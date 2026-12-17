//! The chunk compiler: one chunk key and its tiles in, one validated
//! section out.
//!
//! Builds the frame's matter in the format of `matter-format.md` sections
//! 3 and 5 (matter format version 3, with occupancy), its surface tiles in
//! that of section 10 ([`crate::surface_tile`]):
//!
//! - `registry`: the empty registry (section 5.3). The module declares no
//!   frames; the system module declares the frame this one fills.
//! - `frame-{id}`: the empty frame record (section 11.2), for the same
//!   reason.
//! - A cell: [`crate::plan::plan`] says what it needs. An empty plan gives
//!   an empty section (section 3.4). Otherwise the cell is sampled at
//!   [`RESOLUTION`] per axis, each sample averaging `SUBSAMPLES^3`
//!   stratified points: the cell is divided into `(SUBSAMPLES *
//!   RESOLUTION)^3` equal boxes and each box contributes its center.
//! - Surface tiles and cells of other frames: empty.
//!
//! # A point
//!
//! A point is solid when its height above the reference ball is at or
//! below the height surface there, vacuum above: solid below [`R_SOLID`],
//! vacuum above [`R_VACUUM`], otherwise by its latitude, longitude, and
//! height ([`crate::geodesy`]) against the bicubic height of the plan's
//! level ([`Surface::clamped_height`]). A solid point carries the interior
//! density and temperature at its radius ([`crate::interior`]).
//!
//! # A sample
//!
//! Occupancy (`matter-format.md` section 3.3) is the share of the sample
//! below the surface: a linear ramp of the height of the sample's center
//! below the surface, twice as wide as the sample reaches along the
//! vertical (the radial direction's spread over the cell axes), clamped to
//! 0 and 1. Both ends of any grid edge the surface crosses lie on the
//! ramp, so occupancy is linear in the distance to the surface there and
//! its 0.5 level lies on the height surface between sample centers.
//! Samples of an interior cell have occupancy 1.
//!
//! Density is the occupancy times the mean interior density at the
//! sample's points. Temperature is the density-weighted mean over the
//! points counted as solid (all of them when the occupancy is 1; if none
//! is, the value at the center). The radiating temperature is the
//! temperature at the radius of the sub-cube's farthest corner: opaque
//! matter radiates from its outer side, so a sample that reaches the
//! surface shows the surface's [`SURFACE_TEMPERATURE`]. The albedo of a
//! sample of a surface cell is the brightness at the sample center's
//! latitude and longitude on the plan's level ([`Surface::albedo`]); an
//! interior cell, which no light reaches, takes [`INTERIOR_ALBEDO`]. State
//! is solid, roughness [`ROUGHNESS`], attenuation 0 (opaque). A cell whose
//! samples are all vacuum is an empty section.
//!
//! # Determinism
//!
//! Points are visited in sample index order and, inside a sample, z, then
//! y, then x; sums run in that order in `f64` with plain operators. The
//! tiles are decoded once per call into a `BTreeMap`. The surface's stencil
//! cache is a hash map that is only looked up, never iterated. Nothing
//! depends on time, randomness, or the environment.
//!
//! [`SURFACE_TEMPERATURE`]: crate::interior::SURFACE_TEMPERATURE

use std::collections::BTreeMap;

use gx_core::error::ValidationError;
use gx_core::frame_record::{self, FrameRecord};
use gx_core::key::{CellGeometry, CellKey, ChunkKey};
use gx_core::matter::{self, Compression, Sample, Samples, Section, State};
use gx_core::registry::{self, Registry};
use gx_core::units::{Attenuation, Density, Kelvin, Ratio};
use moon_tiles::{Tile, TileError};

use crate::frame::{Frame, RESOLUTION, SUBSAMPLES};
use crate::geodesy::{atan2, H_MAX, H_MIN, R, R_SOLID, R_VACUUM};
use crate::interior;
use crate::plan::{self, Plan, GRID};
use crate::surface::Surface;

/// Roughness of the whole surface and of every solid sample: one
/// documented constant, a rough powdery surface.
pub const ROUGHNESS: f64 = 0.9;

/// Albedo of the samples of an interior cell, three bands long to short
/// wavelength. No light reaches them; a made-up middle value.
pub const INTERIOR_ALBEDO: [f64; 3] = [0.15, 0.15, 0.15];

/// Why a key could not be compiled.
#[derive(Clone, Debug, PartialEq)]
pub enum CompileError {
    /// A tile did not decode, or one the plan listed is missing.
    Tile(TileError),
    /// The section breaks a rule of the format.
    Invalid(ValidationError),
}

impl core::fmt::Display for CompileError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            CompileError::Tile(e) => write!(f, "{e}"),
            CompileError::Invalid(e) => write!(f, "section is invalid: {e}"),
        }
    }
}

impl std::error::Error for CompileError {}

impl From<TileError> for CompileError {
    fn from(e: TileError) -> Self {
        CompileError::Tile(e)
    }
}

impl From<ValidationError> for CompileError {
    fn from(e: ValidationError) -> Self {
        CompileError::Invalid(e)
    }
}

/// The source tile ids a key needs, ascending and unique: none for the
/// registry, a frame key, and keys of other frames; the plan's tiles for a
/// cell; the surface tile's tiles for a surface key.
pub fn sources(frame: &Frame, key: &ChunkKey) -> Vec<u64> {
    match key {
        ChunkKey::Registry | ChunkKey::Frame(_) => Vec::new(),
        ChunkKey::Cell(cell) => plan::sources(frame, cell),
        ChunkKey::Surface(tile) if tile.frame_id == frame.frame_id => {
            crate::surface_tile::sources(tile)
        }
        ChunkKey::Surface(_) => Vec::new(),
    }
}

/// Decodes the tiles passed to the module, each checked against its id.
pub fn decode_tiles<'a>(
    tiles: impl IntoIterator<Item = (u64, &'a [u8])>,
) -> Result<BTreeMap<u64, Tile>, TileError> {
    let mut out = BTreeMap::new();
    for (id, bytes) in tiles {
        out.insert(id, Tile::decode_id(id, bytes)?);
    }
    Ok(out)
}

/// Compiles one key to its bytes, validated with the library validator.
/// `tiles` must hold the tiles [`sources`] lists for the key.
pub fn compile(
    frame: &Frame,
    key: &ChunkKey,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<Vec<u8>, CompileError> {
    let bytes = match key {
        ChunkKey::Registry => registry::encode(&Registry::empty()),
        ChunkKey::Frame(id) => frame_record::encode(&FrameRecord::empty(*id)),
        ChunkKey::Cell(cell) => matter::encode(&section(frame, cell, tiles)?, Compression::Zstd),
        ChunkKey::Surface(key) if key.frame_id == frame.frame_id => {
            match crate::surface_tile::tile(key, tiles)? {
                Some(t) => gx_core::surface::encode(&t, Compression::Zstd),
                None => gx_core::surface::encode_empty(key),
            }
        }
        ChunkKey::Surface(key) => gx_core::surface::encode_empty(key),
    };
    gx_core::validate(&key.to_string(), &bytes)?;
    Ok(bytes)
}

/// The section of one cell, before encoding. See the module documentation.
pub fn section(
    frame: &Frame,
    key: &CellKey,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<Section, CompileError> {
    let g = plan::geometry(frame, key);
    let samples = match plan::plan(frame, key) {
        Plan::Empty => None,
        Plan::Interior => Some(sample_cell(&g, None)?),
        Plan::Surface { level, .. } => {
            let mut surface = Surface::new(GRID, level, tiles);
            Some(sample_cell(&g, Some(&mut surface))?)
        }
    };
    match samples {
        Some(s) if (0..s.len()).any(|i| s.density(i).value() > 0.0) => {
            Ok(Section::new(*key, g.origin, g.edge, RESOLUTION, s)?)
        }
        _ => Ok(Section::empty(*key, g.origin, g.edge)?),
    }
}

/// The points of a cell: `SUBSAMPLES` per sample along each axis, the
/// centers of the `(SUBSAMPLES * RESOLUTION)^3` equal boxes.
struct Points {
    /// Points per sample along an axis.
    s: usize,
    /// Points per cell along an axis.
    m: usize,
    /// Frame coordinates of the points along each axis, meters.
    c: [Vec<f64>; 3],
    /// Distance from the polar axis and longitude of every column of
    /// points, computed once the first time a column needs them.
    columns: Vec<Option<(f64, f64)>>,
}

impl Points {
    fn new(g: &CellGeometry) -> Points {
        let s = SUBSAMPLES as usize;
        let m = s * usize::from(RESOLUTION);
        let step = g.edge.value() / m as f64;
        let coords = |origin: f64| -> Vec<f64> {
            (0..m).map(|k| origin + step * (k as f64 + 0.5)).collect()
        };
        Points {
            s,
            m,
            c: [coords(g.origin.x), coords(g.origin.y), coords(g.origin.z)],
            columns: vec![None; m * m],
        }
    }

    /// The squared radius of point `(i, j, k)`.
    fn r2(&self, i: usize, j: usize, k: usize) -> f64 {
        let (x, y, z) = (self.c[0][i], self.c[1][j], self.c[2][k]);
        x * x + y * y + z * z
    }

    /// Distance from the polar axis and longitude of the column of points
    /// `(i, j)`.
    fn column(&mut self, i: usize, j: usize) -> (f64, f64) {
        let (px, py) = (self.c[0][i], self.c[1][j]);
        *self.columns[j * self.m + i]
            .get_or_insert_with(|| ((px * px + py * py).sqrt(), atan2(py, px)))
    }

    /// The point index ranges of sample `(x, y, z)`.
    fn ranges(&self, x: usize, y: usize, z: usize) -> [core::ops::Range<usize>; 3] {
        let s = self.s;
        [x * s..(x + 1) * s, y * s..(y + 1) * s, z * s..(z + 1) * s]
    }
}

/// Sums over the points of one sample, each in visiting order.
#[derive(Default)]
struct Sums {
    /// Interior density over every point.
    full: f64,
    /// Interior density over the points counted as solid.
    rho: f64,
    /// Density times temperature over those points.
    rho_t: f64,
}

impl Sums {
    fn add_solid(&mut self, d: f64, r: f64) {
        self.rho += d;
        self.rho_t += d * interior::temperature(r);
    }
}

/// Sums a sample every point of which is solid.
fn all_solid(pts: &Points, x: usize, y: usize, z: usize) -> Sums {
    let mut sums = Sums::default();
    let [ri, rj, rk] = pts.ranges(x, y, z);
    for k in rk {
        for j in rj.clone() {
            for i in ri.clone() {
                let r = pts.r2(i, j, k).sqrt();
                let d = interior::density(r);
                sums.full += d;
                sums.add_solid(d, r);
            }
        }
    }
    sums
}

/// Sums a sample the surface may cross: each point is solid or vacuum as
/// the module documentation says.
fn classified(
    pts: &mut Points,
    x: usize,
    y: usize,
    z: usize,
    sf: &mut Surface,
) -> Result<Sums, TileError> {
    let mut sums = Sums::default();
    let [ri, rj, rk] = pts.ranges(x, y, z);
    for k in rk {
        for j in rj.clone() {
            for i in ri.clone() {
                let r = pts.r2(i, j, k).sqrt();
                let d = interior::density(r);
                sums.full += d;
                let solid = if r < R_SOLID {
                    true
                } else if r > R_VACUUM {
                    false
                } else {
                    let (p, lon) = pts.column(i, j);
                    let lat = atan2(pts.c[2][k], p);
                    r - R <= sf.clamped_height(lat, lon)?
                };
                if solid {
                    sums.add_solid(d, r);
                }
            }
        }
    }
    Ok(sums)
}

/// Samples a cell. With no surface every point is solid (an interior
/// cell); with one, each sample's occupancy comes first, from its center,
/// and says how much of the sample its points need.
fn sample_cell(g: &CellGeometry, mut surface: Option<&mut Surface>) -> Result<Samples, TileError> {
    let n = usize::from(RESOLUTION);
    let mut pts = Points::new(g);
    let total = f64::from(SUBSAMPLES * SUBSAMPLES * SUBSAMPLES);
    let e = g.edge.value() / n as f64;
    let centers = |o: f64| -> Vec<f64> { (0..n).map(|i| o + e * (i as f64 + 0.5)).collect() };
    let (sx, sy, sz) = (
        centers(g.origin.x),
        centers(g.origin.y),
        centers(g.origin.z),
    );
    let mut out = Vec::with_capacity(n * n * n);
    for (z, &pz) in sz.iter().enumerate() {
        for (y, &py) in sy.iter().enumerate() {
            for (x, &px) in sx.iter().enumerate() {
                let r_c = (px * px + py * py + pz * pz).sqrt();
                let (fill, sums, albedo) = match surface.as_deref_mut() {
                    None => (1.0, all_solid(&pts, x, y, z), INTERIOR_ALBEDO),
                    Some(sf) => {
                        let h = r_c - R;
                        // The radial direction's spread over the axes.
                        let width = if r_c > 0.0 {
                            2.0 * e * (px.abs() + py.abs() + pz.abs()) / r_c
                        } else {
                            2.0 * e
                        };
                        let p = (px * px + py * py).sqrt();
                        let (lat, lon) = (atan2(pz, p), atan2(py, px));
                        let fill = if h > H_MAX + width {
                            0.0
                        } else if h < H_MIN - width {
                            1.0
                        } else {
                            let top = sf.clamped_height(lat, lon)?;
                            (0.5 + (top - h) / width).clamp(0.0, 1.0)
                        };
                        if fill as f32 == 0.0 {
                            // More than half the ramp above the surface
                            // (or a share too small to store): vacuum.
                            out.push(Sample::VACUUM);
                            continue;
                        }
                        let albedo = sf.albedo(lat, lon)?;
                        if fill < 1.0 {
                            (fill, classified(&mut pts, x, y, z, sf)?, albedo)
                        } else {
                            (fill, all_solid(&pts, x, y, z), albedo)
                        }
                    }
                };
                let Sums {
                    full,
                    mut rho,
                    mut rho_t,
                } = sums;
                if rho == 0.0 {
                    // The center is within the ramp but no point counted:
                    // take the values at the center.
                    let d = interior::density(r_c);
                    rho = d;
                    rho_t = d * interior::temperature(r_c);
                }
                // Opaque matter radiates from its outer side: the
                // temperature at the sub-cube's farthest radius.
                let far = |origin: f64, i: usize| -> f64 {
                    let lo = origin + e * i as f64;
                    let hi = origin + e * (i + 1) as f64;
                    (lo * lo).max(hi * hi)
                };
                let r_top = (far(g.origin.x, x) + far(g.origin.y, y) + far(g.origin.z, z)).sqrt();
                out.push(Sample {
                    density: Density::new(fill * full / total),
                    state: State::Solid,
                    temperature: Kelvin::new(rho_t / rho),
                    radiating_temperature: Kelvin::new(interior::temperature(r_top)),
                    albedo: albedo.map(Ratio::new),
                    roughness: Ratio::new(ROUGHNESS),
                    attenuation: Attenuation::new(0.0),
                    occupancy: Ratio::new(fill),
                });
            }
        }
    }
    Ok(Samples::from_samples(out))
}
