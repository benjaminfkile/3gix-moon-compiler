//! Reading values off a level: the nearest sample, bicubic (Catmull-Rom)
//! interpolation of heights, and bilinear interpolation of brightness,
//! across tile edges.
//!
//! A module reads its source tiles through these functions
//! (`client-compute.md` section 4, `gx_compile` receives the tiles
//! `gx_sources` asked for). The caller supplies the tiles, normally the ones
//! [`Grid::bicubic_tiles`] or [`Grid::tiles_for_region`] listed. Stencils
//! that reach past 360 degrees wrap and stencils that reach past a pole are
//! clamped, as [`Grid::lattice_col`] and [`Grid::lattice_row`] describe.
//!
//! The arithmetic is `+`, `-`, `*`, `/`, and `floor` on `f64`, written as
//! separate operations (Rust never fuses them), so the result is bitwise the
//! same natively and in WebAssembly.

use std::collections::BTreeMap;

use crate::grid::Grid;
use crate::tile::{albedo, meters, Bright, Kind, Tile, TileError};

/// Where an interpolator gets tiles from.
pub trait TileSource {
    /// The tile with this id, or `None` if the caller did not supply it.
    fn tile(&self, id: u64) -> Option<&Tile>;
}

impl TileSource for BTreeMap<u64, Tile> {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.get(&id)
    }
}

impl TileSource for [Tile] {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.iter().find(|t| t.id() == id)
    }
}

impl TileSource for Vec<Tile> {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.as_slice().tile(id)
    }
}

/// The tile of `kind` holding lattice sample index `(r, c)` on `level`,
/// after wrapping and clamping, and the sample's index in it.
fn tile_at<'a, S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &'a S,
    kind: Kind,
    level: u8,
    r: i64,
    c: i64,
) -> Result<(&'a Tile, usize), TileError> {
    let (key, index) = grid.locate(
        kind,
        level,
        grid.lattice_row(level, r),
        grid.lattice_col(level, c),
    );
    let id = key.id();
    let tile = tiles.tile(id).ok_or(TileError::Missing(id))?;
    Ok((tile, index))
}

/// The height in meters of lattice sample index `(r, c)` on `level`, after
/// wrapping and clamping.
pub fn height_at<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    r: i64,
    c: i64,
) -> Result<f64, TileError> {
    let (tile, index) = tile_at(grid, tiles, Kind::Heights, level, r, c)?;
    let v = tile.height(index).ok_or(TileError::WrongKind(tile.key()))?;
    Ok(meters(v))
}

/// The brightness sample at lattice index `(r, c)` on `level`, after
/// wrapping and clamping.
pub fn bright_at<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    r: i64,
    c: i64,
) -> Result<Bright, TileError> {
    let (tile, index) = tile_at(grid, tiles, Kind::Brightness, level, r, c)?;
    tile.bright(index).ok_or(TileError::WrongKind(tile.key()))
}

/// The lattice indices of the sample whose cell holds `lat`, `lon`.
fn nearest_index(grid: &Grid, level: u8, lat: f64, lon: f64) -> (i64, i64) {
    let p = grid.position(level, lat, lon);
    ((p.y + 0.5).floor() as i64, (p.x + 0.5).floor() as i64)
}

/// The height in meters of the sample whose cell holds latitude `lat` and
/// longitude `lon` (radians) on `level`.
pub fn nearest_height<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    lat: f64,
    lon: f64,
) -> Result<f64, TileError> {
    let (r, c) = nearest_index(grid, level, lat, lon);
    height_at(grid, tiles, level, r, c)
}

/// The brightness sample whose cell holds latitude `lat` and longitude
/// `lon` (radians) on `level`.
pub fn nearest_bright<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    lat: f64,
    lon: f64,
) -> Result<Bright, TileError> {
    let (r, c) = nearest_index(grid, level, lat, lon);
    bright_at(grid, tiles, level, r, c)
}

/// The height in meters at latitude `lat` and longitude `lon` (radians) on
/// `level`, interpolated bicubically (Catmull-Rom, separable, columns first)
/// from the 4 x 4 samples around the point. Passes through every sample
/// exactly; between samples it is smooth with a continuous slope.
pub fn bicubic_height<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    lat: f64,
    lon: f64,
) -> Result<f64, TileError> {
    let p = grid.position(level, lat, lon);
    let (fy, fx) = (p.y.floor(), p.x.floor());
    let (ty, tx) = (p.y - fy, p.x - fx);
    let (r0, c0) = (fy as i64, fx as i64);
    let mut rows = [0.0f64; 4];
    for (i, row) in rows.iter_mut().enumerate() {
        let r = r0 - 1 + i as i64;
        let mut v = [0.0f64; 4];
        for (j, value) in v.iter_mut().enumerate() {
            *value = height_at(grid, tiles, level, r, c0 - 1 + j as i64)?;
        }
        *row = catmull_rom(v, tx);
    }
    Ok(catmull_rom(rows, ty))
}

/// The albedo of the long, middle, and short band (0 to 1) and the valid
/// byte divided by 255 (0 to 1) at latitude `lat` and longitude `lon` (radians) on
/// `level`, interpolated bilinearly from the 2 x 2 samples around the point.
pub fn bilinear_bright<S: TileSource + ?Sized>(
    grid: &Grid,
    tiles: &S,
    level: u8,
    lat: f64,
    lon: f64,
) -> Result<[f64; 4], TileError> {
    let p = grid.position(level, lat, lon);
    let (fy, fx) = (p.y.floor(), p.x.floor());
    let (ty, tx) = (p.y - fy, p.x - fx);
    let (r0, c0) = (fy as i64, fx as i64);
    let mut out = [0.0f64; 4];
    for i in 0..2i64 {
        let wy = if i == 0 { 1.0 - ty } else { ty };
        for j in 0..2i64 {
            let wx = if j == 0 { 1.0 - tx } else { tx };
            let b = bright_at(grid, tiles, level, r0 + i, c0 + j)?;
            let w = wy * wx;
            for (k, o) in out.iter_mut().take(3).enumerate() {
                *o += w * albedo(b.band[k]);
            }
            out[3] += w * (f64::from(b.measured) / 255.0);
        }
    }
    Ok(out)
}

/// The Catmull-Rom spline through `p[1]` (at `t = 0`) and `p[2]` (at
/// `t = 1`), with tangents from the outer points.
pub fn catmull_rom(p: [f64; 4], t: f64) -> f64 {
    let [p0, p1, p2, p3] = p;
    let a = p2 - p0;
    let b = 2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3;
    let c = 3.0 * (p1 - p2) + p3 - p0;
    p1 + 0.5 * t * (a + t * (b + t * c))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tile::TileKey;

    const G: Grid = match Grid::new(8, 16, 4) {
        Some(g) => g,
        None => panic!("valid"),
    };

    /// Every tile of level 0, both kinds, with values from the data index.
    fn tiles() -> BTreeMap<u64, Tile> {
        let mut out = BTreeMap::new();
        for row in 0..G.tile_rows(0) {
            for col in 0..G.tile_cols(0) {
                let (mut h, mut b) = (Vec::new(), Vec::new());
                for i in 0..4 {
                    for j in 0..4 {
                        let (r, c) = (row * 4 + i, col * 4 + j);
                        h.push((r * 100 + c) as i16);
                        b.push(Bright {
                            band: [(r * 1000 + c) as u16, 0, u16::MAX],
                            measured: 255,
                        });
                    }
                }
                let k = |kind| TileKey {
                    kind,
                    level: 0,
                    row,
                    col,
                };
                let t = Tile::heights(k(Kind::Heights), h).unwrap();
                out.insert(t.id(), t);
                let t = Tile::brightness(k(Kind::Brightness), b).unwrap();
                out.insert(t.id(), t);
            }
        }
        out
    }

    #[test]
    fn passes_through_samples_and_wraps() {
        let t = tiles();
        for r in 0..8u32 {
            for c in 0..16u32 {
                let (lat, lon) = G.center(0, r, c);
                let want = f64::from(r * 100 + c) * 0.5;
                assert_eq!(nearest_height(&G, &t, 0, lat, lon).unwrap(), want);
                let b = bicubic_height(&G, &t, 0, lat, lon).unwrap();
                assert!((b - want).abs() < 1e-9);
                let l = bilinear_bright(&G, &t, 0, lat, lon).unwrap();
                assert!((l[0] - albedo((r * 1000 + c) as u16)).abs() < 1e-12);
                assert!((l[2] - 1.0).abs() < 1e-12 && (l[3] - 1.0).abs() < 1e-12);
            }
        }
        // Halfway between the last column and the first, across 0.
        let (lat, _) = G.center(0, 3, 0);
        let l = bilinear_bright(&G, &t, 0, lat, 0.0).unwrap();
        let want = 0.5 * (albedo(3015) + albedo(3000));
        assert!((l[0] - want).abs() < 1e-12);
    }

    #[test]
    fn missing_tiles_are_reported() {
        let t: BTreeMap<u64, Tile> = BTreeMap::new();
        assert!(matches!(
            nearest_height(&G, &t, 0, 0.1, 0.1),
            Err(TileError::Missing(_))
        ));
    }
}
