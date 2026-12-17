//! What one cell needs: nothing, the interior profile alone, or the
//! surface at one level of the tile pyramid and the tiles that level holds
//! for the cell.
//!
//! This is the `gx_sources` half of the module (`client-compute.md` section
//! 4.1): [`plan`] is a function of the chunk key and the frame's record
//! ([`Frame`]) alone, and the compiler ([`crate::compile`]) follows the
//! same plan, so the tiles it reads are always among the ones the plan
//! listed.
//!
//! # Classes
//!
//! The surface lies between the radii [`R_SOLID`] and [`R_VACUUM`]. The
//! cell cube is tested against that shell with its exact range of radius:
//!
//! - [`Plan::Empty`]: the cube is entirely above `R_VACUUM`, or deeper than
//!   [`MAX_DEPTH`], or in another frame than the record's. No sources, an
//!   empty section.
//! - [`Plan::Interior`]: the cube is entirely below `R_SOLID`. No sources;
//!   every sample is solid with the interior profile.
//! - [`Plan::Surface`]: the cube meets the shell. The level and the tiles
//!   below.
//!
//! # Level
//!
//! [`level_for_depth`]: the coarsest level whose sample spacing on the
//! equator is no larger than the cell's sample spacing, and level 0 (the
//! data's spacing) from depth 10 on. Below the data's spacing the surface
//! is the smooth bicubic interpolation of level 0: nothing is invented.
//!
//! # Tiles
//!
//! The height and brightness tiles of the level that the bicubic stencil
//! (and the bilinear one inside it) may read anywhere in the cell's range
//! of latitude and longitude, from [`Grid::tiles_for_region`]. On a ball
//! latitude is the angle above the equatorial plane, largest at the corner
//! of `(p, z)` (distance from the axis, height above the equator) with the
//! largest `z` and, for positive `z`, the smallest `p`; longitude is
//! bounded by the four corners of the cube's projection on the equatorial
//! plane, or spans every longitude if that rectangle holds the polar axis.
//! Both are widened by [`ANGLE_MARGIN`] for rounding. Every tile of the
//! pyramid exists; there is no presence map.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use gx_core::key::{CellGeometry, CellKey};
use gx_core::units::Meters;
use moon_tiles::{Grid, Kind};

use crate::frame::{Frame, MAX_DEPTH, RESOLUTION};
use crate::geodesy::{atan2, R, R_SOLID, R_VACUUM};

/// The grid the module reads: the source data's grid ([`Grid::MOON`]).
pub const GRID: Grid = Grid::MOON;

/// Radians added on every side of a cell's latitude and longitude range,
/// about 2 mm on the surface: far more than the rounding of the bound and
/// of the per-point conversion, far less than a sample.
pub const ANGLE_MARGIN: f64 = 1e-9;

/// What one cell needs. See the module documentation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Plan {
    /// No matter: an empty section, no sources.
    Empty,
    /// Every point is below the surface: the interior profile alone, no
    /// sources.
    Interior,
    /// The cell meets the surface shell.
    Surface {
        /// The pyramid level the surface is read from.
        level: u8,
        /// The tiles of that level the cell may read, both kinds,
        /// ascending and unique.
        tiles: Vec<u64>,
    },
}

/// The cube of a cell in a frame of the record's `root_extent`.
pub fn geometry(frame: &Frame, key: &CellKey) -> CellGeometry {
    key.geometry(Meters::new(frame.root_extent))
}

/// The plan of one cell.
pub fn plan(frame: &Frame, key: &CellKey) -> Plan {
    if key.frame_id != frame.frame_id || key.depth > MAX_DEPTH {
        return Plan::Empty;
    }
    let b = Bounds::of(&geometry(frame, key));
    let (r2_min, r2_max) = b.r2_range();
    if r2_min > R_VACUUM * R_VACUUM {
        return Plan::Empty;
    }
    if r2_max < R_SOLID * R_SOLID {
        return Plan::Interior;
    }
    let level = level_for_depth(frame, key.depth);
    let (la0, la1) = b.latitude_range();
    let (lo0, lo1) = b.longitude_range();
    Plan::Surface {
        level,
        tiles: region_tiles(level, la0, la1, lo0, lo1),
    }
}

/// The height and brightness tiles of `level` any stencil in the region
/// reads, ascending and unique (heights first: their ids are smaller).
pub fn region_tiles(level: u8, la0: f64, la1: f64, lo0: f64, lo1: f64) -> Vec<u64> {
    let mut ids = GRID.tiles_for_region(Kind::Heights, level, la0, la1, lo0, lo1);
    ids.extend(GRID.tiles_for_region(Kind::Brightness, level, la0, la1, lo0, lo1));
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// The tiles a cell needs: the plan's tiles, or none.
pub fn sources(frame: &Frame, key: &CellKey) -> Vec<u64> {
    match plan(frame, key) {
        Plan::Surface { tiles, .. } => tiles,
        _ => Vec::new(),
    }
}

/// The pyramid level a cell of `depth` reads (module documentation): the
/// largest level `k` with `R * spacing(0) * 2^k` at most the cell's sample
/// spacing `root_extent / 2^depth / RESOLUTION`, and 0 if none is.
pub fn level_for_depth(frame: &Frame, depth: u8) -> u8 {
    let spacing = frame.root_extent / (1u64 << depth) as f64 / f64::from(RESOLUTION);
    let base = R * GRID.spacing(0);
    let mut level = 0u8;
    while level < GRID.top_level() && base * (2u64 << level) as f64 <= spacing {
        level += 1;
    }
    level
}

/// The cell of the record's frame at `depth` that holds the frame point
/// `p` (meters), or `None` if `p` is outside the frame's cube.
pub fn cell_at(frame: &Frame, depth: u8, p: [f64; 3]) -> Option<CellKey> {
    let cells = 1u64 << depth;
    let edge = frame.root_extent / cells as f64;
    let index = |v: f64| -> Option<u32> {
        let i = ((v + frame.root_extent / 2.0) / edge).floor();
        (i >= 0.0 && i < cells as f64).then_some(i as u32)
    };
    Some(CellKey {
        frame_id: frame.frame_id,
        depth,
        x: index(p[0])?,
        y: index(p[1])?,
        z: index(p[2])?,
    })
}

/// The cube of a cell as per-axis intervals, meters.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Bounds {
    /// `[x0, x1]`.
    pub x: (f64, f64),
    /// `[y0, y1]`.
    pub y: (f64, f64),
    /// `[z0, z1]`.
    pub z: (f64, f64),
}

impl Bounds {
    /// The cube of a cell.
    pub fn of(g: &CellGeometry) -> Bounds {
        let e = g.edge.value();
        let o = g.origin;
        Bounds {
            x: (o.x, o.x + e),
            y: (o.y, o.y + e),
            z: (o.z, o.z + e),
        }
    }

    /// The smallest and largest squared radius over the cube: the point of
    /// the box nearest the center and its farthest corner.
    pub fn r2_range(&self) -> (f64, f64) {
        let (mut lo, mut hi) = (0.0, 0.0);
        for (a, b) in [self.x, self.y, self.z] {
            let near = nearest_to_zero(a, b);
            let far = if a.abs() > b.abs() { a } else { b };
            lo += near * near;
            hi += far * far;
        }
        (lo, hi)
    }

    /// The smallest and largest distance from the polar axis over the
    /// cube.
    pub fn p_range(&self) -> (f64, f64) {
        let nx = nearest_to_zero(self.x.0, self.x.1);
        let ny = nearest_to_zero(self.y.0, self.y.1);
        let fx = self.x.0.abs().max(self.x.1.abs());
        let fy = self.y.0.abs().max(self.y.1.abs());
        ((nx * nx + ny * ny).sqrt(), (fx * fx + fy * fy).sqrt())
    }

    /// A range holding the latitude of every point of the cube, radians.
    pub fn latitude_range(&self) -> (f64, f64) {
        let (p_min, p_max) = self.p_range();
        let (z0, z1) = self.z;
        let hi = if z1 > 0.0 {
            if p_min == 0.0 {
                FRAC_PI_2
            } else {
                atan2(z1, p_min)
            }
        } else {
            atan2(z1, p_max)
        };
        let lo = if z0 < 0.0 {
            if p_min == 0.0 {
                -FRAC_PI_2
            } else {
                atan2(z0, p_min)
            }
        } else {
            atan2(z0, p_max)
        };
        (lo - ANGLE_MARGIN, hi + ANGLE_MARGIN)
    }

    /// A range holding the longitude of every point of the cube, radians,
    /// possibly reaching past `pi` or `-pi`; wider than `2 pi` when the
    /// cube holds part of the polar axis.
    pub fn longitude_range(&self) -> (f64, f64) {
        let (x0, x1) = self.x;
        let (y0, y1) = self.y;
        if x0 <= 0.0 && 0.0 <= x1 && y0 <= 0.0 && 0.0 <= y1 {
            return (-PI - 1.0, PI + 1.0);
        }
        // The rectangle does not hold the axis, so it spans less than pi
        // as seen from it and its extreme directions are corners.
        let a0 = atan2(y0, x0);
        let (mut lo, mut hi) = (a0, a0);
        for (x, y) in [(x1, y0), (x0, y1), (x1, y1)] {
            let mut a = atan2(y, x);
            if a - a0 > PI {
                a -= TAU;
            } else if a - a0 < -PI {
                a += TAU;
            }
            lo = lo.min(a);
            hi = hi.max(a);
        }
        (lo - ANGLE_MARGIN, hi + ANGLE_MARGIN)
    }
}

/// The value of `[a, b]` nearest zero.
fn nearest_to_zero(a: f64, b: f64) -> f64 {
    if b < 0.0 {
        b
    } else if a > 0.0 {
        a
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture::{frame, FRAME_ID};

    #[test]
    fn levels_by_depth() {
        let levels: Vec<u8> = (0..=MAX_DEPTH)
            .map(|d| level_for_depth(&frame(), d))
            .collect();
        assert_eq!(levels, [5, 5, 5, 5, 5, 5, 4, 3, 2, 1, 0, 0]);
    }

    #[test]
    fn classes() {
        let key = |d, x, y, z| CellKey {
            frame_id: FRAME_ID,
            depth: d,
            x,
            y,
            z,
        };
        let plan = |k: &CellKey| plan(&frame(), k);
        assert_eq!(plan(&key(8, 128, 128, 128)), Plan::Interior);
        assert_eq!(plan(&key(4, 0, 0, 0)), Plan::Empty);
        assert_eq!(plan(&key(MAX_DEPTH + 1, 0, 0, 0)), Plan::Empty);
        assert_eq!(
            plan(&CellKey {
                frame_id: FRAME_ID + 1,
                ..key(2, 1, 1, 1)
            }),
            Plan::Empty
        );
        // The whole frame needs the top level: both tiles of each kind.
        match plan(&key(0, 0, 0, 0)) {
            Plan::Surface { level: 5, tiles } => assert_eq!(tiles.len(), 4),
            other => panic!("{other:?}"),
        }
    }
}
