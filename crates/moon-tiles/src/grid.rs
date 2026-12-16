//! The geometry of the tile pyramid.
//!
//! Implements the layout half of the source set that `client-compute.md`
//! section 5.3 describes ("datasets are cut into pyramids, each level half
//! the resolution of the one below").
//!
//! # The data grid
//!
//! The data is an equirectangular grid in latitude and longitude on the
//! reference ball, with `rows` rows and `cols = 2 * rows` columns covering
//! the whole globe. Samples are cell centered: data row `r` (counted from
//! the north, first row northernmost) is centered on latitude
//! `90 deg - (r + 1/2) s`, where `s = 180 deg / rows`. Data column `c`
//! (counted eastward from longitude 0) is centered on longitude
//! `(c + 1/2) s`. No sample sits on a pole or on the prime meridian. The
//! measured grid, [`Grid::MOON`], has 23040 rows and 46080 columns (128
//! samples per degree) and tiles of 960 x 960 samples.
//!
//! # Levels and tiles
//!
//! Level 0 has the data's own spacing. Level `k` has spacing `s 2^k`. Every
//! tile holds [`Grid::tile_size`] by [`Grid::tile_size`] samples. A level
//! has [`Grid::tile_rows`] rows and [`Grid::tile_cols`] columns of tiles, as
//! many as it takes to cover the globe, so its tiles form a lattice of
//! samples that may extend past the south pole and past 360 degrees east.
//! The top level, [`Grid::top_level`], is the first whose tiles cover the
//! globe in at most 2 by 1 tiles (level 5 for [`Grid::MOON`]: 24 x 48 tiles
//! at level 0, then 12 x 24, 6 x 12, 3 x 6, 2 x 3, and 1 x 2).
//!
//! # Values
//!
//! Lattice sample `(r, c)` of level 0 is data sample
//! `(min(r, rows - 1), c mod cols)`: past 360 degrees the lattice wraps, past
//! the south pole it repeats the last data row.
//!
//! Lattice sample `(r, c)` of level `k > 0` is the mean of the four samples
//! `(2r + i, 2c + j)`, `i, j` in `{0, 1}`, of level `k - 1`, each taken at
//! row `min(2r + i, data_rows(k - 1) - 1)` and column
//! `(2c + j) mod wrap_cols(k - 1)`, where `data_rows(k) = ceil(rows / 2^k)`
//! and `wrap_cols(k) = cols / 2^k`. The mean is integer arithmetic on the
//! stored values (`crate::tile`), so every level is exact and the same
//! everywhere.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::ops::RangeInclusive;

use crate::tile::{Kind, TileKey};

/// Samples along a side of a tile of the measured grid.
pub const MOON_TILE_SIZE: u32 = 960;

/// The most rows a grid may have: a tile index must fit in 24 bits.
pub const MAX_ROWS: u32 = 1 << 24;

/// The largest tile side.
pub const MAX_TILE_SIZE: u32 = 4096;

/// A data grid and its pyramid (module documentation).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash)]
pub struct Grid {
    rows: u32,
    cols: u32,
    tile: u32,
    top: u8,
}

/// Where a point falls on a level, in lattice sample units: `y` grows to the
/// south and `x` to the east, and sample `(r, c)` sits at `(y, x) = (r, c)`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Position {
    /// The level.
    pub level: u8,
    /// Rows from the center of lattice row 0, southward.
    pub y: f64,
    /// Columns from the center of lattice column 0, eastward.
    pub x: f64,
}

impl Grid {
    /// The measured grid: 128 samples per degree, 23040 rows by 46080
    /// columns, tiles of 960 x 960.
    pub const MOON: Grid = match Grid::new(23040, 46080, MOON_TILE_SIZE) {
        Some(g) => g,
        None => panic!("the measured grid is valid"),
    };

    /// A grid of `rows` by `cols` samples in tiles of `tile` by `tile`, or
    /// `None` when `cols` is not `2 * rows`, `rows` is 0 or above
    /// [`MAX_ROWS`], the tile side is 0 or above [`MAX_TILE_SIZE`], or the
    /// columns do not halve evenly down to the top level.
    pub const fn new(rows: u32, cols: u32, tile: u32) -> Option<Grid> {
        if tile == 0 || tile > MAX_TILE_SIZE {
            return None;
        }
        if rows == 0 || rows > MAX_ROWS || cols as u64 != 2 * rows as u64 {
            return None;
        }
        let mut top: u8 = 0;
        while (rows as u64) > (tile as u64) << top {
            top += 1;
        }
        if top > 0 && !cols.is_multiple_of(1u32 << (top - 1)) {
            return None;
        }
        Some(Grid {
            rows,
            cols,
            tile,
            top,
        })
    }

    /// Samples along a side of a tile.
    pub const fn tile_size(&self) -> u32 {
        self.tile
    }

    /// Samples in a tile.
    pub const fn tile_samples(&self) -> usize {
        (self.tile as usize) * (self.tile as usize)
    }

    /// Data rows.
    pub const fn rows(&self) -> u32 {
        self.rows
    }

    /// Data columns.
    pub const fn cols(&self) -> u32 {
        self.cols
    }

    /// The coarsest level.
    pub const fn top_level(&self) -> u8 {
        self.top
    }

    /// All levels, finest first.
    pub fn levels(&self) -> RangeInclusive<u8> {
        0..=self.top
    }

    /// Rows of tiles on `level`.
    pub const fn tile_rows(&self, level: u8) -> u32 {
        (self.rows as u64).div_ceil((self.tile as u64) << level) as u32
    }

    /// Columns of tiles on `level`.
    pub const fn tile_cols(&self, level: u8) -> u32 {
        (self.cols as u64).div_ceil((self.tile as u64) << level) as u32
    }

    /// Tiles on `level`, of one kind.
    pub const fn tile_count(&self, level: u8) -> u64 {
        self.tile_rows(level) as u64 * self.tile_cols(level) as u64
    }

    /// Lattice rows on `level` (tile rows times the tile size).
    pub const fn lattice_rows(&self, level: u8) -> u32 {
        self.tile_rows(level) * self.tile
    }

    /// Lattice columns on `level`.
    pub const fn lattice_cols(&self, level: u8) -> u32 {
        self.tile_cols(level) * self.tile
    }

    /// Lattice rows of `level` that touch the globe: `ceil(rows / 2^level)`.
    pub const fn data_rows(&self, level: u8) -> u32 {
        (self.rows as u64).div_ceil(1u64 << level) as u32
    }

    /// The period of the lattice columns of `level`: `cols / 2^level`.
    pub const fn wrap_cols(&self, level: u8) -> u32 {
        self.cols >> level
    }

    /// The sample spacing of `level`, radians.
    pub fn spacing(&self, level: u8) -> f64 {
        PI / f64::from(self.rows) * pow2(level)
    }

    /// Samples per radian on `level`.
    pub fn samples_per_radian(&self, level: u8) -> f64 {
        f64::from(self.rows) / PI / pow2(level)
    }

    /// Where latitude `lat` and longitude `lon` (radians) fall on `level`.
    /// The latitude is clamped to the poles and the longitude wrapped into
    /// `[0, 2 pi)`.
    pub fn position(&self, level: u8, lat: f64, lon: f64) -> Position {
        let k = self.samples_per_radian(level);
        let lat = lat.clamp(-FRAC_PI_2, FRAC_PI_2);
        let lon = wrap_lon(lon);
        Position {
            level,
            y: (FRAC_PI_2 - lat) * k - 0.5,
            x: lon * k - 0.5,
        }
    }

    /// The latitude and longitude (radians) of the center of lattice sample
    /// `(r, c)` of `level`.
    pub fn center(&self, level: u8, r: u32, c: u32) -> (f64, f64) {
        let s = self.spacing(level);
        (
            FRAC_PI_2 - (f64::from(r) + 0.5) * s,
            (f64::from(c) + 0.5) * s,
        )
    }

    /// Lattice row index `r` of `level`, clamped to the rows that touch the
    /// globe.
    pub fn lattice_row(&self, level: u8, r: i64) -> u32 {
        r.clamp(0, i64::from(self.data_rows(level)) - 1) as u32
    }

    /// Lattice column index `c` of `level`, wrapped by whole turns into the
    /// lattice.
    pub fn lattice_col(&self, level: u8, c: i64) -> u32 {
        let period = i64::from(self.wrap_cols(level).max(1));
        let width = i64::from(self.lattice_cols(level));
        let mut c = c;
        while c < 0 {
            c += period;
        }
        while c >= width {
            c -= period;
        }
        c as u32
    }

    /// The tile of `kind` holding lattice sample `(r, c)` of `level`, and the
    /// sample's index in it (row major).
    pub fn locate(&self, kind: Kind, level: u8, r: u32, c: u32) -> (TileKey, usize) {
        let key = TileKey {
            kind,
            level,
            row: r / self.tile,
            col: c / self.tile,
        };
        let index = (r % self.tile) as usize * self.tile as usize + (c % self.tile) as usize;
        (key, index)
    }

    /// The data row that level 0 lattice row `r` repeats.
    pub fn data_row(&self, r: u32) -> u32 {
        r.min(self.rows - 1)
    }

    /// The data column that level 0 lattice column `c` repeats.
    pub fn data_col(&self, c: u32) -> u32 {
        c % self.cols
    }

    /// Row `i` (0 or 1) of the level `level - 1` samples under lattice row
    /// `r` of `level`.
    pub fn finer_row(&self, level: u8, r: u32, i: u32) -> u32 {
        (2 * r + i).min(self.data_rows(level - 1) - 1)
    }

    /// Column `j` (0 or 1) of the level `level - 1` samples under lattice
    /// column `c` of `level`.
    pub fn finer_col(&self, level: u8, c: u32, j: u32) -> u32 {
        (2 * c + j) % self.wrap_cols(level - 1)
    }

    /// The ids of the tiles of `kind` on `level` that the 4 x 4 bicubic
    /// stencil at `lat`, `lon` reads, ascending.
    pub fn bicubic_tiles(&self, kind: Kind, level: u8, lat: f64, lon: f64) -> Vec<u64> {
        let p = self.position(level, lat, lon);
        let (r0, c0) = (p.y.floor() as i64, p.x.floor() as i64);
        self.tiles_for_indices(kind, level, (r0 - 1)..=(r0 + 2), (c0 - 1)..=(c0 + 2))
    }

    /// The ids of the tiles of `kind` on `level` that any bicubic stencil in
    /// the latitude range `lat_min..lat_max` and the longitude range
    /// `lon_min..lon_max` (radians, the longitude range may cross 0 and may
    /// span more than a turn) reads, ascending.
    pub fn tiles_for_region(
        &self,
        kind: Kind,
        level: u8,
        lat_min: f64,
        lat_max: f64,
        lon_min: f64,
        lon_max: f64,
    ) -> Vec<u64> {
        let k = self.samples_per_radian(level);
        let lat_lo = lat_min.min(lat_max).clamp(-FRAC_PI_2, FRAC_PI_2);
        let lat_hi = lat_min.max(lat_max).clamp(-FRAC_PI_2, FRAC_PI_2);
        let r_lo = ((FRAC_PI_2 - lat_hi) * k - 0.5).floor() as i64 - 1;
        let r_hi = ((FRAC_PI_2 - lat_lo) * k - 0.5).floor() as i64 + 2;
        let (lon_lo, lon_hi) = (lon_min.min(lon_max), lon_min.max(lon_max));
        let cols = if lon_hi - lon_lo >= TAU {
            -1..=i64::from(self.lattice_cols(level))
        } else {
            let start = wrap_lon(lon_lo);
            let end = start + (lon_hi - lon_lo);
            let c_lo = (start * k - 0.5).floor() as i64 - 1;
            let c_hi = (end * k - 0.5).floor() as i64 + 2;
            c_lo..=c_hi
        };
        self.tiles_for_indices(kind, level, r_lo..=r_hi, cols)
    }

    fn tiles_for_indices(
        &self,
        kind: Kind,
        level: u8,
        rows: RangeInclusive<i64>,
        cols: RangeInclusive<i64>,
    ) -> Vec<u64> {
        let mut tile_rows: Vec<u32> = rows
            .map(|r| self.lattice_row(level, r) / self.tile)
            .collect();
        tile_rows.sort_unstable();
        tile_rows.dedup();
        let period = i64::from(self.wrap_cols(level).max(1));
        let mut tile_cols: Vec<u32> = cols
            .flat_map(|c| {
                [
                    self.lattice_col(level, c) / self.tile,
                    self.lattice_col(level, c.rem_euclid(period)) / self.tile,
                ]
            })
            .collect();
        tile_cols.sort_unstable();
        tile_cols.dedup();
        let mut ids = Vec::with_capacity(tile_rows.len() * tile_cols.len());
        for &row in &tile_rows {
            for &col in &tile_cols {
                ids.push(
                    TileKey {
                        kind,
                        level,
                        row,
                        col,
                    }
                    .id(),
                );
            }
        }
        ids
    }
}

/// The mean of four signed stored values, rounded half away from zero.
pub const fn mean4_i16(a: i16, b: i16, c: i16, d: i16) -> i16 {
    let s = a as i32 + b as i32 + c as i32 + d as i32;
    let m = if s >= 0 { (s + 2) / 4 } else { -((-s + 2) / 4) };
    m as i16
}

/// The mean of four unsigned stored values, rounded half up.
pub const fn mean4_u16(a: u16, b: u16, c: u16, d: u16) -> u16 {
    let s = a as u32 + b as u32 + c as u32 + d as u32;
    ((s + 2) / 4) as u16
}

/// The mean of four bytes, rounded half up.
pub const fn mean4_u8(a: u8, b: u8, c: u8, d: u8) -> u8 {
    let s = a as u32 + b as u32 + c as u32 + d as u32;
    ((s + 2) / 4) as u8
}

/// `lon` wrapped into `[0, 2 pi)`.
fn wrap_lon(lon: f64) -> f64 {
    if (0.0..TAU).contains(&lon) {
        lon
    } else {
        let w = lon - TAU * (lon / TAU).floor();
        if w >= TAU {
            0.0
        } else {
            w
        }
    }
}

/// `2^level`, exact.
fn pow2(level: u8) -> f64 {
    f64::from_bits((1023 + u64::from(level)) << 52)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn measured_levels() {
        let g = Grid::MOON;
        assert_eq!(g.top_level(), 5);
        let shapes: Vec<(u32, u32)> = g
            .levels()
            .map(|l| (g.tile_rows(l), g.tile_cols(l)))
            .collect();
        assert_eq!(
            shapes,
            vec![(24, 48), (12, 24), (6, 12), (3, 6), (2, 3), (1, 2)]
        );
        let deg = g.spacing(0) * 180.0 / PI;
        assert!((deg - 1.0 / 128.0).abs() < 1e-15);
        assert_eq!(g.data_rows(5), 720);
        assert_eq!(g.wrap_cols(5), 1440);
    }

    #[test]
    fn rejects_bad_grids() {
        assert!(Grid::new(0, 0, 960).is_none());
        assert!(Grid::new(100, 300, 960).is_none());
        assert!(Grid::new(360, 720, 0).is_none());
        assert!(Grid::new(360, 720, 120).is_some());
    }

    #[test]
    fn rounding() {
        assert_eq!(mean4_i16(1, 1, 0, 0), 1);
        assert_eq!(mean4_i16(-1, -1, 0, 0), -1);
        assert_eq!(mean4_i16(1, 0, 0, 0), 0);
        assert_eq!(mean4_i16(-3, 0, 0, 0), -1);
        assert_eq!(mean4_i16(i16::MIN, i16::MIN, i16::MIN, i16::MIN), i16::MIN);
        assert_eq!(mean4_u16(u16::MAX, u16::MAX, u16::MAX, u16::MAX), u16::MAX);
        assert_eq!(mean4_u16(1, 1, 0, 0), 1);
        assert_eq!(mean4_u8(255, 0, 0, 0), 64);
        assert_eq!(mean4_u8(255, 255, 255, 255), 255);
    }

    #[test]
    fn positions_and_centers() {
        let g = Grid::MOON;
        for level in g.levels() {
            let (lat, lon) = g.center(level, 17, 33);
            let p = g.position(level, lat, lon);
            assert!((p.y - 17.0).abs() < 1e-6 && (p.x - 33.0).abs() < 1e-6);
        }
        let p = g.position(0, FRAC_PI_2, 0.0);
        assert_eq!((p.y, p.x), (-0.5, -0.5));
        let p = g.position(0, 0.0, -1e-9);
        assert!(p.x > 46079.0 && p.x < 46079.5);
        let p = g.position(0, 0.0, TAU + PI);
        assert!((p.x - 23039.5).abs() < 1e-6);
    }

    #[test]
    fn wrapping_and_clamping() {
        let g = Grid::MOON;
        assert_eq!(g.lattice_col(0, -1), 46079);
        assert_eq!(g.lattice_col(0, 46080), 0);
        assert_eq!(g.lattice_col(5, -1), 1439);
        assert_eq!(g.lattice_row(0, -2), 0);
        assert_eq!(g.lattice_row(5, 900), 719);
        assert_eq!(g.finer_col(1, 23039, 1), 46079);
        assert_eq!(g.finer_row(5, 719, 1), 1439);
    }

    #[test]
    fn region_tiles() {
        let g = Grid::MOON;
        let d = PI / 180.0;
        let ids = g.tiles_for_region(Kind::Heights, 0, 80.2 * d, 80.8 * d, 1.2 * d, 1.8 * d);
        let key = TileKey {
            kind: Kind::Heights,
            level: 0,
            row: 1,
            col: 0,
        };
        assert_eq!(ids, vec![key.id()]);
        let ids = g.tiles_for_region(Kind::Brightness, 0, 0.5 * d, 0.5 * d, -0.5 * d, 0.5 * d);
        let cols: Vec<u32> = ids
            .iter()
            .map(|&i| TileKey::from_id(i).unwrap().col)
            .collect();
        assert_eq!(cols, vec![0, 47]);
        assert_eq!(
            g.tiles_for_region(Kind::Heights, 5, -2.0, 2.0, -4.0, 4.0)
                .len(),
            2
        );
    }
}
