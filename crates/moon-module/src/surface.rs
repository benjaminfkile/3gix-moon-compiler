//! The height surface and the brightness of one pyramid level, read from
//! the tiles a key was given.
//!
//! [`Surface::height`] gives exactly the bits of
//! [`moon_tiles::bicubic_height`] (the same operations in the same order)
//! and keeps every 4 x 4 stencil it has read, by its lattice cell, so
//! neighboring points of a cell, far closer together than the data's
//! spacing, read each stencil from the tiles once. [`Surface::albedo`] is
//! [`moon_tiles::bilinear_bright`] of the same level. Every tile of the
//! pyramid exists: there is no fallback to a coarser level.

use std::collections::{BTreeMap, HashMap};

use moon_tiles::interp::{catmull_rom, height_at};
use moon_tiles::{bilinear_bright, Grid, Tile, TileError};

use crate::geodesy::{H_MAX, H_MIN};

/// One level's surface over a set of decoded tiles.
pub struct Surface<'a> {
    grid: Grid,
    level: u8,
    tiles: &'a BTreeMap<u64, Tile>,
    stencil_at: Option<(i64, i64)>,
    stencil: [[f64; 4]; 4],
    /// Every stencil read so far, by the lattice row and column of its
    /// second sample. Only looked up, never iterated.
    stencils: HashMap<(i64, i64), [[f64; 4]; 4]>,
}

impl<'a> Surface<'a> {
    /// The surface of `level` of `grid` over `tiles`.
    pub fn new(grid: Grid, level: u8, tiles: &'a BTreeMap<u64, Tile>) -> Surface<'a> {
        Surface {
            grid,
            level,
            tiles,
            stencil_at: None,
            stencil: [[0.0; 4]; 4],
            stencils: HashMap::new(),
        }
    }

    /// The level.
    pub fn level(&self) -> u8 {
        self.level
    }

    /// The bicubic height at latitude `lat` and longitude `lon` (radians),
    /// meters, bit for bit [`moon_tiles::bicubic_height`].
    pub fn height(&mut self, lat: f64, lon: f64) -> Result<f64, TileError> {
        let p = self.grid.position(self.level, lat, lon);
        let (fy, fx) = (p.y.floor(), p.x.floor());
        let (ty, tx) = (p.y - fy, p.x - fx);
        let (r0, c0) = (fy as i64, fx as i64);
        if self.stencil_at != Some((r0, c0)) {
            self.stencil = match self.stencils.get(&(r0, c0)) {
                Some(&stencil) => stencil,
                None => {
                    let mut stencil = [[0.0f64; 4]; 4];
                    for (i, row) in stencil.iter_mut().enumerate() {
                        for (j, v) in row.iter_mut().enumerate() {
                            *v = height_at(
                                &self.grid,
                                self.tiles,
                                self.level,
                                r0 - 1 + i as i64,
                                c0 - 1 + j as i64,
                            )?;
                        }
                    }
                    self.stencils.insert((r0, c0), stencil);
                    stencil
                }
            };
            self.stencil_at = Some((r0, c0));
        }
        let mut rows = [0.0f64; 4];
        for (row, v) in rows.iter_mut().zip(self.stencil.iter()) {
            *row = catmull_rom(*v, tx);
        }
        Ok(catmull_rom(rows, ty))
    }

    /// [`Surface::height`] clamped to the shell the module assumes the
    /// surface lies in, [`H_MIN`] to [`H_MAX`]. The data lies well inside
    /// it; the clamp makes the surface tiles' `height_floor` a promise
    /// that holds whatever the interpolation does.
    pub fn clamped_height(&mut self, lat: f64, lon: f64) -> Result<f64, TileError> {
        Ok(self.height(lat, lon)?.clamp(H_MIN, H_MAX))
    }

    /// The albedo of the long, middle, and short band (0 to 1) at latitude
    /// `lat` and longitude `lon` (radians): the brightness tiles of the
    /// same level, bilinear.
    pub fn albedo(&self, lat: f64, lon: f64) -> Result<[f64; 3], TileError> {
        let b = bilinear_bright(&self.grid, self.tiles, self.level, lat, lon)?;
        Ok([b[0], b[1], b[2]])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture;
    use crate::plan::GRID;
    use moon_tiles::Kind;

    #[test]
    fn same_bits_as_the_tile_crate() {
        let d = core::f64::consts::PI / 180.0;
        let ids = GRID.tiles_for_region(Kind::Heights, 1, -0.3 * d, 0.3 * d, -0.3 * d, 0.3 * d);
        let tiles = fixture::tiles(&ids);
        let mut s = Surface::new(GRID, 1, &tiles);
        for i in 0..2000 {
            let lat = (f64::from(i) * 0.000_29 - 0.25) * d;
            let lon = (f64::from(i % 97) * 0.0051 - 0.24) * d;
            let a = s.height(lat, lon).unwrap();
            let b = moon_tiles::bicubic_height(&GRID, &tiles, 1, lat, lon).unwrap();
            assert_eq!(a.to_bits(), b.to_bits(), "{i}");
        }
    }
}
