//! A fixed digest over everything this crate computes.
//!
//! [`digest`] encodes a set of tiles of both kinds with fixed contents,
//! decodes them back, and interpolates them at fixed points on every level,
//! and hashes every byte and every `f64` bit pattern that comes out. The
//! native test pins the digest, and `scripts/ci.sh` runs the same function
//! compiled to WebAssembly under Node and requires the same digest
//! (`space-model.md` section 4 item 6, determinism checks). It needs no
//! input, so the check has nothing to disagree about but the code.

use std::collections::BTreeMap;

use gx_core::sha256::{Sha256, DIGEST_LEN};

use crate::grid::Grid;
use crate::interp::{bicubic_height, bilinear_bright, nearest_bright, nearest_height};
use crate::tile::{Bright, Kind, Tile, TileKey};

/// The grid of the check: 240 by 480 samples in tiles of 120, levels 0 to 1.
pub const GRID: Grid = match Grid::new(240, 480, 120) {
    Some(g) => g,
    None => panic!("the check grid is valid"),
};

/// A fixed value of lattice sample `(r, c)` of `level`, mixed so that tiles
/// do not compress to nothing.
pub fn pattern(level: u8, r: u32, c: u32) -> i16 {
    let a = (r as i64 * 7919 + c as i64 * 104_729 + level as i64 * 31) % 4001 - 2000;
    let b = ((r as i64 - 100) * (c as i64 - 250)) % 9000;
    (a + b) as i16
}

/// Every tile of every level of [`GRID`], both kinds, filled from
/// [`pattern`].
pub fn tiles() -> BTreeMap<u64, Tile> {
    let n = GRID.tile_size();
    let mut out = BTreeMap::new();
    for level in GRID.levels() {
        for row in 0..GRID.tile_rows(level) {
            for col in 0..GRID.tile_cols(level) {
                let mut h = Vec::with_capacity(GRID.tile_samples());
                let mut b = Vec::with_capacity(GRID.tile_samples());
                for i in 0..n {
                    for j in 0..n {
                        let v = pattern(level, row * n + i, col * n + j);
                        h.push(v);
                        let u = (i32::from(v) + 32768) as u16;
                        b.push(Bright {
                            band: [u, u.rotate_left(3), u ^ 0x5a5a],
                            measured: (u >> 8) as u8,
                        });
                    }
                }
                let key = |kind| TileKey {
                    kind,
                    level,
                    row,
                    col,
                };
                for t in [
                    Tile::heights(key(Kind::Heights), h).expect("a full tile"),
                    Tile::brightness(key(Kind::Brightness), b).expect("a full tile"),
                ] {
                    out.insert(t.id(), t);
                }
            }
        }
    }
    out
}

/// The digest (module documentation).
pub fn digest() -> [u8; DIGEST_LEN] {
    let mut h = Sha256::new();
    let tiles = tiles();
    let mut decoded = BTreeMap::new();
    for (&id, tile) in &tiles {
        let bytes = tile.encode();
        h.update(&id.to_le_bytes());
        h.update(&(bytes.len() as u64).to_le_bytes());
        h.update(&bytes);
        let back = Tile::decode_id(id, &bytes).expect("the tile decodes");
        assert_eq!(&back, tile, "the tile round trips");
        decoded.insert(id, back);
    }
    for level in GRID.levels() {
        for i in 0..32u32 {
            for j in 0..32u32 {
                // Latitudes from pole to pole and longitudes past both ends.
                let lat = (f64::from(i) / 31.0 - 0.5) * core::f64::consts::PI;
                let lon = (f64::from(j) / 31.0 - 0.5) * 2.2 * core::f64::consts::PI + 0.001;
                let v = bicubic_height(&GRID, &decoded, level, lat, lon).expect("every tile");
                let n = nearest_height(&GRID, &decoded, level, lat, lon).expect("every tile");
                let l = bilinear_bright(&GRID, &decoded, level, lat, lon).expect("every tile");
                let b = nearest_bright(&GRID, &decoded, level, lat, lon).expect("every tile");
                h.update(&v.to_bits().to_le_bytes());
                h.update(&n.to_bits().to_le_bytes());
                for x in l {
                    h.update(&x.to_bits().to_le_bytes());
                }
                for x in b.band {
                    h.update(&x.to_le_bytes());
                }
                h.update(&[b.measured]);
            }
        }
    }
    h.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digest_is_pinned() {
        let want = include_str!("../../../conformance/tiles-digest.sha256").trim();
        assert_eq!(gx_core::sha256::to_hex(&digest()), want);
    }
}
