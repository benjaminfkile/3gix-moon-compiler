//! Surface tiles of the frame (`matter-format.md` section 10).
//!
//! The same height surface the cells are built from, as heights above the
//! reference ball ([`R`] for both `radius_xy` and `radius_z`) on the tiles
//! of `gx_core::surface`. Vertex `(i, j)` of a tile, its border ring
//! included, has the direction the core library gives it
//! ([`vertex_direction`]); on a ball the normal is that direction, so its
//! latitude and longitude are the direction's ([`crate::geodesy::lat_lon`]),
//! and its height is the bicubic height of one pyramid level
//! ([`level_for_tile`]): the coarsest whose spacing is no larger than the
//! tile's vertex spacing on the equator. The parent heights are the same
//! computation at the parent tile's level at the same vertices, so they are
//! bit for bit the parent tile's own heights there (a child's even vertex
//! is its parent's vertex, section 10.1); at level 0 they are the tile's
//! own. Heights below the data's spacing are the smooth interpolation;
//! nothing is invented.
//!
//! Albedo: the brightness tiles of the tile's level, bilinear, per band,
//! rounded to the format's `u8` (`value / 255`). Roughness: [`ROUGHNESS`]
//! everywhere. Radiating temperature: [`SURFACE_TEMPERATURE`] everywhere.
//! `height_floor`: [`H_MIN`], below every height the surface can take
//! (the heights are clamped to it, [`Surface::clamped_height`]).

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI};

use gx_core::key::SurfaceKey;
use gx_core::surface::{vertex_direction, SurfaceTile, HEIGHT_SIDE, PARENT_SIDE, TILE_QUADS};
use moon_tiles::{Tile, TileError};

use crate::compile::ROUGHNESS;
use crate::geodesy::{lat_lon, H_MIN, R};
use crate::interior::SURFACE_TEMPERATURE;
use crate::plan::{region_tiles, ANGLE_MARGIN, GRID};
use crate::surface::Surface;

/// Deepest surface level this module builds; deeper keys are empty. At
/// level 12 the vertex spacing is about 10 m, well below the data's 237 m.
pub const MAX_LEVEL: u8 = 12;

/// The pyramid level a tile of `level` reads: the coarsest whose sample
/// spacing on the equator is no larger than the tile's vertex spacing
/// there (a quarter of the equator over `TILE_QUADS * 2^level`).
pub fn level_for_tile(level: u8) -> u8 {
    let spacing = FRAC_PI_2 * R / (TILE_QUADS as f64 * (1u64 << level) as f64);
    let base = R * GRID.spacing(0);
    let mut k = 0u8;
    while k < GRID.top_level() && base * (2u64 << k) as f64 <= spacing {
        k += 1;
    }
    k
}

/// Latitude and longitude (radians) of the tile vertex `(i, j)`.
fn vertex_lat_lon(key: &SurfaceKey, i: i64, j: i64) -> (f64, f64) {
    lat_lon(vertex_direction(key, i, j))
}

/// Whether the tile holds a pole: a polar face whose tile covers the
/// face's center.
fn holds_pole(key: &SurfaceKey) -> bool {
    if key.face < 4 {
        return false;
    }
    let half = 1u32 << key.level >> 1;
    let covers = |t: u32| key.level == 0 || t == half || t + 1 == half;
    covers(key.x) && covers(key.y)
}

/// The latitude and longitude box of the tile's vertices and its parent
/// heights' vertices, borders included (radians, longitudes unwrapped). A
/// tile within `pole_margin` radians of a pole reaches it and spans every
/// longitude: the bicubic stencil there reads rows across the pole, at
/// other longitudes.
fn bounds(key: &SurfaceKey, pole_margin: f64) -> (f64, f64, f64, f64) {
    // The parent heights' border reaches one parent vertex (two of the
    // tile's) past the tile on every side.
    let last = TILE_QUADS as i64 + 2;
    let (lat0, lon0) = vertex_lat_lon(key, -2, -2);
    let (mut lat_lo, mut lat_hi, mut lon_lo, mut lon_hi) = (lat0, lat0, lon0, lon0);
    for j in -2..=last {
        for i in -2..=last {
            let (lat, mut lon) = vertex_lat_lon(key, i, j);
            if lon - lon0 > PI {
                lon -= 2.0 * PI;
            } else if lon - lon0 < -PI {
                lon += 2.0 * PI;
            }
            lat_lo = lat_lo.min(lat);
            lat_hi = lat_hi.max(lat);
            lon_lo = lon_lo.min(lon);
            lon_hi = lon_hi.max(lon);
        }
    }
    let north = holds_pole(key) && key.face == 4 || lat_hi + pole_margin >= FRAC_PI_2;
    let south = holds_pole(key) && key.face == 5 || lat_lo - pole_margin <= -FRAC_PI_2;
    if north || south {
        return (
            if south {
                -FRAC_PI_2
            } else {
                lat_lo - ANGLE_MARGIN
            },
            if north {
                FRAC_PI_2
            } else {
                lat_hi + ANGLE_MARGIN
            },
            -PI - 1.0,
            PI + 1.0,
        );
    }
    (
        lat_lo - ANGLE_MARGIN,
        lat_hi + ANGLE_MARGIN,
        lon_lo - ANGLE_MARGIN,
        lon_hi + ANGLE_MARGIN,
    )
}

/// The source tiles of a surface key: the height and brightness tiles of
/// its level's pyramid level and of its parent's, over the tile's box,
/// ascending and unique. None for levels past [`MAX_LEVEL`]. The caller
/// checks the frame.
pub fn sources(key: &SurfaceKey) -> Vec<u64> {
    if key.level > MAX_LEVEL {
        return Vec::new();
    }
    let pole_margin = 4.0 * GRID.spacing(GRID.top_level());
    let (la0, la1, lo0, lo1) = bounds(key, pole_margin);
    let mut ids = region_tiles(level_for_tile(key.level), la0, la1, lo0, lo1);
    if let Some(p) = key.parent() {
        ids.extend(region_tiles(level_for_tile(p.level), la0, la1, lo0, lo1));
    }
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// One surface tile, or `None` for a tile with no surface (past
/// [`MAX_LEVEL`]). The caller checks the frame.
pub fn tile(
    key: &SurfaceKey,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<Option<SurfaceTile>, TileError> {
    if key.level > MAX_LEVEL {
        return Ok(None);
    }
    let mut own = Surface::new(GRID, level_for_tile(key.level), tiles);
    let last = TILE_QUADS as i64;
    let mut heights = Vec::with_capacity(HEIGHT_SIDE * HEIGHT_SIDE);
    for j in -1..=(last + 1) {
        for i in -1..=(last + 1) {
            let (lat, lon) = vertex_lat_lon(key, i, j);
            heights.push(own.clamped_height(lat, lon)? as f32);
        }
    }
    let half = last / 2;
    let mut parent = key
        .parent()
        .map(|p| Surface::new(GRID, level_for_tile(p.level), tiles));
    let mut parent_heights = Vec::with_capacity(PARENT_SIDE * PARENT_SIDE);
    for m in -1..=(half + 1) {
        for k in -1..=(half + 1) {
            let (lat, lon) = vertex_lat_lon(key, 2 * k, 2 * m);
            let sf = parent.as_mut().unwrap_or(&mut own);
            parent_heights.push(sf.clamped_height(lat, lon)? as f32);
        }
    }
    let byte = |v: f64| (v * 255.0).round().clamp(0.0, 255.0) as u8;
    let count = (last as usize + 1) * (last as usize + 1);
    let mut albedo = Vec::with_capacity(count);
    for j in 0..=last {
        for i in 0..=last {
            let (lat, lon) = vertex_lat_lon(key, i, j);
            albedo.push(own.albedo(lat, lon)?.map(byte));
        }
    }
    Ok(Some(SurfaceTile {
        key: *key,
        radius_xy: R,
        radius_z: R,
        height_floor: H_MIN,
        heights,
        parent_heights,
        albedo,
        roughness: vec![byte(ROUGHNESS); count],
        temperature: vec![SURFACE_TEMPERATURE as f32; count],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixture;

    #[test]
    fn levels_get_finer_with_the_tile_level() {
        let levels: Vec<u8> = (0..=MAX_LEVEL).map(level_for_tile).collect();
        assert_eq!(levels[0], GRID.top_level());
        assert_eq!(levels[MAX_LEVEL as usize], 0);
        assert!(levels.windows(2).all(|w| w[1] <= w[0]));
    }

    #[test]
    fn parent_heights_are_the_parents_own() {
        let child = SurfaceKey::new(fixture::FRAME_ID, 0, 6, 33, 17).unwrap();
        let parent = child.parent().unwrap();
        let mut ids = sources(&child);
        ids.extend(sources(&parent));
        let tiles = fixture::tiles(&ids);
        let c = tile(&child, &tiles).unwrap().unwrap();
        let p = tile(&parent, &tiles).unwrap().unwrap();
        // The child is the parent's (1, 1) quadrant: its even vertex
        // (2k, 2m) is the parent's vertex (32 + k, 32 + m).
        for m in 0..=32i64 {
            for k in 0..=32i64 {
                assert_eq!(
                    c.parent_height(k, m).to_bits(),
                    p.height(32 + k, 32 + m).to_bits(),
                    "vertex ({k}, {m})"
                );
            }
        }
    }

    #[test]
    fn neighbors_share_their_edge_heights() {
        let left = SurfaceKey::new(fixture::FRAME_ID, 2, 5, 9, 4).unwrap();
        let right = SurfaceKey::new(fixture::FRAME_ID, 2, 5, 10, 4).unwrap();
        let mut ids = sources(&left);
        ids.extend(sources(&right));
        let tiles = fixture::tiles(&ids);
        let l = tile(&left, &tiles).unwrap().unwrap();
        let r = tile(&right, &tiles).unwrap().unwrap();
        for j in -1..=65i64 {
            for d in -1..=1i64 {
                assert_eq!(l.height(64 + d, j).to_bits(), r.height(d, j).to_bits());
            }
        }
    }
}
