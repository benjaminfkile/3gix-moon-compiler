//! Fixture tiles: a small synthetic world on the real tile grid, for the
//! tests and the conformance vectors.
//!
//! The module asks for tiles of the source set's pyramid ([`GRID`]) by
//! their real ids. The fixtures fill any of those tiles from functions of
//! latitude and longitude, [`height`] and [`albedo`], evaluated at each
//! lattice sample's center on its own level (not the means of the level
//! below: a fixture, not a cut). Every value is made up. Most of the
//! globe is a flat plain at [`PLAIN`], which compresses to little per
//! tile; the features sit near latitude 0 and longitude 0, where the
//! frame's `x` axis meets the surface:
//!
//! - a basin [`BASIN`] degrees across around latitude 0, longitude 0, its
//!   floor at [`BASIN_FLOOR`], with a raised rim and a brighter ring;
//! - a peak of [`PEAK_HEIGHT`] at latitude [`PEAK`];
//! - a ramp across longitude 0 near latitude 1.5 degrees, the edge between
//!   two columns of tiles at every level;
//! - over the plain, the albedo varies with latitude so that polar cells
//!   and tiles see other values than equatorial ones.
//!
//! [`record`] is a frame record for the frame the module fills, as a
//! system layer would answer it; the tests and the conformance vectors
//! pass it as the layer's frames slot.

use std::collections::BTreeMap;

use core::f64::consts::PI;

use gx_core::frame_record::FrameRecord;
use gx_core::units::{Kilograms, Meters, Vec3};
use moon_tiles::tile::albedo_value;
use moon_tiles::{Bright, Kind, Tile, TileKey};

use crate::frame::Frame;
use crate::plan::GRID;

/// The frame id of the fixture record (the layer config's default frame).
pub const FRAME_ID: u64 = 10;

/// The fixture's frame record: parent 3, `root_extent` eight times the
/// reference ball's radius, `max_depth` 6, and a mass of 7.346e22 kg (the
/// mass the module's interior model is built for); the other fields are
/// made up and the module does not read them.
pub fn record() -> FrameRecord {
    FrameRecord {
        empty: false,
        frame_id: FRAME_ID,
        parent_frame_id: 3,
        root_extent: Meters::new(1.38992e7),
        max_depth: 6,
        mass: Kilograms::new(7.346e22),
        j2: 2.0e-4,
        reference_radius: Meters::new(1_737_400.0),
        principal_moments: Vec3::new(8.7e34, 8.7e34, 8.8e34),
    }
}

/// The [`Frame`] of [`record`].
pub fn frame() -> Frame {
    Frame::from_record(&record()).expect("a declared frame")
}

/// One degree, radians.
pub const DEG: f64 = PI / 180.0;

/// The plain everywhere away from the features, meters.
pub const PLAIN: f64 = -1200.0;

/// The basin's radius, degrees.
pub const BASIN: f64 = 0.6;

/// The basin's floor, meters.
pub const BASIN_FLOOR: f64 = -8900.0;

/// The peak's latitude and longitude, and its radius, degrees.
pub const PEAK: (f64, f64, f64) = (-0.9, 1.3, 0.15);

/// The peak's height, meters.
pub const PEAK_HEIGHT: f64 = 9600.0;

/// `(1 - u^2)^2` for `|u| < 1`, else 0: a bump with a continuous slope.
fn bump(u: f64) -> f64 {
    if u.abs() >= 1.0 {
        0.0
    } else {
        let v = 1.0 - u * u;
        v * v
    }
}

/// The fixture's height at latitude `lat` and longitude `lon` (radians),
/// meters.
pub fn height(lat: f64, lon: f64) -> f64 {
    let (la, mut lo) = (lat / DEG, lon / DEG);
    if lo > 180.0 {
        lo -= 360.0;
    }
    let r = (la * la + lo * lo).sqrt() / BASIN;
    let mut h = PLAIN + (BASIN_FLOOR - PLAIN) * bump(r) + 1500.0 * bump((r - 1.0) * 4.0);
    let (pl, po, pr) = PEAK;
    let (dl, dn) = (la - pl, lo - po);
    h += (PEAK_HEIGHT - PLAIN) * bump((dl * dl + dn * dn).sqrt() / pr);
    h += 3000.0 * lo * bump((la - 1.5) / 0.2) * bump(lo / 0.2);
    h
}

/// The fixture's albedo in the long, middle, and short band at latitude
/// `lat` and longitude `lon` (radians), and its valid byte.
pub fn albedo(lat: f64, lon: f64) -> ([f64; 3], u8) {
    let (la, mut lo) = (lat / DEG, lon / DEG);
    if lo > 180.0 {
        lo -= 360.0;
    }
    let polar = (la / 90.0) * (la / 90.0);
    let r = (la * la + lo * lo).sqrt() / BASIN;
    let ring = 0.2 * bump((r - 1.0) * 3.0);
    let base = [
        0.11 + 0.05 * polar,
        0.10 + 0.04 * polar,
        0.08 + 0.03 * polar,
    ];
    let valid = if la.abs() > 70.0 { 128 } else { 255 };
    (base.map(|b| b + ring), valid)
}

/// The fixture tile with id `id`. Panics on an id that is not a tile of
/// [`GRID`].
pub fn tile(id: u64) -> Tile {
    let key = TileKey::from_id(id).expect("a tile id");
    let n = GRID.tile_size();
    let mut centers = Vec::with_capacity(GRID.tile_samples());
    for i in 0..n {
        for j in 0..n {
            centers.push(GRID.center(key.level, key.row * n + i, key.col * n + j));
        }
    }
    match key.kind {
        Kind::Heights => {
            let v = centers
                .iter()
                .map(|&(la, lo)| (height(la, lo) * 2.0).round() as i16)
                .collect();
            Tile::heights(key, v).expect("a full tile")
        }
        Kind::Brightness => {
            let v = centers
                .iter()
                .map(|&(la, lo)| {
                    let (a, measured) = albedo(la, lo);
                    Bright {
                        band: a.map(albedo_value),
                        measured,
                    }
                })
                .collect();
            Tile::brightness(key, v).expect("a full tile")
        }
    }
}

/// The fixture tiles of `ids`.
pub fn tiles(ids: &[u64]) -> BTreeMap<u64, Tile> {
    ids.iter().map(|&id| (id, tile(id))).collect()
}
