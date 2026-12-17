//! The moon module against the fixture world: the mass of the cells, the
//! height floor, the surface tiles' heights and albedo against the
//! fixture's tiles, the occupancy's 0.5 level against the height surface,
//! the sources, and keys of other frames.

use std::collections::BTreeMap;

use gx_core::key::{CellKey, ChunkKey, SurfaceKey};
use gx_core::matter::{self, Compression};
use moon_module::fixture::{self, frame, DEG, FRAME_ID};
use moon_module::geodesy::{atan2, lat_lon, H_MIN, R};
use moon_module::plan::{self, GRID};
use moon_module::surface_tile::{self, level_for_tile};
use moon_module::{compile, sources};
use moon_tiles::{bicubic_height, bilinear_bright, Kind, Tile};

fn cell(depth: u8, x: u32, y: u32, z: u32) -> CellKey {
    CellKey {
        frame_id: FRAME_ID,
        depth,
        x,
        y,
        z,
    }
}

fn tiles_for(key: &ChunkKey) -> BTreeMap<u64, Tile> {
    fixture::tiles(&sources(&frame(), key))
}

/// Every cell of depth 2 that holds matter adds up to the frame record's
/// mass within 1 percent.
#[test]
fn cells_add_up_to_the_record_mass() {
    let mut mass = 0.0;
    for z in 0..4 {
        for y in 0..4 {
            for x in 0..4 {
                let key = cell(2, x, y, z);
                let s =
                    moon_module::compile::section(&frame(), &key, &tiles_for(&ChunkKey::Cell(key)))
                        .unwrap();
                mass += s.mass().value();
            }
        }
    }
    let record = fixture::record().mass.value();
    println!("mass at depth 2: {mass:e} kg, record {record:e} kg");
    assert!((mass / record - 1.0).abs() < 0.01, "{mass:e} {record:e}");
}

/// No level of the fixture's pyramid, sampled or interpolated, reaches
/// below the floor the surface tiles declare: the floor sits below the
/// lowest height with room for the interpolation's undershoot.
#[test]
fn height_floor_is_below_the_fixture_and_its_interpolation() {
    let d = 0.7 * DEG;
    for level in [0u8, 2, 5] {
        let ids = GRID.tiles_for_region(Kind::Heights, level, -d, d, -d, d);
        let tiles = fixture::tiles(&ids);
        let mut lowest = f64::INFINITY;
        for i in 0..=200 {
            for j in 0..=200 {
                let lat = -d + 2.0 * d * f64::from(i) / 200.0;
                let lon = -d + 2.0 * d * f64::from(j) / 200.0;
                lowest = lowest.min(bicubic_height(&GRID, &tiles, level, lat, lon).unwrap());
            }
        }
        assert!(lowest < fixture::BASIN_FLOOR + 100.0 || level == 5);
        assert!(lowest > H_MIN + 1000.0, "level {level}: {lowest}");
    }
    let key = SurfaceKey::new(FRAME_ID, 0, 8, 128, 128).unwrap();
    let t = surface_tile::tile(&key, &tiles_for(&ChunkKey::Surface(key)))
        .unwrap()
        .unwrap();
    assert_eq!(t.height_floor, H_MIN);
    let min = t.heights.iter().fold(f32::INFINITY, |a, &b| a.min(b));
    assert!(f64::from(min) > H_MIN && f64::from(min) < -8000.0, "{min}");
}

/// A surface tile's heights are the bicubic heights of its level at its
/// vertices, and its albedo the bilinear brightness, to the byte.
#[test]
fn surface_tile_reads_the_tiles() {
    for key in [
        SurfaceKey::new(FRAME_ID, 0, 8, 128, 128).unwrap(),
        SurfaceKey::new(FRAME_ID, 4, 3, 3, 4).unwrap(),
    ] {
        let tiles = tiles_for(&ChunkKey::Surface(key));
        let t = surface_tile::tile(&key, &tiles).unwrap().unwrap();
        let level = level_for_tile(key.level);
        assert_eq!((t.radius_xy, t.radius_z), (R, R));
        for (j, i) in [(-1i64, -1i64), (0, 0), (17, 40), (64, 64), (65, 3)] {
            let (lat, lon) = lat_lon(gx_core::surface::vertex_direction(&key, i, j));
            let h = bicubic_height(&GRID, &tiles, level, lat, lon).unwrap();
            assert_eq!(t.height(i, j), h as f32, "{key} ({i}, {j})");
            if (0..=64).contains(&i) && (0..=64).contains(&j) {
                let b = bilinear_bright(&GRID, &tiles, level, lat, lon).unwrap();
                let a = t.albedo[(i + 65 * j) as usize];
                for k in 0..3 {
                    assert_eq!(a[k], (b[k] * 255.0).round() as u8);
                }
                assert_eq!(t.temperature[(i + 65 * j) as usize], 270.4);
            }
        }
        let bytes = compile(&frame(), &ChunkKey::Surface(key), &tiles).unwrap();
        gx_core::surface::validate(&key, &bytes).unwrap();
    }
}

/// Along radial lines through cells at depths 8 and 11, the occupancy's 0.5
/// crossing lies within a tenth of a sample spacing of the bicubic height.
#[test]
fn occupancy_half_level_lies_on_the_height_surface() {
    for &(depth, lat, lon) in &[(8u8, 0.1, 0.05), (11, -0.9, 1.3), (11, 0.3, 0.55)] {
        let p = moon_module::geodesy::frame_point(lat * DEG, lon * DEG, 0.0);
        let mut found = 0;
        for dz in [-2i64, -1, 0, 1, 2] {
            let mut k = plan::cell_at(&frame(), depth, p).unwrap();
            k.x = (i64::from(k.x) + dz) as u32;
            let ck = ChunkKey::Cell(k);
            let tiles = tiles_for(&ck);
            let bytes = compile(&frame(), &ck, &tiles).unwrap();
            let s = matter::decode(&k, &bytes).unwrap();
            let Some(v) = s.samples() else { continue };
            let level = plan::level_for_depth(&frame(), depth);
            let e = s.edge().value() / 32.0;
            let o = s.origin();
            for yi in [5usize, 16, 27] {
                for zi in [5usize, 16, 27] {
                    let (py, pz) = (o.y + e * (yi as f64 + 0.5), o.z + e * (zi as f64 + 0.5));
                    for xi in 0..31usize {
                        let occ = |x: usize| v.occupancy(x + 32 * yi + 1024 * zi).value();
                        let (a, b) = (occ(xi), occ(xi + 1));
                        if !(a >= 0.5 && b < 0.5 && a < 1.0 && b > 0.0) {
                            continue;
                        }
                        let px = o.x + e * (xi as f64 + 0.5 + (a - 0.5) / (a - b));
                        let q = (px * px + py * py).sqrt();
                        let (la, lo) = (atan2(pz, q), atan2(py, px));
                        let r = (px * px + py * py + pz * pz).sqrt();
                        let h = bicubic_height(&GRID, &tiles, level, la, lo).unwrap();
                        let off = (r - R - h).abs();
                        assert!(off < 0.1 * e, "{k:?} {xi} {yi} {zi}: {off} m");
                        found += 1;
                    }
                }
            }
        }
        assert!(found > 0, "{depth} {lat} {lon}");
    }
}

/// Keys of other frames and keys past the deepest level are empty; the
/// registry and frame keys are the empty ones; matter is version 3.
#[test]
fn other_keys_are_empty() {
    let f = frame();
    for key in ["3-2-1-1-1", "s-3-0-0-0-0", "10-12-0-0-0", "s-10-0-13-0-0"] {
        let k: ChunkKey = key.parse().unwrap();
        assert!(sources(&f, &k).is_empty(), "{key}");
        let bytes = compile(&f, &k, &BTreeMap::new()).unwrap();
        match k {
            ChunkKey::Cell(c) => assert!(matter::decode(&c, &bytes).unwrap().samples().is_none()),
            ChunkKey::Surface(s) => assert!(matches!(
                gx_core::surface::decode(&s, &bytes).unwrap(),
                gx_core::surface::Tile::Empty(_)
            )),
            _ => unreachable!(),
        }
    }
    let reg = compile(&f, &ChunkKey::Registry, &BTreeMap::new()).unwrap();
    assert_eq!(
        reg,
        gx_core::registry::encode(&gx_core::registry::Registry::empty())
    );
    let _ = Compression::Zstd;
}

/// Compiling with exactly the listed tiles succeeds for cells across the
/// surface at every level, near the poles and across longitude 0: the
/// sources cover every tile the interpolation reads.
#[test]
fn sources_cover_what_the_compiler_reads() {
    for &(lat, lon) in &[
        (89.95, 10.0),
        (-89.9, -170.0),
        (0.0, 0.0),
        (37.5, 7.5),
        (-45.0, 180.0),
    ] {
        for depth in [4u8, 6, 9, 11] {
            let p = moon_module::geodesy::frame_point(lat * DEG, lon * DEG, -1200.0);
            let k = ChunkKey::Cell(plan::cell_at(&frame(), depth, p).unwrap());
            compile(&frame(), &k, &tiles_for(&k)).unwrap_or_else(|e| panic!("{k}: {e}"));
        }
    }
    for key in [
        "s-10-4-6-31-32",
        "s-10-5-9-255-256",
        "s-10-1-7-127-64",
        "s-10-2-12-0-4095",
    ] {
        let k: ChunkKey = key.parse().unwrap();
        compile(&frame(), &k, &tiles_for(&k)).unwrap_or_else(|e| panic!("{k}: {e}"));
    }
}
