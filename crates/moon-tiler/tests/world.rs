//! Cutting a synthetic world written in both raw formats: every tile of
//! both kinds against an independent computation from the definitions,
//! the manifest, the same bytes on 1 and 3 threads, resuming, and the
//! checks on the raw files.

use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use gx_core::manifest;
use moon_tiler::brightness::BrightnessSource;
use moon_tiler::cut::{cut, finish, tile_path, CutOptions, MANIFEST_FILE};
use moon_tiler::heights::HeightsFile;
use moon_tiler::synth::{self, WacShape};
use moon_tiler::wac::{file_name, Mosaic};
use moon_tiles::tile::{albedo_value, Samples, FILLED, MEASURED};
use moon_tiles::{Bright, Grid, Kind, Tile, TileKey};

/// 360 by 720 samples (2 per degree) in tiles of 120: levels 0 to 2, a
/// lattice wider than the globe on level 1, and a partial last tile row on
/// level 1.
const G: Grid = match Grid::new(360, 720, 120) {
    Some(g) => g,
    None => panic!("valid"),
};

/// Maps at 1.2 samples per degree: 85 lines of 108 samples per file.
const SHAPE: WacShape = WacShape { res: 1.2 };

fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn world(dir: &Path) -> (PathBuf, PathBuf) {
    let heights = dir.join("heights.img");
    let wac = dir.join("wac");
    synth::write_heights(&heights, G).unwrap();
    synth::write_wac(&wac, SHAPE).unwrap();
    (heights, wac)
}

fn cut_world(heights: &Path, wac: &Path, out: &Path, threads: usize) -> [u8; 32] {
    let opts = CutOptions {
        threads,
        progress: false,
    };
    let mut h = HeightsFile::open(heights, G).unwrap();
    cut(&mut h, G, out, opts).unwrap();
    let mut b = BrightnessSource::open(wac, G).unwrap();
    cut(&mut b, G, out, opts).unwrap();
    finish(out).unwrap().manifest_hash
}

/// Builds every level of a pyramid from its level 0 lattice by the
/// definition in `moon_tiles::grid`, with `mean` the mean of four.
fn pyramid<T: Copy>(level0: Vec<T>, mean: impl Fn([T; 4]) -> T) -> Vec<(u32, Vec<T>)> {
    let mut levels = vec![(G.lattice_cols(0), level0)];
    for k in 1..=G.top_level() {
        let (pw, prev) = levels.last().unwrap().clone();
        let prows = G.rows().div_ceil(1 << (k - 1));
        let pcols = G.cols() >> (k - 1);
        let w = G.lattice_cols(k);
        let mut cur = Vec::new();
        for r in 0..G.lattice_rows(k) {
            for c in 0..w {
                let at = |i: u32, j: u32| {
                    let rr = (2 * r + i).min(prows - 1);
                    let cc = (2 * c + j) % pcols;
                    prev[(rr * pw + cc) as usize]
                };
                cur.push(mean([at(0, 0), at(0, 1), at(1, 0), at(1, 1)]));
            }
        }
        levels.push((w, cur));
    }
    levels
}

fn level0<T: Copy>(data: impl Fn(u32, u32) -> T) -> Vec<T> {
    let mut v = Vec::new();
    for r in 0..G.lattice_rows(0) {
        for c in 0..G.lattice_cols(0) {
            v.push(data(r.min(G.rows() - 1), c % G.cols()));
        }
    }
    v
}

/// The brightness of every data sample, computed from the synthetic maps'
/// values directly: resampled, then filled by searching rows outward.
fn reference_brightness() -> Vec<Bright> {
    let (rows, cols) = (G.rows(), G.cols());
    let res = SHAPE.res;
    let s = 180.0 / f64::from(rows);
    // Lattice lines 23 (just north of 70 degrees north) to 192 (just south
    // of 70 south) are in files; lattice samples sit half a sample east of
    // whole multiples of the spacing and lines half a line south.
    let value = |j: i64, i: i64| -> Option<[f64; 3]> {
        if !(23..=192).contains(&j) {
            return None;
        }
        let i = i.rem_euclid(432) as u32;
        let v: Vec<f64> = (0..5)
            .map(|m| synth::wac_value(m, j as u32, i).map(f64::from))
            .collect::<Option<_>>()?;
        Some([(v[2] + v[3] + v[4]) / 3.0, v[1], v[0]])
    };
    let mut out = vec![Bright::default(); (rows * cols) as usize];
    for r in 0..rows {
        let y = (f64::from(r) + 0.5) * s * res - 0.5;
        let (j, ty) = (y.floor() as i64, y - y.floor());
        for c in 0..cols {
            let x = (f64::from(c) + 0.5) * s * res - 0.5;
            let (i, tx) = (x.floor() as i64, x - x.floor());
            let q = [
                value(j, i),
                value(j, i + 1),
                value(j + 1, i),
                value(j + 1, i + 1),
            ];
            let o = &mut out[(r * cols + c) as usize];
            if let [Some(a), Some(b), Some(cc), Some(d)] = q {
                o.band = [0, 1, 2].map(|k| {
                    let top = (1.0 - tx) * a[k] + tx * b[k];
                    let bottom = (1.0 - tx) * cc[k] + tx * d[k];
                    albedo_value(2.0 * ((1.0 - ty) * top + ty * bottom))
                });
                o.measured = MEASURED;
            }
        }
    }
    let w = cols as i64 * 10 / 360;
    let measured = out.clone();
    let window = |r: u32, c: u32| -> Vec<Bright> {
        (-w..=w)
            .map(|d| {
                measured[(r * cols) as usize + (c as i64 + d).rem_euclid(cols as i64) as usize]
            })
            .filter(|b| b.measured == MEASURED)
            .collect()
    };
    for r in 0..rows {
        for c in 0..cols {
            if measured[(r * cols + c) as usize].measured == MEASURED {
                continue;
            }
            let mut band = [0u16; 3];
            'search: for d in 0..rows as i64 {
                for rr in [r as i64 - d, r as i64 + d] {
                    if !(0..rows as i64).contains(&rr) {
                        continue;
                    }
                    let found = window(rr as u32, c);
                    if !found.is_empty() {
                        let n = found.len() as u64;
                        band = [0, 1, 2].map(|k| {
                            let sum: u64 = found.iter().map(|b| u64::from(b.band[k])).sum();
                            ((sum + n / 2) / n) as u16
                        });
                        break 'search;
                    }
                }
            }
            out[(r * cols + c) as usize].band = band;
        }
    }
    out
}

fn read(out: &Path, key: TileKey) -> Tile {
    Tile::decode_id(key.id(), &fs::read(tile_path(out, key)).unwrap()).unwrap()
}

#[test]
fn cuts_the_synthetic_world_by_the_definitions() {
    let dir = scratch("world");
    let (heights, wac) = world(&dir);
    let out = dir.join("out");
    let start = Instant::now();
    let hash = cut_world(&heights, &wac, &out, 3);
    println!(
        "cut of the {} x {} synthetic world: {:.3} s",
        G.rows(),
        G.cols(),
        start.elapsed().as_secs_f64()
    );

    let h = pyramid(level0(|r, c| synth::height(&G, r, c)), |[a, b, c, d]| {
        let s = i32::from(a) + i32::from(b) + i32::from(c) + i32::from(d);
        (if s >= 0 { (s + 2) / 4 } else { -((-s + 2) / 4) }) as i16
    });
    let bright = reference_brightness();
    let cols = G.cols();
    let b = pyramid(
        level0(|r, c| bright[(r * cols + c) as usize]),
        |q: [Bright; 4]| {
            let m = |f: &dyn Fn(&Bright) -> u32| ((q.iter().map(f).sum::<u32>() + 2) / 4) as u16;
            Bright {
                band: [0, 1, 2].map(|k| m(&|x: &Bright| u32::from(x.band[k]))),
                measured: m(&|x: &Bright| u32::from(x.measured)) as u8,
            }
        },
    );
    // The synthetic world has both measured and filled samples, and every
    // sample of the rows the maps do not reach (rows 0 to 38, north of
    // 70.5 degrees; the files reach half a lattice line past 70) is filled.
    let filled = bright.iter().filter(|x| x.measured == FILLED).count();
    assert!(filled > 0 && filled < bright.len() / 2, "{filled} filled");
    assert!(bright[..(cols * 39) as usize]
        .iter()
        .all(|x| x.measured == FILLED));

    let n = G.tile_size();
    let mut count = 0u64;
    for level in G.levels() {
        for row in 0..G.tile_rows(level) {
            for col in 0..G.tile_cols(level) {
                let at = |w: u32, i: u32, j: u32| ((row * n + i) * w + col * n + j) as usize;
                let key = |kind| TileKey {
                    kind,
                    level,
                    row,
                    col,
                };
                let (w, want) = &h[level as usize];
                let Samples::Heights(got) = read(&out, key(Kind::Heights)).samples().clone() else {
                    panic!("a heights tile")
                };
                let (wb, wantb) = &b[level as usize];
                let Samples::Brightness(gotb) = read(&out, key(Kind::Brightness)).samples().clone()
                else {
                    panic!("a brightness tile")
                };
                for i in 0..n {
                    for j in 0..n {
                        let k = (i * n + j) as usize;
                        assert_eq!(got[k], want[at(*w, i, j)], "heights {level} {row} {col}");
                        assert_eq!(
                            gotb[k],
                            wantb[at(*wb, i, j)],
                            "brightness {level} {row} {col} sample {i} {j}"
                        );
                    }
                }
                count += 2;
            }
        }
    }
    let m = manifest::decode(&fs::read(out.join(MANIFEST_FILE)).unwrap()).unwrap();
    assert_eq!(m.entries().len() as u64, count);
    assert_eq!(
        manifest::manifest_hash(&fs::read(out.join(MANIFEST_FILE)).unwrap()),
        hash
    );

    // One thread writes the same bytes, and a second run writes nothing.
    let out1 = dir.join("out1");
    assert_eq!(cut_world(&heights, &wac, &out1, 1), hash);
    let mut again = BrightnessSource::open(&wac, G).unwrap();
    let r = cut(&mut again, G, &out1, CutOptions::default()).unwrap();
    assert_eq!(r.written, 0);
}

#[test]
fn checks_the_raw_files() {
    let dir = scratch("world-checks");
    let (heights, wac) = world(&dir);
    let other = Grid::new(180, 360, 120).unwrap();
    let e = HeightsFile::open(&heights, other).err().unwrap();
    assert!(e.0.contains("expected 129600"), "{e}");

    let m = Mosaic::open(&wac).unwrap();
    assert_eq!((m.width, m.lines), (432, 193));
    assert!((m.fy - 0.5).abs() < 1e-9 && (m.fx - 0.5).abs() < 1e-9);

    let gone = wac.join(file_name("566NM", "S2250"));
    let bytes = fs::read(&gone).unwrap();
    fs::write(&gone, &bytes[..bytes.len() - 4]).unwrap();
    let e = Mosaic::open(&wac).err().unwrap();
    assert!(e.0.contains("the label needs"), "{e}");
    fs::remove_file(&gone).unwrap();
    assert!(Mosaic::open(&wac).is_err());

    let out = dir.join("out");
    assert!(finish(&out).is_err());
}
