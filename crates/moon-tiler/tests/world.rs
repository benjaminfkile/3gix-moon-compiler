//! Cutting a synthetic world written in both raw formats, with and without
//! the polar files: every tile of both kinds against an independent
//! computation from the definitions (the projection, the factors, the
//! blend, and the valid byte of the caps among them),
//! the manifest, the same bytes on 1 and 3 threads, resuming, and the
//! checks on the raw files.

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use gx_core::{detmath, manifest};
use moon_tiler::brightness::{write_factors, BrightnessSource, FACTORS_FILE};
use moon_tiler::cut::{
    cut, finish, tile_path, CutOptions, FinishReport, MANIFEST_FILE, SUMMARY_FILE,
};
use moon_tiler::heights::HeightsFile;
use moon_tiler::synth::{self, CapShape, WacShape};
use moon_tiler::wac::{file_name, Mosaic};
use moon_tiles::tile::{albedo_value, Samples, FILLED, MEASURED, SCALED};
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

fn world(dir: &Path) -> (PathBuf, PathBuf, PathBuf) {
    let heights = dir.join("heights.img");
    let wac = dir.join("wac");
    let caps = dir.join("caps");
    synth::write_heights(&heights, G).unwrap();
    synth::write_wac(&wac, SHAPE).unwrap();
    synth::write_caps(&caps, CapShape::TEST).unwrap();
    (heights, wac, caps)
}

/// Cuts both kinds as `moon-tiler` does and finishes: the manifest hash
/// and the summary.
fn cut_world(
    heights: &Path,
    wac: &Path,
    caps: Option<&Path>,
    out: &Path,
    threads: usize,
) -> ([u8; 32], FinishReport) {
    let opts = CutOptions {
        threads,
        progress: false,
    };
    let mut h = HeightsFile::open(heights, G).unwrap();
    cut(&mut h, G, out, opts).unwrap();
    let mut b = BrightnessSource::open_with_caps(wac, caps, G).unwrap();
    write_factors(out, b.factors().as_ref()).unwrap();
    cut(&mut b, G, out, opts).unwrap();
    let f = finish(out).unwrap();
    (f.manifest_hash, f)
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

/// The laser albedo of the synthetic polar file of the half holding
/// latitude `lat` at grid sample `(lat, lon)` (degrees), from the PDS polar
/// stereographic definition written out here: `None` where it is not read
/// (nearer the equator than 50 degrees) or not measured.
fn reference_laser(lat: f64, lon: f64) -> Option<f64> {
    if lat.abs() < 50.0 {
        return None;
    }
    let shape = CapShape::TEST;
    let north = lat > 0.0;
    let rad = PI / 180.0;
    // North: x = 2 R tan(pi/4 - p/2) sin(l), y = -2 R tan(pi/4 - p/2) cos(l).
    // South: x = 2 R tan(pi/4 + p/2) sin(l), y = 2 R tan(pi/4 + p/2) cos(l).
    let rho = if north {
        2.0 * shape.radius * detmath::tan(PI / 4.0 - lat * rad / 2.0)
    } else {
        2.0 * shape.radius * detmath::tan(PI / 4.0 + lat * rad / 2.0)
    };
    let x = rho * detmath::sin(lon * rad);
    let y = if north { -1.0 } else { 1.0 } * rho * detmath::cos(lon * rad);
    // Zero-based: L - 1 = offset - y / scale, S - 1 = offset + x / scale.
    let line = shape.offset() - y / shape.scale;
    let sample = shape.offset() + x / shape.scale;
    let (l, s) = (line.floor(), sample.floor());
    let (ty, tx) = (line - l, sample - s);
    let n = f64::from(shape.side);
    if l < 0.0 || s < 0.0 || l + 1.0 >= n || s + 1.0 >= n {
        return None;
    }
    let v = |dl: u32, ds: u32| {
        let v = synth::cap_value(north, shape.side, l as u32 + dl, s as u32 + ds);
        (v.is_finite() && v > 0.0).then_some(f64::from(v))
    };
    let (a, b, c, d) = (v(0, 0)?, v(0, 1)?, v(1, 0)?, v(1, 1)?);
    let top = (1.0 - tx) * a + tx * b;
    let bottom = (1.0 - tx) * c + tx * d;
    Some((1.0 - ty) * top + ty * bottom)
}

/// The brightness of every data sample, computed from the synthetic maps'
/// (and, with `caps`, the polar files') values directly: resampled, scaled
/// and blended, then filled by searching rows outward. Also the factors
/// of the caps.
fn reference_brightness(caps: bool) -> (Vec<Bright>, Option<[[f64; 3]; 2]>) {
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
        // Each band at its center: the long one from the three maps
        // around 645 nm, the other two on the line through 415 and 566 nm.
        let at = |nm: f64| v[0] * (566.0 - nm) / 151.0 + v[1] * (nm - 415.0) / 151.0;
        Some([(v[2] + v[3] + v[4]) / 3.0, at(550.0), at(450.0)])
    };
    let lat = |r: u32| 90.0 - (f64::from(r) + 0.5) * s;
    let mut camera = vec![None::<[f64; 3]>; (rows * cols) as usize];
    let mut laser = vec![None::<f64>; (rows * cols) as usize];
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
            if let [Some(a), Some(b), Some(cc), Some(d)] = q {
                camera[(r * cols + c) as usize] = Some([0, 1, 2].map(|k| {
                    let top = (1.0 - tx) * a[k] + tx * b[k];
                    let bottom = (1.0 - tx) * cc[k] + tx * d[k];
                    2.0 * ((1.0 - ty) * top + ty * bottom)
                }));
            }
            if caps {
                laser[(r * cols + c) as usize] = reference_laser(lat(r), (f64::from(c) + 0.5) * s);
            }
        }
    }
    // The factors: over 60 to 70 degrees of each half, where both
    // measured, weighted by the cosine of the latitude.
    let factors = caps.then(|| {
        let mut f = [[0.0; 3]; 2];
        for (h, f) in f.iter_mut().enumerate() {
            let (mut cam, mut las) = ([0.0f64; 3], 0.0f64);
            for r in 0..rows {
                let p = lat(r);
                if (p > 0.0) != (h == 0) || !(60.0..=70.0).contains(&p.abs()) {
                    continue;
                }
                let w = detmath::cos(p * PI / 180.0);
                for c in 0..cols {
                    let k = (r * cols + c) as usize;
                    if let (Some(a), Some(l)) = (camera[k], laser[k]) {
                        for b in 0..3 {
                            cam[b] += w * a[b];
                        }
                        las += w * l;
                    }
                }
            }
            *f = cam.map(|a| a / las);
        }
        f
    });
    let mut out = vec![Bright::default(); (rows * cols) as usize];
    for r in 0..rows {
        let p = lat(r);
        let t = ((p.abs() - 68.0) / 2.0).min(1.0);
        for c in 0..cols {
            let k = (r * cols + c) as usize;
            let f = factors.map(|f| f[usize::from(p < 0.0)]).unwrap_or([1.0; 3]);
            out[k] = match (camera[k], laser[k]) {
                (Some(a), Some(l)) if t > 0.0 => Bright {
                    band: [0, 1, 2].map(|b| albedo_value((1.0 - t) * a[b] + t * (f[b] * l))),
                    measured: MEASURED,
                },
                (Some(a), _) => Bright {
                    band: a.map(albedo_value),
                    measured: MEASURED,
                },
                (None, Some(l)) => Bright {
                    band: f.map(|fb| albedo_value(fb * l)),
                    measured: SCALED,
                },
                (None, None) => Bright::default(),
            };
        }
    }
    let w = cols as i64 * 10 / 360;
    let measured = out.clone();
    let window = |r: u32, c: u32| -> Vec<Bright> {
        (-w..=w)
            .map(|d| {
                measured[(r * cols) as usize + (c as i64 + d).rem_euclid(cols as i64) as usize]
            })
            .filter(|b| b.measured != FILLED)
            .collect()
    };
    for r in 0..rows {
        for c in 0..cols {
            if measured[(r * cols + c) as usize].measured != FILLED {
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
    (out, factors)
}

fn read(out: &Path, key: TileKey) -> Tile {
    Tile::decode_id(key.id(), &fs::read(tile_path(out, key)).unwrap()).unwrap()
}

#[test]
fn cuts_the_synthetic_world_by_the_definitions() {
    check_world("world", false);
}

#[test]
fn cuts_the_synthetic_world_with_the_caps_by_the_definitions() {
    check_world("world-caps", true);
}

fn check_world(name: &str, with_caps: bool) {
    let dir = scratch(name);
    let (heights, wac, caps) = world(&dir);
    let caps = with_caps.then_some(caps.as_path());
    let out = dir.join("out");
    let start = Instant::now();
    let (hash, report) = cut_world(&heights, &wac, caps, &out, 3);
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
    let (bright, factors) = reference_brightness(with_caps);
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
    let lat = |r: u32| 90.0 - (f64::from(r) + 0.5) * 180.0 / f64::from(G.rows());
    let count_where = |rows: &dyn Fn(f64) -> bool, valid: u8| {
        (0..G.rows())
            .filter(|&r| rows(lat(r)))
            .flat_map(|r| &bright[(r * cols) as usize..((r + 1) * cols) as usize])
            .filter(|x| x.measured == valid)
            .count()
    };
    if let Some(f) = factors {
        // Every sample beyond 70 degrees comes from the laser but for the
        // blocks the polar files did not measure; the camera's gap between
        // 63 and 69 degrees north is filled from the laser; the blend has
        // samples on both halves.
        let polar = |p: f64| p.abs() > 70.5;
        assert!(count_where(&polar, MEASURED) == 0);
        assert!(count_where(&polar, SCALED) > count_where(&polar, FILLED));
        assert!(count_where(&polar, FILLED) > 0);
        assert!(count_where(&|p| (62.0..69.0).contains(&p), SCALED) > 0);
        assert!(count_where(&|p| (68.0..70.0).contains(&p), MEASURED) > 0);
        assert!(count_where(&|p| (-70.0..-68.0).contains(&p), MEASURED) > 0);
        // The factors as the cut computed them, in the summary.
        let got = report.cap_factors.unwrap();
        for h in 0..2 {
            for k in 0..3 {
                assert!(
                    (got[h][k] - f[h][k]).abs() <= 1e-12 * f[h][k],
                    "factor {h} {k}: {} against {}",
                    got[h][k],
                    f[h][k]
                );
            }
        }
        let summary = fs::read_to_string(out.join(SUMMARY_FILE)).unwrap();
        let north = format!(
            "\"north\": [{:?}, {:?}, {:?}]",
            got[0][0], got[0][1], got[0][2]
        );
        assert!(summary.contains(&north), "{summary}");
        println!("cap factors {got:?}");
    } else {
        // Every sample of the rows the maps do not reach (rows 0 to 38,
        // north of 70.5 degrees; the files reach half a lattice line past
        // 70) is filled.
        assert!(bright[..(cols * 39) as usize]
            .iter()
            .all(|x| x.measured == FILLED));
        assert!(report.cap_factors.is_none());
        assert!(!out.join(FACTORS_FILE).exists());
    }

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
    assert_eq!(cut_world(&heights, &wac, caps, &out1, 1).0, hash);
    let mut again = BrightnessSource::open_with_caps(&wac, caps, G).unwrap();
    let r = cut(&mut again, G, &out1, CutOptions::default()).unwrap();
    assert_eq!(r.written, 0);
}

#[test]
fn checks_the_raw_files() {
    let dir = scratch("world-checks");
    let (heights, wac, _) = world(&dir);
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
