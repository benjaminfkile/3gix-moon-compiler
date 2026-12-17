//! From the camera's reflectance to the brightness tiles: albedo, bands,
//! resampling, and the fill.
//!
//! # Albedo
//!
//! The maps give reflectance (I/F) at incidence 60, emission 0, and phase
//! 60 degrees. A surface that a renderer lights as an even (Lambert)
//! reflector of albedo `a` shows `I/F = a cos(i)` at incidence `i`, so it
//! shows the measured brightness at that geometry when its albedo is the
//! reflectance divided by `cos(60 deg) = 1/2`: albedo = 2 times the value,
//! clamped to 0 and 1 ([`ALBEDO_PER_REFLECTANCE`]). That is exact only at
//! that geometry; the real surface is not an even reflector, and at other
//! angles a renderer that treats it as one shows it brighter or darker than
//! it is.
//!
//! # Bands
//!
//! The long band (600 to 700 nm) is the mean of the 604, 643, and 689 nm
//! maps; the middle band (500 to 600 nm) and the short band (400 to 500
//! nm) are read at their centers from the line through the 415 and 566 nm
//! maps ([`crate::wac::bands`]).
//!
//! # Resampling
//!
//! Grid sample `(r, c)` of the tile grid (cell centered, latitude
//! `90 - (r + 1/2) s` and longitude `(c + 1/2) s` degrees, `s = 180 / rows`)
//! falls at fractional lattice line `y = (r + 1/2) s res - fy` and sample
//! `x = (c + 1/2) s res - fx` of the maps ([`crate::wac`]). When all four
//! lattice samples around it are measured by every map, its bands are the
//! bilinear interpolation of theirs, times 2, stored in steps of 1/65535
//! (`moon_tiles::tile::albedo_value`), and it is marked measured. Otherwise
//! (an unmeasured neighbor, or a place the maps do not reach: past about
//! 70 degrees of latitude) the camera did not measure it, and it comes
//! from the caps or the fill.
//!
//! # The caps
//!
//! With the laser altimeter's polar albedo files ([`crate::caps`]), a grid
//! sample at least 50 degrees from the equator that the camera did not
//! measure (everything beyond about 70 degrees, and gaps between 50 and 70)
//! takes the laser albedo at its center, bilinear between measured
//! samples, times one factor per band and per pole, and its valid byte is
//! [`SCALED`] (128). The factor of a band and a pole makes the two sources
//! agree where both measured: over the grid samples of that half of the
//! globe whose centers lie from 60 to 70 degrees of latitude (inclusive)
//! where both sources measured, the sum of `w a` divided by the sum of
//! `w l`, with `a` the camera's albedo in the band (2 times the bilinear
//! reflectance, before clamping and storing), `l` the laser albedo, and
//! `w` the cosine of the sample's latitude; both sums run north row first,
//! west column first, in `f64`. The laser measures at one wavelength and
//! straight down while the camera's values are for other wavelengths and
//! another geometry, so the pattern is measured and the level and colour
//! are fitted.
//!
//! To avoid a step at 70 degrees, where both measured and the sample's
//! center lies more than 68 degrees from the equator, the albedo is
//! `(1 - t) a + t f l` with `t = (|latitude| - 68) / 2`, at most 1, and the
//! valid byte stays [`MEASURED`]. Without the polar files the cut is the
//! camera and the fill alone.
//!
//! # The fill
//!
//! A sample neither source measured is filled and marked [`FILLED`] (0).
//! It takes the mean of the measured samples (of either source) of the
//! nearest measured row within 10 degrees of longitude: among the grid
//! rows that have a measured sample within `cols / 36` columns (10
//! degrees) of its column, wrapping at 360 degrees, the nearest in
//! latitude (the sample's own row first, then the northern of two at the
//! same distance), and in that row the mean of the stored values of the
//! measured samples within those columns, in integer arithmetic rounded
//! half up. Where no row has one, the bands are 0. The fill is one
//! function, [`BrightnessSource::fill`].
//!
//! # Cost
//!
//! Opening runs the resampling once over every row to learn which rows
//! have measured samples near which columns (one bit per sample of the
//! tile grid, kept for the whole cut: about 133 MB for the measured grid)
//! and to sum the factors of the caps; the cut then resamples every row
//! again. The maps are read line by line, a few lines in memory at a time;
//! the two polar files are held in memory (about 26 MB each).

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use moon_tiles::tile::{albedo_value, FILLED, MEASURED, SCALED};
use moon_tiles::{Bright, Grid};

use crate::caps::{sin_cos_deg, CapFile, Caps, CAP_FROM_DEG};
use crate::cut::{RowSource, SourceError};
use crate::wac::Mosaic;

/// Albedo per unit of reflectance at the maps' geometry: `1 / cos(60 deg)`.
pub const ALBEDO_PER_REFLECTANCE: f64 = 2.0;

/// The fill's reach in longitude, degrees.
pub const FILL_DEGREES: u32 = 10;

/// The factors of the caps are fitted over latitudes from this...
pub const FIT_FROM_DEG: f64 = 60.0;
/// ...to this, degrees from the equator.
pub const FIT_TO_DEG: f64 = 70.0;
/// The blend from the camera to the scaled laser albedo runs from this
/// latitude, degrees from the equator...
pub const BLEND_FROM_DEG: f64 = 68.0;
/// ...over this many degrees.
pub const BLEND_DEGREES: f64 = 2.0;

/// The factors of the caps: per pole (north, south), per band (long,
/// middle, short).
pub type Factors = [[f64; 3]; 2];

/// No row.
const NONE: u32 = u32::MAX;

/// The polar files with what the grid needs of them: per column, the sine
/// and cosine of its longitude east of each file's center longitude.
struct CapsOnGrid {
    caps: Caps,
    lon: [Vec<(f64, f64)>; 2],
}

/// One row before the caps are scaled: the camera's albedo where it
/// measured, the laser albedo where it is read and measured.
struct RawRow {
    camera: Vec<Option<[f64; 3]>>,
    laser: Vec<Option<f64>>,
}

/// Sums of a row's measured samples from column 0 up to each column.
struct RowPrefix {
    sum: Vec<[u64; 3]>,
    count: Vec<u32>,
}

impl RowPrefix {
    fn new(row: &[Bright]) -> RowPrefix {
        let mut sum = Vec::with_capacity(row.len() + 1);
        let mut count = Vec::with_capacity(row.len() + 1);
        let (mut s, mut n) = ([0u64; 3], 0u32);
        sum.push(s);
        count.push(n);
        for b in row {
            if b.measured != FILLED {
                for (k, v) in s.iter_mut().enumerate() {
                    *v += u64::from(b.band[k]);
                }
                n += 1;
            }
            sum.push(s);
            count.push(n);
        }
        RowPrefix { sum, count }
    }

    /// Sums and count over columns `c - w ..= c + w`, wrapping.
    fn window(&self, c: u32, w: u32) -> ([u64; 3], u32) {
        let cols = self.count.len() - 1;
        let span = |a: usize, b: usize| {
            let s = [0, 1, 2].map(|k| self.sum[b][k] - self.sum[a][k]);
            (s, self.count[b] - self.count[a])
        };
        if 2 * w as usize + 1 >= cols {
            return span(0, cols);
        }
        let lo = c as i64 - i64::from(w);
        let hi = c as i64 + i64::from(w) + 1;
        if lo < 0 {
            let (a, n) = span((lo + cols as i64) as usize, cols);
            let (b, m) = span(0, hi as usize);
            ([0, 1, 2].map(|k| a[k] + b[k]), n + m)
        } else if hi as usize > cols {
            let (a, n) = span(lo as usize, cols);
            let (b, m) = span(0, hi as usize - cols);
            ([0, 1, 2].map(|k| a[k] + b[k]), n + m)
        } else {
            span(lo as usize, hi as usize)
        }
    }
}

/// The brightness rows of a grid, from a set of maps: resampled, then
/// filled (module documentation). Rows are read in order, north first.
pub struct BrightnessSource {
    grid: Grid,
    mosaic: Mosaic,
    caps: Option<CapsOnGrid>,
    factors: Option<Factors>,
    window: u32,
    /// Per row, one bit per column: a measured sample lies within the
    /// window.
    near: Vec<Vec<u64>>,
    north: Vec<u32>,
    south: Vec<u32>,
    next: u32,
    prefixes: BTreeMap<u32, Arc<RowPrefix>>,
}

impl BrightnessSource {
    /// Opens the maps in `dir` for `grid` and learns where the measured
    /// samples are.
    pub fn open(dir: &Path, grid: Grid) -> Result<BrightnessSource, SourceError> {
        BrightnessSource::open_with_caps(dir, None, grid)
    }

    /// Opens the maps in `dir` and, when `caps` names a directory, the
    /// polar files in it, for `grid`; learns where the measured samples are
    /// and fits the factors of the caps.
    pub fn open_with_caps(
        dir: &Path,
        caps: Option<&Path>,
        grid: Grid,
    ) -> Result<BrightnessSource, SourceError> {
        let mosaic = Mosaic::open(dir)?;
        let caps = caps.map(Caps::open).transpose()?;
        BrightnessSource::new(mosaic, caps, grid)
    }

    /// The source over an open set of maps and, optionally, polar files.
    pub fn new(
        mosaic: Mosaic,
        caps: Option<Caps>,
        grid: Grid,
    ) -> Result<BrightnessSource, SourceError> {
        let cols = grid.cols();
        let caps = caps.map(|caps| {
            let lon = [&caps.north, &caps.south].map(|f| {
                (0..cols)
                    .map(|c| {
                        let lon = (f64::from(c) + 0.5) * 360.0 / f64::from(cols);
                        sin_cos_deg(lon - f.label.center_lon)
                    })
                    .collect()
            });
            CapsOnGrid { caps, lon }
        });
        let window = cols * FILL_DEGREES / 360;
        let words = (cols as usize).div_ceil(64);
        let mut s = BrightnessSource {
            grid,
            mosaic,
            caps,
            factors: None,
            window,
            near: Vec::with_capacity(grid.rows() as usize),
            north: vec![NONE; cols as usize],
            south: vec![NONE; cols as usize],
            next: 0,
            prefixes: BTreeMap::new(),
        };
        // Per pole: the sums of `w a` per band and of `w l`.
        let mut sums = [([0.0f64; 3], 0.0f64); 2];
        for r in 0..grid.rows() {
            let raw = s.raw(r)?;
            let lat = s.lat(r);
            if (FIT_FROM_DEG..=FIT_TO_DEG).contains(&lat.abs()) {
                let w = sin_cos_deg(lat).1;
                let (cam, las) = &mut sums[usize::from(lat < 0.0)];
                for (a, l) in raw.camera.iter().zip(&raw.laser) {
                    if let (Some(a), Some(l)) = (a, l) {
                        for k in 0..3 {
                            cam[k] += w * a[k];
                        }
                        *las += w * l;
                    }
                }
            }
            let row = s.combine(r, raw, &[[1.0; 3]; 2]);
            let p = RowPrefix::new(&row);
            let mut bits = vec![0u64; words];
            for c in 0..cols {
                if p.window(c, window).1 > 0 {
                    bits[(c / 64) as usize] |= 1 << (c % 64);
                }
            }
            s.near.push(bits);
        }
        for c in 0..cols {
            s.south[c as usize] = s.search_south(0, c);
        }
        if s.caps.is_some() {
            let mut f = [[0.0; 3]; 2];
            for (h, (cam, las)) in sums.iter().enumerate() {
                if *las <= 0.0 {
                    return Err(SourceError(format!(
                        "the {} half has no grid sample from {FIT_FROM_DEG} to {FIT_TO_DEG} \
                         degrees that both the camera and the polar file measured",
                        ["northern", "southern"][h]
                    )));
                }
                f[h] = cam.map(|a| a / las);
            }
            s.factors = Some(f);
        }
        Ok(s)
    }

    /// The factors of the caps, per pole (north, south) and band (long,
    /// middle, short): `None` without polar files.
    pub fn factors(&self) -> Option<Factors> {
        self.factors
    }

    /// The latitude of row `r`'s centers, degrees.
    fn lat(&self, r: u32) -> f64 {
        90.0 - (f64::from(r) + 0.5) * (180.0 / f64::from(self.grid.rows()))
    }

    fn is_near(&self, r: u32, c: u32) -> bool {
        self.near[r as usize][(c / 64) as usize] >> (c % 64) & 1 == 1
    }

    /// The first row at or south of `r` with a measured sample near `c`.
    fn search_south(&self, r: u32, c: u32) -> u32 {
        (r..self.grid.rows())
            .find(|&rr| self.is_near(rr, c))
            .unwrap_or(NONE)
    }

    /// The camera's albedo of row `r` (2 times the bilinear reflectance,
    /// not clamped) where all four lattice samples around a grid sample
    /// are measured.
    fn camera(&mut self, r: u32) -> Result<Vec<Option<[f64; 3]>>, SourceError> {
        let g = self.grid;
        let m = &self.mosaic;
        let s = 180.0 / f64::from(g.rows());
        let (res, fy, fx, width, lines) = (m.resolution, m.fy, m.fx, m.width, m.lines);
        let y = (f64::from(r) + 0.5) * s * res - fy;
        let fj = y.floor();
        let ty = y - fj;
        let j = fj as i64;
        let mut out = vec![None; g.cols() as usize];
        if j < 0 || j + 1 >= i64::from(lines) {
            return Ok(out);
        }
        let a = self.mosaic.line(j as u32)?;
        let b = self.mosaic.line(j as u32 + 1)?;
        for (c, o) in out.iter_mut().enumerate() {
            let x = (c as f64 + 0.5) * s * res - fx;
            let fi = x.floor();
            let tx = x - fi;
            let i0 = (fi as i64).rem_euclid(i64::from(width)) as usize;
            let i1 = (i0 + 1) % width as usize;
            if !(a.measured[i0] && a.measured[i1] && b.measured[i0] && b.measured[i1]) {
                continue;
            }
            *o = Some([0, 1, 2].map(|k| {
                let top = (1.0 - tx) * a.value[i0][k] + tx * a.value[i1][k];
                let bottom = (1.0 - tx) * b.value[i0][k] + tx * b.value[i1][k];
                ALBEDO_PER_REFLECTANCE * ((1.0 - ty) * top + ty * bottom)
            }));
        }
        Ok(out)
    }

    /// Row `r` from both sources, before scaling. The laser albedo is read
    /// only where it is used: where the camera did not measure, in the
    /// latitudes of the fit, and in the blend.
    fn raw(&mut self, r: u32) -> Result<RawRow, SourceError> {
        let camera = self.camera(r)?;
        let mut laser = vec![None; camera.len()];
        let lat = self.lat(r);
        if let Some(g) = &self.caps {
            if lat.abs() >= CAP_FROM_DEG {
                let h = usize::from(lat < 0.0);
                let file: &CapFile = [&g.caps.north, &g.caps.south][h];
                let (sl, cl) = sin_cos_deg(lat);
                let all = lat.abs() >= FIT_FROM_DEG;
                for (c, l) in laser.iter_mut().enumerate() {
                    if all || camera[c].is_none() {
                        let (sd, cd) = g.lon[h][c];
                        let (y, x) = file.label.project(sl, cl, sd, cd);
                        *l = file.bilinear(y, x);
                    }
                }
            }
        }
        Ok(RawRow { camera, laser })
    }

    /// Row `r` from both sources with the factors `f`: measured samples
    /// carry their bands, the others are marked filled with bands 0.
    fn combine(&self, r: u32, raw: RawRow, f: &Factors) -> Vec<Bright> {
        let lat = self.lat(r);
        let f = f[usize::from(lat < 0.0)];
        let t = ((lat.abs() - BLEND_FROM_DEG) / BLEND_DEGREES).min(1.0);
        raw.camera
            .iter()
            .zip(&raw.laser)
            .map(|(a, l)| match (a, l) {
                (Some(a), Some(l)) if t > 0.0 => Bright {
                    band: [0, 1, 2].map(|k| albedo_value((1.0 - t) * a[k] + t * (f[k] * l))),
                    measured: MEASURED,
                },
                (Some(a), _) => Bright {
                    band: a.map(albedo_value),
                    measured: MEASURED,
                },
                (None, Some(l)) => Bright {
                    band: f.map(|fk| albedo_value(fk * l)),
                    measured: SCALED,
                },
                (None, None) => Bright {
                    band: [0; 3],
                    measured: FILLED,
                },
            })
            .collect()
    }

    /// Row `r` from both sources: measured samples carry their bands, the
    /// others are marked filled with bands 0.
    pub fn resample(&mut self, r: u32) -> Result<Vec<Bright>, SourceError> {
        let raw = self.raw(r)?;
        Ok(self.combine(r, raw, &self.factors.unwrap_or([[1.0; 3]; 2])))
    }

    fn prefix(&mut self, r: u32) -> Result<Arc<RowPrefix>, SourceError> {
        if let Some(p) = self.prefixes.get(&r) {
            return Ok(p.clone());
        }
        let p = Arc::new(RowPrefix::new(&self.resample(r)?));
        if self.prefixes.len() >= 16 {
            let first = *self.prefixes.keys().next().expect("not empty");
            self.prefixes.remove(&first);
        }
        self.prefixes.insert(r, p.clone());
        Ok(p)
    }

    /// The bands of the filled sample `(r, c)` (module documentation, the
    /// fill). Rows must be visited in order: `r` is the row being read.
    pub fn fill(&mut self, r: u32, c: u32) -> Result<[u16; 3], SourceError> {
        let n = self.north[c as usize];
        let s = self.south[c as usize];
        let dn = (n != NONE).then(|| r - n);
        let ds = (s != NONE).then(|| s - r);
        let row = match (dn, ds) {
            (None, None) => return Ok([0; 3]),
            (Some(_), None) => n,
            (None, Some(_)) => s,
            (Some(a), Some(b)) => {
                if a <= b {
                    n
                } else {
                    s
                }
            }
        };
        let (sum, count) = self.prefix(row)?.window(c, self.window);
        let count = u64::from(count.max(1));
        Ok(sum.map(|v| ((v + count / 2) / count) as u16))
    }

    /// Row `r` resampled and filled. Rows must be read in order.
    fn row(&mut self, r: u32) -> Result<Vec<Bright>, SourceError> {
        if r != self.next {
            return Err(SourceError(format!(
                "brightness rows are read in order: asked for {r}, next is {}",
                self.next
            )));
        }
        self.next += 1;
        let cols = self.grid.cols();
        for c in 0..cols {
            if self.is_near(r, c) {
                self.north[c as usize] = r;
            }
            if self.south[c as usize] < r {
                self.south[c as usize] = self.search_south(r, c);
            }
        }
        let mut out = self.resample(r)?;
        if out.iter().any(|b| b.measured == FILLED) {
            self.prefixes.insert(r, Arc::new(RowPrefix::new(&out)));
        }
        for c in 0..cols {
            if out[c as usize].measured == FILLED {
                out[c as usize].band = self.fill(r, c)?;
            }
        }
        Ok(out)
    }
}

impl RowSource<Bright> for BrightnessSource {
    fn read_rows(&mut self, start: u32, count: u32) -> Result<Vec<Bright>, SourceError> {
        let mut out = Vec::with_capacity(count as usize * self.grid.cols() as usize);
        for r in start..start + count {
            out.extend(self.row(r)?);
        }
        Ok(out)
    }
}

/// The file in the output directory that keeps the factors of the caps
/// for the summary: written by a cut with polar files, removed by one
/// without.
pub const FACTORS_FILE: &str = "caps.factors";

/// The text of [`FACTORS_FILE`]: a line per pole, `north` then `south`,
/// each the pole's name and the long, middle, and short band's factor,
/// printed so that they read back to the same bits.
pub fn factors_text(f: &Factors) -> String {
    let mut s = String::new();
    for (name, f) in ["north", "south"].iter().zip(f) {
        s.push_str(&format!("{name} {:?} {:?} {:?}\n", f[0], f[1], f[2]));
    }
    s
}

/// Writes [`FACTORS_FILE`] into `out`, or removes it when `f` is `None`.
pub fn write_factors(out: &Path, f: Option<&Factors>) -> Result<(), SourceError> {
    let path = out.join(FACTORS_FILE);
    let err = |e: std::io::Error| SourceError(format!("{}: {e}", path.display()));
    match f {
        Some(f) => {
            std::fs::create_dir_all(out).map_err(err)?;
            std::fs::write(&path, factors_text(f)).map_err(err)
        }
        None => match std::fs::remove_file(&path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => Err(err(e)),
            _ => Ok(()),
        },
    }
}

/// Reads [`FACTORS_FILE`] from `out`: `None` when there is none.
pub fn read_factors(out: &Path) -> Result<Option<Factors>, SourceError> {
    let path = out.join(FACTORS_FILE);
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(SourceError(format!("{}: {e}", path.display()))),
    };
    let bad = || SourceError(format!("{}: not a factors file", path.display()));
    let mut f = [[0.0; 3]; 2];
    let mut lines = text.lines();
    for (name, f) in ["north", "south"].iter().zip(&mut f) {
        let words: Vec<&str> = lines.next().ok_or_else(bad)?.split(' ').collect();
        let [n, a, b, c] = words[..] else {
            return Err(bad());
        };
        if n != *name {
            return Err(bad());
        }
        for (v, w) in f.iter_mut().zip([a, b, c]) {
            *v = w.parse().map_err(|_| bad())?;
        }
    }
    if lines.next().is_some() {
        return Err(bad());
    }
    Ok(Some(f))
}
