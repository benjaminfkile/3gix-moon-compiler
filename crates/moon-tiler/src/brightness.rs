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
//! maps, the middle band (500 to 600 nm) the 566 nm map, the short band
//! (400 to 500 nm) the 415 nm map ([`crate::wac::SourceLine`]).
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
//! 70 degrees of latitude) it is filled by [`BrightnessSource::fill`] and
//! marked filled.
//!
//! # The fill
//!
//! For now a filled sample takes the mean of the measured samples of the
//! nearest measured row within 10 degrees of longitude: among the grid rows
//! that have a measured sample within `cols / 36` columns (10 degrees) of
//! its column, wrapping at 360 degrees, the nearest in latitude (the sample's
//! own row first, then the northern of two at the same distance), and in
//! that row the mean of the stored values of the measured samples within
//! those columns, in integer arithmetic rounded half up. Where no row has
//! one, the bands are 0. A measured source for the caps replaces this later;
//! the fill is one function, [`BrightnessSource::fill`], for that reason.
//!
//! # Cost
//!
//! Opening runs the resampling once over every row to learn which rows
//! have measured samples near which columns (one bit per sample of the
//! tile grid, kept for the whole cut: about 133 MB for the measured grid);
//! the cut then resamples every row again. The maps are read line by line,
//! a few lines in memory at a time.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

use moon_tiles::tile::{albedo_value, FILLED, MEASURED};
use moon_tiles::{Bright, Grid};

use crate::cut::{RowSource, SourceError};
use crate::wac::Mosaic;

/// Albedo per unit of reflectance at the maps' geometry: `1 / cos(60 deg)`.
pub const ALBEDO_PER_REFLECTANCE: f64 = 2.0;

/// The fill's reach in longitude, degrees.
pub const FILL_DEGREES: u32 = 10;

/// No row.
const NONE: u32 = u32::MAX;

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
            if b.measured == MEASURED {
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
        let mosaic = Mosaic::open(dir)?;
        BrightnessSource::new(mosaic, grid)
    }

    /// The source over an open set of maps.
    pub fn new(mosaic: Mosaic, grid: Grid) -> Result<BrightnessSource, SourceError> {
        let cols = grid.cols();
        let window = cols * FILL_DEGREES / 360;
        let words = (cols as usize).div_ceil(64);
        let mut s = BrightnessSource {
            grid,
            mosaic,
            window,
            near: Vec::with_capacity(grid.rows() as usize),
            north: vec![NONE; cols as usize],
            south: vec![NONE; cols as usize],
            next: 0,
            prefixes: BTreeMap::new(),
        };
        for r in 0..grid.rows() {
            let row = s.resample(r)?;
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
        Ok(s)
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

    /// Row `r` resampled: measured samples carry their bands, the others
    /// are marked filled with bands 0.
    pub fn resample(&mut self, r: u32) -> Result<Vec<Bright>, SourceError> {
        let g = self.grid;
        let m = &self.mosaic;
        let s = 180.0 / f64::from(g.rows());
        let (res, fy, fx, width, lines) = (m.resolution, m.fy, m.fx, m.width, m.lines);
        let y = (f64::from(r) + 0.5) * s * res - fy;
        let fj = y.floor();
        let ty = y - fj;
        let j = fj as i64;
        let filled = vec![
            Bright {
                band: [0; 3],
                measured: FILLED,
            };
            g.cols() as usize
        ];
        if j < 0 || j + 1 >= i64::from(lines) {
            return Ok(filled);
        }
        let a = self.mosaic.line(j as u32)?;
        let b = self.mosaic.line(j as u32 + 1)?;
        let mut out = filled;
        for (c, o) in out.iter_mut().enumerate() {
            let x = (c as f64 + 0.5) * s * res - fx;
            let fi = x.floor();
            let tx = x - fi;
            let i0 = (fi as i64).rem_euclid(i64::from(width)) as usize;
            let i1 = (i0 + 1) % width as usize;
            if !(a.measured[i0] && a.measured[i1] && b.measured[i0] && b.measured[i1]) {
                continue;
            }
            let band = [0, 1, 2].map(|k| {
                let top = (1.0 - tx) * a.value[i0][k] + tx * a.value[i1][k];
                let bottom = (1.0 - tx) * b.value[i0][k] + tx * b.value[i1][k];
                let v = (1.0 - ty) * top + ty * bottom;
                albedo_value(ALBEDO_PER_REFLECTANCE * v)
            });
            *o = Bright {
                band,
                measured: MEASURED,
            };
        }
        Ok(out)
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
