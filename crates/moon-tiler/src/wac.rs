//! The measured brightness: the LROC wide angle camera's Hapke-normalised
//! mosaic.
//!
//! Five maps, one per filter (415, 566, 604, 643, and 689 nm), each in
//! eight files `WAC_HAPKE_{MAP}_E350{N,S}{0450,1350,2250,3150}.IMG`: 0 to 70
//! degrees of latitude north or south by 90 degrees of longitude starting at
//! 0, 90, 180, or 270. Each file is a PDS3 label of `LABEL_RECORDS` records
//! of `RECORD_BYTES` bytes, then `LINES` lines of `LINE_SAMPLES` samples of
//! 32 bit little-endian floats, equirectangular (76 samples per degree in
//! the published files). Everything is read from the label, nothing is
//! assumed: `RECORD_BYTES`, `LABEL_RECORDS`, `LINES`, `LINE_SAMPLES`,
//! `SAMPLE_BITS` (32), `MAP_RESOLUTION` (samples per degree),
//! `LINE_PROJECTION_OFFSET`, `SAMPLE_PROJECTION_OFFSET`, `CENTER_LATITUDE`
//! (0, or absent), and `CENTER_LONGITUDE`.
//!
//! # Where a sample is
//!
//! The labels' own definition (adopted by the camera's team in 2011 and
//! written out in every label): the center of the upper left pixel is line
//! and sample (1, 1), and the projection offsets are the pixel offsets from
//! it to the projection origin (`CENTER_LATITUDE`, `CENTER_LONGITUDE`),
//! positive when the origin is to the right or below. So with one-based
//! line `L` and sample `S` at pixel centers, latitude
//! `CENTER_LATITUDE + (LINE_PROJECTION_OFFSET + 1 - L) / MAP_RESOLUTION`
//! and longitude
//! `CENTER_LONGITUDE + (S - SAMPLE_PROJECTION_OFFSET - 1) / MAP_RESOLUTION`
//! degrees, so lines run north to south. (In the published northern
//! files `LINE_PROJECTION_OFFSET` is 5320.5 and `SAMPLE_PROJECTION_OFFSET`
//! -0.5 at 76 samples per degree: the first line is centered half a sample
//! north of 70 degrees, the last half a sample north of the equator, and
//! the first sample half a sample east of the tile's west edge.) Every file
//! of the set must share the resolution (to 1e-9 of it) and lie on one
//! global lattice: line `J` at latitude
//! `90 - (J + fy) / res` and sample `I` at longitude `(I + fx) / res`, with
//! the same fractions `fy` and `fx` for every file (checked to 1e-6 of a
//! sample; 0.5 and 0.5 for the published files). Where two files hold the
//! same lattice sample, the first file in name order gives it.
//!
//! # Values
//!
//! Values are reflectance (I/F) at incidence 60, emission 0, and phase 60
//! degrees. Bit patterns `FF7FFFFB` to `FF7FFFFF` (read as little-endian
//! words) are null or saturated, and are not measured; so is any value that
//! is not finite. See [`crate::brightness`] for what becomes of them.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::cut::SourceError;

/// The five maps, shortest wavelength first, as their file names spell
/// them.
pub const MAPS: [&str; 5] = ["415NM", "566NM", "604NM", "643NM", "689NM"];

/// The file name parts after the map: hemisphere and center longitude.
pub const TILES: [&str; 8] = [
    "N0450", "N1350", "N2250", "N3150", "S0450", "S1350", "S2250", "S3150",
];

/// The file name of one map's tile.
pub fn file_name(map: &str, tile: &str) -> String {
    format!("WAC_HAPKE_{map}_E350{tile}.IMG")
}

/// The lowest bit pattern of the null and saturated values.
pub const NULL_LO: u32 = 0xFF7F_FFFB;
/// The highest bit pattern of the null and saturated values.
pub const NULL_HI: u32 = 0xFF7F_FFFF;

/// Whether the word `bits` is a measured value.
pub fn measured_bits(bits: u32) -> bool {
    !(NULL_LO..=NULL_HI).contains(&bits) && f32::from_bits(bits).is_finite()
}

/// What the tiler reads from a PDS3 label.
#[derive(Clone, Debug, PartialEq)]
pub struct Label {
    /// Bytes per record.
    pub record_bytes: u64,
    /// Records of label before the image.
    pub label_records: u64,
    /// Lines of the image.
    pub lines: u32,
    /// Samples per line.
    pub samples: u32,
    /// Samples per degree.
    pub resolution: f64,
    /// `LINE_PROJECTION_OFFSET`.
    pub line_offset: f64,
    /// `SAMPLE_PROJECTION_OFFSET`.
    pub sample_offset: f64,
    /// `CENTER_LATITUDE`, degrees.
    pub center_lat: f64,
    /// `CENTER_LONGITUDE`, degrees.
    pub center_lon: f64,
}

impl Label {
    /// Parses the label text at the start of a file. Keys are read at the
    /// first line that names them; units in angle brackets and quotes are
    /// ignored.
    pub fn parse(text: &str) -> Result<Label, SourceError> {
        let mut keys: BTreeMap<String, String> = BTreeMap::new();
        for line in text.lines() {
            let line = line.trim();
            if line == "END" {
                break;
            }
            if let Some((k, v)) = line.split_once('=') {
                let v = v.split('<').next().unwrap_or("").trim().trim_matches('"');
                keys.entry(k.trim().to_string())
                    .or_insert_with(|| v.trim().to_string());
            }
        }
        let num = |k: &str| -> Result<f64, SourceError> {
            let v = keys
                .get(k)
                .ok_or_else(|| SourceError(format!("label: no {k}")))?;
            v.parse::<f64>()
                .map_err(|_| SourceError(format!("label: {k} = {v} is not a number")))
        };
        let int = |k: &str| -> Result<u64, SourceError> {
            let v = num(k)?;
            if v < 0.0 || v.fract() != 0.0 {
                return Err(SourceError(format!("label: {k} = {v} is not a count")));
            }
            Ok(v as u64)
        };
        if let Ok(bits) = int("SAMPLE_BITS") {
            if bits != 32 {
                return Err(SourceError(format!("label: SAMPLE_BITS = {bits}, not 32")));
            }
        }
        let center_lat = if keys.contains_key("CENTER_LATITUDE") {
            num("CENTER_LATITUDE")?
        } else {
            0.0
        };
        if center_lat != 0.0 {
            return Err(SourceError(format!(
                "label: CENTER_LATITUDE = {center_lat}, only 0 is read"
            )));
        }
        Ok(Label {
            record_bytes: int("RECORD_BYTES")?,
            label_records: int("LABEL_RECORDS")?,
            lines: int("LINES")? as u32,
            samples: int("LINE_SAMPLES")? as u32,
            resolution: num("MAP_RESOLUTION")?,
            line_offset: num("LINE_PROJECTION_OFFSET")?,
            sample_offset: num("SAMPLE_PROJECTION_OFFSET")?,
            center_lat,
            center_lon: num("CENTER_LONGITUDE")?,
        })
    }

    /// The latitude of zero-based line `l`, degrees.
    pub fn line_lat(&self, l: f64) -> f64 {
        self.center_lat + (self.line_offset - l) / self.resolution
    }

    /// The longitude of zero-based sample `s`, degrees.
    pub fn sample_lon(&self, s: f64) -> f64 {
        self.center_lon + (s - self.sample_offset) / self.resolution
    }

    /// The byte where the image starts.
    pub fn image_start(&self) -> u64 {
        self.record_bytes * self.label_records
    }
}

/// One open file of one map.
struct MapFile {
    path: PathBuf,
    file: File,
    label: Label,
    /// The global lattice line of the file's line 0.
    j0: i64,
    /// The global lattice sample of the file's sample 0.
    i0: i64,
}

/// The format's three bands from the five maps' values at one sample, in
/// the order of [`MAPS`] (415, 566, 604, 643, 689 nm): each band takes the
/// reflectance at its center. The long band (600 to 700 nm, center 650) is
/// the mean of the 604, 643, and 689 nm maps, whose mean wavelength is 645
/// nm. The middle band (500 to 600 nm) and the short band (400 to 500 nm)
/// have one map each near them, and the reflectance rises steadily with
/// wavelength, so each is read at its center (550 and 450 nm) from the
/// straight line through the 415 and 566 nm maps: the 415 nm map alone
/// would be darker than the short band's mean, the 566 nm map alone
/// brighter than the middle band's.
pub fn bands(v: [f64; 5]) -> [f64; 3] {
    let slope = (v[1] - v[0]) / (566.0 - 415.0);
    [
        (v[2] + v[3] + v[4]) / 3.0,
        v[0] + slope * (550.0 - 415.0),
        v[0] + slope * (450.0 - 415.0),
    ]
}

/// One global lattice line of the combined maps: for each sample, the
/// albedo-ready reflectance of the three bands (long, middle, short) and
/// whether every map measured it.
#[derive(Clone, Debug, PartialEq)]
pub struct SourceLine {
    /// Reflectance of the long, middle, and short band ([`bands`]).
    pub value: Vec<[f64; 3]>,
    /// Whether all five maps measured the sample.
    pub measured: Vec<bool>,
}

/// The whole set of files on one global lattice.
pub struct Mosaic {
    /// Per map, its files in name order.
    files: Vec<Vec<MapFile>>,
    /// Samples per degree.
    pub resolution: f64,
    /// The fraction of a line between 90 degrees north and line 0.
    pub fy: f64,
    /// The fraction of a sample between longitude 0 and sample 0.
    pub fx: f64,
    /// Samples around the globe.
    pub width: u32,
    /// Lattice lines from the north pole that may hold data.
    pub lines: u32,
    cache: Vec<(u32, u64, Arc<SourceLine>)>,
    clock: u64,
}

/// Lines kept in memory.
const CACHE_LINES: usize = 8;

/// Splits `v` into an integer and the fraction left over, the fraction in
/// `[-1e-6, 1 - 1e-6)`, so that values a rounding error apart split alike.
fn split(v: f64) -> (i64, f64) {
    let n = (v + 1e-6).floor();
    (n as i64, v - n)
}

impl Mosaic {
    /// Opens every file of the set in `dir` and checks their labels,
    /// lengths, and lattice.
    pub fn open(dir: &Path) -> Result<Mosaic, SourceError> {
        let mut files = Vec::new();
        let mut lattice: Option<(f64, f64, f64)> = None;
        let mut lines = 0u32;
        for map in MAPS {
            let mut list = Vec::new();
            for tile in TILES {
                let path = dir.join(file_name(map, tile));
                let err = |e: std::io::Error| SourceError(format!("{}: {e}", path.display()));
                let mut file = File::open(&path).map_err(err)?;
                let mut head = vec![0u8; 65536];
                let n = read_up_to(&mut file, &mut head).map_err(err)?;
                let text = String::from_utf8_lossy(&head[..n]);
                let label = Label::parse(&text)
                    .map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
                let len = fs::metadata(&path).map_err(err)?.len();
                let want =
                    label.image_start() + 4 * u64::from(label.lines) * u64::from(label.samples);
                if len < want {
                    return Err(SourceError(format!(
                        "{}: {len} bytes, the label needs {want}",
                        path.display()
                    )));
                }
                let res = label.resolution;
                let (j0, fy) = split((90.0 - label.line_lat(0.0)) * res);
                let (i0, fx) = split(label.sample_lon(0.0) * res);
                match lattice {
                    None => lattice = Some((res, fy, fx)),
                    Some((r, y, x)) => {
                        if (r - res).abs() > 1e-9 * r
                            || (y - fy).abs() > 1e-6
                            || (x - fx).abs() > 1e-6
                        {
                            return Err(SourceError(format!(
                                "{}: not on the lattice of the other files",
                                path.display()
                            )));
                        }
                    }
                }
                if j0 < 0 {
                    return Err(SourceError(format!(
                        "{}: starts north of the pole",
                        path.display()
                    )));
                }
                lines = lines.max(j0 as u32 + label.lines);
                list.push(MapFile {
                    path,
                    file,
                    label,
                    j0,
                    i0,
                });
            }
            files.push(list);
        }
        let (resolution, fy, fx) = lattice.expect("at least one file");
        let w = 360.0 * resolution;
        let width = (w + 0.5).floor();
        if (w - width).abs() > 1e-6 {
            return Err(SourceError(format!(
                "{resolution} samples per degree is not a whole number around the globe"
            )));
        }
        Ok(Mosaic {
            files,
            resolution,
            fy,
            fx,
            width: width as u32,
            lines,
            cache: Vec::new(),
            clock: 0,
        })
    }

    /// Global lattice line `j`, from the cache or the files.
    pub fn line(&mut self, j: u32) -> Result<Arc<SourceLine>, SourceError> {
        self.clock += 1;
        if let Some(e) = self.cache.iter_mut().find(|e| e.0 == j) {
            e.1 = self.clock;
            return Ok(e.2.clone());
        }
        let line = Arc::new(self.read_line(j)?);
        if self.cache.len() == CACHE_LINES {
            let oldest = (0..self.cache.len())
                .min_by_key(|&i| self.cache[i].1)
                .expect("a full cache");
            self.cache.swap_remove(oldest);
        }
        self.cache.push((j, self.clock, line.clone()));
        Ok(line)
    }

    fn read_line(&mut self, j: u32) -> Result<SourceLine, SourceError> {
        let w = self.width as usize;
        let mut maps = vec![vec![None::<f64>; w]; MAPS.len()];
        for (m, list) in self.files.iter_mut().enumerate() {
            for f in list.iter_mut() {
                let l = i64::from(j) - f.j0;
                if l < 0 || l >= i64::from(f.label.lines) {
                    continue;
                }
                let n = f.label.samples as usize;
                let at = f.label.image_start() + 4 * l as u64 * n as u64;
                let err = |e: std::io::Error| SourceError(format!("{}: {e}", f.path.display()));
                f.file.seek(SeekFrom::Start(at)).map_err(err)?;
                let mut bytes = vec![0u8; 4 * n];
                f.file.read_exact(&mut bytes).map_err(err)?;
                for (s, b) in bytes.as_chunks::<4>().0.iter().enumerate() {
                    let i = (f.i0 + s as i64).rem_euclid(w as i64) as usize;
                    if maps[m][i].is_some() {
                        continue;
                    }
                    let bits = u32::from_le_bytes(*b);
                    // A sample not measured is NaN, so it stays unmeasured
                    // but still claims the place for this file.
                    maps[m][i] = Some(if measured_bits(bits) {
                        f64::from(f32::from_bits(bits))
                    } else {
                        f64::NAN
                    });
                }
            }
        }
        let mut value = Vec::with_capacity(w);
        let mut measured = Vec::with_capacity(w);
        for i in 0..w {
            let v: Vec<f64> = maps.iter().map(|m| m[i].unwrap_or(f64::NAN)).collect();
            let ok = v.iter().all(|x| !x.is_nan());
            measured.push(ok);
            value.push(if ok {
                bands([v[0], v[1], v[2], v[3], v[4]])
            } else {
                [0.0; 3]
            });
        }
        Ok(SourceLine { value, measured })
    }
}

fn read_up_to(file: &mut File, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        let k = file.read(&mut buf[n..])?;
        if k == 0 {
            break;
        }
        n += k;
    }
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_a_label() {
        let text = "PDS_VERSION_ID = PDS3\nRECORD_BYTES = 400\nLABEL_RECORDS = 2\n\
            OBJECT = IMAGE\n  LINES = 85\n  LINE_SAMPLES = 100\n  SAMPLE_BITS = 32\nEND_OBJECT = IMAGE\n\
            MAP_RESOLUTION = 76.000000000064 <PIX/DEG>\nLINE_PROJECTION_OFFSET = 5320.4999999999 <PIXEL>\n\
            SAMPLE_PROJECTION_OFFSET = -0.5\nCENTER_LONGITUDE = 0 <DEG>\nEND\nLINES = 7\n";
        let l = Label::parse(text).unwrap();
        assert_eq!((l.lines, l.samples, l.image_start()), (85, 100, 800));
        // The first line half a sample north of 70 degrees, the last half
        // a sample north of the equator, the first sample half a sample
        // east of 0.
        assert!((l.line_lat(0.0) - (70.0 + 0.5 / 76.0)).abs() < 1e-9);
        assert!((l.line_lat(5320.0) - 0.5 / 76.0).abs() < 1e-9);
        assert!((l.sample_lon(0.0) - 0.5 / 76.0).abs() < 1e-9);
        assert_eq!(split(1519.4999999), (1519, 1519.4999999 - 1519.0));
        assert_eq!(split(6840.5000001).0, 6840);
        assert_eq!(split(-0.0000001).0, 0);
        assert!(Label::parse("RECORD_BYTES = 4\nEND").is_err());
    }

    #[test]
    fn null_patterns() {
        assert!(!measured_bits(0xFF7F_FFFB));
        assert!(!measured_bits(0xFF7F_FFFF));
        assert!(measured_bits(0xFF7F_FFFA));
        assert!(measured_bits(0.25f32.to_bits()));
        assert!(!measured_bits(f32::NAN.to_bits()));
    }
}
