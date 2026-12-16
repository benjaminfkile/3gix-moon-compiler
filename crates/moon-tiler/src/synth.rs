//! A synthetic world in both raw formats, for tests and timing.
//!
//! Heights: a headerless file of 16 bit little-endian samples in the
//! layout of [`crate::heights`], filled with [`height`]. Brightness: the
//! forty files of [`crate::wac`] (five maps, eight tiles each), with PDS3
//! labels of whole records and made-up reflectance from [`wac_value`],
//! including scattered null and saturated samples and two blocks that no map
//! measured. The caps: the two polar files of [`crate::caps`] with separate
//! labels, made-up albedo from [`cap_value`], on a made-up ball, with
//! samples not measured and one block in each that is not measured. Every
//! value is made up; none is a value of a real body.

use std::fs;
use std::path::Path;

use moon_tiles::Grid;

use crate::caps::{NORTH, SOUTH};
use crate::cut::SourceError;
use crate::wac::{file_name, MAPS, NULL_LO, TILES};

/// The made-up stored height (half meters) of data sample `(r, c)`: a broad
/// rise and basin, ridges at two scales, and a little roughness.
pub fn height(grid: &Grid, r: u32, c: u32) -> i16 {
    let (rows, cols) = (i64::from(grid.rows()), i64::from(grid.cols()));
    let (r, c) = (i64::from(r), i64::from(c));
    let y = r * 2000 / rows - 1000;
    let x = c * 2000 / cols - 1000;
    let large = 9000 - (y * y + x * x / 2) * 15 / 1000;
    let tri = |v: i64, period: i64, amp: i64| {
        let p = v.rem_euclid(period);
        let half = period / 2;
        (if p < half { p } else { period - p }) * 2 * amp / period - amp / 2
    };
    let ridges = tri(r, 37, 900) + tri(c + r / 3, 53, 700);
    let rough = (r * 7919 + c * 104_729 + r * c) % 17 - 8;
    (large + ridges + rough) as i16
}

/// Writes the heights of `grid` to `path`.
pub fn write_heights(path: &Path, grid: Grid) -> Result<(), SourceError> {
    let mut bytes = Vec::with_capacity(2 * grid.rows() as usize * grid.cols() as usize);
    for r in 0..grid.rows() {
        for c in 0..grid.cols() {
            bytes.extend_from_slice(&height(&grid, r, c).to_le_bytes());
        }
    }
    fs::write(path, bytes).map_err(|e| SourceError(format!("{}: {e}", path.display())))
}

/// The shape of a synthetic set of maps: `res` samples per degree, with
/// `70 res` and `90 res` whole numbers.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct WacShape {
    /// Samples per degree.
    pub res: f64,
}

impl WacShape {
    /// Lines per file: `70 res + 1`, as in the published files.
    pub fn lines(&self) -> u32 {
        (70.0 * self.res + 0.5).floor() as u32 + 1
    }

    /// Samples per line: 90 degrees.
    pub fn samples(&self) -> u32 {
        (90.0 * self.res + 0.5).floor() as u32
    }
}

/// The made-up value of map `m` (index into [`MAPS`]) at global lattice
/// line `j` (centered at `90 - (j + 1/2) / res` degrees) and sample `i`
/// (centered at `(i + 1/2) / res` degrees), the lattice of the published
/// files: `None` where it is null or saturated. Blocks of lines 120 to
/// 129 and samples 230 to 259, and of lines 26 to 31 and samples 100 to
/// 114 (between 63 and 69 degrees north at 1.2 samples per degree), are
/// not measured by any map, and scattered samples of map 2 are null.
pub fn wac_value(m: usize, j: u32, i: u32) -> Option<f32> {
    if (120..130).contains(&j) && (230..260).contains(&i) {
        return None;
    }
    if (26..32).contains(&j) && (100..115).contains(&i) {
        return None;
    }
    if m == 2 && (j * 7 + i * 3).is_multiple_of(211) {
        return None;
    }
    let (j, i) = (j as f32, i as f32);
    let base = 0.04 + 0.01 * m as f32;
    let tilt = 0.06 * (j / 200.0) + 0.03 * (i / 432.0);
    let ripple = 0.004 * (((j * 13.0 + i * 7.0) % 29.0) / 29.0);
    Some(base + tilt + ripple)
}

/// The label of one synthetic file, padded to whole records of
/// `4 * samples` bytes, at least two.
fn label(shape: WacShape, north: bool, start_lon: f64) -> Vec<u8> {
    let record = 4 * shape.samples() as usize;
    let mut records = 2;
    loop {
        let text = label_text(shape, north, start_lon, records);
        if text.len() <= records * record {
            let mut bytes = text.into_bytes();
            bytes.resize(records * record, b' ');
            return bytes;
        }
        records += 1;
    }
}

/// The text of [`label`] with `records` label records.
fn label_text(shape: WacShape, north: bool, start_lon: f64, records: usize) -> String {
    let (lines, samples) = (shape.lines(), shape.samples());
    let record = 4 * samples as usize;
    // As in the published files: the northern files' first line half a
    // sample north of 70 degrees, the southern files' half a sample south
    // of the equator, and every first sample half a sample east of the
    // tile's west edge.
    let line_offset = if north { 70.0 * shape.res + 0.5 } else { -0.5 };
    format!(
        "PDS_VERSION_ID = PDS3\r\nRECORD_TYPE = FIXED_LENGTH\r\nRECORD_BYTES = {record}\r\n\
         FILE_RECORDS = {}\r\nLABEL_RECORDS = {records}\r\n^IMAGE = {}\r\nOBJECT = IMAGE\r\n\
         \x20 LINES = {lines}\r\n  LINE_SAMPLES = {samples}\r\n  SAMPLE_TYPE = PC_REAL\r\n\
         \x20 SAMPLE_BITS = 32\r\nEND_OBJECT = IMAGE\r\nOBJECT = IMAGE_MAP_PROJECTION\r\n\
         \x20 MAP_PROJECTION_TYPE = \"EQUIRECTANGULAR\"\r\n  CENTER_LATITUDE = 0.0 <DEG>\r\n\
         \x20 CENTER_LONGITUDE = {:.1} <DEG>\r\n  MAP_RESOLUTION = {} <PIX/DEG>\r\n\
         \x20 LINE_PROJECTION_OFFSET = {line_offset:.1} <PIXEL>\r\n\
         \x20 SAMPLE_PROJECTION_OFFSET = {:.1} <PIXEL>\r\nEND_OBJECT = IMAGE_MAP_PROJECTION\r\nEND\r\n",
        lines as usize + records,
        records + 1,
        start_lon,
        shape.res,
        -0.5,
    )
}

/// Writes the forty files of a synthetic set of maps into `dir`.
pub fn write_wac(dir: &Path, shape: WacShape) -> Result<(), SourceError> {
    fs::create_dir_all(dir).map_err(|e| SourceError(format!("{}: {e}", dir.display())))?;
    let (lines, samples) = (shape.lines(), shape.samples());
    for (m, map) in MAPS.iter().enumerate() {
        for (t, tile) in TILES.iter().enumerate() {
            let north = t < 4;
            let start_lon = 90.0 * (t % 4) as f64;
            let j0 = if north {
                20.0 * shape.res - 1.0
            } else {
                90.0 * shape.res
            };
            let j0 = (j0 + 0.5).floor() as u32;
            let i0 = (start_lon * shape.res + 0.5).floor() as u32;
            let mut bytes = label(shape, north, start_lon);
            for l in 0..lines {
                for s in 0..samples {
                    let bits = match wac_value(m, j0 + l, i0 + s) {
                        Some(v) => v.to_bits(),
                        None => NULL_LO + (l + s) % 5,
                    };
                    bytes.extend_from_slice(&bits.to_le_bytes());
                }
            }
            let path = dir.join(file_name(map, tile));
            fs::write(&path, bytes).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
        }
    }
    Ok(())
}

/// The shape of a synthetic pair of polar files: square images of `side`
/// samples, `scale` meters per sample at the pole, on a ball of `radius`
/// meters, the pole at the image's center.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct CapShape {
    /// Lines and samples.
    pub side: u32,
    /// Meters per sample at the pole.
    pub scale: f64,
    /// The ball's radius, meters.
    pub radius: f64,
}

impl CapShape {
    /// The shape the tests use: 90 by 90 samples of 25 km on a ball of
    /// 1500 km, reaching about 49.6 degrees from the equator.
    pub const TEST: CapShape = CapShape {
        side: 90,
        scale: 25_000.0,
        radius: 1_500_000.0,
    };

    /// `LINE_PROJECTION_OFFSET` and `SAMPLE_PROJECTION_OFFSET`: the image's
    /// center.
    pub fn offset(&self) -> f64 {
        f64::from(self.side - 1) / 2.0
    }
}

/// The made-up stored value of the north (or south) polar file at
/// zero-based line `l` and sample `s` of a `side` by `side` image: 0 (not
/// measured) outside the circle of radius `side / 2` around the center
/// and at scattered samples, NaN in a block of lines 50 to 57 and samples
/// 36 to 45 (north) or -1 in a block of lines 30 to 36 and samples 50 to 59
/// (south), and otherwise a value from 0.25 to 0.53.
pub fn cap_value(north: bool, side: u32, l: u32, s: u32) -> f32 {
    let c = f64::from(side - 1) / 2.0;
    let (dl, ds) = (f64::from(l) - c, f64::from(s) - c);
    if dl * dl + ds * ds > f64::from(side) * f64::from(side) / 4.0 {
        return 0.0;
    }
    if (l * 7 + s * 11).is_multiple_of(101) {
        return 0.0;
    }
    if north && (50..58).contains(&l) && (36..46).contains(&s) {
        return f32::NAN;
    }
    if !north && (30..37).contains(&l) && (50..60).contains(&s) {
        return -1.0;
    }
    let n = side as f32;
    let (lf, sf) = (l as f32, s as f32);
    let ripple = 0.02 * (((l * 5 + s * 3) % 13) as f32 / 13.0);
    0.25 + 0.15 * (lf / n) + 0.08 * (sf / n) + ripple + if north { 0.0 } else { 0.03 }
}

/// The label text of one synthetic polar file.
fn cap_label(shape: CapShape, north: bool) -> String {
    let side = shape.side;
    format!(
        "PDS_VERSION_ID = PDS3\r\nRECORD_TYPE = FIXED_LENGTH\r\nRECORD_BYTES = {}\r\n\
         FILE_RECORDS = {side}\r\n^IMAGE = \"{}.IMG\"\r\nOBJECT = IMAGE\r\n\
         \x20 LINES = {side}\r\n  LINE_SAMPLES = {side}\r\n  SAMPLE_TYPE = PC_REAL\r\n\
         \x20 SAMPLE_BITS = 32\r\n  UNIT = \"N/A\"\r\nEND_OBJECT = IMAGE\r\n\
         OBJECT = IMAGE_MAP_PROJECTION\r\n  MAP_PROJECTION_TYPE = \"POLAR STEREOGRAPHIC\"\r\n\
         \x20 A_AXIS_RADIUS = {} <km>\r\n  B_AXIS_RADIUS = {} <km>\r\n\
         \x20 CENTER_LATITUDE = {} <deg>\r\n  CENTER_LONGITUDE = 0 <deg>\r\n\
         \x20 MAP_SCALE = {} <m/pix>\r\n  LINE_PROJECTION_OFFSET = {} <pix>\r\n\
         \x20 SAMPLE_PROJECTION_OFFSET = {} <pix>\r\nEND_OBJECT = IMAGE_MAP_PROJECTION\r\nEND\r\n",
        4 * side,
        if north { NORTH } else { SOUTH },
        shape.radius / 1000.0,
        shape.radius / 1000.0,
        if north { 90 } else { -90 },
        shape.scale,
        shape.offset(),
        shape.offset(),
    )
}

/// Writes both synthetic polar files and their labels into `dir`.
pub fn write_caps(dir: &Path, shape: CapShape) -> Result<(), SourceError> {
    fs::create_dir_all(dir).map_err(|e| SourceError(format!("{}: {e}", dir.display())))?;
    for north in [true, false] {
        let name = if north { NORTH } else { SOUTH };
        let mut bytes = Vec::with_capacity(4 * (shape.side * shape.side) as usize);
        for l in 0..shape.side {
            for s in 0..shape.side {
                bytes.extend_from_slice(&cap_value(north, shape.side, l, s).to_le_bytes());
            }
        }
        for (ext, b) in [
            ("IMG", bytes),
            ("LBL", cap_label(shape, north).into_bytes()),
        ] {
            let path = dir.join(format!("{name}.{ext}"));
            fs::write(&path, b).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
        }
    }
    Ok(())
}
