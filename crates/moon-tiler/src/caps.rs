//! The measured brightness of the caps: the laser altimeter's gridded
//! albedo of the polar regions.
//!
//! Two files, `LDAM_50N_1000M_FLOAT.IMG` and `LDAM_50S_1000M_FLOAT.IMG`
//! ([`NORTH`], [`SOUTH`]), each with a separate PDS3 label (`.LBL`) beside
//! it. The image has no header: `LINES` lines of `LINE_SAMPLES` samples of
//! 32 bit little-endian floats, and its length must be exactly that. The
//! value is the surface's normal albedo at the laser's wavelength, without
//! unit; a value that is not finite or not above 0 is not measured (the
//! label names no missing value).
//!
//! Everything about the projection is read from the label:
//! `MAP_PROJECTION_TYPE` (`POLAR STEREOGRAPHIC`), `CENTER_LATITUDE` (90 for
//! the north file, -90 for the south), `CENTER_LONGITUDE`, `MAP_SCALE`
//! (meters per sample at the pole, unit `m` or `km` per pixel),
//! `A_AXIS_RADIUS` (unit `m` or `km`), `LINE_PROJECTION_OFFSET`, and
//! `SAMPLE_PROJECTION_OFFSET`.
//!
//! # Where a sample is
//!
//! The PDS polar stereographic definition, on the ball of radius `R`
//! (`A_AXIS_RADIUS`), with latitude `p` and longitude `l` east and
//! `l0 = CENTER_LONGITUDE`:
//!
//! - north (`CENTER_LATITUDE` 90): `x = 2 R tan(pi/4 - p/2) sin(l - l0)`,
//!   `y = -2 R tan(pi/4 - p/2) cos(l - l0)`;
//! - south (`CENTER_LATITUDE` -90): `x = 2 R tan(pi/4 + p/2) sin(l - l0)`,
//!   `y = 2 R tan(pi/4 + p/2) cos(l - l0)`;
//!
//! and with one-based line `L` and sample `S` at pixel centers,
//! `L = LINE_PROJECTION_OFFSET - y / MAP_SCALE + 1` and
//! `S = SAMPLE_PROJECTION_OFFSET + x / MAP_SCALE + 1`: the offsets run from
//! the center of the first pixel to the pole, as in the labels of the
//! camera's maps ([`crate::wac`]) and of the global heights, and the
//! published offsets (1265.5 in an image of 2532) put the pole at the
//! image's center. So lines run downward and samples to the right; in the
//! north file longitude `l0` points toward the bottom of the image
//! (increasing line) and `l0 + 90` degrees east toward the right
//! (increasing sample); in the south file `l0` points toward the top and
//! `l0 + 90` east toward the right. `tan(pi/4 - p/2)` is computed as
//! `cos p / (1 + sin p)` (and `tan(pi/4 + p/2)` as `cos p / (1 - sin p)`)
//! with the core library's deterministic sine and cosine.
//!
//! # The albedo at a point
//!
//! Bilinear between the four samples around the point when all four are
//! measured and inside the image, otherwise not measured. Only points at
//! least [`CAP_FROM_DEG`] degrees from the equator on the file's own half
//! of the globe are read. See [`crate::brightness`] for how the value is
//! scaled and blended.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use gx_core::detmath;

use crate::cut::SourceError;

/// The north file's name without extension.
pub const NORTH: &str = "LDAM_50N_1000M_FLOAT";
/// The south file's name without extension.
pub const SOUTH: &str = "LDAM_50S_1000M_FLOAT";

/// The latitude (degrees from the equator) from which the polar files are
/// read.
pub const CAP_FROM_DEG: f64 = 50.0;

/// What is read from a polar file's label.
#[derive(Clone, Debug, PartialEq)]
pub struct CapLabel {
    /// Lines of the image.
    pub lines: u32,
    /// Samples per line.
    pub samples: u32,
    /// `CENTER_LATITUDE`: 90 or -90 degrees.
    pub center_lat: f64,
    /// `CENTER_LONGITUDE`, degrees.
    pub center_lon: f64,
    /// `MAP_SCALE`, meters per sample.
    pub scale: f64,
    /// `A_AXIS_RADIUS`, meters.
    pub radius: f64,
    /// `LINE_PROJECTION_OFFSET`, samples.
    pub line_offset: f64,
    /// `SAMPLE_PROJECTION_OFFSET`, samples.
    pub sample_offset: f64,
}

impl CapLabel {
    /// Parses a label. Keys are read at the first line that names them;
    /// the unit in angle brackets is kept for `MAP_SCALE` and
    /// `A_AXIS_RADIUS`, which must name one.
    pub fn parse(text: &str) -> Result<CapLabel, SourceError> {
        let mut keys: BTreeMap<String, (String, String)> = BTreeMap::new();
        for line in text.lines() {
            let line = line.trim();
            if line == "END" {
                break;
            }
            if let Some((k, v)) = line.split_once('=') {
                let (v, unit) = match v.split_once('<') {
                    Some((v, u)) => (v, u.split('>').next().unwrap_or("")),
                    None => (v, ""),
                };
                let v = v.trim().trim_matches('"').trim().to_string();
                keys.entry(k.trim().to_string())
                    .or_insert((v, unit.trim().to_ascii_lowercase()));
            }
        }
        let get = |k: &str| {
            keys.get(k)
                .ok_or_else(|| SourceError(format!("label: no {k}")))
        };
        let num = |k: &str| -> Result<f64, SourceError> {
            let (v, _) = get(k)?;
            v.parse::<f64>()
                .map_err(|_| SourceError(format!("label: {k} = {v} is not a number")))
        };
        let count = |k: &str| -> Result<u32, SourceError> {
            let v = num(k)?;
            if !(1.0..=f64::from(u32::MAX)).contains(&v) || v.fract() != 0.0 {
                return Err(SourceError(format!("label: {k} = {v} is not a count")));
            }
            Ok(v as u32)
        };
        let meters = |k: &str| -> Result<f64, SourceError> {
            let v = num(k)?;
            let unit = get(k)?.1.split('/').next().unwrap_or("").trim().to_string();
            let per = match unit.as_str() {
                "m" | "meter" | "meters" | "metre" | "metres" => 1.0,
                "km" | "kilometer" | "kilometers" | "kilometre" | "kilometres" => 1000.0,
                _ => {
                    return Err(SourceError(format!(
                        "label: {k} has unit <{}>, not meters or kilometers",
                        get(k)?.1
                    )))
                }
            };
            Ok(v * per)
        };
        let kind = &get("MAP_PROJECTION_TYPE")?.0;
        if !kind.eq_ignore_ascii_case("POLAR STEREOGRAPHIC") {
            return Err(SourceError(format!(
                "label: MAP_PROJECTION_TYPE = {kind}, only POLAR STEREOGRAPHIC is read"
            )));
        }
        if keys.contains_key("SAMPLE_BITS") && count("SAMPLE_BITS")? != 32 {
            return Err(SourceError("label: SAMPLE_BITS is not 32".into()));
        }
        if let Some((t, _)) = keys.get("SAMPLE_TYPE") {
            if t != "PC_REAL" {
                return Err(SourceError(format!(
                    "label: SAMPLE_TYPE = {t}, only PC_REAL is read"
                )));
            }
        }
        let center_lat = num("CENTER_LATITUDE")?;
        if center_lat != 90.0 && center_lat != -90.0 {
            return Err(SourceError(format!(
                "label: CENTER_LATITUDE = {center_lat}, not a pole"
            )));
        }
        let l = CapLabel {
            lines: count("LINES")?,
            samples: count("LINE_SAMPLES")?,
            center_lat,
            center_lon: num("CENTER_LONGITUDE")?,
            scale: meters("MAP_SCALE")?,
            radius: meters("A_AXIS_RADIUS")?,
            line_offset: num("LINE_PROJECTION_OFFSET")?,
            sample_offset: num("SAMPLE_PROJECTION_OFFSET")?,
        };
        if !(l.scale > 0.0 && l.radius > 0.0) {
            return Err(SourceError(
                "label: MAP_SCALE and A_AXIS_RADIUS must be above 0".into(),
            ));
        }
        Ok(l)
    }

    /// Whether the file is centered on the north pole.
    pub fn north(&self) -> bool {
        self.center_lat > 0.0
    }

    /// The zero-based fractional line and sample of the point at latitude
    /// `sin_lat`, `cos_lat` (its sine and cosine) and at longitude
    /// `sin_dlon`, `cos_dlon` east of `CENTER_LONGITUDE` (module
    /// documentation).
    pub fn project(&self, sin_lat: f64, cos_lat: f64, sin_dlon: f64, cos_dlon: f64) -> (f64, f64) {
        let (rho, y) = if self.north() {
            let rho = 2.0 * self.radius * cos_lat / (1.0 + sin_lat);
            (rho, -rho * cos_dlon)
        } else {
            let rho = 2.0 * self.radius * cos_lat / (1.0 - sin_lat);
            (rho, rho * cos_dlon)
        };
        let x = rho * sin_dlon;
        (
            self.line_offset - y / self.scale,
            self.sample_offset + x / self.scale,
        )
    }
}

/// Whether a stored value is measured: finite and above 0.
pub fn measured_value(v: f32) -> bool {
    v.is_finite() && v > 0.0
}

/// One open polar file, held in memory.
pub struct CapFile {
    /// Its label.
    pub label: CapLabel,
    data: Vec<f32>,
}

impl CapFile {
    /// Reads `{dir}/{name}.LBL` and `{dir}/{name}.IMG` and checks the
    /// image's length against the label.
    pub fn open(dir: &Path, name: &str) -> Result<CapFile, SourceError> {
        let lbl = dir.join(format!("{name}.LBL"));
        let img = dir.join(format!("{name}.IMG"));
        let text = fs::read(&lbl).map_err(|e| SourceError(format!("{}: {e}", lbl.display())))?;
        let label = CapLabel::parse(&String::from_utf8_lossy(&text))
            .map_err(|e| SourceError(format!("{}: {e}", lbl.display())))?;
        let bytes = fs::read(&img).map_err(|e| SourceError(format!("{}: {e}", img.display())))?;
        let want = 4 * u64::from(label.lines) * u64::from(label.samples);
        if bytes.len() as u64 != want {
            return Err(SourceError(format!(
                "{}: {} bytes, the label needs exactly {want}",
                img.display(),
                bytes.len()
            )));
        }
        let data = bytes
            .as_chunks::<4>()
            .0
            .iter()
            .map(|b| f32::from_le_bytes(*b))
            .collect();
        Ok(CapFile { label, data })
    }

    /// The stored value at zero-based line `l` and sample `s`.
    pub fn value(&self, l: u32, s: u32) -> f32 {
        self.data[l as usize * self.label.samples as usize + s as usize]
    }

    /// The albedo at fractional line `y` and sample `x`, bilinear between
    /// the four samples around it when all four are inside and measured.
    pub fn bilinear(&self, y: f64, x: f64) -> Option<f64> {
        let (fl, fs) = (y.floor(), x.floor());
        let (ty, tx) = (y - fl, x - fs);
        if !(fl >= 0.0 && fs >= 0.0) {
            return None;
        }
        let (l, s) = (fl as u64, fs as u64);
        if l + 1 >= u64::from(self.label.lines) || s + 1 >= u64::from(self.label.samples) {
            return None;
        }
        let (l, s) = (l as u32, s as u32);
        let q = [
            self.value(l, s),
            self.value(l, s + 1),
            self.value(l + 1, s),
            self.value(l + 1, s + 1),
        ];
        if !q.iter().all(|&v| measured_value(v)) {
            return None;
        }
        let q = q.map(f64::from);
        let top = (1.0 - tx) * q[0] + tx * q[1];
        let bottom = (1.0 - tx) * q[2] + tx * q[3];
        Some((1.0 - ty) * top + ty * bottom)
    }
}

/// Both polar files.
pub struct Caps {
    /// The north file.
    pub north: CapFile,
    /// The south file.
    pub south: CapFile,
}

impl Caps {
    /// Opens [`NORTH`] and [`SOUTH`] in `dir` and checks that each is
    /// centered on its own pole.
    pub fn open(dir: &Path) -> Result<Caps, SourceError> {
        let north = CapFile::open(dir, NORTH)?;
        let south = CapFile::open(dir, SOUTH)?;
        if !north.label.north() || south.label.north() {
            return Err(SourceError(format!(
                "{}: {NORTH} must be centered on 90 degrees and {SOUTH} on -90",
                dir.display()
            )));
        }
        Ok(Caps { north, south })
    }
}

/// The sine and cosine of an angle in degrees, by the core library's
/// deterministic math.
pub fn sin_cos_deg(deg: f64) -> (f64, f64) {
    let a = deg * (core::f64::consts::PI / 180.0);
    (detmath::sin(a), detmath::cos(a))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The projection keywords of the published north label, with its
    /// units.
    const NORTH_LABEL: &str = "PDS_VERSION_ID = PDS3\nOBJECT = IMAGE\n  LINES = 2532\n\
        \x20 LINE_SAMPLES = 2532\n  SAMPLE_TYPE = PC_REAL\n  SAMPLE_BITS = 32\nEND_OBJECT = IMAGE\n\
        OBJECT = IMAGE_MAP_PROJECTION\n  MAP_PROJECTION_TYPE = \"POLAR STEREOGRAPHIC\"\n\
        \x20 A_AXIS_RADIUS = 1737.4 <km>\n  CENTER_LATITUDE = 90 <deg>\n  CENTER_LONGITUDE = 0 <deg>\n\
        \x20 MAP_SCALE = 1000 <m/pix>\n  LINE_PROJECTION_OFFSET = 1265.5 <pix>\n\
        \x20 SAMPLE_PROJECTION_OFFSET = 1265.5 <pix>\nEND_OBJECT = IMAGE_MAP_PROJECTION\nEND\n";

    #[test]
    fn parses_a_label_and_orients_it() {
        let l = CapLabel::parse(NORTH_LABEL).unwrap();
        assert_eq!((l.lines, l.samples), (2532, 2532));
        assert_eq!((l.scale, l.radius), (1000.0, 1_737_400.0));
        assert!(l.north());
        // The pole at the center of the image.
        assert_eq!(l.project(1.0, 0.0, 0.0, 1.0), (1265.5, 1265.5));
        // Longitude 0 toward the bottom, 90 east toward the right, both
        // about 1265 samples out at 50 degrees.
        let (s, c) = sin_cos_deg(50.0);
        let (y, x) = l.project(s, c, 0.0, 1.0);
        assert!(
            y > 2500.0 && y < 2531.0 && (x - 1265.5).abs() < 1e-9,
            "{y} {x}"
        );
        let (y, x) = l.project(s, c, 1.0, 0.0);
        assert!(
            x > 2500.0 && x < 2531.0 && (y - 1265.5).abs() < 1e-6,
            "{y} {x}"
        );
        // The south file: longitude 0 toward the top.
        let south =
            CapLabel::parse(&NORTH_LABEL.replace("LATITUDE = 90", "LATITUDE = -90")).unwrap();
        assert!(!south.north());
        let (y, _) = south.project(-s, c, 0.0, 1.0);
        assert!(y < 31.0 && y > 0.0, "{y}");
        assert!(CapLabel::parse(&NORTH_LABEL.replace("<m/pix>", "")).is_err());
        assert!(CapLabel::parse(&NORTH_LABEL.replace("POLAR ", "")).is_err());
    }

    #[test]
    fn measured_values() {
        assert!(measured_value(0.25));
        assert!(!measured_value(0.0));
        assert!(!measured_value(-0.1));
        assert!(!measured_value(f32::NAN));
        assert!(!measured_value(f32::INFINITY));
    }
}
