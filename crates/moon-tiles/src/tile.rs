//! One tile's bytes and its id.
//!
//! A tile is one source tile in the sense of `client-compute.md` section
//! 5.1: the hub stores its bytes under their SHA-256 and the manifest lists
//! it under its id. Both are private to this crate and the module that
//! reads them. One pyramid holds two kinds of tile, heights and brightness,
//! over the same grid and in the same manifest.
//!
//! # Id
//!
//! `(kind << 56) | (level << 48) | (row << 24) | col`, with `kind` 0 for
//! heights and 1 for brightness, and `row` and `col` the tile's row (from
//! the north) and column (from longitude 0, eastward) on its level, each
//! below `2^24`. Ids ascend by kind, then level, then row, then column.
//!
//! # Bytes
//!
//! One zstd frame at [`ZSTD_LEVEL`] of:
//!
//! | Offset | Size | Field |
//! |---|---|---|
//! | 0 | 4 | magic `3GMN` |
//! | 4 | 2 | version, `u16` LE, 1 |
//! | 6 | 1 | level, `u8` |
//! | 7 | 1 | kind, `u8`: 0 heights, 1 brightness |
//! | 8 | 4 | row, `u32` LE |
//! | 12 | 4 | col, `u32` LE |
//! | 16 | | the samples, N x N, north row first, west column first |
//!
//! The tile side N follows from the length (N^2 samples of 2 bytes for
//! heights, 7 bytes for brightness).
//!
//! - **Heights**: N^2 `i16` LE, the height above the reference ball in steps
//!   of [`HEIGHT_STEP`] (half meters): `value * 0.5` meters.
//! - **Brightness**: three planes of N^2 `u16` LE, the albedo of the long
//!   (600 to 700 nm), middle (500 to 600 nm), and short (400 to 500 nm)
//!   band in steps of 1/65535, then one plane of N^2 `u8`, the valid byte:
//!   at level 0, 255 ([`MEASURED`]) where the camera's maps measured the
//!   sample, 128 ([`SCALED`]) where the value is the laser albedo of the
//!   polar files scaled to the camera's level, and 0 ([`FILLED`]) where
//!   neither measured and the value was filled; at coarser levels the mean
//!   of the four below, rounded half up.
//!
//! Everything is little-endian. Readers work in the stored values (the
//! coarser levels' mean of four is integer arithmetic on them). The
//! compressed bytes depend on the zstd crate and its bundled C library,
//! which this workspace pins exactly as the core library does
//! (`zstd = "=0.14.0"`, core `docs/determinism.md`), and on the level.

use core::fmt;
use std::io::Read;

use crate::grid::MAX_TILE_SIZE;

/// The magic at the start of every tile.
pub const MAGIC: [u8; 4] = *b"3GMN";

/// The tile format version.
pub const VERSION: u16 = 1;

/// Meters per stored height step.
pub const HEIGHT_STEP: f64 = 0.5;

/// The bytes before the samples.
pub const HEADER_LEN: usize = 16;

/// The zstd level every tile is compressed at.
pub const ZSTD_LEVEL: i32 = 9;

/// The largest tile row or column index.
pub const MAX_INDEX: u32 = (1 << 24) - 1;

/// The largest stored band value: albedo 1.
pub const ALBEDO_ONE: u16 = u16::MAX;

/// The valid byte of a sample that the camera's maps measured.
pub const MEASURED: u8 = 255;

/// The valid byte of a sample whose value is the laser albedo of the
/// polar files, scaled to the camera's level and colour.
pub const SCALED: u8 = 128;

/// The valid byte of a sample that neither source measured, filled.
pub const FILLED: u8 = 0;

/// The kind of a tile.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// Heights above the reference ball.
    Heights,
    /// Albedo in three bands and the valid byte.
    Brightness,
}

impl Kind {
    /// The kind's number in ids and headers.
    pub const fn code(self) -> u8 {
        match self {
            Kind::Heights => 0,
            Kind::Brightness => 1,
        }
    }

    /// The kind with this number.
    pub const fn from_code(code: u8) -> Option<Kind> {
        match code {
            0 => Some(Kind::Heights),
            1 => Some(Kind::Brightness),
            _ => None,
        }
    }

    /// Stored bytes per sample.
    pub const fn sample_bytes(self) -> usize {
        match self {
            Kind::Heights => 2,
            Kind::Brightness => 7,
        }
    }

    /// The kind's name in file names and messages.
    pub const fn name(self) -> &'static str {
        match self {
            Kind::Heights => "heights",
            Kind::Brightness => "brightness",
        }
    }
}

/// The height in meters of a stored height value.
pub fn meters(value: i16) -> f64 {
    f64::from(value) * HEIGHT_STEP
}

/// The albedo (0 to 1) of a stored band value.
pub fn albedo(value: u16) -> f64 {
    f64::from(value) / f64::from(ALBEDO_ONE)
}

/// The stored band value of an albedo: clamped to 0 and 1, then rounded to
/// the nearest step, half up.
pub fn albedo_value(a: f64) -> u16 {
    let a = a.clamp(0.0, 1.0);
    (a * f64::from(ALBEDO_ONE) + 0.5).floor() as u16
}

/// One brightness sample.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct Bright {
    /// Albedo of the long, middle, and short band, steps of 1/65535.
    pub band: [u16; 3],
    /// The valid byte: [`MEASURED`], [`SCALED`], or [`FILLED`] at level 0.
    pub measured: u8,
}

/// A tile's place: kind, level, row, and column.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TileKey {
    /// The kind.
    pub kind: Kind,
    /// The level, 0 finest.
    pub level: u8,
    /// Tile row from the north.
    pub row: u32,
    /// Tile column from longitude 0, eastward.
    pub col: u32,
}

impl TileKey {
    /// The tile's id (module documentation).
    pub const fn id(&self) -> u64 {
        ((self.kind.code() as u64) << 56)
            | ((self.level as u64) << 48)
            | (((self.row & MAX_INDEX) as u64) << 24)
            | ((self.col & MAX_INDEX) as u64)
    }

    /// The key of an id, or `None` when the id names no kind.
    pub const fn from_id(id: u64) -> Option<TileKey> {
        let Some(kind) = Kind::from_code((id >> 56) as u8) else {
            return None;
        };
        Some(TileKey {
            kind,
            level: (id >> 48) as u8,
            row: ((id >> 24) as u32) & MAX_INDEX,
            col: (id as u32) & MAX_INDEX,
        })
    }
}

impl fmt::Display for TileKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} level {} row {} col {}",
            self.kind.name(),
            self.level,
            self.row,
            self.col
        )
    }
}

/// Why tile bytes could not be read, or a tile could not be made.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TileError {
    /// The bytes are not one readable zstd frame.
    Compression(String),
    /// The magic is wrong.
    BadMagic([u8; 4]),
    /// The version is not [`VERSION`].
    BadVersion(u16),
    /// The kind byte names no kind.
    BadKind(u8),
    /// The header names another tile than the one asked for.
    KeyMismatch {
        /// The tile asked for.
        expected: u64,
        /// The tile the header names.
        found: u64,
    },
    /// The samples do not make a square tile.
    SampleCount(usize),
    /// A row or column index does not fit an id.
    IndexTooLarge(TileKey),
    /// The kind of the samples is not the kind of the key.
    WrongKind(TileKey),
    /// An interpolator needed a tile the caller did not supply.
    Missing(u64),
}

impl fmt::Display for TileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TileError::Compression(why) => write!(f, "tile: {why}"),
            TileError::BadMagic(m) => write!(
                f,
                "tile: magic {:02x} {:02x} {:02x} {:02x} is not 33 47 4d 4e",
                m[0], m[1], m[2], m[3]
            ),
            TileError::BadVersion(v) => write!(f, "tile: version {v} is not {VERSION}"),
            TileError::BadKind(k) => write!(f, "tile: kind {k} is not 0 or 1"),
            TileError::KeyMismatch { expected, found } => {
                write!(f, "tile: header names {found:#x}, expected {expected:#x}")
            }
            TileError::SampleCount(n) => write!(f, "tile: {n} samples is not a square tile"),
            TileError::IndexTooLarge(k) => write!(f, "tile: {k} does not fit a tile id"),
            TileError::WrongKind(k) => write!(f, "tile: samples of another kind for {k}"),
            TileError::Missing(id) => write!(f, "tile: id {id:#x} was not supplied"),
        }
    }
}

impl std::error::Error for TileError {}

/// A tile's samples.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Samples {
    /// Stored heights.
    Heights(Box<[i16]>),
    /// Brightness samples.
    Brightness(Box<[Bright]>),
}

impl Samples {
    fn kind(&self) -> Kind {
        match self {
            Samples::Heights(_) => Kind::Heights,
            Samples::Brightness(_) => Kind::Brightness,
        }
    }

    fn len(&self) -> usize {
        match self {
            Samples::Heights(v) => v.len(),
            Samples::Brightness(v) => v.len(),
        }
    }
}

/// One tile: its key and its samples.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tile {
    key: TileKey,
    size: u32,
    samples: Samples,
}

/// The side of a square of `n` samples, if it is one no larger than
/// [`MAX_TILE_SIZE`].
fn side(n: usize) -> Option<u32> {
    let mut s = 1usize;
    while s * s < n && s <= MAX_TILE_SIZE as usize {
        s += 1;
    }
    (n > 0 && s * s == n && s <= MAX_TILE_SIZE as usize).then_some(s as u32)
}

impl Tile {
    /// A tile from its key and samples, row major from the north west.
    pub fn new(key: TileKey, samples: Samples) -> Result<Tile, TileError> {
        if key.row > MAX_INDEX || key.col > MAX_INDEX {
            return Err(TileError::IndexTooLarge(key));
        }
        if samples.kind() != key.kind {
            return Err(TileError::WrongKind(key));
        }
        let size = side(samples.len()).ok_or(TileError::SampleCount(samples.len()))?;
        Ok(Tile { key, size, samples })
    }

    /// A heights tile.
    pub fn heights(key: TileKey, values: Vec<i16>) -> Result<Tile, TileError> {
        Tile::new(key, Samples::Heights(values.into_boxed_slice()))
    }

    /// A brightness tile.
    pub fn brightness(key: TileKey, values: Vec<Bright>) -> Result<Tile, TileError> {
        Tile::new(key, Samples::Brightness(values.into_boxed_slice()))
    }

    /// The key.
    pub fn key(&self) -> TileKey {
        self.key
    }

    /// The id.
    pub fn id(&self) -> u64 {
        self.key.id()
    }

    /// Samples along a side.
    pub fn size(&self) -> u32 {
        self.size
    }

    /// The samples.
    pub fn samples(&self) -> &Samples {
        &self.samples
    }

    /// The stored height at `index`, or `None` for a brightness tile.
    pub fn height(&self, index: usize) -> Option<i16> {
        match &self.samples {
            Samples::Heights(v) => Some(v[index]),
            Samples::Brightness(_) => None,
        }
    }

    /// The brightness sample at `index`, or `None` for a heights tile.
    pub fn bright(&self, index: usize) -> Option<Bright> {
        match &self.samples {
            Samples::Heights(_) => None,
            Samples::Brightness(v) => Some(v[index]),
        }
    }

    /// The uncompressed bytes (module documentation).
    pub fn raw_bytes(&self) -> Vec<u8> {
        let n = self.samples.len();
        let mut out = Vec::with_capacity(HEADER_LEN + n * self.key.kind.sample_bytes());
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.push(self.key.level);
        out.push(self.key.kind.code());
        out.extend_from_slice(&self.key.row.to_le_bytes());
        out.extend_from_slice(&self.key.col.to_le_bytes());
        match &self.samples {
            Samples::Heights(v) => v
                .iter()
                .for_each(|s| out.extend_from_slice(&s.to_le_bytes())),
            Samples::Brightness(v) => {
                for b in 0..3 {
                    v.iter()
                        .for_each(|s| out.extend_from_slice(&s.band[b].to_le_bytes()));
                }
                out.extend(v.iter().map(|s| s.measured));
            }
        }
        out
    }

    /// The tile's bytes: [`Tile::raw_bytes`] in one zstd frame.
    pub fn encode(&self) -> Vec<u8> {
        zstd::bulk::compress(&self.raw_bytes(), ZSTD_LEVEL)
            .expect("in-memory zstd compression of a bounded block does not fail")
    }

    /// Reads tile bytes.
    pub fn decode(bytes: &[u8]) -> Result<Tile, TileError> {
        let raw = decompress(bytes)?;
        if raw.len() < HEADER_LEN {
            return Err(TileError::Compression(format!(
                "{} bytes is shorter than the header",
                raw.len()
            )));
        }
        let magic: [u8; 4] = raw[0..4].try_into().expect("4 bytes");
        if magic != MAGIC {
            return Err(TileError::BadMagic(magic));
        }
        let version = u16::from_le_bytes([raw[4], raw[5]]);
        if version != VERSION {
            return Err(TileError::BadVersion(version));
        }
        let kind = Kind::from_code(raw[7]).ok_or(TileError::BadKind(raw[7]))?;
        let key = TileKey {
            kind,
            level: raw[6],
            row: u32::from_le_bytes(raw[8..12].try_into().expect("4 bytes")),
            col: u32::from_le_bytes(raw[12..16].try_into().expect("4 bytes")),
        };
        let body = &raw[HEADER_LEN..];
        let per = kind.sample_bytes();
        if body.len() % per != 0 {
            return Err(TileError::SampleCount(body.len() / per));
        }
        let n = body.len() / per;
        side(n).ok_or(TileError::SampleCount(n))?;
        match kind {
            Kind::Heights => {
                let v = body.as_chunks::<2>().0;
                Tile::heights(key, v.iter().map(|&b| i16::from_le_bytes(b)).collect())
            }
            Kind::Brightness => {
                let plane = |b: usize| &body[2 * n * b..2 * n * (b + 1)];
                let (l, m, s) = (plane(0), plane(1), plane(2));
                let flags = &body[6 * n..];
                let u = |p: &[u8], i: usize| u16::from_le_bytes([p[2 * i], p[2 * i + 1]]);
                let v = (0..n)
                    .map(|i| Bright {
                        band: [u(l, i), u(m, i), u(s, i)],
                        measured: flags[i],
                    })
                    .collect();
                Tile::brightness(key, v)
            }
        }
    }

    /// Reads tile bytes and checks that they are the tile with `id`.
    pub fn decode_id(id: u64, bytes: &[u8]) -> Result<Tile, TileError> {
        let tile = Tile::decode(bytes)?;
        if tile.id() != id {
            return Err(TileError::KeyMismatch {
                expected: id,
                found: tile.id(),
            });
        }
        Ok(tile)
    }
}

/// The content of the single zstd frame `bytes` holds.
fn decompress(bytes: &[u8]) -> Result<Vec<u8>, TileError> {
    let frame_len = zstd::zstd_safe::find_frame_compressed_size(bytes).map_err(|e| {
        TileError::Compression(format!(
            "no readable zstd frame ({})",
            zstd::zstd_safe::get_error_name(e)
        ))
    })?;
    if frame_len != bytes.len() {
        return Err(TileError::Compression(format!(
            "{} bytes follow the {frame_len} byte zstd frame",
            bytes.len() - frame_len
        )));
    }
    let limit = (HEADER_LEN + 7 * (MAX_TILE_SIZE as usize).pow(2)) as u64;
    let invalid = |e: std::io::Error| TileError::Compression(format!("zstd frame ({e})"));
    let mut out = Vec::new();
    zstd::stream::read::Decoder::new(bytes)
        .map_err(invalid)?
        .take(limit + 1)
        .read_to_end(&mut out)
        .map_err(invalid)?;
    if out.len() as u64 > limit {
        return Err(TileError::Compression("the frame is too large".into()));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn key(kind: Kind) -> TileKey {
        TileKey {
            kind,
            level: 3,
            row: 2,
            col: 5,
        }
    }

    #[test]
    fn ids_round_trip_and_order_by_kind() {
        let h = key(Kind::Heights);
        let b = key(Kind::Brightness);
        assert_eq!(h.id(), (3 << 48) | (2 << 24) | 5);
        assert_eq!(b.id(), (1 << 56) | h.id());
        assert_eq!(TileKey::from_id(h.id()), Some(h));
        assert_eq!(TileKey::from_id(b.id()), Some(b));
        assert_eq!(TileKey::from_id(2 << 56), None);
    }

    #[test]
    fn heights_round_trip() {
        let v: Vec<i16> = (0..120 * 120).map(|i| (i % 3000 - 1500) as i16).collect();
        let t = Tile::heights(key(Kind::Heights), v).unwrap();
        assert_eq!(t.size(), 120);
        let bytes = t.encode();
        assert_eq!(Tile::decode_id(t.id(), &bytes).unwrap(), t);
        assert!(Tile::decode_id(key(Kind::Brightness).id(), &bytes).is_err());
        assert_eq!(meters(-3), -1.5);
    }

    #[test]
    fn brightness_round_trip() {
        let v: Vec<Bright> = (0..60 * 60u32)
            .map(|i| Bright {
                band: [i as u16, (i * 7) as u16, u16::MAX - i as u16],
                measured: if i % 5 == 0 { FILLED } else { MEASURED },
            })
            .collect();
        let t = Tile::brightness(key(Kind::Brightness), v).unwrap();
        let raw = t.raw_bytes();
        assert_eq!(raw.len(), HEADER_LEN + 7 * 3600);
        assert_eq!(raw[7], 1);
        assert_eq!(Tile::decode(&t.encode()).unwrap(), t);
    }

    #[test]
    fn refuses_bad_tiles() {
        assert_eq!(
            Tile::heights(key(Kind::Heights), vec![0; 10]),
            Err(TileError::SampleCount(10))
        );
        assert_eq!(
            Tile::heights(key(Kind::Brightness), vec![0; 4]),
            Err(TileError::WrongKind(key(Kind::Brightness)))
        );
        let t = Tile::heights(key(Kind::Heights), vec![0; 4]).unwrap();
        let mut raw = t.raw_bytes();
        raw[0] = b'X';
        let bytes = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert!(matches!(Tile::decode(&bytes), Err(TileError::BadMagic(_))));
        let mut raw = t.raw_bytes();
        raw[7] = 9;
        let bytes = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert_eq!(Tile::decode(&bytes), Err(TileError::BadKind(9)));
        let mut bytes = t.encode();
        bytes.push(0);
        assert!(matches!(
            Tile::decode(&bytes),
            Err(TileError::Compression(_))
        ));
    }

    #[test]
    fn albedo_steps() {
        assert_eq!(albedo_value(-0.2), 0);
        assert_eq!(albedo_value(1.5), ALBEDO_ONE);
        assert_eq!(albedo_value(0.5), 32768);
        assert_eq!(albedo(ALBEDO_ONE), 1.0);
    }
}
