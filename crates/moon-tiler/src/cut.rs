//! Cutting rows of samples into every tile of every level of one kind, and
//! finishing the source set.
//!
//! The source set of `client-compute.md` section 5.3: tiles in the format
//! of [`moon_tiles::tile`]. [`cut`] writes one kind's tiles and its entries
//! file (`heights.entries` or `brightness.entries`); [`finish`] reads the
//! entries of both kinds and writes the manifest of section 5.1
//! (`manifest.bin`, the core library's encoder) and `summary.json` (with
//! the factors of the caps when the brightness cut left them in
//! [`crate::brightness::FACTORS_FILE`]).
//!
//! # Streaming
//!
//! The rows are read one band of a tile's height at a time, north to south.
//! Each band becomes one row of level 0 tiles, which are written at once.
//! Every two rows of level `k` tiles (or the last one alone) become one row
//! of level `k + 1` tiles by the rule in `moon_tiles::grid`, and are then
//! dropped. At most two full-width rows of tiles per level are held at a
//! time.
//!
//! # Determinism and resuming
//!
//! Every tile is a pure function of the rows, and the entries, the manifest,
//! and the summary are pure functions of the tiles (and the factors), so every run on every
//! machine writes the same bytes. Threads only compress tiles of one row
//! side by side; the results are gathered in column order. A tile whose file
//! already exists with the SHA-256 of the bytes it should have is not written
//! again. Every file is written to a temporary name first and renamed into
//! place, so an interrupted write never leaves a partial file under a tile's
//! name.

use std::fmt;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use crate::brightness::{read_factors, Factors};
use gx_core::manifest::{self, Entry, Manifest};
use gx_core::sha256::{sha256, to_hex, DIGEST_LEN};
use moon_tiles::grid::{mean4_i16, mean4_u16, mean4_u8};
use moon_tiles::{Bright, Grid, Kind, Tile, TileKey};

/// The manifest file in the output directory.
pub const MANIFEST_FILE: &str = "manifest.bin";
/// The summary file in the output directory.
pub const SUMMARY_FILE: &str = "summary.json";
/// The directory of tiles in the output directory.
pub const TILES_DIR: &str = "tiles";

/// The path of a tile's file under the output directory `out`:
/// `tiles/{kind}/{level}/{row}/{col}.3gmn`.
pub fn tile_path(out: &Path, key: TileKey) -> PathBuf {
    out.join(TILES_DIR)
        .join(key.kind.name())
        .join(key.level.to_string())
        .join(key.row.to_string())
        .join(format!("{}.3gmn", key.col))
}

/// The entries file of one kind under `out`: `{kind}.entries`.
pub fn entries_path(out: &Path, kind: Kind) -> PathBuf {
    out.join(format!("{}.entries", kind.name()))
}

/// Why reading the raw data failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceError(pub String);

impl fmt::Display for SourceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for SourceError {}

/// Why a cut or a finish failed.
#[derive(Debug)]
pub enum CutError {
    /// The raw data could not be read.
    Source(SourceError),
    /// A file could not be read or written.
    Io(PathBuf, io::Error),
    /// An entries file is malformed or missing.
    Entries(String),
}

impl fmt::Display for CutError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CutError::Source(e) => write!(f, "{e}"),
            CutError::Io(p, e) => write!(f, "{}: {e}", p.display()),
            CutError::Entries(e) => write!(f, "entries: {e}"),
        }
    }
}

impl std::error::Error for CutError {}

impl From<SourceError> for CutError {
    fn from(e: SourceError) -> Self {
        CutError::Source(e)
    }
}

/// A stored sample of one kind of tile.
pub trait Sample: Copy + Send + Sync {
    /// The kind of tile it makes.
    const KIND: Kind;
    /// The coarser sample over four (`moon_tiles::grid`, values).
    fn mean4(a: Self, b: Self, c: Self, d: Self) -> Self;
    /// A tile of these samples.
    fn tile(key: TileKey, samples: Vec<Self>) -> Tile;
}

impl Sample for i16 {
    const KIND: Kind = Kind::Heights;
    fn mean4(a: i16, b: i16, c: i16, d: i16) -> i16 {
        mean4_i16(a, b, c, d)
    }
    fn tile(key: TileKey, samples: Vec<i16>) -> Tile {
        Tile::heights(key, samples).expect("a full tile with a valid key")
    }
}

impl Sample for Bright {
    const KIND: Kind = Kind::Brightness;
    fn mean4(a: Bright, b: Bright, c: Bright, d: Bright) -> Bright {
        let band = [0, 1, 2].map(|k| mean4_u16(a.band[k], b.band[k], c.band[k], d.band[k]));
        Bright {
            band,
            measured: mean4_u8(a.measured, b.measured, c.measured, d.measured),
        }
    }
    fn tile(key: TileKey, samples: Vec<Bright>) -> Tile {
        Tile::brightness(key, samples).expect("a full tile with a valid key")
    }
}

/// Rows of data samples, north row first.
pub trait RowSource<T> {
    /// Data rows `start..start + count`, each of the grid's columns, row
    /// major.
    fn read_rows(&mut self, start: u32, count: u32) -> Result<Vec<T>, SourceError>;
}

/// How to cut.
#[derive(Copy, Clone, Debug)]
pub struct CutOptions {
    /// Threads that compress tiles. The output does not depend on it.
    pub threads: usize,
    /// Print a line per finished level 0 row of tiles.
    pub progress: bool,
}

impl Default for CutOptions {
    fn default() -> Self {
        CutOptions {
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
            progress: false,
        }
    }
}

/// What a cut of one kind produced.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CutReport {
    /// The entries of every tile written, ascending by id.
    pub entries: Vec<Entry>,
    /// Tiles written by this run.
    pub written: u64,
    /// Tiles already present with the right hash.
    pub skipped: u64,
}

/// One full-width row of tiles of one level.
struct Band<T> {
    level: u8,
    index: u32,
    width: usize,
    samples: Vec<T>,
}

impl<T> Band<T> {
    fn row(&self, i: u32) -> &[T] {
        let a = i as usize * self.width;
        &self.samples[a..a + self.width]
    }
}

struct Cutter<'a, T> {
    grid: Grid,
    out: &'a Path,
    opts: CutOptions,
    pending: Vec<Vec<Band<T>>>,
    entries: Vec<Entry>,
    written: u64,
    skipped: u64,
}

/// Cuts every tile of every level of `grid` of the kind of `T` from
/// `source` into `out`, then writes the kind's entries file (module
/// documentation).
pub fn cut<T: Sample>(
    source: &mut dyn RowSource<T>,
    grid: Grid,
    out: &Path,
    opts: CutOptions,
) -> Result<CutReport, CutError> {
    fs::create_dir_all(out).map_err(|e| CutError::Io(out.to_path_buf(), e))?;
    let mut c = Cutter {
        grid,
        out,
        opts,
        pending: grid.levels().map(|_| Vec::new()).collect(),
        entries: Vec::new(),
        written: 0,
        skipped: 0,
    };
    let n = grid.tile_size();
    let width = grid.lattice_cols(0) as usize;
    let cols = grid.cols() as usize;
    for b in 0..grid.tile_rows(0) {
        let start = b * n;
        let count = n.min(grid.rows() - start);
        let data = source.read_rows(start, count)?;
        if data.len() != count as usize * cols {
            return Err(CutError::Source(SourceError(format!(
                "rows {start} to {}: {} samples, expected {}",
                start + count,
                data.len(),
                count as usize * cols
            ))));
        }
        let mut samples = Vec::with_capacity(n as usize * width);
        for i in 0..n {
            let r = (grid.data_row(start + i) - start) as usize;
            let row = &data[r * cols..(r + 1) * cols];
            for c in 0..width as u32 {
                samples.push(row[grid.data_col(c) as usize]);
            }
        }
        c.push(Band {
            level: 0,
            index: b,
            width,
            samples,
        })?;
        if opts.progress {
            println!(
                "{}: level 0 row {} of {}, {} tiles so far",
                T::KIND.name(),
                b + 1,
                grid.tile_rows(0),
                c.entries.len()
            );
        }
    }
    let mut entries = c.entries;
    entries.sort_by_key(|e| e.id);
    write_atomic(
        &entries_path(out, T::KIND),
        entries_text(&entries).as_bytes(),
    )?;
    Ok(CutReport {
        entries,
        written: c.written,
        skipped: c.skipped,
    })
}

impl<T: Sample> Cutter<'_, T> {
    /// Writes a band's tiles and feeds it to the next level.
    fn push(&mut self, band: Band<T>) -> Result<(), CutError> {
        self.emit(&band)?;
        let k = band.level;
        if k == self.grid.top_level() {
            return Ok(());
        }
        let last = band.index + 1 == self.grid.tile_rows(k);
        let slot = &mut self.pending[k as usize];
        slot.push(band);
        if slot.len() == 2 || last {
            let finer = std::mem::take(slot);
            let parent = self.coarsen(k + 1, &finer);
            self.push(parent)?;
        }
        Ok(())
    }

    /// Band `finer[0].index / 2` of `level` from one or two bands of
    /// `level - 1` (`moon_tiles::grid`, values).
    fn coarsen(&self, level: u8, finer: &[Band<T>]) -> Band<T> {
        let g = self.grid;
        let n = g.tile_size();
        let index = finer[0].index / 2;
        let width = g.lattice_cols(level) as usize;
        let cols: Vec<[usize; 2]> = (0..width as u32)
            .map(|c| {
                [
                    g.finer_col(level, c, 0) as usize,
                    g.finer_col(level, c, 1) as usize,
                ]
            })
            .collect();
        let mut samples = Vec::with_capacity(n as usize * width);
        for i in 0..n {
            let r = index * n + i;
            let [a, b] = [0, 1].map(|ii| {
                let src = g.finer_row(level, r, ii);
                let band = finer
                    .iter()
                    .find(|f| f.index == src / n)
                    .expect("a coarse row reads only the two bands below it");
                band.row(src % n)
            });
            for &[c0, c1] in &cols {
                samples.push(T::mean4(a[c0], a[c1], b[c0], b[c1]));
            }
        }
        Band {
            level,
            index,
            width,
            samples,
        }
    }

    /// Encodes, hashes, and writes every tile of a band, threads side by
    /// side, and records the entries in column order.
    fn emit(&mut self, band: &Band<T>) -> Result<(), CutError> {
        let tile_cols = self.grid.tile_cols(band.level);
        let threads = self.opts.threads.clamp(1, tile_cols as usize);
        let per = (tile_cols as usize).div_ceil(threads);
        let out = self.out;
        let n = self.grid.tile_size();
        let results: Vec<Result<(Entry, bool), CutError>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..threads)
                .map(|t| {
                    s.spawn(move || {
                        let lo = (t * per) as u32;
                        let hi = (((t + 1) * per) as u32).min(tile_cols);
                        (lo..hi)
                            .map(|col| write_tile(out, band, n, col))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().expect("a tile thread does not panic"))
                .collect()
        });
        for r in results {
            let (entry, wrote) = r?;
            if wrote {
                self.written += 1;
            } else {
                self.skipped += 1;
            }
            self.entries.push(entry);
        }
        Ok(())
    }
}

/// Builds, encodes, and writes tile column `col` of a band. Returns its
/// entry and whether the file was written (`false` when it already held
/// these bytes).
fn write_tile<T: Sample>(
    out: &Path,
    band: &Band<T>,
    n: u32,
    col: u32,
) -> Result<(Entry, bool), CutError> {
    let key = TileKey {
        kind: T::KIND,
        level: band.level,
        row: band.index,
        col,
    };
    let x0 = (col * n) as usize;
    let mut samples = Vec::with_capacity((n * n) as usize);
    for i in 0..n {
        samples.extend_from_slice(&band.row(i)[x0..x0 + n as usize]);
    }
    let bytes = T::tile(key, samples).encode();
    let hash = sha256(&bytes);
    let entry = Entry {
        id: key.id(),
        sha256: hash,
        length: bytes.len() as u64,
    };
    let path = tile_path(out, key);
    if let Ok(existing) = fs::read(&path) {
        if sha256(&existing) == hash {
            return Ok((entry, false));
        }
    }
    write_atomic(&path, &bytes)?;
    Ok((entry, true))
}

/// The text of an entries file: one line per tile, ascending by id, of the
/// id in hexadecimal, the SHA-256 in hexadecimal, and the length.
pub fn entries_text(entries: &[Entry]) -> String {
    entries
        .iter()
        .map(|e| format!("{:016x} {} {}\n", e.id, to_hex(&e.sha256), e.length))
        .collect()
}

/// Reads an entries file written by [`cut`].
pub fn read_entries(path: &Path) -> Result<Vec<Entry>, CutError> {
    let text = fs::read_to_string(path).map_err(|e| CutError::Io(path.to_path_buf(), e))?;
    let bad = |line: &str| CutError::Entries(format!("{}: bad line {line:?}", path.display()));
    let mut out = Vec::new();
    for line in text.lines() {
        let mut parts = line.split(' ');
        let (Some(id), Some(hash), Some(len), None) =
            (parts.next(), parts.next(), parts.next(), parts.next())
        else {
            return Err(bad(line));
        };
        let id = u64::from_str_radix(id, 16).map_err(|_| bad(line))?;
        let length = len.parse::<u64>().map_err(|_| bad(line))?;
        if hash.len() != 2 * DIGEST_LEN {
            return Err(bad(line));
        }
        let mut sha = [0u8; DIGEST_LEN];
        for (i, b) in sha.iter_mut().enumerate() {
            *b = u8::from_str_radix(&hash[2 * i..2 * i + 2], 16).map_err(|_| bad(line))?;
        }
        out.push(Entry {
            id,
            sha256: sha,
            length,
        });
    }
    Ok(out)
}

/// Per kind and level counts of a finished source set.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LevelSummary {
    /// The kind.
    pub kind: Kind,
    /// The level.
    pub level: u8,
    /// Tiles.
    pub tiles: u64,
    /// Bytes of all tiles.
    pub bytes: u64,
}

/// What [`finish`] wrote.
#[derive(Clone, Debug, PartialEq)]
pub struct FinishReport {
    /// Per kind and level counts, heights first, finest first.
    pub levels: Vec<LevelSummary>,
    /// Tiles in the manifest.
    pub tiles: u64,
    /// Distinct tile hashes: the most files an upload sends.
    pub distinct: u64,
    /// Bytes of all tiles.
    pub bytes: u64,
    /// Bytes of the manifest.
    pub manifest_bytes: u64,
    /// SHA-256 of the manifest.
    pub manifest_hash: [u8; DIGEST_LEN],
    /// The factors of the caps when the brightness was cut with polar
    /// files ([`crate::brightness::FACTORS_FILE`]).
    pub cap_factors: Option<Factors>,
}

impl FinishReport {
    /// The contents of `summary.json`, in a fixed order with a fixed layout.
    pub fn summary_json(&self) -> String {
        let mut s = String::from("{\n  \"levels\": [\n");
        for (i, l) in self.levels.iter().enumerate() {
            s.push_str(&format!(
                "    {{ \"kind\": \"{}\", \"level\": {}, \"tiles\": {}, \"bytes\": {} }}{}\n",
                l.kind.name(),
                l.level,
                l.tiles,
                l.bytes,
                if i + 1 < self.levels.len() { "," } else { "" }
            ));
        }
        s.push_str("  ],\n");
        s.push_str(&format!("  \"tiles\": {},\n", self.tiles));
        s.push_str(&format!("  \"distinctTiles\": {},\n", self.distinct));
        s.push_str(&format!("  \"tileBytes\": {},\n", self.bytes));
        s.push_str(&format!("  \"manifestBytes\": {},\n", self.manifest_bytes));
        if let Some(f) = &self.cap_factors {
            let band = |f: &[f64; 3]| format!("[{:?}, {:?}, {:?}]", f[0], f[1], f[2]);
            s.push_str(&format!(
                "  \"capFactors\": {{ \"bands\": [\"long\", \"middle\", \"short\"], \
                 \"north\": {}, \"south\": {} }},\n",
                band(&f[0]),
                band(&f[1])
            ));
        }
        s.push_str(&format!(
            "  \"manifestHash\": \"{}\"\n}}\n",
            to_hex(&self.manifest_hash)
        ));
        s
    }
}

/// Reads the entries of both kinds in `out` and writes `manifest.bin` and
/// `summary.json`. Both kinds must have been cut.
pub fn finish(out: &Path) -> Result<FinishReport, CutError> {
    let mut entries = Vec::new();
    for kind in [Kind::Heights, Kind::Brightness] {
        let path = entries_path(out, kind);
        if !path.exists() {
            return Err(CutError::Entries(format!(
                "{} is missing: cut the {} first",
                path.display(),
                kind.name()
            )));
        }
        entries.extend(read_entries(&path)?);
    }
    entries.sort_by_key(|e| e.id);
    let mut levels: Vec<LevelSummary> = Vec::new();
    for e in &entries {
        let key = TileKey::from_id(e.id)
            .ok_or_else(|| CutError::Entries(format!("id {:#x} is not a tile id", e.id)))?;
        match levels.last_mut() {
            Some(l) if l.kind == key.kind && l.level == key.level => {
                l.tiles += 1;
                l.bytes += e.length;
            }
            _ => levels.push(LevelSummary {
                kind: key.kind,
                level: key.level,
                tiles: 1,
                bytes: e.length,
            }),
        }
    }
    let mut hashes: Vec<[u8; DIGEST_LEN]> = entries.iter().map(|e| e.sha256).collect();
    hashes.sort_unstable();
    hashes.dedup();
    let tiles = entries.len() as u64;
    let bytes = entries.iter().map(|e| e.length).sum();
    let m =
        Manifest::new(entries).map_err(|e| CutError::Entries(format!("not a manifest: {e:?}")))?;
    let mbytes = manifest::encode(&m);
    write_atomic(&out.join(MANIFEST_FILE), &mbytes)?;
    let report = FinishReport {
        levels,
        tiles,
        distinct: hashes.len() as u64,
        bytes,
        manifest_bytes: mbytes.len() as u64,
        manifest_hash: manifest::manifest_hash(&mbytes),
        cap_factors: read_factors(out).map_err(|e| CutError::Entries(e.0))?,
    };
    write_atomic(&out.join(SUMMARY_FILE), report.summary_json().as_bytes())?;
    Ok(report)
}

/// Writes `bytes` to `path` through a temporary file in the same directory.
pub(crate) fn write_atomic(path: &Path, bytes: &[u8]) -> Result<(), CutError> {
    let io = |e| CutError::Io(path.to_path_buf(), e);
    if let Some(dir) = path.parent() {
        fs::create_dir_all(dir).map_err(io)?;
    }
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    fs::write(&tmp, bytes).map_err(io)?;
    fs::rename(&tmp, path).map_err(io)
}
