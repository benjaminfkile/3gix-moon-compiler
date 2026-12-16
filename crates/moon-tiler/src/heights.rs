//! The measured heights: NASA LRO LOLA gridded elevation, `LDEM_128.IMG`.
//!
//! The file has no header (its label is a separate file): 23040 lines of
//! 46080 samples, 16 bit signed little-endian integers, simple cylindrical,
//! the first line at 90 degrees north, the first sample at longitude 0
//! going east, cell centered, 128 samples per degree. The height in meters
//! is the value times 0.5 above the ball of radius [`REFERENCE_RADIUS`];
//! there is no missing value. That is exactly the grid of
//! [`moon_tiles::Grid::MOON`] and the stored heights of
//! [`moon_tiles::tile`], so the values are copied, not resampled. The file's
//! length is checked against the grid before anything is read.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use moon_tiles::Grid;

use crate::cut::{RowSource, SourceError};

/// The radius of the reference ball the heights are given against, meters.
pub const REFERENCE_RADIUS: f64 = 1_737_400.0;

/// An open heights file.
pub struct HeightsFile {
    path: PathBuf,
    file: File,
    grid: Grid,
}

impl HeightsFile {
    /// Opens `path` and checks that it holds exactly `grid`'s samples.
    pub fn open(path: &Path, grid: Grid) -> Result<HeightsFile, SourceError> {
        let err = |e: std::io::Error| SourceError(format!("{}: {e}", path.display()));
        let file = File::open(path).map_err(err)?;
        let len = file.metadata().map_err(err)?.len();
        let want = 2 * u64::from(grid.rows()) * u64::from(grid.cols());
        if len != want {
            return Err(SourceError(format!(
                "{}: {len} bytes, expected {want} ({} lines of {} 16 bit samples)",
                path.display(),
                grid.rows(),
                grid.cols()
            )));
        }
        Ok(HeightsFile {
            path: path.to_path_buf(),
            file,
            grid,
        })
    }
}

impl RowSource<i16> for HeightsFile {
    fn read_rows(&mut self, start: u32, count: u32) -> Result<Vec<i16>, SourceError> {
        let err = |e: std::io::Error| SourceError(format!("{}: {e}", self.path.display()));
        let cols = u64::from(self.grid.cols());
        self.file
            .seek(SeekFrom::Start(2 * u64::from(start) * cols))
            .map_err(err)?;
        let mut bytes = vec![0u8; 2 * count as usize * cols as usize];
        self.file.read_exact(&mut bytes).map_err(err)?;
        Ok(bytes
            .as_chunks::<2>()
            .0
            .iter()
            .map(|&b| i16::from_le_bytes(b))
            .collect())
    }
}
