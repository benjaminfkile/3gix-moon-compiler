//! The moon tiler: cuts measured heights and measured brightness into the
//! tile pyramid of [`moon_tiles`] and uploads it to a hub as a source set.
//!
//! This is the producing side of `client-compute.md` section 5 (source
//! data): section 5.3 says a source set is made by a tool in the compiler's
//! repository that reads the raw dataset from local disk, writes tiles,
//! uploads each with `PUT /source/{hash}`, then uploads the manifest of
//! section 5.1.
//!
//! - [`heights`]: the LOLA gridded elevation file and its checks.
//! - [`wac`]: the camera's map files, their labels, and their lattice.
//! - [`caps`]: the laser altimeter's polar albedo files and their labels.
//! - [`brightness`]: albedo, bands, resampling, the caps, and the fill.
//! - [`cut`]: the deterministic, resumable, streaming cutter of one kind,
//!   and the finish that writes the manifest of both.
//! - [`synth`]: a synthetic world in both raw formats, for tests and timing.
//! - [`upload`]: the uploader.

#![warn(missing_docs)]

pub mod brightness;
pub mod caps;
pub mod cut;
pub mod heights;
pub mod synth;
pub mod upload;
pub mod wac;
