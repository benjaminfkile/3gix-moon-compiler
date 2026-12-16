//! The moon tile format, shared by the tiler and the module that will read
//! it.
//!
//! A source set in the sense of `client-compute.md` section 5 (source data):
//! measured heights and measured brightness of one frame's surface, on one
//! equirectangular grid, cut into one pyramid of square tiles of two kinds,
//! each stored by the hub as opaque bytes under its SHA-256 and listed in
//! one source manifest (section 5.1) under an integer id. The ids and the
//! bytes are private to this crate and the module that reads them (section
//! 5.1); the hub and the worker never look inside.
//!
//! - [`grid`]: the geometry of the pyramid. Levels, tile counts, the sample
//!   lattice, how a coarser level is built from the one below, and where a
//!   latitude and longitude falls on a level.
//! - [`tile`]: one tile's bytes (`3GMN`, version 1), its kind, and its id.
//! - [`interp`]: nearest sample, bicubic interpolation of heights, and
//!   bilinear interpolation of brightness over a level, across tile edges,
//!   from tiles the caller supplies.
//! - [`check`]: a fixed digest over encoding, decoding, and interpolation,
//!   used to prove that native code and WebAssembly agree byte for byte.
//!
//! Every function here is deterministic (`space-model.md` section 1 rule 7).
//! Encoding is integer work plus zstd at a fixed level with the same zstd pin
//! as the core library. Interpolation uses only `+`, `-`, `*`, `/`, and
//! `floor`, which are exact or correctly rounded in IEEE 754 on every target,
//! with no fused multiply add, so it gives the same bits natively and in
//! WebAssembly. All angles are radians, heights meters, and albedo a
//! fraction from 0 to 1.

#![warn(missing_docs)]

pub mod check;
pub mod grid;
pub mod interp;
pub mod tile;

pub use grid::{Grid, Position};
pub use interp::{bicubic_height, bilinear_bright, nearest_bright, nearest_height, TileSource};
pub use tile::{Bright, Kind, Tile, TileError, TileKey};
