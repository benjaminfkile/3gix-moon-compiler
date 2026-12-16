//! `moon-tiler`: cuts measured heights and brightness into the moon tile
//! pyramid and uploads it to a hub (`client-compute.md` section 5.3).
//!
//! ```text
//! moon-tiler heights <LDEM file> <out dir> [--grid ROWSxCOLSxTILE] [--threads N]
//! moon-tiler brightness <map dir> <out dir> [--caps DIR] [--grid ROWSxCOLSxTILE] [--threads N]
//! moon-tiler finish <out dir>
//! moon-tiler upload <out dir>
//! moon-tiler synth <dir> <rows> <tile> <map samples per degree>
//! ```
//!
//! `heights` cuts the heights pyramid and writes `heights.entries`;
//! `brightness` cuts the brightness pyramid from the forty map files in the
//! directory (and, with `--caps`, the two polar albedo files and their
//! labels in that directory) and writes `brightness.entries`, printing the
//! six factors of the caps and keeping them for the summary; `finish` writes the manifest
//! of both and the summary. The grid is [`moon_tiles::Grid::MOON`] unless
//! `--grid` names another. `upload` reads `GX_HUB_URL` and `GX_API_KEY`
//! from the environment. `synth` writes a synthetic world into a directory:
//! `heights.img` of `rows` by `2 rows` samples and the map files in `wac/`,
//! for timing a cut with `--grid ROWSx(2 ROWS)xTILE`.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use gx_core::sha256::to_hex;
use moon_tiler::brightness::{write_factors, BrightnessSource};
use moon_tiler::cut::{cut, finish, CutOptions, CutReport};
use moon_tiler::heights::HeightsFile;
use moon_tiler::synth;
use moon_tiler::upload::{upload, Hub};
use moon_tiles::Grid;

const USAGE: &str = "usage:
  moon-tiler heights <LDEM file> <out dir> [--grid ROWSxCOLSxTILE] [--threads N]
  moon-tiler brightness <map dir> <out dir> [--caps DIR] [--grid ROWSxCOLSxTILE] [--threads N]
  moon-tiler finish <out dir>
  moon-tiler upload <out dir>
  moon-tiler synth <dir> <rows> <tile> <map samples per degree>";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("moon-tiler: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[String]) -> Result<(), String> {
    match args.first().map(String::as_str) {
        Some(kind @ ("heights" | "brightness")) => run_cut(kind, &args[1..]),
        Some("finish") => {
            let [out] = &args[1..] else {
                return Err(USAGE.into());
            };
            let f = finish(&PathBuf::from(out)).map_err(|e| e.to_string())?;
            for l in &f.levels {
                println!(
                    "finish: {} level {}: {} tiles, {} bytes",
                    l.kind.name(),
                    l.level,
                    l.tiles,
                    l.bytes
                );
            }
            println!(
                "finish: {} tiles ({} distinct), {} bytes, manifest {} bytes",
                f.tiles, f.distinct, f.bytes, f.manifest_bytes
            );
            println!("manifest {}", to_hex(&f.manifest_hash));
            Ok(())
        }
        Some("upload") => {
            let [dir] = &args[1..] else {
                return Err(USAGE.into());
            };
            let hub = Hub::from_env().map_err(|e| e.to_string())?;
            let r = upload(&PathBuf::from(dir), hub, true).map_err(|e| e.to_string())?;
            println!(
                "upload: {} tiles, {} sent, {} skipped, {} bytes sent",
                r.tiles, r.sent, r.skipped, r.bytes_sent
            );
            println!("manifest {}", to_hex(&r.manifest_hash));
            Ok(())
        }
        Some("synth") => {
            let [dir, rows, tile, res] = &args[1..] else {
                return Err(USAGE.into());
            };
            let rows: u32 = rows.parse().map_err(|_| format!("rows: {rows}"))?;
            let tile: u32 = tile.parse().map_err(|_| format!("tile: {tile}"))?;
            let res: f64 = res.parse().map_err(|_| format!("resolution: {res}"))?;
            let grid = Grid::new(rows, 2 * rows, tile).ok_or("not a pyramid grid")?;
            let dir = PathBuf::from(dir);
            std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
            synth::write_heights(&dir.join("heights.img"), grid).map_err(|e| e.to_string())?;
            synth::write_wac(&dir.join("wac"), synth::WacShape { res })
                .map_err(|e| e.to_string())?;
            synth::write_caps(&dir.join("caps"), synth::CapShape::TEST)
                .map_err(|e| e.to_string())?;
            println!(
                "synth: {rows} x {} heights, the maps, and the polar files written",
                2 * rows
            );
            Ok(())
        }
        _ => Err(USAGE.into()),
    }
}

fn run_cut(kind: &str, args: &[String]) -> Result<(), String> {
    let mut positional = Vec::new();
    let mut grid = Grid::MOON;
    let mut caps: Option<PathBuf> = None;
    let mut opts = CutOptions {
        progress: true,
        ..CutOptions::default()
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--grid" => {
                let v = it.next().ok_or(USAGE)?;
                let parts: Vec<u32> = v
                    .split('x')
                    .map(|s| s.parse::<u32>().map_err(|_| format!("--grid: {v}")))
                    .collect::<Result<_, _>>()?;
                let [r, c, t] = parts[..] else {
                    return Err(format!("--grid: {v} is not ROWSxCOLSxTILE"));
                };
                grid = Grid::new(r, c, t).ok_or_else(|| format!("--grid: {v} is not a grid"))?;
            }
            "--caps" if kind == "brightness" => {
                caps = Some(PathBuf::from(it.next().ok_or(USAGE)?));
            }
            "--threads" => {
                let v = it.next().ok_or(USAGE)?;
                opts.threads = v.parse().map_err(|_| format!("--threads: {v}"))?;
            }
            _ => positional.push(a),
        }
    }
    let [src, out] = positional[..] else {
        return Err(USAGE.into());
    };
    let (src, out) = (PathBuf::from(src), PathBuf::from(out));
    let start = Instant::now();
    let r: CutReport = if kind == "heights" {
        let mut f = HeightsFile::open(&src, grid).map_err(|e| e.to_string())?;
        cut(&mut f, grid, &out, opts)
    } else {
        let mut s = BrightnessSource::open_with_caps(&src, caps.as_deref(), grid)
            .map_err(|e| e.to_string())?;
        if let Some(f) = s.factors() {
            for (pole, f) in ["north", "south"].iter().zip(&f) {
                println!(
                    "brightness: {pole} cap factors: long {:?}, middle {:?}, short {:?}",
                    f[0], f[1], f[2]
                );
            }
        }
        write_factors(&out, s.factors().as_ref()).map_err(|e| e.to_string())?;
        cut(&mut s, grid, &out, opts)
    }
    .map_err(|e| e.to_string())?;
    let bytes: u64 = r.entries.iter().map(|e| e.length).sum();
    println!(
        "{kind}: {} tiles ({} written, {} already present), {bytes} bytes, {:.2} s",
        r.entries.len(),
        r.written,
        r.skipped,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
