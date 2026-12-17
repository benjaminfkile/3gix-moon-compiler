# 3gix-moon-compiler

A 3GIX compiler that builds the whole matter of one frame, its cells and its surface tiles, from measured heights and measured brightness, and the tool that cuts its source data into tiles. See the 3GIXHub architecture docs (`client-compute.md` section 5, source tiles and manifests) and `docs/build/gas-light/plan.md` there.

The frame is the Moon's (frame 10 of the system module's registry; the layer config names it). This repository holds the tile format, the tiler, and the module that builds the frame from the tiles. Compilers are allowed to know what things are: this one knows it cuts the Moon. Nothing it emits says so.

This repository holds no data. The tiles are cut on your machine from the public data sets below and stored on your hub; the tests write and cut a small synthetic world.

## Crates

| Crate | What it is |
|---|---|
| `crates/moon-tiles` | The tile format, shared by the tiler and the module: grid geometry, tile bytes and ids of both kinds, nearest sample, bicubic interpolation of heights, and bilinear interpolation of brightness across tile edges. Builds for `wasm32-unknown-unknown`. |
| `crates/moon-tiler` | The native command that reads the raw data, cuts it into tiles, finishes the manifest, and uploads to a hub. |
| `crates/moon-module` | The module (WebAssembly, and a native library and command): the frame's cells and surface tiles from the tiles and an interior model. |
| `tools/tiles-wasm-check` | The determinism digest of `moon-tiles` as a WebAssembly export, run under Node by `scripts/ci.sh`. |

`gx-core` and `gx-module-guest` come from GitHub, pinned by revision (`4e59fa36bb1ac15d4acdcff1b1519cc6c31e740a`, the head of the core library's `grunt` branch when this workspace was made). The zstd crates are locked exactly as the core library locks them (`zstd` 0.14.0, `zstd-safe` 8.0.0, `zstd-sys` 2.1.0+zstd.1.5.7), and `scripts/ci.sh` checks that. The toolchain is pinned in `rust-toolchain.toml` (1.99.0).

## The data

**Heights.** NASA LRO LOLA gridded elevation, the 128 samples per degree global map `LDEM_128.IMG` (PDS data set LRO-L-LOLA-4-GDR-V1.0): 23040 lines of 46080 samples, 16 bit signed little-endian integers, no header (the label is a separate file), simple cylindrical, the first line at 90 degrees north, the first sample at longitude 0 going east, the height in meters the value times 0.5 above a ball of radius 1,737,400 m, no missing value.

**Brightness.** The LROC wide angle camera's Hapke-normalised mosaic (PDS data set LRO-L-LROC-5-RDR-V1.0), files `WAC_HAPKE_{415NM,566NM,604NM,643NM,689NM}_E350{N,S}{0450,1350,2250,3150}.IMG`: forty files, five filters by eight tiles of 70 degrees of latitude (0 to 70 north or south) by 90 degrees of longitude. Each has a PDS3 label at the start (`LABEL_RECORDS` records of `RECORD_BYTES` bytes; one record of 27,360 bytes in the published files), then `LINES` lines of `LINE_SAMPLES` 32 bit little-endian floats (5321 by 6840 at 76 samples per degree), equirectangular. Values are reflectance (I/F) at incidence 60, emission 0, and phase 60 degrees; the bit patterns `FF7FFFFB` to `FF7FFFFF` are null or saturated.

**Brightness of the caps.** NASA LRO LOLA gridded albedo of the polar regions (PDS data set LRO-L-LOLA-4-GDR-V1.0, product family `LDAM`; method: Lemelin and others 2016), `LDAM_50N_1000M_FLOAT.IMG` and `LDAM_50S_1000M_FLOAT.IMG`, each with a separate label (`.LBL`) beside it: 2532 lines of 2532 32 bit little-endian floats with no header (25,644,096 bytes, checked against the label), polar stereographic on the ball of radius 1,737,400 m, 1,000 m per sample at the pole, centered on the pole, covering latitudes 50 to 90. The value is the surface's normal albedo at the laser's wavelength (1,064 nm), without unit. The label names no missing value: a value that is not finite or not above 0 is not measured.

**Coordinates.** The frame's z is the pole and its x the prime meridian; the system module sets the frame by the IAU rotation elements. All three data sets are given in the mean Earth / polar axis frame, which differs from the IAU frame by less than the data's spacing, so latitude and longitude are used as they are.

**Sources and credit.** All three data sets are public domain as works of the United States government, published through NASA's Planetary Data System.

- LOLA: Smith, D. E., et al., Lunar Orbiter Laser Altimeter gridded data records, LRO-L-LOLA-4-GDR-V1.0, NASA Planetary Data System. Credit: NASA / LRO LOLA science team (NASA Goddard Space Flight Center).
- LOLA polar albedo: Lemelin, M., et al. (2016), High-resolution mapping and analysis of the lunar polar regions with the Lunar Orbiter Laser Altimeter albedo, and Smith, D. E., et al., LRO-L-LOLA-4-GDR-V1.0, NASA Planetary Data System. Credit: NASA / LRO LOLA science team.
- LROC WAC: Sato, H., et al. (2014), Resolved Hapke parameter maps of the Moon, Journal of Geophysical Research: Planets 119, and Robinson, M. S., et al., LRO-L-LROC-5-RDR-V1.0, NASA Planetary Data System. Credit: NASA / GSFC / Arizona State University.

Keep the credit lines with anything built from the tiles.

## Tile format

The full definition is in the module docs of `moon-tiles` (`grid` and `tile`). In short:

- **Grid.** Equirectangular in latitude and longitude on the reference ball (radius 1,737,400 m), cell centered, 128 samples per degree: data row `r` (first row northernmost) is centered on latitude `90 deg - (r + 1/2) s`, data column `c` on longitude `(c + 1/2) s` east, `s = 1/128 degree`; 23040 rows by 46080 columns (`Grid::MOON`). This is the LOLA file's grid, so heights are copied, not resampled.
- **Levels.** Level 0 has the data's spacing; level `k` has `2^k` times it, each sample the mean of the 2 x 2 below in integer arithmetic (heights rounded half away from zero, brightness half up). Columns past 360 degrees wrap; rows past the south pole repeat the last row that touches the globe. Tiles are 960 x 960 samples (7.5 degrees at level 0). Levels run to 5, the first that covers the globe in at most 2 x 1 tiles:

  | Level | Spacing | Tiles (rows x cols) |
  |---|---|---|
  | 0 | 1/128 deg (237 m at the equator) | 24 x 48 |
  | 1 | 1/64 deg | 12 x 24 |
  | 2 | 1/32 deg | 6 x 12 |
  | 3 | 1/16 deg | 3 x 6 |
  | 4 | 1/8 deg | 2 x 3 |
  | 5 | 1/4 deg | 1 x 2 |

  1538 tiles of each kind, 3076 in all.
- **Two kinds in one pyramid and one manifest.** Heights: `i16`, half meters above the 1,737,400 m ball (the raw data's own step). Brightness: three `u16` per sample, the albedo of the long (600 to 700 nm), middle (500 to 600 nm), and short (400 to 500 nm) band in steps of 1/65535, stored as three planes, then a `u8` plane, the valid byte: 255 where the camera measured the sample, 128 where the value comes from the laser albedo of the polar files (scaled, see below), 0 where neither measured and the value was filled; at coarser levels the mean of the four below, rounded half up.
- **Bytes.** One zstd frame (level 9) of: `"3GMN"`, version `u16` 1, level `u8`, kind `u8` (0 heights, 1 brightness), row `u32`, col `u32`, then the samples, north row first, west column first. Everything little-endian. The tile side follows from the length.
- **Id.** `(kind << 56) | (level << 48) | (row << 24) | col`.

Angles in the API are radians. `Grid::position`, `Grid::bicubic_tiles`, and `Grid::tiles_for_region` say where a point falls and which tiles it needs; `nearest_height`, `bicubic_height`, `nearest_bright`, and `bilinear_bright` read tiles the caller supplies. Only `+`, `-`, `*`, `/`, and `floor` are used, so native code and WebAssembly agree bit for bit; `scripts/ci.sh` proves it with a digest over encoding, decoding, and interpolation of tiles of both kinds, natively and under Node.

## From the camera's maps to brightness tiles

- **Where a map sample is.** Read from each label: `MAP_RESOLUTION`, `LINE_PROJECTION_OFFSET`, `SAMPLE_PROJECTION_OFFSET`, `CENTER_LATITUDE` (must be 0), `CENTER_LONGITUDE`, by the labels' own definition (the center of the upper left pixel is line and sample (1, 1); the offsets run from it to the projection origin, positive to the right and below). In the published northern files the first line is centered half a sample north of 70 degrees and the last half a sample north of the equator. All forty files must lie on one lattice at one resolution.
- **Albedo.** A surface that a renderer lights as an even (Lambert) reflector shows the measured brightness at the maps' geometry when its albedo is the reflectance divided by the cosine of 60 degrees, so albedo = 2 times the value, clamped to 0 and 1. This is exact only at that geometry: the real surface is not an even reflector, and at other angles it is shown brighter or darker than it is.
- **Bands.** Each band takes the reflectance at its center. Long (600 to 700 nm): the mean of the 604, 643, and 689 nm maps, whose mean wavelength is 645 nm. Middle (500 to 600 nm) and short (400 to 500 nm): read at 550 and 450 nm from the straight line through the 415 and 566 nm maps (the reflectance rises steadily with wavelength, so the 415 nm map alone would be darker than the short band's mean; this is an estimate between two measured wavelengths). A map sample counts as measured only when all five maps measured it.
- **Resampling.** The 76 per degree maps go onto the 128 per degree grid bilinearly between measured samples; a grid sample with an unmeasured neighbor is marked filled.
- **The caps** (with `--caps DIR`). Where the camera did not measure and the laser did (everything beyond 70 degrees, and gaps between 50 and 70), the brightness is the laser albedo, bilinear between measured samples, times one factor per band and per pole, and the valid byte is 128. The factor makes the two sources agree where both measured: over the grid samples of that half of the globe from 60 to 70 degrees of latitude where both measured, the mean of the camera's albedo in the band divided by the mean of the laser albedo over the same samples, each sample weighted by the cosine of its latitude. **The laser measures at one wavelength (1,064 nm) and straight down, while the camera's values are for other wavelengths and another geometry, so in the caps the pattern is measured and the level and colour are fitted.** To avoid a visible step at 70 degrees, where both measured from 68 to 70 degrees the albedo goes from the camera's value to the scaled laser value, linear in latitude (valid byte 255). The six factors are printed by the cut and kept in `summary.json`.
- **Where a polar sample is.** Read from each label: `MAP_PROJECTION_TYPE` (`POLAR STEREOGRAPHIC`), `CENTER_LATITUDE` (90 or -90), `CENTER_LONGITUDE`, `MAP_SCALE` and `A_AXIS_RADIUS` (with their units, meters or kilometers), `LINE_PROJECTION_OFFSET`, `SAMPLE_PROJECTION_OFFSET`, `LINES`, `LINE_SAMPLES`. By the PDS polar stereographic definition, north: `x = 2R tan(pi/4 - lat/2) sin(lon - lon0)`, `y = -2R tan(pi/4 - lat/2) cos(lon - lon0)`; south: `x = 2R tan(pi/4 + lat/2) sin(lon - lon0)`, `y = 2R tan(pi/4 + lat/2) cos(lon - lon0)`; one-based line `LINE_PROJECTION_OFFSET - y / MAP_SCALE + 1` and sample `SAMPLE_PROJECTION_OFFSET + x / MAP_SCALE + 1`. So lines run down the image and samples to the right; in the north file longitude 0 points toward the bottom of the image and 90 east toward the right, in the south file longitude 0 toward the top and 90 east toward the right; the pole is at the image's center.
- **The fill.** Where neither source measured (and everywhere beyond the maps without `--caps`), the brightness is filled with valid byte 0: the mean of the measured samples (of either source) of the nearest measured grid row within 10 degrees of longitude (the sample's own row first, then the northern of two at the same distance), in integer arithmetic on the stored values. The fill is one function, `BrightnessSource::fill`.
- **Cost.** The brightness cut resamples every row twice (once to learn where the measured samples are and to fit the factors, keeping one bit per grid sample, about 133 MB for the full grid; once to cut) and reads the maps a few lines at a time. The polar files are held in memory (about 26 MB each).

## Commands

```sh
cargo build --release -p moon-tiler
target/release/moon-tiler heights LDEM_128.IMG out
target/release/moon-tiler brightness WAC_DIR out --caps LDAM_DIR
target/release/moon-tiler finish out
GX_HUB_URL=... GX_API_KEY=... target/release/moon-tiler upload out
```

- `heights FILE OUT` checks the file's length (2 x 23040 x 46080 bytes) and cuts the heights pyramid into `OUT/tiles/heights/{level}/{row}/{col}.3gmn`, writing `OUT/heights.entries`.
- `brightness DIR OUT [--caps CAPS]` opens the forty map files in `DIR` (and with `--caps` the two polar files and their labels in `CAPS`), checks every label and length, prints the six factors of the caps (written to `OUT/caps.factors` for the summary), and cuts the brightness pyramid into `OUT/tiles/brightness/...`, writing `OUT/brightness.entries`.
- `finish OUT` reads both entries files and writes `OUT/manifest.bin` (the source manifest, `client-compute.md` section 5.1) and `OUT/summary.json` (tiles and bytes per kind and level, the manifest hash, and `capFactors` when the brightness was cut with `--caps`), and prints the manifest hash.
- `upload OUT`: for each tile in the manifest, read it, check it against the manifest, then `HEAD /source/{hash}` and `PUT /source/{hash}` unless the hub already has it; then the manifest with `PUT /source-manifest` unless `HEAD /source-manifest/{hash}` says it is stored. The key needs the admin capability. See `.env.example`.
- `heights` and `brightness` take `--threads N` (the output does not depend on it) and `--grid ROWSxCOLSxTILE` for another grid. `synth DIR ROWS TILE RES` writes a synthetic world (`DIR/heights.img`, `ROWS x 2 ROWS`, forty map files at `RES` samples per degree in `DIR/wac`, and two small polar files in `DIR/caps`) for timing. Without `--caps` the brightness cut is the camera and the fill alone, and `caps.factors` is removed.

The cut is deterministic (the same files give the same bytes on every run, machine, and thread count) and resumable (tiles already on disk with the right hash are not rewritten). Each kind streams: one row of tiles at a time, and at most two rows of tiles per level in memory.

**Timing** (synthetic world, release build, a 10 core container): `synth /tmp/w 2880 960 9.6`, then `heights ... --grid 2880x5760x960` 0.29 s and `brightness ... --grid 2880x5760x960` 1.35 s for 26 tiles each (levels 0 to 2); measured again with the caps in place: `brightness /tmp/w/wac OUT --grid 2880x5760x960` 1.52 s, and with `--caps /tmp/w/caps` (90 x 90 polar files) 1.75 s. The test world of `tests/world.rs` (360 x 720, tiles of 120) cuts both kinds in 0.1 s. The full grid has not been cut here.

## The module

`crates/moon-module`, module ABI v2 (`client-compute.md` sections 4.1 and 10). One request in, one section out; the origin and the span are ignored.

- **The frame record.** The layer reads one input, the record of the frame it fills (`matter-format.md` section 11), and the module fills the frame that record names at the record's `root_extent`: it holds no frame id and no frame size of its own. `gx_inputs` returns an empty list. An empty record, or a number of records other than one, is a module failure with the reason.
- **Surface tiles** (`matter-format.md` section 10, `surface_tile.rs`), levels 0 to 12 (deeper keys are empty tiles). `radius_xy` and `radius_z` are both 1,737,400 m. A vertex's latitude and longitude are those of its direction (on a ball the normal is the direction); its height is the bicubic height of one pyramid level, the coarsest whose equatorial spacing is no larger than the tile's vertex spacing (level 5 for tile levels 0 to 2, level 0 from tile level 7). The border ring is computed the same way, and the parent heights are the same computation at the parent's level at the tile's even vertices, so they are bit for bit the parent tile's heights (level 0: the tile's own). Albedo: the brightness tiles of the tile's level, bilinear, per band, `round(255 a)`. Roughness 0.9 everywhere (`ROUGHNESS`, one constant for a rough powdery surface). Radiating temperature 270.4 K everywhere (`SURFACE_TEMPERATURE`, the system module's value for this body; a measured map is not used). `height_floor` -11,000 m (`H_MIN`): the data's lowest sample is -9,127.5 m, and every height the module reads is clamped to `H_MIN` to `H_MAX` (13,000 m), so the floor holds whatever the interpolation does; `tests/moon.rs` checks the fixture's lowest interpolated heights and a tile over its basin against it.
- **Cells** of depth 0 to 11, resolution 32, matter format 3, each sample averaging 4 x 4 x 4 stratified points. A point is solid when its height above the ball is at or below the bicubic height there. Occupancy is a linear ramp of the height of the sample's center below the surface, twice as wide as the sample reaches along the radial direction, clamped to 0 and 1, so its 0.5 level lies on the height surface between sample centers (`tests/moon.rs` checks the crossing along lines through cells at depths 8 and 11 within a tenth of a sample). Density is the occupancy times the mean interior density at the sample's points; temperature the density-weighted mean over the solid points; radiating temperature the profile at the sub-cube's farthest radius (270.4 K wherever a sample reaches the surface). The albedo of a sample of a cell that meets the surface is the brightness at the sample center's latitude and longitude on the cell's level; samples of interior cells, which no light reaches, take 0.15 in each band. State solid, roughness 0.9, attenuation 0. Level by depth: level 5 to depth 5, then one level finer per depth, level 0 from depth 10.
- **Max depth 11**: the first depth at which a cell's sample spacing reaches the data's spacing (237 m on the equator). With the frame's `root_extent` of 1.38992e7 m (eight times the radius) a sample is 424 m at depth 10 and 212 m at depth 11.
- **Geodesy** (`geodesy.rs`): latitude `atan2(z, sqrt(x^2 + y^2))`, longitude `atan2(y, x)`, height `r - R`, with an inverse tangent (and an inverse sine) written out from `+`, `-`, `*`, `/`, and `sqrt`.
- **Sources.** For a cell, the height and brightness tiles of its level that the bicubic stencil can read anywhere in the cell's latitude and longitude range (every longitude over a pole); for a surface tile, those of its level and its parent's over the box of its vertices and its parent heights' vertices, border included. Every tile of the pyramid exists: there is no presence map. A cell entirely more than 11 km below the ball lists none and is filled from the interior alone; a cell entirely more than 13 km above it lists none and is empty.
- **Other keys.** The registry key gets the empty registry and a frame key the empty record: the module declares no frame. Cells deeper than 11, surface tiles deeper than 12, and cells and surface tiles of other frames are empty sections and empty tiles.
- **Mass.** With the fixture tiles, the cells of depth 2 add up to 7.313e22 kg against the fixture record's 7.346e22 kg (0.45 percent low; the test requires 1 percent).

### The interior

Density (`interior.rs`): constant in five shells. Solid inner core to 240 km, 8,000 kg/m^3; fluid outer core to 330 km, 5,100 kg/m^3; partially molten layer to 480 km, 3,400 kg/m^3 (all three from Weber, R. C., et al. (2011), Seismic detection of the lunar core, Science 331, 309 to 312); crust 40 km thick at 2,550 kg/m^3 (Wieczorek, M. A., et al. (2013), The crust of the Moon as seen by GRAIL, Science 339, 671 to 675), continuing up to the surface wherever it is; mantle between, 3,380 kg/m^3. The mantle's density is not taken from a model: it is the one value that brings the shells over the ball to 7.346e22 kg, and it lies in the range of published mantle models.

Temperature: piecewise linear in depth through 270.4 K at the surface, 900 K at 100 km, 1,300 K at 500 km, 1,650 K at the top of the partially molten layer (radius 480 km), 1,700 K at the core boundary (radius 330 km), and 1,750 K at the center; 270.4 K above the ball. The values are rounded, within the ranges of published present-day profiles (Gagnepain-Beyneix, J., et al. (2006), Physics of the Earth and Planetary Interiors 159, for the mantle; Weber et al. (2011) for the partial melt and the core), which are hundreds of kelvin wide.

## Layer config

The matter depends on nothing but the key, the frame record, and the tiles, so the layer runs with `usesOrigin` false and `spanSeconds` 0. It is attached to one frame alone and exclusively. Slot 0 of `inputs` is a frames slot with the system layer's record of the same frame:

```json
{
  "module": "<sha256 of target/module/moon.wasm>",
  "sourceManifest": "<sha256 of out/manifest.bin>",
  "attachment": [10],
  "exclusive": true,
  "maxDepth": { "10": 11 },
  "spanSeconds": 0,
  "usesOrigin": false,
  "inputs": [{ "layer": "system", "frames": [10] }]
}
```

## Publishing

Cut the tiles and upload them first (`moon-tiler upload` prints the manifest hash). Then

```sh
GX_HUB_URL=... GX_API_KEY=... GX_SPACE_ID=... sh scripts/publish.sh MANIFEST_SHA256
```

builds the module, uploads it (`PUT /module`, checking the returned hash), and puts layer `moon` of the space (`PUT /space/{spaceId}/layer/moon`) with the config above. `GX_FRAME_ID` chooses the frame (default 10). The key needs the admin capability. The variables come from the environment only; `.env.example` lists them.

## The module locally

```sh
sh scripts/build-module.sh                      # target/module/moon.wasm, size and hash
cargo run --release -p moon-module -- sources KEY
cargo run --release -p moon-module -- describe KEY --fixture
cargo run --release -p moon-module -- compile KEY --tiles out/tiles --out section.bin
cargo run --release -p moon-module -- cell LAT_DEG LON_DEG HEIGHT_M DEPTH
cargo run --release -p moon-module -- bench 21 KEY... --fixture
```

`--tiles` reads the tiles the tiler wrote; `--fixture` uses the synthetic fixture world. `bench` times what `gx_compile` does (decode the tiles, compile, encode, validate) and prints the median, minimum, and maximum. Every command uses the fixture's frame record (frame 10, `root_extent` 1.38992e7 m, mass 7.346e22 kg).

**Timing** (release build, fixture tiles, the 10 core aarch64 build container, `target/release/moon-module bench 21 KEY... --fixture`): surface tiles `s-10-0-0-0-0` 8.05 ms median, `s-10-4-1-0-0` 8.06 ms, `s-10-2-5-10-4` 7.93 ms, `s-10-0-8-128-128` 15.69 ms, `s-10-0-12-2048-2048` 14.39 ms; all under the 50 ms median of `rendering.md` 5.2. Most of it is decoding the 960 x 960 tiles (4 tiles for the coarse keys, 8 where the tile and its parent read level 0 tiles of both kinds). The fixture's tiles compress better than the measured data, so with real tiles the decoding takes somewhat longer; not measured here, as no cut of the real data was at hand. Cells: `10-11-1281-1029-1019` 6.69 ms, `10-8-159-128-128` 30.41 ms.

## Conformance

`conformance/module/` holds thirteen vectors (`NAME.request.bin`, `NAME.frames.bin`, `NAME.input-list.bin`, `NAME.tiles.bin`, `NAME.inputs.bin`, `NAME.sha256`) and `index.json` saying what each covers: the registry, cells at depths 0, 3, 6 (interior), 8, 9 (the pole), 10 (a tile edge), and 11 (the peak), an empty cell above the surface, surface tiles at levels 0, 1 (the pole), and 8, and a cell of another frame. The tiles are fixture tiles (`crates/moon-module/src/fixture.rs`): real ids of the pyramid filled from made-up functions, a flat plain with a basin, a peak, and a ramp across longitude 0, so the vectors take 1.2 MB in all. `tests/conformance.rs` regenerates them and requires every file to match; `scripts/ci.sh` runs them through the built module with the core determinism harness, natively and under Node. After an intended change, run `cargo run --release -p moon-module -- conformance conformance/module` and review the diff; a changed hash is a new module hash, so the layer must be published again.

## Checks

`sh scripts/ci.sh`: format, clippy, the zstd pin, the WebAssembly builds, the module build, the digest under Node, the module determinism harness, the tests, and no em or en dashes. It prints `ci ok`.

`crates/moon-tiler/tests/world.rs` writes a synthetic world in all three raw formats (with null and saturated samples, blocks no map measured, and a block of each polar file not measured), cuts it with and without the polar files, and checks every sample of every tile of both kinds against an independent computation from the definitions (resampling, albedo, bands, the polar projection, the factors, the blend, the valid byte, the fill by searching rows outward, the mean of four), the factors in the summary, the manifest, the same bytes on 1 and 3 threads, resuming, and the checks on the raw files. `tests/upload.rs` uploads to a stand-in hub.
