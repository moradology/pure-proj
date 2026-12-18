# pure-proj

**Degrees. `(x, y)`. Always.** Geographic coordinates are `(lon, lat)` in degrees, and every API takes `x` first. There are no radians and no axis-order surprises.

A pure-Rust coordinate reference system (CRS) and map-projection engine. It ships 4,000+ built-in EPSG codes, parses WKT and PROJJSON, runs closed-form projections and WGS84 geodesics, and evaluates RPC00B and GCP sensor models. It does not need `libproj`, `proj.db`, a C toolchain, or network access.

## Example

From the repository root, run `cargo run --example quickstart`. The [`examples/quickstart.rs`](https://github.com/moradology/pure-proj/blob/main/examples/quickstart.rs) example converts a point from WGS84 to UTM and back, then computes the geodesic distance from San Francisco to New York.

The example below also covers batch transforms, bounding boxes, and raster reprojection.

```rust
use pure_proj::geodesic;
use pure_proj::{Affine2D, CrsModel, Transformer, Warp};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // a) Point transform and its inverse. Degrees in, metres out; (x, y) = (lon, lat).
    let to_utm = Transformer::from_epsg(4326, 32610)?;
    let (x, y) = to_utm.point(-122.4194, 37.7749)?;
    let (lon, lat) = to_utm.inverse().point(x, y)?;
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    // b) Parse any CRS string, then transform a batch and a bounding box.
    let merc: CrsModel = "urn:ogc:def:crs:EPSG::3857".parse()?;
    let wgs84 = CrsModel::WGS84;
    let to_merc = wgs84.transformer_to(&merc);
    let mut pts = [[-122.4194, 37.7749], [-74.0060, 40.7128]];
    let ok = to_merc.points(&mut pts); // failed points become NaN
    assert_eq!(ok, 2);
    let bbox = to_merc.bounds([-123.0, 37.0, -122.0, 38.0])?;
    println!("{bbox:?}");

    // c) Scanline raster reprojection: output pixel centres -> source pixel coordinates.
    let utm = CrsModel::from_epsg(32610)?;
    let src_affine = Affine2D::from_gdal([500_000.0, 30.0, 0.0, 4_200_000.0, 0.0, -30.0]);
    let dst_affine = Affine2D::from_gdal([-13_630_000.0, 30.0, 0.0, 4_550_000.0, 0.0, -30.0]);
    let warp = Warp::new(&utm, &src_affine, &CrsModel::WEB_MERCATOR, &dst_affine)
        .ok_or("source affine is not invertible")?;
    let (mut cols, mut rows) = ([0.0; 256], [0.0; 256]);
    let valid = warp.row(0, &mut cols, &mut rows); // NaN where a pixel fails
    println!("{valid} valid pixels in row 0");

    // d) Geodesic distance on WGS84 (Karney).
    let m = geodesic::distance_m(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", m / 1000.0);
    Ok(())
}
```

Extracted from [cogzilla](https://github.com/moradology/cogzilla).

- `#![forbid(unsafe_code)]`
- Builds for `wasm32-unknown-unknown`
- MSRV 1.88
- Dependencies: `thiserror` plus the companion crates [`pure-proj-core`](https://github.com/moradology/pure-proj/tree/main/core) and [`pure-proj-sensor`](https://github.com/moradology/pure-proj/tree/main/sensor). `serde_json` and `geo-types` are optional.

A `CrsModel` is a `Projection` plus a `DatumBridge` to WGS84. The bridge is either none, a Helmert shift, or a shift grid with an explicit `GridFallback`. You transform through a `Transformer`. Its `point` and `bounds` methods return a typed `TransformError` on failure, and its bulk `points` method writes NaN for points that fail. Resolution and parsing errors are `CrsError`.

`CrsModel::epsg()` returns the canonical code for the resolved model. For example, EPSG:4979 resolves to the horizontal WGS84 model with canonical code 4326. Use `CrsModel::from_user_str_with_authority` or `CrsModel::from_wkt_with_authority` to retain the input code alongside the model.

## Installation

```sh
cargo add pure-proj
```

Or add this line under `[dependencies]` in `Cargo.toml`.

```toml
pure-proj = "0.2"
```

## Planning raster reads

Use the base pixel-edge affine in `Warp::new`. For a reduced source, call
`with_source_overview([517, 517], [259, 259])`. For geographic or Web
Mercator grids spanning a world seam, call `with_periodic_source([517, 517])`
with the base size. Both builders return `Option<Warp>` and can be combined.

`source_bounds_for_rect(x, y, width, height)` reduces the same finite source
coordinates as `row_from`. To discard pixels outside a level first, use
`source_bounds_in_grid(x, y, width, height, [259, 259])`. Neither writes a UV
tile. Both evaluate discrete output pixel centers.

For continuous rectangles, `Transformer::conservative_bounds` encloses the
whole transform using interval arithmetic on supported paths, including
same-datum UTM to Web Mercator and its reverse. If it returns `None`, keep
all candidates. The sampled `bounds` method can miss interior extrema.
See the method documentation for numerical assumptions. Run
`cargo run --release --example warp_planning` for the microbenchmarks.

## Why pure-proj

`pure-proj` covers the projection and CRS-resolution work that tile servers and browsers need,
without `libproj`, `proj.db` or a C toolchain. Measured against PROJ 9.9.1 on 1,000,000 random
points per projection (same-datum pairs, core calls only, single thread, AMD Threadripper
3960X), it is faster in every case and agrees with PROJ's default to a few nanometres:

| Projection | pure-proj fwd / inv, ns per point | PROJ fwd / inv | Speedup | Max difference from PROJ |
| --- | ---: | ---: | ---: | ---: |
| Web Mercator (3857) | 31 / 22 | 87 / 75 | 2.8x / 3.5x | 5.3 nm |
| UTM 10N, in zone (32610) | 110 / 100 | 154 / 171 | 1.4x / 1.7x | 4.2 nm |
| UTM 10N, up to 30 degrees off meridian | 129 / 130 | 169 / 184 | 1.3x / 1.4x | 4.2 nm |
| LAEA Europe (3035) | 91 / 109 | 103 / 150 | 1.1x / 1.4x | 5.7 nm |
| Lambert-93 LCC (2154) | 44 / 52 | 109 / 226 | 2.5x / 4.4x | 4.7 nm |
| CONUS Albers (5070) | 39 / 34 | 79 / 123 | 2.0x / 3.6x | 7.5 nm |
| Antarctic polar stereographic (3031) | 56 / 41 | 101 / 307 | 1.8x / 7.4x | 2.6 nm |

Creating a transformer takes about 0.1-0.3 microseconds, against roughly 100 microseconds for
PROJ's `proj_create_crs_to_crs`, which matters for short-lived processes such as serverless
functions.

![Transverse Mercator: accuracy vs speed for pure-proj, PROJ and PROJ +approx](https://raw.githubusercontent.com/moradology/pure-proj/main/benchmarks/proj_pareto.png)

For Transverse Mercator, PROJ's faster `+approx` option takes about 72 ns forward (against 110 ns
for `pure-proj`) but differs from PROJ's default by 15 micrometres inside a UTM zone and by about
115 m at 30 degrees off the central meridian. `pure-proj` and PROJ's default sit on the same
accuracy line, with `pure-proj` the cheaper of the two.

These results cover same-datum projection math only. Datum transformations and grid shifts are
outside what was measured, and `pure-proj` supports only Helmert shifts (see
[Limitations](#limitations)). Figures come from one machine with background load; see
[`benchmarks/proj-compare`](benchmarks/proj-compare) to reproduce them.

### Size and EPSG coverage

`pure-proj` adds about 0.5 MiB to a stripped release binary, EPSG tables included. A pyproj wheel
ships about 16.4 MiB for PROJ: 9.8 MiB of `proj.db`, 4.4 MiB of `libproj` and 2.2 MiB of libtiff
and its codecs, with SQLite and libcurl taken from the OS. In exchange, `pure-proj` resolves
3,960 of the 5,346 current EPSG projected CRSs (74%) and 299 of the 611 latitude/longitude CRSs.
It has no 3D, geocentric, vertical or compound CRSs.

![pure-proj vs PROJ: size on disk, and EPSG codes resolved by CRS kind and by projection formula](https://raw.githubusercontent.com/moradology/pure-proj/main/benchmarks/footprint.png)

Coverage is counted against the same `proj.db` the tables are generated from (see
[EPSG data version](#epsg-data-version)). See [`benchmarks/footprint`](benchmarks/footprint) to
reproduce the figure.

## Features

- **EPSG table:** 3,247 projected codes, 842 extended projected codes (datum-shifted), 70 shifted geographic codes, and 229 WGS84-like geographic codes. CI tests every projected entry in the core table against PROJ reference coordinates (`tests/data/*.csv`) to within 1 mm.
- **Parsing:** EPSG codes, URIs/URNs, PROJ strings, WKT1/WKT2, GeoTIFF GeoKeys, and PROJJSON (behind the `projjson` feature). `wkt::DeclaredCrs` cross-checks declared WKT/PROJJSON parameters against the resolved CRS and returns structured `CrsMismatch` errors.
- **Projections:** Transverse Mercator, Lambert Conformal Conic, Albers Equal Area, polar and oblique Stereographic, Hotine Oblique Mercator, Krovak, Lambert Azimuthal Equal Area, Mollweide, Equal Earth, Geostationary, and rotated pole.
- **Geodesics:** `geodesic::inverse` and `geodesic::direct`, based on Karney's algorithms.
- **Sensor models:** RPC00B forward/inverse, and GCP polynomial fitting (`fit_gcps`, `GcpPoly`).

### Cargo features

| Feature | Default | Enables |
|---|---|---|
| `epsg-extended` | yes | About 135 KB of datum-shifted (Helmert) projected and geographic EPSG tables. Without it, about 3,500 core codes still resolve. |
| `projjson` | no | `wkt::DeclaredCrs::from_projjson` (adds `serde_json`). |
| `geo-types` | no | `Transformer::{coord, coords, geo_point, rect}` and `Bounds` ↔ `geo_types::Rect` conversions. |

CI builds `wasm32-unknown-unknown` with and without default features.

### Companion crates

- [`pure-proj-core`](https://github.com/moradology/pure-proj/tree/main/core): WGS84 geodesics, raster geometry, XYZ tile math, and GeoTIFF GeoKeys, with no CRS engine.
- [`pure-proj-sensor`](https://github.com/moradology/pure-proj/tree/main/sensor): GCP fitting and RPC coefficients.

Both support `no_std` with `alloc`. `pure-proj` re-exports their types. If you depend on more than one of these crates, use the same source and version for all of them so Cargo resolves a single copy of the shared types. [benchmarks/README.md](https://github.com/moradology/pure-proj/blob/main/benchmarks/README.md) covers build cost and feature selection.

## Limitations

pure-proj does not replace `libproj` for survey-grade datum transformations.

- Datum shifts use 7-parameter Helmert transforms. NTv2/NADCON grids are not bundled. If you need grid-shift accuracy (for example NAD27→NAD83 or OSGB36→ETRS89), load a grid with `grids::ShiftGrid` and attach it with `CrsModel::with_shift_grid`, or use `libproj`.
- Unknown datums, non-Greenwich prime meridians, and unsupported projection families return an error. They are never silently approximated.
- The 1 mm guarantee covers projection math on a given datum. It does not cover datum shifts.

## EPSG data version

The generated tables (`src/epsg_table.rs`, `src/epsg_extended_table.rs`) and reference fixtures (`tests/data/*.csv`) come from **PROJ 9.8.1 / EPSG v12.029** (`proj.db` sha256 prefix `bcc6d2ae8b36a063`), as bundled in the `pyproj==3.8.0` wheels pinned in `scripts/requirements-epsg.txt`. An extended entry is included only when its published Helmert accuracy is 2.0 m or better.

To regenerate:

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r scripts/requirements-epsg.txt
.venv/bin/python scripts/gen_epsg_table.py            # core + extended tables and fixtures
# or: --core-only / --extended-only [--max-accuracy 2.0]
cargo test                                            # re-verifies every entry against PROJ
```

If the counts change, update the numbers above. The `table_tests::epsg_counts` unit tests fail when they drift.

## Testing

- **Unit and reference tests:** `RUST_MIN_STACK=8388608 cargo test` (CI sets the same stack size).
- **Differential oracle:** the [oracle workflow](https://github.com/moradology/pure-proj/blob/main/.github/workflows/oracle.yml) regenerates transforms from a pinned `libproj` (pyproj 3.8.0) and compares pure-proj against them on pushes to `main`, release tags, pull requests, and weekly.
- **Fuzzing:** `fuzz/` is a standalone [`cargo-fuzz`](https://github.com/rust-fuzz/cargo-fuzz) crate. It is not part of the published package. CI runs each target for 60 seconds.
  - `wkt_crs` feeds `CrsModel::from_wkt_with_authority` and `wkt::extract_epsg` raw text and structured mutations. It checks that nothing panics, that oversized inputs return `CrsError::WktLimitExceeded`, that unit factors are finite and positive, and that EPSG codes round-trip.
  - `projjson_crs` feeds `wkt::DeclaredCrs::from_projjson`. It checks that nothing panics, that parameters are finite, that EPSG ids round-trip, and that PROJJSON and WKT validation agree.

```sh
cargo install cargo-fuzz
mkdir -p fuzz/corpus/wkt_crs
cargo +nightly fuzz run wkt_crs fuzz/corpus/wkt_crs fuzz/seeds/wkt_crs -- -max_total_time=60
# add `--target x86_64-unknown-linux-gnu` if your default target is musl
```

Seeds in `fuzz/seeds/` are built from the unit-test WKT fixtures and `fuzz/projjson_fixtures/`. Regenerate them with `python3 fuzz/make_seeds.py`.

## Releasing

See [RELEASING.md](https://github.com/moradology/pure-proj/blob/main/RELEASING.md).

## License

[MIT](https://github.com/moradology/pure-proj/blob/main/LICENSE). EPSG, PROJ, and algorithm attributions are in [NOTICE](https://github.com/moradology/pure-proj/blob/main/NOTICE).
