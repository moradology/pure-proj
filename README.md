# pure-proj

A pure-Rust coordinate reference system (CRS) and map-projection engine. It ships 4,000+ built-in EPSG codes, parses WKT and PROJJSON, runs closed-form projections and WGS84 geodesics, and evaluates RPC00B and GCP sensor models. It does not need `libproj`, `proj.db`, a C toolchain, or network access.

Extracted from [cogzilla](https://github.com/moradology/cogzilla).

- `#![forbid(unsafe_code)]`
- Builds for `wasm32-unknown-unknown`
- MSRV 1.88
- Dependencies: `thiserror` plus the workspace crates [`pure-proj-core`](core) and [`pure-proj-sensor`](sensor). `serde_json` and `geo-types` are optional.
- Not yet published to crates.io.

## Example

```rust
use pure_proj::CrsModel;
use pure_proj::geodesic::geodesic_inverse;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let wgs84 = CrsModel::WGS84;
    let utm = CrsModel::from_epsg(32610)?; // WGS84 / UTM zone 10N
    let to_utm = wgs84.transformer_to(&utm);
    let (x, y) = to_utm.point(-122.4194, 37.7749)?;

    let (lon, lat) = to_utm.inverse().point(x, y)?;
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    let inv = geodesic_inverse(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", inv.distance_m / 1000.0);
    Ok(())
}
```

A `CrsModel` is a `Projection` plus a `DatumBridge` to WGS84. The bridge is either none, a Helmert shift, or a shift grid with an explicit `GridFallback`. You transform through a `Transformer`. Its `point` and `bounds` methods return a typed `TransformError` on failure, and its bulk `points` method writes NaN for points that fail. Resolution and parsing errors are `CrsError`.

## Features

- **EPSG table:** 3,247 projected codes, 842 extended projected codes (datum-shifted), 70 shifted geographic codes, and 229 WGS84-like geographic codes. CI tests every projected entry in the core table against PROJ reference coordinates (`tests/data/*.csv`) to within 1 mm.
- **Parsing:** EPSG codes, URIs/URNs, PROJ strings, WKT1/WKT2, GeoTIFF GeoKeys, and PROJJSON (behind the `projjson` feature). `wkt::DeclaredCrs` cross-checks declared WKT/PROJJSON parameters against the resolved CRS and returns structured `CrsMismatch` errors.
- **Projections:** Transverse Mercator, Lambert Conformal Conic, Albers Equal Area, polar and oblique Stereographic, Hotine Oblique Mercator, Krovak, Lambert Azimuthal Equal Area, Mollweide, Equal Earth, Geostationary, and rotated pole.
- **Geodesics:** `geodesic::geodesic_inverse` and `geodesic::geodesic_direct`, based on Karney's algorithms.
- **Sensor models:** RPC00B forward/inverse with an optional `ElevationSampler`, and GCP polynomial fitting (`fit_gcps`, `GcpPoly`).

### Cargo features

| Feature | Default | Enables |
|---|---|---|
| `epsg-extended` | yes | About 135 KB of datum-shifted (Helmert) projected and geographic EPSG tables. Without it, about 3,500 core codes still resolve. |
| `projjson` | no | `wkt::DeclaredCrs::from_projjson` (adds `serde_json`). |
| `geo-types` | no | `Transformer::{coord, coords, geo_point, rect}` and `Bounds` ↔ `geo_types::Rect` conversions. |

CI builds `wasm32-unknown-unknown` with and without default features.

### Workspace crates

- [`pure-proj-core`](core): raster geometry, XYZ tile math, and GeoTIFF GeoKeys, with no CRS engine.
- [`pure-proj-sensor`](sensor): GCP fitting and RPC coefficients.

Both support `no_std` with `alloc`. `pure-proj` re-exports their types. If you depend on more than one of these crates, use the same source and version for all of them so Cargo resolves a single copy of the shared types. [benchmarks/README.md](benchmarks/README.md) covers build cost and feature selection.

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
- **Differential oracle:** the [oracle workflow](.github/workflows/oracle.yml) regenerates transforms from a pinned `libproj` (pyproj 3.8.0) and compares pure-proj against them on pushes to `main`, release tags, pull requests, and weekly.
- **Fuzzing:** `fuzz/` is a standalone [`cargo-fuzz`](https://github.com/rust-fuzz/cargo-fuzz) crate. It is not part of the published package. CI runs each target for 60 seconds.
  - `wkt_crs` feeds `CrsModel::from_wkt` and `wkt::extract_epsg` raw text and structured mutations. It checks that nothing panics, that oversized inputs return `CrsError::WktLimitExceeded`, that unit factors are finite and positive, and that EPSG codes round-trip.
  - `projjson_crs` feeds `wkt::DeclaredCrs::from_projjson`. It checks that nothing panics, that parameters are finite, that EPSG ids round-trip, and that PROJJSON and WKT validation agree.

```sh
cargo install cargo-fuzz
mkdir -p fuzz/corpus/wkt_crs
cargo +nightly fuzz run wkt_crs fuzz/corpus/wkt_crs fuzz/seeds/wkt_crs -- -max_total_time=60
# add `--target x86_64-unknown-linux-gnu` if your default target is musl
```

Seeds in `fuzz/seeds/` are built from the unit-test WKT fixtures and `fuzz/projjson_fixtures/`. Regenerate them with `python3 fuzz/make_seeds.py`.

## Release verification

Before tagging, run the oracle workflow manually on the candidate commit. Its **Verify release candidate** job requires the differential comparison to pass and then runs `cargo publish --dry-run`. It does not publish.

## License

[MIT](LICENSE). EPSG, PROJ, and algorithm attributions are in [NOTICE](NOTICE).
