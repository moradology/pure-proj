# `pure-proj`

**A pure-Rust CRS and map-projection engine with 4,000+ built-in EPSG codes, WKT/PROJJSON parsing, closed-form projections, WGS84 geodesics, and RPC00B/GCP sensor models — without `libproj` or `proj.db`.** Extracted from [cogzilla](https://github.com/moradology/cogzilla).

`#![forbid(unsafe_code)]`, builds for `wasm32-unknown-unknown`. Uses `thiserror` and the local [pure-proj-core](core) and [pure-proj-sensor](sensor) crates (plus optional `serde_json` for the `projjson` feature and `geo-types` for the `geo-types` feature). Not yet published to crates.io.

## What it does

- **Built-in EPSG table:** 3,247 projected codes, 842 extended projected codes, 70 shifted geographic codes, and 229 WGS84-like geographic codes. Every projected entry in the core table is tested in CI against PROJ reference coordinates (`tests/data/*.csv`) to **1 mm** for projection math.
- **Parsing:** EPSG codes, URIs/URNs, PROJ strings, WKT1/WKT2, GeoTIFF GeoKeys, and optional PROJJSON (`projjson` feature). Declared WKT/PROJJSON parameters are cross-checked against the resolved CRS (`wkt::DeclaredCrs`), with structured `CrsMismatch` errors.
- **Projections & geodesics:** Transverse Mercator, Lambert Conformal Conic, Albers Equal Area, Polar/Oblique Stereographic, Hotine Oblique Mercator, Krovak, LAEA, Mollweide, Equal Earth, Geostationary, rotated pole, plus Karney `geodesic::geodesic_inverse` / `geodesic::geodesic_direct`.
- **Sensor models (`sensor`):** RPC00B forward/inverse with optional `ElevationSampler`, and GCP polynomial fitting (`fit_gcps`, `GcpPoly`).

## Cargo features

| Feature | Default | What it enables |
|---|---|---|
| `epsg-extended` | yes | ~135 KB of datum-shifted (Helmert) projected and geographic EPSG tables. Without it, about 3,500 core codes still resolve. |
| `projjson` | no | `wkt::DeclaredCrs::from_projjson` (pulls in `serde_json`). |
| `geo-types` | no | `Transformer::{coord, coords, geo_point, rect}` and `Bounds` ↔ `geo_types::Rect` conversions. |

The minimum supported Rust version is **1.88**. `wasm32-unknown-unknown` is built in CI with and without default features.

For raster geometry, XYZ tiles and GeoTIFF metadata, depend on `pure-proj-core`.
Add `pure-proj-sensor` for GCP fitting and RPC coefficients. Both support
`no_std` with alloc. The full engine re-exports the same types. Use a common
Git source and revision for all three packages so Cargo shares their types.

Resolve metadata with `CrsModel::from_geokeys(&keys)`. Existing callers of
`keys.to_crs_model()` can import `pure_proj::geotiff::GeoKeysExt` to keep
the detailed `GeoKeyError` result. The shared `GeoKeys` type replaces the
sensor crate's field-generating macro.

See [raster build costs and feature selection](benchmarks/README.md) for codec and sensor consumers.

## EPSG data version and regeneration

The generated tables (`src/epsg_table.rs`, `src/epsg_extended_table.rs`) and the PROJ reference fixtures (`tests/data/*.csv`) come from **PROJ 9.8.1 / EPSG v12.029** (`proj.db` sha256 prefix `bcc6d2ae8b36a063`), as bundled in the `pyproj==3.8.0` wheels pinned in `scripts/requirements-epsg.txt`. Extended entries are admitted only when the published Helmert accuracy is 2.0 m or better.

To regenerate:

```sh
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r scripts/requirements-epsg.txt
.venv/bin/python scripts/gen_epsg_table.py            # core + extended tables and fixtures
# or: --core-only / --extended-only [--max-accuracy 2.0]
cargo test                                            # re-verifies every entry against PROJ
```

If the regenerated counts change, update the numbers above; the `table_tests::epsg_counts` unit tests fail when they drift.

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

A `CrsModel` is a `Projection` plus a `DatumBridge` to WGS84 (none, a Helmert shift, or a
shift grid with an explicit `GridFallback`). Transforms go through a `Transformer`, whose
`point` / `bounds` return a typed `TransformError` on failure and whose bulk `points` marks
failures with NaN. Resolution and parsing errors are `CrsError`.

## Fuzzing

`fuzz/` is a standalone [`cargo-fuzz`](https://github.com/rust-fuzz/cargo-fuzz) crate (not published, not part of the package) with two targets:

- `wkt_crs` drives `CrsModel::from_wkt` / `wkt::extract_epsg` with raw text and with structured mutations of authority, unit factor, quoting, nesting depth, and sibling width. Invariants: no panics; inputs over `wkt::MAX_WKT_BYTES` are rejected with `CrsError::WktLimitExceeded`; accepted CRSs have finite, positive unit factors; invalid unit factors are always rejected; EPSG authority codes round-trip through `CrsModel::from_epsg`.
- `projjson_crs` drives `wkt::DeclaredCrs::from_projjson` (`projjson` feature). Invariants: no panics on arbitrary JSON; extracted parameters are finite; EPSG ids round-trip; PROJJSON and WKT validation agree for equivalent CRSs.

```sh
cargo install cargo-fuzz
mkdir -p fuzz/corpus/wkt_crs
cargo +nightly fuzz run wkt_crs fuzz/corpus/wkt_crs fuzz/seeds/wkt_crs -- -max_total_time=60
# same for projjson_crs; add `--target x86_64-unknown-linux-gnu` if your default target is musl
```

Seeds in `fuzz/seeds/` come from the unit-test WKT fixtures and `fuzz/projjson_fixtures/`; regenerate them with `python3 fuzz/make_seeds.py`. CI runs each target for 60 seconds on every push.

## What this is not

**Not a replacement for `libproj` on survey-grade datum transformations.**
- Datum shifts use 7-parameter Helmert transforms, not bundled NTv2/NADCON grid shifts. If you need grid-shift accuracy (e.g. NAD27→NAD83 or OSGB36→ETRS89), either load and attach a shift grid via `CrsModel::with_shift_grid` (`grids::ShiftGrid`) or use `proj` (`libproj`).
- Unknown datums, non-Greenwich prime meridians, and unsupported projection families return an error instead of silently drawing coordinates in the wrong place.
- The 1 mm test guarantee covers projection math on a given datum, not datum shifts.

## License

[MIT](LICENSE) — EPSG/PROJ attributions are in [NOTICE](NOTICE).

## Release verification

Run the [oracle workflow](https://github.com/moradology/pure-proj/actions/workflows/oracle.yml)
manually on the candidate revision before tagging. Require a successful
**Verify release candidate** job on that same commit and its `v*` tag before
publishing. The job requires the independent comparison to pass and runs
`cargo publish --dry-run`. It does not publish.

Keep reference versions pinned and inputs reproducible. When updating a
reference, review fixture differences and document any tolerance or intentional
deviation alongside the comparison.
