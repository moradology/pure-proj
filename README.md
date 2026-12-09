# `pure-proj`

**A pure-Rust CRS and map-projection engine with 4,000+ built-in EPSG codes, WKT/PROJJSON parsing, closed-form projections, WGS84 geodesics, and RPC00B/GCP sensor models — without `libproj` or `proj.db`.** Extracted from [cogzilla](https://github.com/moradology/cogzilla).

`#![forbid(unsafe_code)]`, builds for `wasm32-unknown-unknown`. Only dependency is `thiserror` (plus optional `serde_json` for the `projjson` feature). Not yet published to crates.io.

## What it does

- **Built-in EPSG table:** 3,247 projected codes, 842 extended projected codes, 70 shifted geographic codes, and 229 WGS84-like geographic codes. Every projected entry in the core table is tested in CI against PROJ reference coordinates (`tests/data/*.csv`) to **1 mm** for projection math.
- **Parsing:** EPSG codes, URIs/URNs, WKT1/WKT2, GeoTIFF GeoKeys, and optional PROJJSON (`projjson` feature).
- **Projections & geodesics:** Transverse Mercator, Lambert Conformal Conic, Albers Equal Area, Polar/Oblique Stereographic, Hotine Oblique Mercator, Krovak, LAEA, Mollweide, Equal Earth, Geostationary, rotated pole, plus Karney `geodesic_inverse` / `geodesic_direct`.
- **Sensor models (`sensor`):** RPC00B forward/inverse with optional `ElevationSampler`, and GCP polynomial fitting (`fit_gcps`, `GcpPoly`).

## Cargo features

| Feature | Default | What it enables |
|---|---|---|
| `epsg-extended` | yes | ~135 KB of datum-shifted (Helmert) projected and geographic EPSG tables (`epsg_extended_table`). Without it, about 3,500 core codes still resolve. |
| `projjson` | no | PROJJSON parameter/identifier extraction (pulls in `serde_json`). |

The minimum supported Rust version is **1.88**. `wasm32-unknown-unknown` is built in CI with and without default features.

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

If the regenerated counts change, update the numbers above; `tests/epsg_counts.rs` fails when they drift.

## Example

```rust
use pure_proj::CrsModel;

fn main() -> Result<(), pure_proj::ProjError> {
    let utm = CrsModel::from_epsg(32610)?; // WGS84 / UTM zone 10N
    let (x, y) = CrsModel::Geographic
        .transform_point(&utm, -122.4194, 37.7749)
        .expect("valid WGS84 coordinate");

    let (lon, lat) = utm.to_lonlat_deg(x, y);
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    let inv = pure_proj::geodesic_inverse(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", inv.distance_m / 1000.0);
    Ok(())
}
```

## Fuzzing

`fuzz/` is a standalone [`cargo-fuzz`](https://github.com/rust-fuzz/cargo-fuzz) crate (not published, not part of the package) with two targets:

- `wkt_crs` drives `CrsModel::from_wkt` / `extract_epsg_from_wkt` with raw text and with structured mutations of authority, unit factor, quoting, nesting depth, and sibling width. Invariants: no panics; inputs over `MAX_WKT_BYTES` are rejected by the byte budget; accepted CRSs have finite, positive unit factors; invalid unit factors are always rejected; EPSG authority codes round-trip through `CrsModel::from_epsg`.
- `projjson_crs` drives `extract_epsg_from_projjson` / `extract_params_from_projjson` (`projjson` feature). Invariants: no panics on arbitrary JSON; extracted parameters are finite; EPSG ids round-trip; PROJJSON and WKT validation agree for equivalent CRSs.

```sh
cargo install cargo-fuzz
mkdir -p fuzz/corpus/wkt_crs
cargo +nightly fuzz run wkt_crs fuzz/corpus/wkt_crs fuzz/seeds/wkt_crs -- -max_total_time=60
# same for projjson_crs; add `--target x86_64-unknown-linux-gnu` if your default target is musl
```

Seeds in `fuzz/seeds/` come from the unit-test WKT fixtures and `fuzz/projjson_fixtures/`; regenerate them with `python3 fuzz/make_seeds.py`. CI runs each target for 60 seconds on every push.

## What this is not

**Not a replacement for `libproj` on survey-grade datum transformations.**
- Datum shifts use 7-parameter Helmert transforms, not bundled NTv2/NADCON grid shifts. If you need grid-shift accuracy (e.g. NAD27→NAD83 or OSGB36→ETRS89), either load and attach a shift grid via `CrsModel::with_shift_grid` or use `proj` (`libproj`).
- Unknown datums, non-Greenwich prime meridians, and unsupported projection families return an error instead of silently drawing coordinates in the wrong place.
- The 1 mm test guarantee covers projection math on a given datum, not datum shifts.

## License

[MIT](LICENSE) — EPSG/PROJ attributions are in [NOTICE](NOTICE).
