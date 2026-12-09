# pure-proj

Pure-Rust coordinate reference system (CRS) engine: **3,280+ EPSG codes**, WKT / PROJJSON parsing,
closed-form map projections, ellipsoid and geodesic math, Helmert datum shifts, and RPC00B / GCP
sensor models. No `libproj`, no C toolchain, `#![forbid(unsafe_code)]`, and it builds for
`wasm32-unknown-unknown`. The only dependency is `thiserror` (plus optional `serde_json` for the
`projjson` feature).

## Accuracy

Every projected EPSG code in the built-in table is verified in CI against reference coordinates
generated from PROJ (forward and inverse, `tests/data/*.csv`) to **1 mm** for the projection math.
The tables and fixtures are regenerated with `scripts/gen_epsg_table.py` (pinned PROJ / EPSG in
`scripts/requirements-epsg.txt`).

### Helmert vs. grid shifts — an honest note

Datum changes use **7-parameter Helmert transforms** (the same ones PROJ falls back to). These are
good to roughly 1–5 m depending on the datum pair and region, not 1 mm. Where PROJ would apply a
NTv2 / grid-based shift (NAD27→NAD83, OSGB36→ETRS89, …) results can differ by metres from PROJ's
best pipeline. Attach a loaded grid with `CrsModel::with_shift_grid` for grid-quality shifts;
grid file loading is up to the caller. The 1 mm figure applies to projection math on a given
datum, not to datum transformations.

## Features

- `CrsModel` — build from EPSG code, URI/URN, WKT1/WKT2, PROJJSON (feature `projjson`) or GeoTIFF keys; transform points
- Closed-form projections: Transverse Mercator, Lambert Conformal Conic, Albers, Polar/Oblique Stereographic,
  Hotine Oblique Mercator, Krovak, LAEA, Mollweide, Equal Earth, Geostationary, rotated pole, …
- `geodesic_inverse` / `geodesic_direct` — WGS84 ellipsoidal geodesics
- `sensor` — `RpcModel` (RPC00B) forward/inverse, optional `ElevationSampler`, and GCP polynomial warps (`fit_gcps`, `GcpPoly`)
- WASM-ready: pure Rust, no I/O

## Quickstart

```toml
[dependencies]
pure-proj = "0.1"
```

```rust
use pure_proj::CrsModel;

fn main() -> Result<(), pure_proj::ProjError> {
    // WGS84 lon/lat -> UTM zone 10N (EPSG:32610)
    let utm = CrsModel::from_epsg(32610)?;
    let (x, y) = CrsModel::Geographic
        .transform_point(&utm, -122.4194, 37.7749)
        .expect("valid WGS84 coordinate");
    println!("UTM 10N: {x:.3}, {y:.3}");

    // ...and back again
    let (lon, lat) = utm.to_lonlat_deg(x, y);
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    // Geodesic distance, San Francisco -> New York
    let inv = pure_proj::geodesic_inverse(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", inv.distance_m / 1000.0);
    Ok(())
}
```

(This is `examples/quickstart.rs`: `cargo run --example quickstart`.)

## Development

```sh
RUST_MIN_STACK=8388608 cargo test      # includes the PROJ 1 mm verification suites
cargo clippy --all-targets -- -D warnings
cargo check --target wasm32-unknown-unknown
```

Requires Rust 1.88+.

## License

MIT. EPSG-derived data is attributed in [NOTICE](NOTICE). Extracted from the
[cogzilla](https://github.com/moradology/cogzilla) project.
