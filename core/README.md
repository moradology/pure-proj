# pure-proj-core

WGS84 geodesics and shared raster geometry for [`pure-proj`](https://crates.io/crates/pure-proj), without a CRS
engine. The crate provides the `Affine2D` pixel↔CRS transform with explicit inversion policies
(`invert_absolute` / `invert_normalized`), Web Mercator tile math, GeoTIFF GeoKey parsing,
and `Bounds` / `LonSpan` vocabulary types.

`#![no_std]` (with `alloc`) by default; enable `std` for `std`-backed math and
`geo-types` for `geo_types` conversions. `#![forbid(unsafe_code)]`.

Use `pure-proj-core = "0.2"` for Karney’s WGS84 inverse and direct solvers without
the EPSG tables or WKT parser. Coordinates are in longitude, latitude order in degrees.

```rust
use pure_proj_core::geodesic::{direct, inverse};

let route = inverse(179.0, 0.0, -179.0, 0.0);
let end = direct(179.0, 0.0, route.azi1_deg, route.distance_m);
assert!((end.lon_deg + 179.0).abs() < 1e-9);
```

[`pure-proj`](https://crates.io/crates/pure-proj) re-exports the solvers in
`pure_proj::geodesic` alongside `LocalFrame`.

License: MIT
