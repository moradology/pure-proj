# pure-proj-core

Shared raster geometry for [`pure-proj`](https://crates.io/crates/pure-proj), without a CRS
engine: the `Affine2D` pixel↔CRS transform with explicit inversion policies
(`invert_absolute` / `invert_normalized`), Web Mercator tile math, GeoTIFF GeoKey parsing,
and `Bounds` / `LonSpan` vocabulary types.

`#![no_std]` (with `alloc`) by default; enable `std` for `std`-backed math and
`geo-types` for `geo_types` conversions. `#![forbid(unsafe_code)]`.

Most users should depend on [`pure-proj`](https://crates.io/crates/pure-proj), which
re-exports these types.

License: MIT
