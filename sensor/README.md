# pure-proj-sensor

Affine, ground-control-point (GCP) polynomial and RPC00B rational polynomial camera
primitives for raster georeferencing, used by [`pure-proj`](https://crates.io/crates/pure-proj).

- `fit_gcps` / `fit_gcps_with`: fit an affine or order 2–3 polynomial to GeoTIFF tiepoints.
- `RpcCoeffs`: RPC00B coefficients with validation (`RpcError`) and nominal tangent affine.
- `InversionPolicy`: choose the absolute (default) or scale-normalized singularity test.

`#![no_std]` (with `alloc`) by default; enable `std` for `std`-backed math.
`#![forbid(unsafe_code)]`.

License: MIT
