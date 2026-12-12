# Raster vocabulary build costs

Keep the current feature split. For a raster library using bounds, tile math,
GeoKeys and sensor models, set `default-features = false` on `pure-proj` if
the core EPSG set suffices. This still builds the projection engine and
requires std. Applications that need extended transforms should enable
`epsg-extended` directly or keep defaults.

For affine, GCP and RPC alone, use [pure-proj-sensor](../sensor) with its
default empty feature set. It supports no_std with alloc and has no EPSG
lookup. It does not provide Bounds or the tile helpers.

## Measurement

Run `python3 benchmarks/vocabulary.py` with Cargo and the
`wasm32-unknown-unknown` target installed. The script exports the same
tile and georeferencing functions from three stripped release cdylibs with
LTO. They take runtime inputs and exercise bounds intersection, tile spacing,
GeoKeys raster type, GCP fitting and RPC fallback. They never look up a CRS.

Apple M5, Python 3.9.6, rustc 1.95.0, pure-proj 960593c. Each row reports the median of
three builds in fresh target directories, rotating the order each round.
Cargo fetch runs before timing. Times include dependency builds and linking.
Archive bytes sum target dependency rlibs, including metadata. They exclude
host build scripts and proc macros. Linked bytes measure the entire output
file. Gzip uses Python's level 9 with a zero timestamp.

| Target | Configuration | Seconds | Archive bytes | Linked bytes | Gzip bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| aarch64-apple-darwin | default | 7.86 | 5,541,880 | 285,376 | 137,181 |
| aarch64-apple-darwin | base | 8.24 | 5,449,688 | 285,376 | 137,168 |
| aarch64-apple-darwin | prototype | 3.80 | 2,053,760 | 285,376 | 136,992 |
| wasm32-unknown-unknown | default | 6.26 | 5,184,604 | 30,464 | 13,237 |
| wasm32-unknown-unknown | base | 7.63 | 5,117,430 | 30,464 | 13,233 |
| wasm32-unknown-unknown | prototype | 2.30 | 1,948,134 | 30,080 | 12,862 |

Disabling extended tables saved 92,192 native archive bytes and 67,174
WASM archive bytes. Both linked sizes stayed constant and compressed WASM
changed by four bytes. Treat small timing differences as noise.

The prototype compiles a temporary subset of the existing bounds and tile
sources with the sensor crate and its GeoKeys macro. It cuts clean build
time substantially but saves only 375 gzip bytes over defaults. It omits
CRS-aware tile helpers, GeoKey errors and conversion to a CRS model.
The script depends on source section boundaries, so revisit those cut points
if modules move. A new public package would need a stable boundary for
these APIs. Revisit that work if clean compilation becomes a measured
bottleneck in a downstream build.

## Feature checks

After measurement the script runs each configuration alone and with a
second dependency requesting default pure-proj from the same path.
EPSG 4326 works in both supported pure-proj configurations. EPSG 2006 is
absent in the standalone base build and resolves through both dependents
after Cargo unifies features. The prototype leaves CRS lookup to the peer.
All six runs check tile construction, pixel-centre affine fitting and
degenerate GCP rejection. Mixed builds also pass the fitted affine to
the peer's type. This assumes a shared sensor source. Different Git
revisions can produce distinct Rust types.
