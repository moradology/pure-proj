# Raster vocabulary build costs

For raster geometry and GeoKeys use [pure-proj-core](../core). For GCP
and RPC coefficients also use [pure-proj-sensor](../sensor). This pair
has no CRS resolver. Both packages support no_std with alloc. The probe
enables std for native math parity with the engine.

For CRS interpretation, use pure-proj. Disabling defaults removes the
extended EPSG transformations while retaining the core engine.

## Measurement

Run `python3 benchmarks/vocabulary.py` with Cargo and the
`wasm32-unknown-unknown` target installed. The script exports the same
tile and georeferencing functions from three stripped release cdylibs with
LTO. They take runtime inputs and exercise bounds intersection, tile spacing,
GeoKeys raster type, GCP fitting and RPC fallback. They never look up a CRS.

Apple M5, Python 3.9.6, rustc 1.95.0, local core and sensor packages. Each row reports the median of
three builds in fresh target directories, rotating the order each round.
Cargo fetch runs before timing. Times include dependency builds and linking.
Archive bytes sum target dependency rlibs, including metadata. They exclude
host build scripts and proc macros. Linked bytes measure the entire output
file. Gzip uses Python's level 9 with a zero timestamp.

| Target | Configuration | Seconds | Archive bytes | Linked bytes | Gzip bytes |
| --- | --- | ---: | ---: | ---: | ---: |
| aarch64-apple-darwin | default | 4.40 | 5,543,616 | 285,360 | 137,128 |
| aarch64-apple-darwin | base | 4.00 | 5,478,544 | 285,360 | 137,122 |
| aarch64-apple-darwin | split | 2.10 | 2,052,232 | 285,360 | 136,943 |
| wasm32-unknown-unknown | default | 2.56 | 5,164,064 | 30,351 | 13,188 |
| wasm32-unknown-unknown | base | 2.70 | 5,099,422 | 30,351 | 13,188 |
| wasm32-unknown-unknown | split | 0.87 | 1,946,234 | 29,967 | 12,821 |

The split build uses the real core and sensor libraries through a thin
re-export module. It took about half the native build time of the default
configuration. Native linked size stayed constant and gzipped WASM shrank
by 367 bytes. Disabling extended tables alone had no measurable impact
on either linked file size. Compare times within one run on the same host.

## Feature checks

After measurement the script runs each configuration alone and with a
second dependency requesting default pure-proj from the same path.
EPSG 4326 works in both supported pure-proj configurations. EPSG 2006 is
absent in the standalone base build and resolves through both dependents
after Cargo unifies features. The split build leaves CRS lookup to the peer.
All six runs check tile construction, pixel-centre affine fitting and
degenerate GCP rejection. Mixed builds also pass affine, bounds and GeoKeys values to
the peer's types. This assumes a shared sensor source. Different Git
revisions can produce distinct Rust types.
