# pure-proj vs PROJ

Times and compares `pure-proj` with PROJ 9.9.1 on batches of 1,000,000 random points per
projection. Every pair is same-datum (for example EPSG:4258 to 3035), so only projection math is
compared, not datum transformations or grids.

- **Timing** covers the core call only, single-threaded, on identical inputs: `Transformer::points`
  for `pure-proj`, `proj_trans_array` for PROJ (via `proj_create_crs_to_crs` with
  `proj_normalize_for_visualization`). Each figure is the best of 7 runs. Input is re-copied
  before every timed call, outside the timer.
- **Agreement** is the largest Euclidean difference in metres from PROJ's default result on the
  first 50,000 points. PROJ is the reference, not an independent exact solution.
- **UTM variants.** PROJ's default Transverse Mercator is `etmerc` (Poder/Engsager); its outputs
  are bit-identical to `+proj=etmerc`. The faster `+approx` option (Evenden/Snyder) is included as a
  speed/accuracy trade-off. The "wide" task samples up to 30 degrees from the central meridian.
- **Setup cost** is `Transformer::from_epsg` vs `proj_create_crs_to_crs` (best of 5 after the first
  call, which includes opening `proj.db`).

![Transverse Mercator accuracy vs speed](../proj_pareto.png)

## Reproduce

Needs Rust, a C compiler, PROJ (headers, library and `proj.db`) and `uv`.

```sh
cd benchmarks/proj-compare
uv run --no-project --python 3.12 gen_points.py              # work/points.bin, work/tasks.txt
mkdir -p work/out
(cd rust && cargo run --release -- ../work/points.bin ../work/out ../work/tasks.txt) > work/rust.json
gcc -O2 -I"$PREFIX/include" c/harness.c -L"$PREFIX/lib" -lproj -lm -o work/cproj
PROJ_DATA="$PREFIX/share/proj" ./work/cproj work/points.bin work/out work/tasks.txt > work/c.json
uv run --no-project --python 3.12 compare.py > results.json
uv run --no-project --python 3.12 plot.py ../proj_pareto.png
```

`results.json` holds the numbers behind the main README. Timings depend on the machine and load
(published figures: AMD Threadripper 3960X, pinned to one core, with other work running on the
host); agreement figures are deterministic.
