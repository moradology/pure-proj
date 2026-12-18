# pure-proj vs PROJ: size and EPSG coverage

Measures what each library ships and which current EPSG codes `pure-proj` resolves.

- **Size.** For `pure-proj`, the size of a stripped, LTO release binary that links it (`rust/src/bin/probe.rs`: EPSG lookup, transforms and WKT parsing), minus the same build without it (`baseline.rs`). For PROJ, `proj.db` plus every shared library in `--lib-dir`. The published figure uses everything the `pyproj==3.8.0` macOS arm64 wheel bundles in `pyproj/.dylibs`; SQLite and libcurl come from the OS and are not counted.
- **Coverage.** Every code from `pure_proj::epsg_codes()` is looked up in `proj.db` and grouped by CRS kind and, for projected CRSs, by EPSG projection method. Totals count only current (non-deprecated) EPSG entries. The plot merges variants of one formula (for example Polar Stereographic A and B) and adds plain-language labels.

![pure-proj vs PROJ: size and EPSG coverage](../footprint.png)

## Reproduce

Needs Rust and `uv`. Use the `proj.db` from the wheel pinned in `scripts/requirements-epsg.txt`, so the counts match the generated tables.

```sh
cd benchmarks/footprint
uv venv --python 3.12 work/.venv
uv pip install --python work/.venv/bin/python -r ../../scripts/requirements-epsg.txt
P=$(work/.venv/bin/python -c 'import pyproj, os; print(os.path.dirname(pyproj.__file__))')
uv run --no-project --python 3.12 measure.py --proj-db "$P/proj_dir/share/proj/proj.db" --lib-dir "$P/.dylibs" > results.json
uv run --no-project --python 3.12 plot.py ../footprint.png
```

On Linux, pass `--lib-dir "$P/../pyproj.libs"`. The manylinux x86_64 wheel bundles SQLite and libcurl as well, so its libraries come to about 12.7 MiB rather than 6.6 MiB, about 22.4 MiB with `proj.db`. `results.json` holds the numbers behind the figure and the main README.
