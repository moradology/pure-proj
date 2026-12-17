# /// script
# dependencies = ["numpy"]
# ///
"""Summarise timings and agreement with PROJ.

    uv run --no-project --python 3.12 compare.py > results.json

Reads work/rust.json, work/c.json (harness timings) and work/out/*.f64 (first 50,000 outputs of
each run). Agreement is the largest Euclidean difference in metres from PROJ's default result.
"""
import json
import numpy as np

tasks = [l.split()[0] for l in open("work/tasks.txt")]
perf = {(d["task"], d["method"]): d for d in json.load(open("work/rust.json")) + json.load(open("work/c.json"))}
load = lambda f: np.fromfile(f, "<f8").reshape(-1, 2)
out = {}
for t in tasks:
    ref = load(f"work/out/proj_PROJ_{t}.f64"); row = {}
    for method, f in (("pure-proj", f"work/out/pp_{t}.f64"), ("PROJ_approx", f"work/out/proj_PROJ_approx_{t}.f64"),
                      ("PROJ_etmerc", f"work/out/proj_PROJ_etmerc_{t}.f64"), ("PROJ", None)):
        d = dict(perf[(t, method)]) if (t, method) in perf else None
        if d is None: continue
        if f:
            try: e = np.hypot(*(load(f) - ref).T); d["max_diff_from_proj_m"] = float(np.nanmax(e[np.isfinite(e)]))
            except FileNotFoundError: pass
        else: d["max_diff_from_proj_m"] = 0.0
        row[method] = {k: v for k, v in d.items() if k not in ("task", "method")}
    out[t] = row
print(json.dumps(out, indent=1))
