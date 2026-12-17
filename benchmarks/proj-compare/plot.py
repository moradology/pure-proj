# /// script
# dependencies = ["matplotlib", "numpy"]
# ///
"""uv run --no-project --python 3.12 plot.py ../proj_pareto.png"""
import json, sys, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Polygon
BG, INK, MUTED, PURPLE = "#faf8f2", "#1f1f2e", "#6b6b78", "#b07cc6"
perf = {(d["task"], d["method"]): d for d in json.load(open("work/rust.json")) + json.load(open("work/c.json"))}
def err(task, f, ref="work/out/proj_PROJ_{}.f64"):
    a = np.fromfile(f, "<f8").reshape(-1, 2); b = np.fromfile(ref.format(task), "<f8").reshape(-1, 2)
    e = np.hypot(*(a - b).T); return float(np.nanmax(e[np.isfinite(e)]))
FLOOR = 1e-9
names = {"pure-proj": "pure-proj", "PROJ": "PROJ default (reference)", "PROJ_approx": "PROJ +approx"}
files = {"pure-proj": "work/out/pp_{}.f64", "PROJ": "work/out/proj_PROJ_{}.f64", "PROJ_approx": "work/out/proj_PROJ_approx_{}.f64"}
def frontier(p):
    keep = [k for k, (x, y) in p.items() if not any(x2 <= x and y2 >= y and (x2, y2) != (x, y) for m, (x2, y2) in p.items() if m != k)]
    return sorted(keep, key=lambda k: p[k][0])
sty = {"pure-proj": ("o", "#7b4b94", 200), "PROJ": ("s", "#2f6fa8", 120), "PROJ_approx": ("D", "#c0752f", 110)}
fig, axes = plt.subplots(1, 2, figsize=(15, 6.2), facecolor=BG)
for ax, (task, title) in zip(axes, (("utm10_inzone", "UTM zone 10, inside the zone (lon -126..-120)"), ("utm10_wide", "UTM zone 10, up to ±30° from the central meridian"))):
    pts = {}
    for m in names:
        d = perf[(task, m)]; e = max(err(task, files[m].format(task)) if m != "PROJ" else 0.0, FLOOR)
        pts[m] = ((d["fwd_ns_per_pt"] + d["inv_ns_per_pt"]) / 2, -np.log10(e))
    fe = frontier(pts); xs = [v[0] for v in pts.values()]; ys = [v[1] for v in pts.values()]
    x0, x1 = min(xs) / 1.6, max(xs) * 1.9; ylo, yhi = min(ys) - 1.5, max(ys) + 1.0
    ax.set_facecolor(BG); ax.set_xscale("log"); ax.set_xlim(x0, x1); ax.set_ylim(ylo, yhi)
    fx, fy = [pts[k][0] for k in fe], [pts[k][1] for k in fe]; lx, ly = [fx[0]] + fx + [x1], [ylo] + fy + [fy[-1]]
    im = ax.imshow(np.linspace(0, 1, 256).reshape(-1, 1), extent=[x0, x1, ylo, yhi], origin="lower", aspect="auto",
                   cmap=LinearSegmentedColormap.from_list("g", [(0.69, .49, .78, 0), (0.69, .49, .78, .5)]), zorder=1)
    clip = Polygon(np.column_stack([lx + [x1], ly + [ylo]]), transform=ax.transData, closed=True, fc="none", ec="none"); ax.add_patch(clip); im.set_clip_path(clip)
    ax.plot(lx[1:-1], ly[1:-1], color=PURPLE, lw=2.4, zorder=3)
    ax.plot([fx[-1], x1], [fy[-1], fy[-1]], color=PURPLE, lw=2.4, alpha=.5, ls=(0, (1, 3)), zorder=3)
    ax.plot([fx[0], fx[0]], [ylo, fy[0]], color=PURPLE, lw=2.4, alpha=.5, ls=(0, (1, 3)), zorder=3)
    for m, (x, y) in pts.items():
        mk, c, s = sty[m]; on = m in fe
        ax.scatter(x, y, s=s, marker=mk, facecolor=c if on else BG, edgecolor=c, linewidth=1.8, zorder=4)
        off = {"pure-proj": (-10, 12), "PROJ": (10, 8), "PROJ_approx": (10, 8)}[m]
        ax.annotate(names[m], (x, y), xytext=off, textcoords="offset points", fontsize=11 if m == "pure-proj" else 9.5,
                    fontweight="bold" if m == "pure-proj" else "normal", color=INK if on else MUTED, zorder=5, ha="right" if m == "pure-proj" else "left")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    ax.grid(axis="y", color="#d9d6cc", lw=.8); ax.set_axisbelow(True)
    ticks = list(range(-2, 10, 2)); ax.set_yticks([t for t in ticks if ylo < t < yhi]); ax.set_yticklabels([f"{10.0**-t:g} m" for t in ticks if ylo < t < yhi])
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_xlabel("Time per point, ns (mean of forward and inverse, log scale)", fontsize=11, fontweight="bold", color=INK)
    ax.set_ylabel("Max difference from PROJ default, m (log; floor 1 nm)", fontsize=11, fontweight="bold", color=INK)
    ax.set_title(title, fontsize=12, color=INK, pad=8)
fig.suptitle("Transverse Mercator (UTM 10N): accuracy vs speed, 1M points per run", fontsize=16, color=INK, y=0.985)
fig.text(.5, .925, "Core calls only, single thread, same points; PROJ 9.9.1 and pure-proj 0.2.0; AMD Threadripper 3960X. Upper-left is better.", ha="center", fontsize=10.5, color=INK)
fig.tight_layout(rect=(0, 0, 1, .91)); fig.savefig(sys.argv[1], dpi=150, facecolor=BG)
print({t: frontier({m: ((perf[(t, m)]["fwd_ns_per_pt"] + perf[(t, m)]["inv_ns_per_pt"]) / 2, -np.log10(max(err(t, files[m].format(t)) if m != "PROJ" else 0, FLOOR))) for m in names}) for t in ("utm10_inzone", "utm10_wide")})
