# /// script
# dependencies = ["matplotlib"]
# ///
"""uv run --no-project --python 3.12 plot.py ../footprint.png  (reads results.json)"""
import json, sys, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

BG, INK, MUTED, GRID = "#faf8f2", "#1f1f2e", "#6b6b78", "#d9d6cc"
PP, PROJ_ONLY = "#7b4b94", "#d6d2c4"
LIB, DB, DEPS = "#2f6fa8", "#9fbcd8", "#c0752f"
r = json.load(open("results.json"))
MiB = 2 ** 20

# Projection formulas: EPSG method name -> plain-language row; variants of one formula are merged.
GROUPS = [
    ("Transverse Mercator (UTM, most national grids)", ["Transverse Mercator"]),
    ("Lambert conformal conic, 2 parallels (US state plane, France)", ["Lambert Conic Conformal (2SP)", "Lambert Conic Conformal (2SP Belgium)"]),
    ("Lambert conformal conic, 1 parallel", ["Lambert Conic Conformal (1SP)"]),
    ("Albers equal-area (continental US, Canada)", ["Albers Equal Area"]),
    ("Lambert azimuthal equal-area (EU-wide grids)", ["Lambert Azimuthal Equal Area", "Lambert Azimuthal Equal Area (Spherical)"]),
    ("Polar stereographic (Arctic, Antarctic)", ["Polar Stereographic (variant A)", "Polar Stereographic (variant B)"]),
    ("Oblique Mercator (Malaysia, Alaska, Switzerland)", ["Hotine Oblique Mercator (variant A)", "Hotine Oblique Mercator (variant B)"]),
    ("Oblique stereographic (Netherlands, Romania)", ["Oblique Stereographic"]),
    ("Mercator", ["Mercator (variant A)", "Mercator (variant B)", "Popular Visualisation Pseudo Mercator"]),
    ("Colombia urban grids", ["Colombia Urban"]),
    ("Cassini-Soldner (older national grids)", ["Cassini-Soldner"]),
    ("Transverse Mercator, south-up (southern Africa)", ["Transverse Mercator (South Orientated)"]),
    ("Lambert conformal conic, west-oriented", ["Lambert Conic Conformal (West Orientated)"]),
]
methods = r["epsg_projected_by_method"]
rows, used = [], set()
for label, names in GROUPS:
    got = [methods[n] for n in names if n in methods]; used.update(names)
    if got: rows.append((label, sum(g["pure_proj"] for g in got), sum(g["proj"] for g in got)))
rest = [v for k, v in methods.items() if k not in used]
rows.append((f"{len(rest)} rarer formulas", sum(v["pure_proj"] for v in rest), sum(v["proj"] for v in rest)))

KINDS = [("projected", "Flat map projections (UTM, state plane, ...)"), ("geographic 2D", "Latitude / longitude (WGS 84, NAD83, ...)"),
         ("geographic 3D", "Latitude / longitude + height"), ("geocentric", "Earth-centred XYZ"),
         ("vertical", "Height only (sea-level datums)"), ("compound", "Position + height combined")]
kinds = [(lbl, r["epsg_current_by_kind"][k]["pure_proj"], r["epsg_current_by_kind"][k]["proj"]) for k, lbl in KINDS]

fig = plt.figure(figsize=(13, 15.5), facecolor=BG)
gs = fig.add_gridspec(3, 1, height_ratios=[1.3, 3.2, 6.2], hspace=0.42, left=0.36, right=0.97, top=0.9, bottom=0.04)
def style(ax, title, sub):
    ax.set_facecolor(BG)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID); ax.tick_params(colors=INK, length=0, labelsize=10.5)
    ax.grid(axis="x", color=GRID, lw=.8); ax.set_axisbelow(True)
    top = ax.get_position().y1
    fig.text(.03, top + .03, title, fontsize=14, fontweight="bold", color=INK)
    fig.text(.03, top + .013, sub, fontsize=10.5, color=MUTED)

# 1. Size
ax = fig.add_subplot(gs[0]); b = r["bytes"]; p = b["proj"]
db, lib = p.pop("proj.db") / MiB, p.pop("libproj") / MiB; deps = sum(p.values()) / MiB; pp = b["pure_proj"] / MiB; total = db + lib + deps
ax.barh([1], [pp], color=PP, height=.55)
left = 0
for w, c, name in ((db, DB, "proj.db database"), (lib, LIB, "libproj"), (deps, DEPS, "libtiff etc.")):
    ax.barh([0], [w], left=left, color=c, height=.55, edgecolor=BG, linewidth=2)
    if w > 1.2: ax.text(left + w / 2, 0, f"{name}\n{w:.1f}", ha="center", va="center", fontsize=9.5, color="white" if c != DB else INK)
    left += w
ax.text(total + .2, 0, f"{total:.1f} MiB", va="center", fontsize=11, fontweight="bold", color=INK)
ax.text(pp + .2, 1, f"{pp:.2f} MiB, EPSG tables included  ({total / pp:.0f}x smaller)", va="center", fontsize=11, fontweight="bold", color=PP)
ax.set_yticks([0, 1], [f"PROJ {r['proj_version']}", "pure-proj"], fontsize=12); ax.set_xlim(0, total * 1.12)
ax.set_xlabel("MiB on disk", color=MUTED)
style(ax, "How much each one ships", "pure-proj: growth of a stripped release binary that links it. PROJ: what a pyproj wheel bundles; libtiff etc. = libtiff and its codecs; SQLite and libcurl come from the OS.")

def coverage(ax, data, pct):
    labels = [f"{l}\n{a:,} of {t:,}" + (f"  ({100 * a / t:.0f}%)" if pct else "") for l, a, t in data]
    y = range(len(data))[::-1]
    if pct:
        ax.barh(y, [100 * a / t for _, a, t in data], color=PP, height=.6)
        ax.barh(y, [100 - 100 * a / t for _, a, t in data], left=[100 * a / t for _, a, t in data], color=PROJ_ONLY, height=.6)
        ax.set_xlim(0, 100); ax.xaxis.set_major_formatter(matplotlib.ticker.PercentFormatter())
    else:
        ax.barh(y, [a for _, a, _ in data], color=PP, height=.6)
        ax.barh(y, [t - a for _, a, t in data], left=[a for _, a, _ in data], color=PROJ_ONLY, height=.6)
        ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.set_yticks(list(y), labels, fontsize=10.5); ax.set_ylim(-.6, len(data) - .4)

ax = fig.add_subplot(gs[1]); coverage(ax, kinds, pct=False); ax.set_xlabel("current EPSG codes", color=MUTED)
style(ax, "Which kinds of coordinate system each can read", "Each full bar is what PROJ knows; purple is the part pure-proj also resolves.")
ax.legend([plt.Rectangle((0, 0), 1, 1, color=c) for c in (PP, PROJ_ONLY)], ["pure-proj resolves it", "only PROJ"],
          loc="lower right", frameon=False, fontsize=11, labelcolor=INK)
ax = fig.add_subplot(gs[2]); coverage(ax, rows, pct=True); ax.set_xlabel("share of that formula's current EPSG codes pure-proj resolves", color=MUTED)
style(ax, "Map projections: which formulas pure-proj can do", "Each row is one projection formula and every EPSG code built on it; 100% means pure-proj resolves all of them.")

fig.suptitle("pure-proj vs PROJ: size and EPSG coverage", fontsize=18, fontweight="bold", color=INK, x=.03, ha="left", y=.985)
fig.text(.03, .953, f"PROJ {r['proj_version']} (EPSG {r['epsg_version']}); pure-proj resolves {r['pure_proj_epsg_codes']:,} EPSG codes, "
         f"{r['pure_proj_deprecated_codes_accepted']} of them deprecated and not counted below. {r['target']} release build.",
         fontsize=10.5, color=MUTED)
fig.savefig(sys.argv[1], dpi=130, facecolor=BG)
