"""Measure what pure-proj ships and which EPSG codes it resolves, against PROJ.

    uv run --no-project --python 3.12 measure.py --proj-db PATH/proj.db \
        --lib-dir PATH/pyproj/.dylibs > results.json

Builds rust/ (a probe that links pure-proj and a baseline that does not) and reports the
difference in stripped release binary size. Every code pure-proj resolves is classified with
proj.db; counts for PROJ include only current (non-deprecated) EPSG entries.
"""
import argparse, json, os, platform, sqlite3, subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--proj-db", required=True)
ap.add_argument("--lib-dir", required=True, help="folder of shared libraries shipped with PROJ (libproj and its dependencies)")
a = ap.parse_args()

env = dict(os.environ, RUSTFLAGS="")  # portable build, no target-cpu=native
subprocess.run(["cargo", "build", "--release", "--quiet"], cwd=HERE / "rust", env=env, check=True)
bins = HERE / "rust/target/release"
probe, baseline = (bins / "probe").stat().st_size, (bins / "baseline").stat().st_size
codes = [int(c) for c in subprocess.check_output([bins / "probe", "--codes"], text=True).split()]

db = sqlite3.connect(a.proj_db)
db.execute("create temp table pp(code text primary key)")
db.executemany("insert into pp values (?)", [(str(c),) for c in codes])
q = lambda sql: db.execute(sql).fetchall()
proj_version = q("select value from metadata where key = 'PROJ.VERSION'")
epsg_version = q("select value from metadata where key = 'EPSG.VERSION'")

kinds = {}
for kind, table, where in [
    ("projected", "projected_crs", ""),
    ("geographic 2D", "geodetic_crs", "and t.type = 'geographic 2D'"),
    ("geographic 3D", "geodetic_crs", "and t.type = 'geographic 3D'"),
    ("geocentric", "geodetic_crs", "and t.type = 'geocentric'"),
    ("vertical", "vertical_crs", ""),
    ("compound", "compound_crs", ""),
]:
    total, ours = q(f"select count(*), count(pp.code) from {table} t left join pp on pp.code = t.code "
                    f"where t.auth_name = 'EPSG' and t.deprecated = 0 {where}")[0]
    kinds[kind] = {"proj": total, "pure_proj": ours}

methods = {name: {"proj": n, "pure_proj": ours} for name, n, ours in q(
    "select c.method_name, count(*), count(pp.code) from projected_crs p "
    "join conversion c on c.auth_name = p.conversion_auth_name and c.code = p.conversion_code "
    "left join pp on pp.code = p.code where p.auth_name = 'EPSG' and p.deprecated = 0 "
    "group by c.method_name order by count(*) desc")}

all_crs = sum(q(f"select count(*) from {t}")[0][0] for t in ("projected_crs", "geodetic_crs", "vertical_crs", "compound_crs"))
deprecated_accepted = q("select count(*) from pp where code in (select code from projected_crs where auth_name='EPSG' and deprecated=1 "
                        "union select code from geodetic_crs where auth_name='EPSG' and deprecated=1)")[0][0]

print(json.dumps({
    "target": f"{platform.system()} {platform.machine()}",
    "proj_version": proj_version[0][0] if proj_version else None,
    "epsg_version": epsg_version[0][0] if epsg_version else None,
    "bytes": {
        "pure_proj": probe - baseline,
        "proj": {"proj.db": os.path.getsize(a.proj_db), **{f.name.split(".")[0]: f.stat().st_size for f in sorted(Path(a.lib_dir).iterdir()) if f.is_file()}},
    },
    "pure_proj_epsg_codes": len(codes),
    "pure_proj_deprecated_codes_accepted": deprecated_accepted,
    "proj_crs_all_authorities": all_crs,
    "epsg_current_by_kind": kinds,
    "epsg_projected_by_method": methods,
}, indent=1))
