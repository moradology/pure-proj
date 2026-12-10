# /// script
# requires-python = ">=3.10"
# dependencies = ["pyproj==3.8.0"]
# ///
"""Generate tests/data/oracle_transform.tsv from libproj (via pyproj).

Pinned reference: pyproj 3.8.0 -> PROJ 9.8.1, EPSG database v12.029.
Run:  uv run scripts/gen_oracle_fixtures.py > tests/data/oracle_transform.tsv

Each CRS pair uses proj_create_crs_to_crs + always_xy (proj_normalize_for_visualization),
with network and grids disabled so output is reproducible. Forward and inverse are
generated independently: the inverse rows feed PROJ's own dst->src pipeline with
projected inputs, they are not the round trip of the forward rows.

Row format (tab separated):
  fwd|inv  src  dst  tol_m  x  y  ox  oy      (oy/ox = PROJ result; "err" = PROJ rejects)
"""
import sys

import pyproj
from pyproj import Transformer
from pyproj.network import set_network_enabled

set_network_enabled(False)

# (src, dst, tolerance in metres). Core rows sample inside the area of use of the
# projected CRS (shrunk 3%), where both implementations are specified to be accurate.
# LAEA/Lambert iterative inverses and the Helmert/ballpark datum steps get looser bounds.
PAIRS = [
    (4326, 3857, 1e-3),
    (4326, 3395, 1e-3),
    (4326, 32633, 1e-3),
    (4326, 32611, 1e-3),
    (4326, 32760, 1e-3),
    (4326, 3035, 5e-3),
    (4326, 2154, 1e-3),
    (4326, 5070, 1e-3),
    (4326, 3413, 1e-3),
    (4326, 3031, 1e-3),
    (4326, 3338, 2.0),  # NAD83 datum: PROJ picks area-specific sub-metre shifts
    (4326, 2193, 1e-3),
    (4326, 6933, 5e-3),
    (4326, 3978, 1e-3),
    (3857, 32633, 1e-3),
    (3035, 2154, 5e-3),
    (4258, 3035, 5e-3),
    (4269, 4326, 2.0),  # NAD83 -> WGS84: PROJ applies a sub-metre shift, pure-proj treats as identity
]

# Edge matrix. "edge-" rows: pure-proj may reject (documented domain guards), but if it
# answers it must agree with PROJ within tolerance.
EDGE_LON = [-180.0, -179.999999, 179.999999, 180.0, 181.0, 270.0, 359.0, 360.0, 375.0]
EDGE_LAT = [-89.999999, -85.0, 0.0, 85.0, 89.999999]
POLES = [(0.0, 90.0), (0.0, -90.0), (180.0, 90.0), (-180.0, -90.0), (45.0, 90.0)]
# Zones that straddle the antimeridian (central meridians -177 / 177).
EDGE_PAIRS = [(4326, 3857), (4326, 3395), (4326, 32601), (4326, 32660), (4326, 32633),
              (4326, 3413), (4326, 3031), (4326, 4326), (3857, 4326)]


def fmt(v):
    return repr(float(v))


def ok_pair(vals):
    # Outputs beyond ~1e12 m are antipodal-singularity noise, not a meaningful answer.
    return all(abs(v) < 1e12 for v in vals)


def row(out, kind, src, dst, tol, x, y, t):
    try:
        ox, oy = t.transform(x, y, errcheck=True)
        good = ok_pair((ox, oy))
    except Exception:
        good = False
    res = f"{fmt(ox)}\t{fmt(oy)}" if good else "err\terr"
    out.write(f"{kind}\t{src}\t{dst}\t{tol}\t{fmt(x)}\t{fmt(y)}\t{res}\n")


def area(code):
    a = pyproj.CRS.from_epsg(code).area_of_use
    if a is None:
        return None
    w, s_, e, n = a.west, a.south, a.east, a.north
    if w > e:  # crosses the antimeridian
        e += 360.0
    dw, dh = (e - w) * 0.03, (n - s_) * 0.03
    return w + dw, s_ + dh, e - dw, n - dh


def main():
    out = sys.stdout
    out.write(f"# pyproj {pyproj.__version__} / PROJ {pyproj.proj_version_str} / "
              f"EPSG {pyproj.database.get_database_metadata('EPSG.VERSION')}\n")
    for src, dst, tol in PAIRS:
        fwd = Transformer.from_crs(src, dst, always_xy=True)
        inv = Transformer.from_crs(dst, src, always_xy=True)
        geo_in = Transformer.from_crs(4326, src, always_xy=True)
        geo_dst = Transformer.from_crs(4326, dst, always_xy=True)
        # Sample inside the smaller area of use (so 3857 -> UTM samples the UTM zone).
        boxes = [b for b in (area(src), area(dst)) if b is not None]
        box = min(boxes, key=lambda b: (b[2] - b[0]) * (b[3] - b[1])) if boxes else None
        if box is None:
            continue
        w, s_, e, n = box
        n = min(n, 89.0)
        s_ = max(s_, -89.0)
        N = 12
        for i in range(N):
            for j in range(N):
                lon = w + (e - w) * i / (N - 1)
                lat = s_ + (n - s_) * j / (N - 1)
                if lon > 180.0:
                    lon -= 360.0
                x, y = geo_in.transform(lon, lat)
                if ok_pair((x, y)):
                    row(out, "fwd", src, dst, tol, x, y, fwd)
                # Inverse: PROJ's dst->src on an offset projected input.
                px, py = geo_dst.transform(lon + 0.0123, lat + 0.0071)
                if ok_pair((px, py)):
                    row(out, "inv", src, dst, tol, px, py, inv)
    for src, dst in EDGE_PAIRS:
        fwd = Transformer.from_crs(src, dst, always_xy=True)
        geo_in = Transformer.from_crs(4326, src, always_xy=True)
        pts = [(lo, la) for lo in EDGE_LON for la in EDGE_LAT] + POLES
        for lon, lat in pts:
            if src == 4326:
                x, y = lon, lat
            else:
                try:
                    x, y = geo_in.transform(lon, lat, errcheck=True)
                except Exception:
                    continue
                if not ok_pair((x, y)):
                    continue
            row(out, "edge-fwd", src, dst, 1e-3 if dst != 4326 else 1e-4, x, y, fwd)


if __name__ == "__main__":
    main()
