# /// script
# dependencies = ["numpy"]
# ///
import struct, numpy as np
rng = np.random.default_rng(7)
N = 1_000_000
# (name, src_epsg, dst_epsg, lon_range, lat_range)   same-datum pairs, so only projection math is compared
tasks = [
    ("webmerc",      4326, 3857,  (-180, 180), (-85, 85)),
    ("utm10_inzone", 4326, 32610, (-126, -120), (0, 84)),
    ("utm10_wide",   4326, 32610, (-153, -93), (-80, 84)),      # up to +-30 deg from the central meridian
    ("laea_3035",    4258, 3035,  (-35, 45), (25, 72)),
    ("lcc_2154",     4171, 2154,  (-5, 10), (41, 52)),
    ("albers_5070",  4269, 5070,  (-125, -66), (24, 50)),
    ("polar_3031",   4326, 3031,  (-180, 180), (-90, -55)),
]
import os; os.makedirs("work", exist_ok=True)
with open("work/points.bin", "wb") as f:
    f.write(struct.pack("<I", len(tasks)))
    for name, s, d, lo, la in tasks:
        xy = np.empty((N, 2)); xy[:, 0] = rng.uniform(*lo, N); xy[:, 1] = rng.uniform(*la, N)
        f.write(struct.pack("<III", s, d, N)); f.write(xy.astype("<f8").tobytes())
with open("work/tasks.txt", "w") as f:
    for t in tasks: f.write(f"{t[0]} {t[1]} {t[2]}\n")
print("wrote", len(tasks), "tasks x", N)
