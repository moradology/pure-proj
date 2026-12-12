"""Measure a raster-only consumer and verify feature unification.

Run python3 benchmarks/vocabulary.py with the wasm32-unknown-unknown target.
All generated manifests and build products live under a temporary directory.
"""

import gzip
import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WASM = "wasm32-unknown-unknown"
NATIVE = (
    subprocess.check_output(["rustc", "-vV"], text=True)
    .split("host: ")[1]
    .splitlines()[0]
)
MODES = ["default", "base", "prototype"]
CONSUMER = """
use spatial::{Affine2D, Bounds, tiles, geotiff::GeoKeys, sensor::{RpcCoeffs, fit_gcps}};

// Keep inputs and complete results live without linking benchmark machinery.
#[unsafe(no_mangle)]
pub fn tile(z: u8, x: u32, y: u32, region: Bounds) -> Option<(bool, f64)> {
    let xyz = tiles::TileCoord::new(z, x, y)?;
    Some((region.intersects(tiles::tile_bounds_3857(xyz)), tiles::tile_ground_dxy_3857(xyz, 256).0))
}

#[unsafe(no_mangle)]
pub fn georef(keys: &GeoKeys, points: &[f64], camera: &RpcCoeffs) -> Option<Affine2D> {
    fit_gcps(points, keys.raster_type == Some(2)).ok().map(|fit| *fit.affine())
        .or_else(|| camera.nominal_tangent_affine())
}
"""
CHECK = """
fn main() {
    let points = [0.,0.,0.,10.,30.,0., 2.,0.,0.,14.,28.,0., 0.,2.,0.,12.,24.,0.];
    let fit = spatial::sensor::fit_gcps(&points, true).unwrap();
    let (x, y) = fit.affine().forward(0.5, 0.5);
    assert!((x - 10.).abs() < 1e-10 && (y - 30.).abs() < 1e-10);
    assert!(spatial::sensor::fit_gcps(&[0.; 18], false).is_err());
    assert_eq!(spatial::tiles::TileCoord::new(0, 0, 0).unwrap().z(), 0);
    // FEATURE_CHECKS
}
"""


def package(root, name, deps, source, kind="rlib"):
    root.mkdir()
    (root / "Cargo.toml").write_text(f"""[package]
name = "{name}"
version = "0.1.0"
edition = "2024"
[lib]
path = "lib.rs"
crate-type = ["{kind}"]
[profile.release]
strip = true
lto = true
[dependencies]
{deps}
""")
    (root / "lib.rs").write_text(source)


def prepare(base):
    # Model a vocabulary package using the actual sensor, bounds and tile code.
    # CRS-dependent helpers are deliberately outside this prototype.
    proto = base / "prototype-lib"
    sensor = json.dumps(str(ROOT / "sensor"))
    package(
        proto,
        "vocabulary",
        f'pure-proj-sensor = {{ path = {sensor}, features = ["std"] }}',
        """pub use pure_proj_sensor::absolute::Affine2D;
pub mod sensor { pub use pure_proj_sensor::absolute::*; }
pub mod geotiff { pure_proj_sensor::define_geo_keys!(String); }
mod vocab;
pub use vocab::{Bounds, LonSpan};
pub mod tiles;
""",
    )
    vocab = (ROOT / "src/vocab.rs").read_text()
    (proto / "vocab.rs").write_text(
        vocab[: vocab.index('#[cfg(feature = "geo-types")]')]
    )
    tiles = (ROOT / "src/tiles.rs").read_text()
    tiles = tiles[: tiles.index("/// Map Web Mercator metres")].replace(
        "use crate::{Bounds, CrsModel};", "use crate::Bounds;"
    )
    (proto / "tiles.rs").write_text(tiles)
    for mode in MODES:
        path = proto if mode == "prototype" else ROOT
        name = "vocabulary" if mode == "prototype" else "pure-proj"
        defaults = str(mode == "default").lower()
        dep = f'spatial = {{ package = "{name}", path = {json.dumps(str(path))}, default-features = {defaults} }}'
        package(base / mode, "raster_probe", dep, CONSUMER, "cdylib")


def cargo(cwd, *args):
    subprocess.run(["cargo", *args], cwd=cwd, check=True)


def measure(base, target, mode, rep):
    root = base / mode
    out = base / f"build-{target}-{mode}-{rep}"
    start = time.monotonic()
    cargo(
        root, "build", "--release", "--offline", "--target", target, "--target-dir", out
    )
    elapsed = time.monotonic() - start
    release = out / target / "release"
    if target == WASM:
        artifact = "raster_probe.wasm"
    elif sys.platform == "win32":
        artifact = "raster_probe.dll"
    else:
        artifact = "libraster_probe" + (".dylib" if sys.platform == "darwin" else ".so")
    data = (release / artifact).read_bytes()
    archives = sum(p.stat().st_size for p in (release / "deps").glob("*.rlib"))
    return elapsed, archives, len(data), len(gzip.compress(data, mtime=0))


def verify(base):
    for mode in MODES:
        root = base / mode
        (root / "src").mkdir()
        for mixed in [False, True]:
            # A second dependent enables pure-proj defaults on the same source.
            if mixed:
                dep = f"pure-proj = {{ path = {json.dumps(str(ROOT))} }}"
                package(base / ("peer-" + mode), "peer", dep, "pub use pure_proj::*;")
                with (root / "Cargo.toml").open("a") as f:
                    print(f'peer = {{ path = "../peer-{mode}" }}', file=f)
            checks = []
            if mode != "prototype":
                extended = str(mixed or mode == "default").lower()
                checks.extend(
                    [
                        "assert!(spatial::CrsModel::from_epsg(4326).is_ok());",
                        f"assert_eq!(spatial::CrsModel::from_epsg(2006).is_ok(), {extended});",
                    ]
                )
            if mixed:
                checks.extend(
                    [
                        "let _: &peer::Affine2D = fit.affine();",
                        "assert!(peer::CrsModel::from_epsg(2006).is_ok());",
                    ]
                )
            src = CHECK.replace("// FEATURE_CHECKS", "\n    ".join(checks))
            (root / "src/main.rs").write_text(src)
            cargo(root, "run", "--offline", "--quiet", "--bin", "raster_probe")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        os.environ["CARGO_TARGET_DIR"] = str(base / "check")
        prepare(base)
        for mode in MODES:
            cargo(base / mode, "fetch", "--target", NATIVE)
        for target in [NATIVE, WASM]:
            results = {mode: [] for mode in MODES}
            for i in range(3):
                for mode in MODES[i:] + MODES[:i]:
                    sample = measure(base, target, mode, i)
                    print("sample", target, mode, *sample, flush=True)
                    results[mode].append(sample)
            for mode, values in results.items():
                print(
                    "median",
                    target,
                    mode,
                    *map(statistics.median, zip(*values)),
                    flush=True,
                )
        verify(base)
        print("feature checks passed")
