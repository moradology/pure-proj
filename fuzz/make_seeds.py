#!/usr/bin/env python3
"""Regenerate fuzz/seeds/* from the crate's unit-test fixtures.

Every raw-string WKT literal (r#"..."#) in src/**/tests.rs and every PROJJSON
file in fuzz/projjson_fixtures/ is written as a seed prefixed with a 0x00 mode
byte (the "raw text" mode of each fuzz target).

Usage: python3 fuzz/make_seeds.py   (from the repository root)
"""
import hashlib
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
SEEDS = ROOT / "fuzz" / "seeds"
WKT_ROOTS = ("PROJCS", "GEOGCS", "PROJCRS", "GEOGCRS", "BOUNDCRS", "COMPD_CS", "GEODCRS")


def write(target: str, payload: bytes) -> None:
    out = SEEDS / target
    out.mkdir(parents=True, exist_ok=True)
    name = hashlib.sha1(payload).hexdigest()[:16]
    (out / name).write_bytes(b"\x00" + payload)


def main() -> None:
    n = 0
    for path in sorted((ROOT / "src").rglob("tests.rs")):
        text = path.read_text()
        for m in re.finditer(r'r#"(.*?)"#', text, re.S):
            lit = m.group(1).strip()
            if lit.upper().startswith(WKT_ROOTS):
                write("wkt_crs", lit.encode())
                n += 1
    m = 0
    for path in sorted((ROOT / "fuzz" / "projjson_fixtures").glob("*.json")):
        write("projjson_crs", path.read_bytes())
        m += 1
    print(f"wrote {n} wkt_crs and {m} projjson_crs seeds")


if __name__ == "__main__":
    main()
