//! Differential oracle: `pure-proj` against libproj.
//!
//! `data/oracle_transform.tsv` is generated offline by `scripts/gen_oracle_fixtures.py`
//! (pyproj 3.8.0 -> PROJ 9.8.1, EPSG database v12.029, always_xy i.e.
//! `proj_normalize_for_visualization`, no network/grids). Normal CI replays the checked-in
//! fixture; the `oracle` workflow regenerates it and fails on any diff.
//!
//! Forward rows compare `src(lon/lat-ish) -> dst`; inverse rows feed PROJ's own
//! `dst -> src` output for independent projected inputs, so the two directions are
//! checked separately rather than as a round trip. Edge-case matrix: longitude ±180 and
//! 0-360 domains, latitude ±(90 - eps), poles, antimeridian.

use pure_proj::CrsModel;
use pure_proj::wkt::DeclaredCrs;

const FIXTURE: &str = include_str!("data/oracle_transform.tsv");

/// Metres represented by one unit of `crs`'s axes at the given latitude.
fn metres_per_unit(crs: &CrsModel, lat_deg: f64) -> f64 {
    if crs.is_geographic() {
        111_320.0 * lat_deg.to_radians().cos().abs().max(1e-3)
    } else {
        crs.linear_unit().metres()
    }
}

fn load(code: u32) -> Option<CrsModel> {
    match CrsModel::from_epsg(code) {
        Ok(crs) => Some(crs),
        Err(_) if !cfg!(feature = "epsg-extended") => None,
        Err(e) => panic!("EPSG:{code} not supported: {e}"),
    }
}

#[test]
fn transforms_match_libproj() {
    let (mut checked, mut rejected) = (0, 0);
    let mut failures = Vec::new();
    for line in FIXTURE.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let (row_kind, src, dst, tol) = (f[0], f[1].parse().unwrap(), f[2].parse().unwrap(), f[3]);
        let tol_m: f64 = tol.parse().unwrap();
        // "edge-" rows: pure-proj may reject (documented domain guards) but must not
        // disagree when it answers.
        let (edge, kind) = match row_kind.strip_prefix("edge-") {
            Some(k) => (true, k),
            None => (false, row_kind),
        };
        let (Some(src_crs), Some(dst_crs)) = (load(src), load(dst)) else {
            continue;
        };
        let (x, y): (f64, f64) = (f[4].parse().unwrap(), f[5].parse().unwrap());
        let (from, to, to_crs) = match kind {
            "fwd" => (&src_crs, &dst_crs, &dst_crs),
            "inv" => (&dst_crs, &src_crs, &src_crs),
            k => panic!("bad row kind {k}"),
        };
        let got = from.transformer_to(to).point(x, y);
        let label = format!("{kind} {src}->{dst} ({x}, {y})");
        if f[6] == "err" {
            if let (Ok(p), false) = (got, edge) {
                failures.push(format!("{label}: PROJ rejects, pure-proj gave {p:?}"));
            }
            rejected += 1;
            continue;
        }
        let (ox, oy): (f64, f64) = (f[6].parse().unwrap(), f[7].parse().unwrap());
        let Ok((gx, gy)) = got else {
            if edge {
                rejected += 1;
                continue;
            }
            failures.push(format!(
                "{label}: pure-proj rejected, PROJ gave ({ox}, {oy})"
            ));
            continue;
        };
        let mut dx = gx - ox;
        if to_crs.is_geographic() {
            dx = (dx + 540.0).rem_euclid(360.0) - 180.0;
        }
        let err_m = dx.hypot(gy - oy) * metres_per_unit(to_crs, oy);
        if err_m > tol_m || !err_m.is_finite() {
            failures.push(format!(
                "{label}: got ({gx}, {gy}), PROJ ({ox}, {oy}), off {err_m} m (tol {tol_m})"
            ));
        }
        checked += 1;
    }
    assert!(checked > 3000, "only {checked} rows compared");
    assert!(
        failures.is_empty(),
        "{} discrepancies ({checked} ok, {rejected} agreed rejections):\n{}",
        failures.len(),
        failures
            .iter()
            .take(40)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn epsg_codes_beyond_u16_are_rejected_not_truncated() {
    // 65536 would alias EPSG:0 and 69633 would alias 4097 under a lossy cast.
    for code in [65_536, 70_000, 69_633, 4_294_967_295] {
        assert!(CrsModel::from_epsg(code).is_err(), "EPSG:{code}");
    }
}

fn utm_wkt(unit: &str) -> String {
    format!(
        r#"PROJCS["t",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],
PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",15],PARAMETER["scale_factor",0.9996],
PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["u",{unit}]]"#
    )
}

#[test]
fn nonpositive_or_odd_unit_factors_are_rejected() {
    assert!(DeclaredCrs::from_wkt(&utm_wkt("1")).is_ok());
    for bad in ["0", "-1", "-0.3048", "NaN", "inf", "1e999"] {
        assert!(
            DeclaredCrs::from_wkt(&utm_wkt(bad)).is_err(),
            "unit factor {bad} must be rejected"
        );
    }
}

/// Exercise the extracted tile helpers directly. The engine can use its own
/// projection fast paths, so its transform comparison alone is insufficient.
#[test]
fn core_mercator_matches_libproj_in_both_directions() {
    use pure_proj_core::tiles::{lonlat_deg_to_mercator_checked, mercator_to_lonlat_deg};

    let (mut forward, mut inverse) = (0, 0);
    for line in FIXTURE.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<_> = line.split('\t').collect();
        let [kind @ ("fwd" | "inv"), "4326", "3857", tol, x, y, ox, oy] = fields[..] else {
            continue;
        };
        let parse = |s: &str| s.parse::<f64>().unwrap();
        let (x, y) = (parse(x), parse(y));
        let (ox, oy) = (parse(ox), parse(oy));
        let err_m = if kind == "fwd" {
            forward += 1;
            let (mx, my) = lonlat_deg_to_mercator_checked(x, y).unwrap();
            (mx - ox).hypot(my - oy)
        } else {
            inverse += 1;
            let (lon, lat) = mercator_to_lonlat_deg(x, y);
            ((lon - ox) * oy.to_radians().cos()).hypot(lat - oy) * 111_320.0
        };
        assert!(err_m <= parse(tol), "{line}: off by {err_m} metres");
    }
    assert!(
        forward >= 144 && inverse >= 144,
        "compared {forward} forward and {inverse} inverse points"
    );
}
