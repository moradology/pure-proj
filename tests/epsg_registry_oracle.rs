//! Differential oracle verifying `pure-proj`'s EPSG registry boundaries against PROJ 9.8.1
//! (`pyproj 3.8.0`).
//!
//! Specifically guards against fabricated/nonexistent EPSG codes such as `EPSG:26723` (NAD27 UTM
//! stops at zone 22N = `EPSG:26722`, whereas NAD83 UTM extends to zone 23N = `EPSG:26923`), and
//! verifies cross-API consistency across `CrsModel::from_epsg`, `epsg_codes()`,
//! `CrsModel::from_user_str_with_authority`, and `DatumCode::of_crs_epsg`.

use pure_proj::grids::DatumCode;
use pure_proj::{CrsError, CrsModel, epsg_codes};

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }
}

#[test]
fn nad27_and_nad83_utm_registry_boundaries_match_proj_9_8_1() {
    let all_codes: Vec<u32> = epsg_codes().collect();

    // Every official NAD27 UTM zone (1N..=22N -> EPSG:26701..=26722) must resolve consistently.
    for zone in 1u32..=22 {
        let code = 26700 + zone;
        let model = CrsModel::from_epsg(code).unwrap_or_else(|e| panic!("EPSG:{code} failed: {e}"));
        assert!(
            all_codes.binary_search(&code).is_ok(),
            "epsg_codes() missing valid NAD27 UTM EPSG:{code}"
        );
        assert_eq!(
            DatumCode::of_crs_epsg(code),
            Some(DatumCode::NAD27),
            "DatumCode::of_crs_epsg({code}) must be NAD27"
        );
        let proj = format!("+proj=utm +zone={zone} +datum=NAD27");
        let (parsed, parsed_code) = CrsModel::from_user_str_with_authority(&proj)
            .unwrap_or_else(|e| panic!("from_user_str({proj:?}) failed: {e}"));
        assert_eq!(parsed_code, Some(code));
        assert_eq!(parsed, model);
    }

    // EPSG:26723 does NOT exist in the official EPSG registry (PROJ 9.8.1: crs not found).
    for invalid_nad27 in [26700u32, 26723, 26724] {
        assert_eq!(
            CrsModel::from_epsg(invalid_nad27),
            Err(CrsError::UnsupportedEpsg {
                code: invalid_nad27
            }),
            "nonexistent EPSG:{invalid_nad27} must be rejected by from_epsg"
        );
        assert!(
            all_codes.binary_search(&invalid_nad27).is_err(),
            "nonexistent EPSG:{invalid_nad27} must not appear in epsg_codes()"
        );
        assert_eq!(
            DatumCode::of_crs_epsg(invalid_nad27),
            None,
            "nonexistent EPSG:{invalid_nad27} must not map to a datum"
        );
        assert!(
            CrsModel::from_user_str(&format!("EPSG:{invalid_nad27}")).is_err(),
            "nonexistent EPSG:{invalid_nad27} must be rejected by from_user_str"
        );
    }
    for invalid_zone in [0u32, 23, 24] {
        let proj = format!("+proj=utm +zone={invalid_zone} +datum=NAD27");
        assert!(
            CrsModel::from_user_str(&proj).is_err(),
            "NAD27 UTM zone {invalid_zone} has no EPSG code and must be rejected"
        );
    }

    // NAD83 UTM zones 1N..=23N (EPSG:26901..=26923) all exist in EPSG.
    for zone in 1u32..=23 {
        let code = 26900 + zone;
        let model = CrsModel::from_epsg(code).unwrap_or_else(|e| panic!("EPSG:{code} failed: {e}"));
        assert!(
            all_codes.binary_search(&code).is_ok(),
            "epsg_codes() missing valid NAD83 UTM EPSG:{code}"
        );
        let proj = format!("+proj=utm +zone={zone} +datum=NAD83");
        let (parsed, parsed_code) = CrsModel::from_user_str_with_authority(&proj)
            .unwrap_or_else(|e| panic!("from_user_str({proj:?}) failed: {e}"));
        assert_eq!(parsed_code, Some(code));
        assert_eq!(parsed, model);
    }
    for invalid_nad83 in [26900u32, 26924] {
        assert_eq!(
            CrsModel::from_epsg(invalid_nad83),
            Err(CrsError::UnsupportedEpsg {
                code: invalid_nad83
            })
        );
        assert!(all_codes.binary_search(&invalid_nad83).is_err());
    }

    // Pinned PROJ 9.8.1 reference points for boundary zones (Helmert 3-param NAD27 -> WGS84
    // matches PROJ's default NAD27 transform within 25 m; NAD83 matches to < 1 mm).
    let ref_cases: &[(u32, f64, f64, f64, f64, f64)] = &[
        (
            26701,
            -177.0,
            52.0,
            500_151.836_448,
            5_760_954.656_476,
            25.0,
        ),
        (
            26710,
            -123.0,
            40.0,
            500_093.269_429,
            4_427_564.362_969,
            25.0,
        ),
        (26722, -51.0, 47.0, 499_908.375_630, 5_204_961.020_471, 25.0),
        (26923, -45.0, 47.0, 500_000.000_000, 5_205_164.110_031, 0.01),
    ];
    for &(code, lon, lat, exp_x, exp_y, tol_m) in ref_cases {
        let m = CrsModel::from_epsg(code).unwrap();
        let (x, y) = m.from_lonlat_deg_raw(lon, lat);
        let err = (x - exp_x).hypot(y - exp_y);
        assert!(
            err < tol_m,
            "EPSG:{code} ({lon},{lat}): got ({x},{y}) vs PROJ 9.8.1 ({exp_x},{exp_y}), err={err} m"
        );
    }
}

#[test]
fn epsg_codes_list_is_sorted_unique_resolvable_and_hole_free() {
    let codes: Vec<u32> = epsg_codes().collect();
    assert!(!codes.is_empty());
    for pair in codes.windows(2) {
        assert!(
            pair[0] < pair[1],
            "epsg_codes() not strictly increasing: {pair:?}"
        );
    }
    for &c in &codes {
        assert!(
            CrsModel::from_epsg(c).is_ok(),
            "epsg_codes() yielded unresolvable EPSG:{c}"
        );
    }
    // PROJ 9.8.1-verified non-EPSG registry holes adjacent to contiguous ranges in pure-proj
    // (plus legacy non-EPSG alias 900913, which epsg_codes() intentionally omits).
    let holes = [
        26700u32, 26723, 26724, 26900, 26924, 28347, 28359, 7860, 32762, 900913,
    ];
    for hole in holes {
        assert!(
            codes.binary_search(&hole).is_err(),
            "known non-EPSG hole {hole} must not appear in epsg_codes()"
        );
    }

    // Deterministic round-trip sweep across all 22 NAD27 + 23 NAD83 UTM zones (seed = 2026_1213_1712).
    let mut rng = SplitMix64(2026_1213_1712);
    for zone in 1u32..=22 {
        let code = 26700 + zone;
        let m = CrsModel::from_epsg(code).unwrap();
        let cm = -183.0 + 6.0 * f64::from(zone);
        let lon = cm + (rng.next_f64() - 0.5) * 4.0;
        let lat = 25.0 + rng.next_f64() * 35.0;
        let (x, y) = m.from_lonlat_deg_raw(lon, lat);
        let (rlon, rlat) = m.to_lonlat_deg_raw(x, y);
        assert!(
            (rlon - lon).abs() < 1e-6 && (rlat - lat).abs() < 1e-6,
            "EPSG:{code}"
        );
    }
    for zone in 1u32..=23 {
        let code = 26900 + zone;
        let m = CrsModel::from_epsg(code).unwrap();
        let cm = -183.0 + 6.0 * f64::from(zone);
        let lon = cm + (rng.next_f64() - 0.5) * 4.0;
        let lat = 25.0 + rng.next_f64() * 35.0;
        let (x, y) = m.from_lonlat_deg_raw(lon, lat);
        let (rlon, rlat) = m.to_lonlat_deg_raw(x, y);
        assert!(
            (rlon - lon).abs() < 1e-6 && (rlat - lat).abs() < 1e-6,
            "EPSG:{code}"
        );
    }
}
