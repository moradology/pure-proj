use super::*;

#[test]
fn wgs84_like_gcs_is_strictly_sorted_and_geographic_epsg_lookup_works() {
    for pair in WGS84_LIKE_GCS.windows(2) {
        assert!(
            pair[0] < pair[1],
            "WGS84_LIKE_GCS not strictly sorted at {pair:?}"
        );
    }
    // WGS84, first/last table entries, common datums, and datum-shifted geographic CRSes
    for code in [
        4326,
        4979,
        u32::from(WGS84_LIKE_GCS[0]),
        u32::from(*WGS84_LIKE_GCS.last().unwrap()),
        4269,
        4258,
        4149,
        4150,
        4267,
        4277,
        4289,
    ] {
        assert!(
            is_geographic_epsg(code),
            "expected EPSG:{code} to be geographic"
        );
    }
    // Projected or unknown codes
    for code in [0, 3857, 32610, 32718, 2154, u32::from(u16::MAX), u32::MAX] {
        assert!(
            !is_geographic_epsg(code),
            "expected EPSG:{code} not to be geographic"
        );
    }
}

#[test]
fn shifted_gcs_respects_epsg_extended_feature() {
    let expected = cfg!(feature = "epsg-extended");
    assert_eq!(is_geographic_epsg(4121), expected);
    assert_eq!(CrsModel::from_epsg(4121).is_ok(), expected);
}

#[test]
fn ct_mercator_validates_nat_origin_lat_before_filtering() {
    let make_merc = |std_parallel_1: Option<f64>, nat_origin_lat: Option<f64>| {
        let mut gk = GeoKeys::default();
        gk.model_type = Some(1);
        gk.geographic_type = Some(4326);
        gk.projected_cs_type = Some(32767);
        gk.proj_coord_trans = Some(7);
        gk.proj_linear_units = Some(9001);
        gk.std_parallel_1 = std_parallel_1;
        gk.nat_origin_lat = nat_origin_lat;
        gk
    };

    // Non-finite and pole/out-of-range nat_origin_lat must be rejected rather than filtered to 1SP.
    for bad in [
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        90.0,
        -90.0,
        95.0,
    ] {
        let err = CrsModel::from_geokeys(&make_merc(None, Some(bad))).unwrap_err();
        assert!(
            err.to_string().contains("latitude of natural origin"),
            "expected nat_origin_lat rejection for {bad}, got {err}"
        );
        let err_with_sp1 = CrsModel::from_geokeys(&make_merc(Some(30.0), Some(bad))).unwrap_err();
        assert!(
            err_with_sp1
                .to_string()
                .contains("latitude of natural origin"),
            "expected nat_origin_lat rejection with std_parallel_1 for {bad}, got {err_with_sp1}"
        );
    }

    // Valid 0.0 selects Merc1sp; non-zero selects Merc2sp; explicit std_parallel_1 takes precedence.
    let m1sp = CrsModel::from_geokeys(&make_merc(None, Some(0.0))).unwrap();
    let m2sp_from_nat = CrsModel::from_geokeys(&make_merc(None, Some(60.0))).unwrap();
    let m2sp_from_sp1 = CrsModel::from_geokeys(&make_merc(Some(60.0), Some(0.0))).unwrap();

    let wgs84 = CrsModel::from_epsg(4326).unwrap();
    let (x_1sp, y_1sp) = wgs84.transformer_to(&m1sp).point(1.0, 0.0).unwrap();
    let (x_2sp, y_2sp) = wgs84
        .transformer_to(&m2sp_from_nat)
        .point(1.0, 0.0)
        .unwrap();
    let (x_sp1, y_sp1) = wgs84
        .transformer_to(&m2sp_from_sp1)
        .point(1.0, 0.0)
        .unwrap();
    assert!(y_1sp.abs() < 1e-9 && y_2sp.abs() < 1e-9 && y_sp1.abs() < 1e-9);
    assert!((x_2sp - x_sp1).abs() < 1e-9);
    // At lat_ts = 60°, k0 ≈ cos(60°) ≈ 0.501 (ellipsoidal), so x_2sp is roughly half of x_1sp.
    assert!(
        x_2sp > 0.49 * x_1sp && x_2sp < 0.51 * x_1sp,
        "x_1sp={x_1sp}, x_2sp={x_2sp}"
    );
}

#[test]
fn epsg_29702_accepts_grad_angular_units_and_paris_pm_in_grads() {
    let mut keys = GeoKeys::default();
    keys.model_type = Some(1);
    keys.projected_cs_type = Some(29702);
    keys.proj_linear_units = Some(9001);
    keys.geog_angular_units = Some(9105); // grad (EPSG:4810 base CRS)
    keys.prime_meridian = Some(8903); // Paris
    keys.prime_meridian_long = Some(2.596_921_3); // Paris in grads
    assert_eq!(CrsModel::from_geokeys(&keys).unwrap().epsg(), Some(29702));

    // Degree-valued PM longitude under grad angular units must be rejected.
    keys.prime_meridian_long = Some(2.337_229_17);
    assert!(CrsModel::from_geokeys(&keys).is_err());

    // Grad angular units on a degree-based CRS must remain rejected.
    let mut utm = GeoKeys::default();
    utm.model_type = Some(1);
    utm.projected_cs_type = Some(32610);
    utm.geog_angular_units = Some(9105);
    assert!(CrsModel::from_geokeys(&utm).is_err());
}
