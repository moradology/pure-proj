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
