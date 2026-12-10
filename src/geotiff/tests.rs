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
