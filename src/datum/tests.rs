use super::*;

#[test]
fn cf_datum_and_ellipsoid_name_classifiers() {
    assert!(is_wgs84_like_datum_name(""));
    assert!(is_wgs84_like_datum_name("unknown"));
    assert!(is_wgs84_like_datum_name("unnamed"));
    assert!(is_wgs84_like_datum_name("WGS_1984"));
    assert!(is_wgs84_like_datum_name("North American Datum 1983"));
    assert!(is_wgs84_like_datum_name("ETRS89"));
    assert!(is_wgs84_like_datum_name("GDA2020"));
    assert!(is_wgs84_like_datum_name("PZ-90"));
    assert!(is_wgs84_like_datum_name("MAGNA-SIRGAS"));
    // CF-only aliases do not force WKT authority validation to treat them as Wgs84Like.
    assert!(is_wgs84_like_datum_name("GRS80"));
    assert_eq!(classify_datum_name("GRS80"), None);
    assert!(!is_wgs84_like_datum_name("North American Datum 1927"));
    assert!(!is_wgs84_like_datum_name("OSGB_1936"));
    assert!(!is_wgs84_like_datum_name("European Datum 1950"));
    assert!(!is_wgs84_like_datum_name("Unknown Historical Datum"));

    assert!(is_wgs84_like_ellipsoid_name(""));
    assert!(is_wgs84_like_ellipsoid_name("WGS 84"));
    assert!(is_wgs84_like_ellipsoid_name("GRS_1980"));
    assert!(is_wgs84_like_ellipsoid_name("GRS 80"));
    assert!(is_wgs84_like_ellipsoid_name("Normal Sphere"));
    assert!(!is_wgs84_like_ellipsoid_name("unknown"));
    assert!(!is_wgs84_like_ellipsoid_name("Clarke 1866"));
    assert!(!is_wgs84_like_ellipsoid_name("Bessel 1841"));
}

#[test]
fn cf_datum_gate_handles_sphere_endpoint_and_zero_towgs84() {
    let base = CfDatumDeclaration {
        horizontal_datum_name: None,
        reference_ellipsoid_name: None,
        has_numeric_ellipsoid: true,
        towgs84: None,
    };
    // CF sphere gate uses half-open `6.35e6..6.40e6`.
    assert!(
        resolve_cf_datum(Ellipsoid::sphere(6_371_229.0), base)
            .unwrap()
            .is_wgs84()
    );
    assert!(resolve_cf_datum(Ellipsoid::sphere(6_400_000.0), base).is_err());

    let sphere = resolve_cf_datum(
        Ellipsoid::sphere(6_371_000.0),
        CfDatumDeclaration {
            towgs84: Some(&[0.0; 3]),
            ..base
        },
    )
    .unwrap();
    let sphere = sphere.helmert().unwrap();
    let (lon, lat) = sphere.datum_to_wgs84_deg(0.0, 45.0);
    assert_eq!(lon, 0.0);
    assert!((lat - 45.192_315_024).abs() < 1e-9);

    // Zero towgs84 on a historical ellipsoid still produces a Helmert transform (ellipsoid shift).
    let clarke66 = Ellipsoid::new(6_378_206.4, 294.978_698_213_898_2);
    let shift = resolve_cf_datum(
        clarke66,
        CfDatumDeclaration {
            horizontal_datum_name: Some("NAD27"),
            reference_ellipsoid_name: Some("Clarke 1866"),
            towgs84: Some(&[0.0; 7]),
            ..base
        },
    )
    .unwrap();
    assert!(shift.helmert().is_some());

    // Zero towgs84 on WGS84 elides the shift.
    let elided = resolve_cf_datum(
        Ellipsoid::WGS84,
        CfDatumDeclaration {
            horizontal_datum_name: Some("WGS 84"),
            towgs84: Some(&[0.0; 3]),
            ..base
        },
    )
    .unwrap();
    assert!(elided.is_wgs84());
}

#[test]
fn datum_class_matches_unspecified_shifted_epsg_wildcard_without_accepting_wgs84() {
    // Unspecified shifted expected datum (`ShiftedEpsg(0)`) accepts any non-WGS84 shifted datum,
    // including specific shifted EPSG codes and named historical datums (e.g. regional NAD27).
    assert!(
        DatumClass::Known(ExpectedDatum::ShiftedEpsg(6230)).matches(ExpectedDatum::ShiftedEpsg(0))
    );
    assert!(DatumClass::Known(ExpectedDatum::Nad27).matches(ExpectedDatum::ShiftedEpsg(0)));
    assert!(DatumClass::Known(ExpectedDatum::Osgb36).matches(ExpectedDatum::ShiftedEpsg(0)));
    // Symmetric: an unrecorded shifted base geographic datum matches a specific shifted datum.
    assert!(
        DatumClass::Known(ExpectedDatum::ShiftedEpsg(0)).matches(ExpectedDatum::ShiftedEpsg(6230))
    );

    // WGS84-like declarations must still be rejected against any shifted expected datum.
    assert!(!DatumClass::Known(ExpectedDatum::Wgs84Like).matches(ExpectedDatum::ShiftedEpsg(0)));
    assert!(!DatumClass::Known(ExpectedDatum::Wgs84Like).matches(ExpectedDatum::ShiftedEpsg(6230)));
    assert!(!DatumClass::Known(ExpectedDatum::ShiftedEpsg(0)).matches(ExpectedDatum::Wgs84Like));

    // Distinct specific shifted datums must still be rejected when both codes/names are known.
    assert!(
        !DatumClass::Known(ExpectedDatum::ShiftedEpsg(6230))
            .matches(ExpectedDatum::ShiftedEpsg(6314))
    );
    assert!(!DatumClass::Known(ExpectedDatum::Nad27).matches(ExpectedDatum::ShiftedEpsg(6230)));
    assert!(!DatumClass::Known(ExpectedDatum::ShiftedEpsg(6230)).matches(ExpectedDatum::Nad27));
}

#[test]
fn helmert_and_cf_datum_reject_singular_or_non_positive_scale() {
    // ds = -1_000_000 ppm -> scale == 0.0 (singular); ds = -2_000_000 ppm -> scale == -1.0.
    for bad_ds in [-1_000_000.0, -2_000_000.0, f64::NAN, f64::INFINITY] {
        assert!(
            HelmertTransform::try_position_vector(Ellipsoid::WGS84, [0.0; 3], [0.0; 3], bad_ds)
                .is_none(),
            "try_position_vector must reject ds_ppm={bad_ds}"
        );
        let towgs84 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, bad_ds];
        let decl = CfDatumDeclaration {
            towgs84: Some(&towgs84),
            ..Default::default()
        };
        assert!(
            resolve_cf_datum(Ellipsoid::WGS84, decl).is_err(),
            "resolve_cf_datum must reject ds_ppm={bad_ds}"
        );
    }

    // Valid small scale shift still succeeds.
    assert!(
        HelmertTransform::try_position_vector(Ellipsoid::WGS84, [1.0, 2.0, 3.0], [0.0; 3], -20.5)
            .is_some()
    );
}
