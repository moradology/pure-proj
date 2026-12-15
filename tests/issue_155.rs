use pure_proj::{Bounds, CrsModel, Transformer};

#[test]
fn polar_laea_quadrant_and_inverse_pole() {
    // PROJ reference at longitude 0, between the edge samples.
    for (code, sign) in [(6931, 1.0), (6932, -1.0)] {
        let tr = Transformer::from_epsg(4326, code).unwrap();
        let mid = sign * 75.0;
        let b = tr
            .bounds(Bounds::new(-50.0, mid - 5.0, 90.0, mid + 5.0))
            .unwrap();
        let y = if sign > 0.0 { b.min_y } else { b.max_y };
        assert!((y + sign * 2_221_670.887_496).abs() < 1e-4, "{code}: {b:?}");
        let inv = tr
            .inverse()
            .bounds(Bounds::new(-50000., -30000., 90000., 70000.))
            .unwrap();
        assert_eq!((inv.min_x, inv.max_x), (-180., 180.));
        assert_eq!(if sign > 0.0 { inv.max_y } else { inv.min_y }, sign * 90.);
    }
}

#[test]
fn krovak_method_names() {
    for name in [
        "Krovak Modified",
        "Krovak Modified (North Orientated)",
        "Krovak_Modified",
    ] {
        for wkt in [
            format!(r#"PROJCS["x",PROJECTION["{name}"],AUTHORITY["EPSG","5513"]]"#),
            format!(r#"PROJCRS["x",CONVERSION["x",METHOD["{name}"]],ID["EPSG",5514]]"#),
        ] {
            assert!(CrsModel::from_wkt(&wkt).is_err(), "{wkt}");
        }
    }
}

#[test]
fn krovak_method_ids() {
    for (crs, name, standard) in [
        (5513, "Krovak", 9819),
        (5514, "Krovak (North Orientated)", 1041),
    ] {
        for id in [standard, 1042, 1043] {
            for wkt in [
                format!(
                    r#"PROJCS["x",PROJECTION["{name}",AUTHORITY["EPSG","{id}"]],AUTHORITY["EPSG","{crs}"]]"#
                ),
                format!(
                    r#"PROJCRS["x",CONVERSION["x",METHOD["{name}",ID["EPSG",{id}]]],ID["EPSG",{crs}]]"#
                ),
            ] {
                assert_eq!(CrsModel::from_wkt(&wkt).is_ok(), id == standard, "{wkt}");
            }
        }
    }
}
