//! Issue #160. Reference coordinates from PROJ 9.8.1.
use pure_proj::{Ellipsoid, projections::LambertConformalConic, wkt::DeclaredCrs};
use std::f64::consts::FRAC_PI_2;

#[test]
fn wkt2_meridian_does_not_override_a_single_south_axis() {
    for (code, x, y, valid) in [
        (32632, "east", "south,MERIDIAN[90]", false),
        (32632, "east,MERIDIAN[0]", "south,MERIDIAN[90]", false),
        (3413, "south,MERIDIAN[45]", "south,MERIDIAN[135]", true),
        (3031, "north,MERIDIAN[90]", "north,MERIDIAN[0]", true),
    ] {
        let wkt = format!(r#"PROJCRS["test",AXIS["X",{x}],AXIS["Y",{y}],ID["EPSG",{code}]]"#);
        assert_eq!(DeclaredCrs::from_wkt(&wkt).is_ok(), valid, "{wkt}");
    }
}

#[cfg(feature = "projjson")]
#[test]
fn projjson_meridians_must_be_paired_for_south_axes() {
    use serde_json::json;
    for (code, first, second, valid) in [
        (32632, "east", "south", false),
        (3413, "south", "south", true),
        (3031, "north", "north", true),
    ] {
        let mut crs = json!({
            "type": "ProjectedCRS",
            "id": {"authority": "EPSG", "code": code},
            "coordinate_system": {"axis": [
                {"direction": first, "meridian": {"longitude": 90}},
                {"direction": second, "meridian": {"longitude": 0}}
            ]}
        });
        assert_eq!(DeclaredCrs::from_projjson(&crs).is_ok(), valid, "{crs}");
        crs["coordinate_system"]["axis"][0]
            .as_object_mut()
            .unwrap()
            .remove("meridian");
        if second == "south" {
            assert!(DeclaredCrs::from_projjson(&crs).is_err(), "{crs}");
        }
    }
}

#[cfg(feature = "projjson")]
#[test]
fn projjson_requires_nonempty_string_direction_on_each_axis() {
    use serde_json::json;
    for i in 0..2 {
        for bad in [
            json!({}),
            json!({"direction":""}),
            json!({"direction":"  "}),
            json!({"direction":null}),
            json!({"direction":42}),
        ] {
            let mut crs = json!({
                "type": "ProjectedCRS",
                "id": {"authority": "EPSG", "code": 32632},
                "coordinate_system": {"axis": [
                    {"direction": "east", "unit": "metre"},
                    {"direction": "north", "unit": "metre"}
                ]}
            });
            crs["coordinate_system"]["axis"][i] = bad;
            let err = DeclaredCrs::from_projjson(&crs).unwrap_err();
            assert!(err.to_string().contains("direction"), "{err}");
        }
    }
}

#[test]
fn lcc_opposite_cone_origin_preserves_offsets() {
    for (s, x, y) in [(1.0, 0.0, 0.0), (-1.0, 500_000.0, 100_000.0)] {
        let lat = -89.9999 * s;
        let lcc =
            LambertConformalConic::new_2sp(Ellipsoid::GRS80, 30.0 * s, 60.0 * s, lat, 0.0, x, y);
        assert_eq!(lcc.forward(0.0, lat.to_radians()), (x, y));
    }
}

#[test]
fn lcc_near_polar_origin_matches_proj_apex() {
    let lcc = LambertConformalConic::new_2sp(Ellipsoid::GRS80, 10.0, 20.0, 89.9999, 0.0, 0.0, 0.0);
    let apex = 683_321.129_942_606_8;
    assert_eq!(lcc.inverse(0.0, apex), (0.0, FRAC_PI_2));
    assert!((lcc.forward(0.0, FRAC_PI_2).1 - apex).abs() < 1e-6);
}
