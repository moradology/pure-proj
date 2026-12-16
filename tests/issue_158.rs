//! Issue #158. Reference coordinates from pyproj 3.8.0 / PROJ 9.8.1, GRS80.

use pure_proj::Ellipsoid;
use pure_proj::projections::{
    HotineObliqueMercator, HotineObliqueMercatorParams, LambertConformalConic,
};
use std::f64::consts::FRAC_PI_2;

fn close(actual: (f64, f64), expected: (f64, f64), tolerance: f64) {
    assert!(
        (actual.0 - expected.0).hypot(actual.1 - expected.1) < tolerance,
        "got {actual:?}, expected {expected:?} within {tolerance}"
    );
}

#[test]
fn lcc_2sp_polar_false_origin_is_the_cone_apex() {
    for sign in [-1.0, 1.0] {
        let lcc = LambertConformalConic::new_2sp(
            Ellipsoid::GRS80,
            sign * 10.0,
            sign * 20.0,
            sign * 90.0,
            0.0,
            0.0,
            0.0,
        );
        let pole = sign * FRAC_PI_2;
        assert_eq!(lcc.forward(0.0, pole), (0.0, 0.0));
        assert_eq!(lcc.forward(1.0, pole), (0.0, 0.0));
        assert_eq!(lcc.inverse(0.0, 0.0), (0.0, pole));
        assert_eq!(lcc.forward(0.0, pole - sign * 5e-11), (0.0, 0.0));
        let (x, y) = lcc.forward(0.0, -pole);
        assert!(x.is_nan() && y.is_nan());

        // A bad rho0 also shifts every non-polar northing, even when it round-trips.
        let lon = 12_f64.to_radians();
        let lat = sign * 35_f64.to_radians();
        let xy = lcc.forward(lon, lat);
        close(xy, (1_162_795.60383034, -sign * 21_402_054.37127788), 1e-6);
        close(lcc.inverse(xy.0, xy.1), (lon, lat), 1e-11);
    }
}

fn hotine(lat0_deg: f64, alpha_deg: f64) -> HotineObliqueMercatorParams {
    HotineObliqueMercatorParams {
        ellip: Ellipsoid::GRS80,
        lat0_deg,
        lonc_deg: 0.0,
        alpha_deg,
        gamma_deg: alpha_deg,
        k0: 1.0,
        false_easting: 0.0,
        false_northing: 0.0,
        no_uoff: false,
    }
}

#[test]
fn hotine_east_west_centre_and_neighbours() {
    for lat0 in [10.0, -10.0, 30.0, -30.0, 0.01, -0.01, -89.99] {
        for alpha in [90.0, -90.0] {
            let hom = HotineObliqueMercator::new(hotine(lat0, alpha));
            let lat = lat0.to_radians();
            close(hom.forward(0.0, lat), (0.0, 0.0), 1e-7);
            close(hom.inverse(0.0, 0.0), (0.0, lat), 1e-11);
            for lon in [-1_f64.to_radians(), 1_f64.to_radians()] {
                let xy = hom.forward(lon, lat);
                if lat0.abs() == 10.0 {
                    close(
                        xy,
                        (
                            109_639.19623996245_f64.copysign(lon),
                            166.13954453_f64.copysign(lat),
                        ),
                        1e-6,
                    );
                }
                close(hom.inverse(xy.0, xy.1), (lon, lat), 1e-11);
            }
        }
    }

    // Grid rotation is independent of the azimuth of the initial line.
    let rotated = HotineObliqueMercator::new(HotineObliqueMercatorParams {
        gamma_deg: 37.0,
        lonc_deg: 12.0,
        k0: 0.9996,
        false_easting: 1234.0,
        false_northing: 5678.0,
        ..hotine(-10.0, -90.0)
    });
    close(
        rotated.forward(12_f64.to_radians(), -10_f64.to_radians()),
        (1234.0, 5678.0),
        1e-7,
    );
    close(
        rotated.forward(13_f64.to_radians(), -9_f64.to_radians()),
        (23_245.0013791952, -148_556.2978471961),
        1e-6,
    );

    let variant_a = HotineObliqueMercator::new(HotineObliqueMercatorParams {
        no_uoff: true,
        ..hotine(10.0, 90.0)
    });
    close(
        variant_a.forward(0.0, 10_f64.to_radians()),
        (9_987_179.199959856, 0.0),
        1e-6,
    );
}

#[test]
fn hotine_inverse_near_geographic_poles() {
    let hom = HotineObliqueMercator::new(hotine(45.0, 45.0));
    for (lat, x, y) in [
        (89.99995_f64, 299_490.36081324867, 5_259_281.546237309),
        (-89.99995, -8_909_283.975587357, -13_869_085.594576485),
        (90.0, 299_491.4413024037, 5_259_287.828840971),
        (-90.0, -8_909_290.293623444, -13_869_086.681162009),
    ] {
        // Longitude at a pole is indeterminate. PROJ uses the natural origin.
        let pole = (
            -35.212006809144086_f64.to_radians(),
            FRAC_PI_2.copysign(lat),
        );
        close(hom.inverse(x, y), pole, 1e-12);
        let xy = hom.forward(0.0, lat.to_radians());
        close(xy, (x, y), 1e-6);
        close(hom.inverse(xy.0, xy.1), pole, 1e-12);
    }

    // Outside PROJ's pole tolerance longitude still matters.
    for lat in [89.999_f64, -89.999] {
        let ll = (12_f64.to_radians(), lat.to_radians());
        let (x, y) = hom.forward(ll.0, ll.1);
        close(hom.inverse(x, y), ll, 1e-10);
    }

    // For an equatorial east-west line the geographic poles really are singular.
    let equatorial = HotineObliqueMercator::new(hotine(0.0, 90.0));
    for pole in [FRAC_PI_2, -FRAC_PI_2] {
        let (x, y) = equatorial.forward(0.0, pole);
        assert!(x.is_nan() && y.is_nan());
    }
}

#[cfg(feature = "projjson")]
#[test]
fn projjson_and_wkt2_agree_on_axis_directions() {
    use pure_proj::wkt::DeclaredCrs;
    use serde_json::json;

    for (code, first, second, supported) in [
        (32632, "east", "north", true),
        (32632, "north", "east", true),
        (32632, "west", "north", false),
        (32632, "east", "SOUTH", false),
        (2054, "west", "south", false),
        (5513, "south", "west", true),
        (2065, "south", "west", true),
        (5513, "west", "south", false),
        (5513, "east", "north", false),
        (5514, "south", "west", false),
        (3413, "south", "south", false),
    ] {
        let wkt =
            format!(r#"PROJCRS["test",AXIS["X",{first}],AXIS["Y",{second}],ID["EPSG",{code}]]"#);
        let crs = json!({
            "type": "ProjectedCRS",
            "id": {"authority": "EPSG", "code": code},
            "coordinate_system": {"axis": [
                {"direction": first, "unit": "metre"},
                {"direction": second, "unit": "metre"}
            ]}
        });
        assert_eq!(DeclaredCrs::from_wkt(&wkt).is_ok(), supported, "{wkt}");
        assert_eq!(DeclaredCrs::from_projjson(&crs).is_ok(), supported, "{crs}");
    }

    let polar = json!({
        "type": "ProjectedCRS",
        "id": {"authority": "EPSG", "code": 3413},
        "coordinate_system": {"axis": [
            {"direction": "south", "meridian": {"longitude": 45}, "unit": "metre"},
            {"direction": "south", "meridian": {"longitude": 135}, "unit": "metre"}
        ]}
    });
    DeclaredCrs::from_projjson(&polar).unwrap();
    for kind in ["ProjectedCRS", "GeographicCRS", "GeodeticCRS"] {
        let crs = json!({
            "type": kind,
            "coordinate_system": {"axis": [{"direction":"north"}, {"direction":"West"}]}
        });
        let err = DeclaredCrs::from_projjson(&crs).unwrap_err();
        assert!(
            err.to_string()
                .contains("unsupported AXIS direction 'West' at position 2"),
            "{err}"
        );
    }
}

#[cfg(feature = "projjson")]
#[test]
fn native_krovak_axes_without_a_crs_id_still_constrain_the_target() {
    use pure_proj::CrsModel;
    use pure_proj::wkt::{DeclaredCrs, MismatchKind};
    use serde_json::json;

    let wkt = r#"PROJCRS["test",CONVERSION["test",METHOD["Krovak",ID["EPSG",9819]]],
        AXIS["X",south],AXIS["Y",west]]"#;
    let mut crs = json!({
        "type": "ProjectedCRS",
        "conversion": {"method": {"name": "Krovak", "id": {"authority":"EPSG","code":9819}}},
        "coordinate_system": {"axis": [{"direction":"south"}, {"direction":"west"}]}
    });
    let native = CrsModel::from_epsg(5513).unwrap();
    let east_north = CrsModel::from_epsg(5514).unwrap();
    for declared in [
        DeclaredCrs::from_wkt(wkt).unwrap(),
        DeclaredCrs::from_projjson(&crs).unwrap(),
    ] {
        declared.validate_against(&native).unwrap();
        let error = declared.validate_against(&east_north).unwrap_err();
        assert_eq!(error.kind(), &MismatchKind::AxisDirection);
    }
    crs["conversion"]["method"]["id"]["code"] = json!(1041);
    assert!(DeclaredCrs::from_projjson(&crs).is_err());
    assert!(DeclaredCrs::from_wkt(&wkt.replace("9819", "1041")).is_err());
}
