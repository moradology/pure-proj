//! Regression controls from pyproj 3.8.0 / PROJ 9.8.1 (EPSG v12.029).

use pure_proj::wkt::{DeclaredCrs, MismatchKind, extract_epsg};
use pure_proj::{Bounds, CrsModel, Transformer};

fn osgb36(shift: &str) -> String {
    format!(
        r#"GEOGCS["OSGB36",DATUM["OSGB_1936",SPHEROID["Airy 1830",6377563.396,299.3249646],
        TOWGS84[{shift}]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4277"]]"#
    )
}

#[test]
fn explicit_osgb36_shifts_replace_only_the_datum_bridge() {
    let authority = CrsModel::from_epsg(4277).unwrap();
    for (shift, lon, lat) in [
        ("100,200,300", -1.997038599480, 52.001684096516),
        (
            "446.448,-125.157,542.06,-0.1502,-0.247,-0.8421,-20.4894",
            -2.001778330508,
            52.000564663855,
        ),
        ("0,0,0", -2.0, 52.000682526986),
    ] {
        let wkt = osgb36(shift);
        let (model, code) = CrsModel::from_wkt_with_authority(&wkt).unwrap();
        let (x, y) = model
            .transformer_to(&CrsModel::WGS84)
            .point(-2., 52.)
            .unwrap();
        assert!((x - lon).hypot(y - lat) < 1e-10, "{shift}: {x}, {y}");
        assert_eq!(code, None);
        assert_eq!(extract_epsg(&wkt), None);
        let declaration = DeclaredCrs::from_wkt(&wkt).unwrap();
        assert!(matches!(
            declaration.validate_against(&authority).unwrap_err().kind(),
            MismatchKind::Towgs84 { .. }
        ));
        declaration.validate_against(&model).unwrap();

        let projected = format!(
            r#"PROJCS["British National Grid",{wkt},PROJECTION["Transverse_Mercator"],
            PARAMETER["central_meridian",-2],UNIT["metre",1],AUTHORITY["EPSG","27700"]]"#
        );
        let (grid, code) = CrsModel::from_wkt_with_authority(&projected).unwrap();
        assert_eq!(code, None);
        assert_eq!(grid.helmert(), model.helmert());
        assert_eq!(
            grid.projection(),
            CrsModel::from_epsg(27700).unwrap().projection()
        );
        assert!(CrsModel::from_wkt(&projected.replace("meridian\",-2", "meridian\",15")).is_err());
    }
}

#[test]
fn matching_and_rounded_shifts_preserve_authority() {
    for shift in [
        "446.448,-125.157,542.06,0.1502,0.247,0.8421,-20.4894",
        "446.448,-125.157,542.06,0.15,0.247,0.842,-20.489",
    ] {
        let wkt = osgb36(shift);
        assert_eq!(
            CrsModel::from_wkt_with_authority(&wkt).unwrap(),
            (CrsModel::from_epsg(4277).unwrap(), Some(4277))
        );
        assert_eq!(extract_epsg(&wkt), Some(4277));
    }
    let changed_scale = osgb36("446.448,-125.157,542.06,0.1502,0.247,0.8421,20.4894");
    assert_eq!(
        CrsModel::from_wkt_with_authority(&changed_scale).unwrap().1,
        None
    );
}

#[test]
fn invalid_shifts_cannot_fall_back_to_the_authority() {
    for shift in [
        "0,0",
        "1,2,3,4",
        "NaN,0,0",
        "0,0,0,NaN,0,0,0",
        "0,0,0,0,0,0,-1000000",
    ] {
        let wkt = osgb36(shift);
        assert!(CrsModel::from_wkt(&wkt).is_err(), "{shift}");
        assert_eq!(extract_epsg(&wkt), None);
    }
}

#[test]
fn authority_free_mollweide_rejects_malformed_towgs84() {
    let wkt = |shift: &str| {
        format!(
            r#"PROJCS["Mollweide",GEOGCS["WGS 84",DATUM["WGS_1984",
            SPHEROID["WGS 84",6378137,298.257223563],TOWGS84[{shift}]],
            PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],
            PROJECTION["Mollweide"],UNIT["metre",1]]"#
        )
    };
    assert!(CrsModel::from_wkt(&wkt("0,0,0")).is_ok());
    for shift in ["100,200,300,0", "0,0,0,0", "bad,0,0", "0,0,0,0,bad,0,0"] {
        let input = wkt(shift);
        assert!(CrsModel::from_wkt(&input).is_err(), "{shift}");
        assert!(DeclaredCrs::from_wkt(&input).is_err(), "{shift}");
    }
    let non_finite = wkt("NaN,0,0,0,0,0,0");
    assert!(CrsModel::from_wkt(&non_finite).is_err());
    assert_eq!(
        DeclaredCrs::from_wkt(&non_finite).unwrap().datum.towgs84,
        None
    );
}

#[test]
fn bounds_cover_both_limits_of_projected_longitude_cuts() {
    for (code, cut) in [
        (8858, 90.),
        (8857, 180.),
        #[cfg(feature = "epsg-extended")]
        (4087, 180.),
        (3395, 180.),
        #[cfg(feature = "epsg-extended")]
        (3832, -30.),
        (8859, -30.),
    ] {
        let tr = Transformer::from_epsg(4326, code).unwrap();
        for (seam, west, east, south, north) in [
            (cut, -10., 20., 0., 10.),
            (cut - 360., 20., -10., -50., -30.),
            (cut, -0.00001, 0.00002, -9., 13.),
        ] {
            let b = tr
                .bounds(Bounds::new(seam + west, south, seam + east, north))
                .unwrap();
            let lat = 0.0_f64.clamp(south, north);
            let offset = if west.abs() < 0.1 { 1e-6 } else { 0.1 };
            for delta in [-offset, -1e-9, 1e-9, offset] {
                let (x, y) = tr.point(seam + delta, lat).unwrap();
                assert!(
                    (b.min_x..=b.max_x).contains(&x) && (b.min_y..=b.max_y).contains(&y),
                    "EPSG:{code} {seam} + {delta}: ({x},{y}) outside {b:?}"
                );
            }
            // A high-latitude box must stay tight even on a pseudocylindrical projection.
            let edge = tr.point(seam - 1e-9, lat).unwrap().0;
            assert!(
                (b.max_x - edge).abs() < 0.001 && (b.min_x + edge).abs() < 0.001,
                "EPSG:{code}: {b:?}"
            );
        }
        let b = tr
            .bounds(Bounds::new(cut - 10., 0., cut - 0.01, 10.))
            .unwrap();
        assert!(b.min_x > 0., "EPSG:{code}: {b:?}");
    }
}

#[test]
fn shifted_datum_moves_the_cut_inside_a_narrow_box() {
    // EPSG:1314 moves the antimeridian to 179.998641654713° at latitude 0.
    let tr = Transformer::from_epsg(4277, 3395).unwrap();
    let b = tr.bounds(Bounds::new(179.99, 0., 179.999, 0.)).unwrap();
    assert!((b.min_x + 20_037_508.342789).abs() < 1e-5, "{b:?}");
    assert!((b.max_x - 20_037_508.342789).abs() < 1e-5, "{b:?}");
}

#[test]
fn sinusoidal_seam_is_symmetric_about_false_easting() {
    use pure_proj::{Ellipsoid, Projection, projections::Sinusoidal};
    let projection = Sinusoidal::new(Ellipsoid::WGS84, -15., 500_000., 0.);
    let tr = Transformer::new(
        CrsModel::WGS84,
        CrsModel::new(Projection::Sinusoidal(projection)),
    );
    let b = tr.bounds(Bounds::new(160., -3., 177., 5.)).unwrap();
    assert!((b.min_x + 19_537_508.342789).abs() < 1e-5, "{b:?}");
    assert!((b.max_x - 20_537_508.342789).abs() < 1e-5, "{b:?}");
}

#[cfg(feature = "projjson")]
mod projjson {
    use super::*;
    use pure_proj::wkt::ValidateOptions;
    use serde_json::json;

    #[test]
    fn registry_scale_in_metres_is_dimensionless() {
        // CRS.to_json_dict() reduced to the affected conversion parameters and IDs.
        for (code, lon, k) in [
            (3143, 178.75, 0.99985),
            (3778, -120., 0.9999),
            (3782, -120., 0.9999),
        ] {
            let mut doc = json!({
                "type":"ProjectedCRS", "id":{"authority":"EPSG","code":code},
                "conversion":{
                    "method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},
                    "parameters":[
                        {"name":"Longitude of natural origin","value":lon,"unit":"degree","id":{"authority":"EPSG","code":8802}},
                        {"name":"Scale factor at natural origin","value":k,"unit":"metre","id":{"authority":"EPSG","code":8805}}
                    ]
                }
            });
            let crs = DeclaredCrs::from_projjson(&doc).unwrap();
            assert_eq!(crs.projection().unwrap().k0, Some(k));
            if code != 3143 || cfg!(feature = "epsg-extended") {
                let model = CrsModel::from_epsg(code).unwrap();
                let opts = ValidateOptions::new().with_epsg(code);
                crs.validate_against_with(&model, &opts).unwrap();
                doc["conversion"]["parameters"][1]["value"] = json!(0.5);
                let bad = DeclaredCrs::from_projjson(&doc).unwrap();
                assert!(matches!(
                    bad.validate_against_with(&model, &opts).unwrap_err().kind(),
                    MismatchKind::ScaleFactor { .. }
                ));
            }
            doc["conversion"]["parameters"][1]["value"] = json!(k);
            doc["conversion"]["parameters"][1]["unit"] =
                json!({"type":"LinearUnit","name":"metre","conversion_factor":1});
            let typed = DeclaredCrs::from_projjson(&doc).unwrap();
            assert_eq!(typed.projection().unwrap().k0, Some(k));
            for unit in [
                json!("foot"),
                json!("degree"),
                json!("unknown"),
                json!({"type":"LinearUnit","name":"metre","conversion_factor":0}),
                json!({"type":"LinearUnit","name":"metre","conversion_factor":0.3048}),
                json!({"type":"LinearUnit","name":"foot","conversion_factor":0.3048}),
            ] {
                doc["conversion"]["parameters"][1]["unit"] = unit;
                assert!(DeclaredCrs::from_projjson(&doc).is_err());
            }
            doc["id"]["code"] = json!(32632);
            doc["conversion"]["parameters"][1]["unit"] = json!("metre");
            assert!(DeclaredCrs::from_projjson(&doc).is_err());
        }
    }

    #[test]
    fn modified_krovak_ids_cannot_hide_behind_standard_names() {
        for code in [5513, 5514, 2065, 5221] {
            let (name, method) = match code {
                5513 | 2065 => ("Krovak", 9819),
                _ => ("Krovak (North Orientated)", 1041),
            };
            let mut doc = json!({
                "type":"ProjectedCRS","id":{"authority":"EPSG","code":code},
                "conversion":{"method":{"name":name,"id":{"authority":"EPSG","code":method}}}
            });
            let model = CrsModel::from_epsg(code).unwrap();
            DeclaredCrs::from_projjson(&doc)
                .unwrap()
                .validate_against_with(&model, &ValidateOptions::new().with_epsg(code))
                .unwrap();
            for bad in [json!(1042), json!(1043), json!("1043")] {
                doc["conversion"]["method"]["id"]["code"] = bad;
                assert!(DeclaredCrs::from_projjson(&doc).is_err(), "{doc}");
            }
        }
    }
}
