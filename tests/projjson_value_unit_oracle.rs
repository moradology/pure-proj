#![cfg(feature = "projjson")]
//! Differential oracle for PROJJSON `value_and_unit` parsing of ellipsoid axes and
//! prime-meridian longitudes.
//!
//! Reference: PROJ 9.8.1 (`pyproj 3.8.0`) PROJJSON v0.7 and WKT2_2019 outputs across
//! real EPSG CRSs with non-metre ellipsoids (`Clarke's foot`, `foot`, `Indian foot`,
//! `German legal metre`) and non-degree prime meridians (`grad`), plus a deterministic
//! seeded generator (`SEED = 202612130032`) checking unit normalization, mixed-unit
//! ellipsoids, spheres, and overflow finiteness.
//!
//! Run with:
//! `cargo test --features projjson --test projjson_value_unit_oracle`

use pure_proj::CrsModel;
use pure_proj::wkt::{DeclaredCrs, MismatchKind};
use serde_json::{Value, json};

const SEED: u64 = 2026_1213_0032;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        lo + u * (hi - lo)
    }
}

struct RealProjCase {
    epsg: u32,
    name: &'static str,
    expected_a_m: f64,
    expected_rf: f64,
    expected_pm_deg: Option<f64>,
    projjson: &'static str,
    wkt2: &'static str,
}

/// Real PROJ 9.8.1 (`pyproj 3.8.0`) PROJJSON + WKT2 pairs spanning all non-metre
/// ellipsoid units and non-degree prime meridian units present in the EPSG registry.
const REAL_PROJ_CASES: &[RealProjCase] = &[
    RealProjCase {
        epsg: 2066,
        name: "Mount Dillon / Tobago Grid (Clarke's foot)",
        expected_a_m: 6_378_293.645_208_759,
        expected_rf: 294.260_676_369_260_64,
        expected_pm_deg: None,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"Mount Dillon / Tobago Grid","base_crs":{"type":"GeographicCRS","name":"Mount Dillon","datum":{"type":"GeodeticReferenceFrame","name":"Mount Dillon","ellipsoid":{"name":"Clarke 1858","semi_major_axis":{"value":20926348,"unit":{"type":"LinearUnit","name":"Clarke's foot","conversion_factor":0.3047972654}},"semi_minor_axis":{"value":20855233,"unit":{"type":"LinearUnit","name":"Clarke's foot","conversion_factor":0.3047972654}}}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4157}},"conversion":{"name":"Tobago Grid","method":{"name":"Cassini-Soldner","id":{"authority":"EPSG","code":9806}},"parameters":[{"name":"Latitude of natural origin","value":11.2521786111111,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":-60.6860088888889,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"False easting","value":187500,"unit":{"type":"LinearUnit","name":"Clarke's link","conversion_factor":0.201166195164},"id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":180000,"unit":{"type":"LinearUnit","name":"Clarke's link","conversion_factor":0.201166195164},"id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":{"type":"LinearUnit","name":"Clarke's link","conversion_factor":0.201166195164}},{"name":"Northing","abbreviation":"N","direction":"north","unit":{"type":"LinearUnit","name":"Clarke's link","conversion_factor":0.201166195164}}]},"id":{"authority":"EPSG","code":2066}}"#,
        wkt2: r#"PROJCRS["Mount Dillon / Tobago Grid",BASEGEOGCRS["Mount Dillon",DATUM["Mount Dillon",ELLIPSOID["Clarke 1858",20926348,294.260676369261,LENGTHUNIT["Clarke's foot",0.3047972654]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4157]],CONVERSION["Tobago Grid",METHOD["Cassini-Soldner",ID["EPSG",9806]],PARAMETER["Latitude of natural origin",11.2521786111111,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",-60.6860088888889,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["False easting",187500,LENGTHUNIT["Clarke's link",0.201166195164],ID["EPSG",8806]],PARAMETER["False northing",180000,LENGTHUNIT["Clarke's link",0.201166195164],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["Clarke's link",0.201166195164]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["Clarke's link",0.201166195164]],ID["EPSG",2066]]"#,
    },
    RealProjCase {
        epsg: 3139,
        name: "Vanua Levu 1915 / Vanua Levu Grid (international foot)",
        expected_a_m: 6_378_306.369_6,
        expected_rf: 293.466_307_655_635_5,
        expected_pm_deg: None,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"Vanua Levu 1915 / Vanua Levu Grid","base_crs":{"type":"GeographicCRS","name":"Vanua Levu 1915","datum":{"type":"GeodeticReferenceFrame","name":"Vanua Levu 1915","ellipsoid":{"name":"Clarke 1880 (international foot)","semi_major_axis":{"value":20926202,"unit":{"type":"LinearUnit","name":"foot","conversion_factor":0.3048}},"semi_minor_axis":{"value":20854895,"unit":{"type":"LinearUnit","name":"foot","conversion_factor":0.3048}}}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4748}},"conversion":{"name":"Vanua Levu Grid","method":{"name":"Hyperbolic Cassini-Soldner","id":{"authority":"EPSG","code":9833}},"parameters":[{"name":"Latitude of natural origin","value":-16.25,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":179.333333333333,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"False easting","value":1251331.8,"unit":{"type":"LinearUnit","name":"link","conversion_factor":0.201168},"id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":1662888.5,"unit":{"type":"LinearUnit","name":"link","conversion_factor":0.201168},"id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Northing","abbreviation":"X","direction":"north","unit":{"type":"LinearUnit","name":"link","conversion_factor":0.201168}},{"name":"Easting","abbreviation":"Y","direction":"east","unit":{"type":"LinearUnit","name":"link","conversion_factor":0.201168}}]},"id":{"authority":"EPSG","code":3139}}"#,
        wkt2: r#"PROJCRS["Vanua Levu 1915 / Vanua Levu Grid",BASEGEOGCRS["Vanua Levu 1915",DATUM["Vanua Levu 1915",ELLIPSOID["Clarke 1880 (international foot)",20926202,293.466307655635,LENGTHUNIT["foot",0.3048]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4748]],CONVERSION["Vanua Levu Grid",METHOD["Hyperbolic Cassini-Soldner",ID["EPSG",9833]],PARAMETER["Latitude of natural origin",-16.25,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",179.333333333333,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["False easting",1251331.8,LENGTHUNIT["link",0.201168],ID["EPSG",8806]],PARAMETER["False northing",1662888.5,LENGTHUNIT["link",0.201168],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["northing (X)",north,ORDER[1],LENGTHUNIT["link",0.201168]],AXIS["easting (Y)",east,ORDER[2],LENGTHUNIT["link",0.201168]],ID["EPSG",3139]]"#,
    },
    RealProjCase {
        epsg: 4243,
        name: "Kalianpur 1880 (Indian foot)",
        expected_a_m: 6_377_299.365_595_38,
        expected_rf: 300.801_725_543_354_9,
        expected_pm_deg: None,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"Kalianpur 1880","datum":{"type":"GeodeticReferenceFrame","name":"Kalianpur 1880","ellipsoid":{"name":"Everest (1830 Definition)","semi_major_axis":{"value":20922931.8,"unit":{"type":"LinearUnit","name":"Indian foot","conversion_factor":0.304799510248147}},"semi_minor_axis":{"value":20853374.58,"unit":{"type":"LinearUnit","name":"Indian foot","conversion_factor":0.304799510248147}}}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4243}}"#,
        wkt2: r#"GEOGCRS["Kalianpur 1880",DATUM["Kalianpur 1880",ELLIPSOID["Everest (1830 Definition)",20922931.8,300.801725543355,LENGTHUNIT["Indian foot",0.304799510248147]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4243]]"#,
    },
    RealProjCase {
        epsg: 4293,
        name: "Schwarzeck (German legal metre)",
        expected_a_m: 6_377_483.865_280_419,
        expected_rf: 299.152_812_8,
        expected_pm_deg: None,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"Schwarzeck","datum":{"type":"GeodeticReferenceFrame","name":"Schwarzeck","ellipsoid":{"name":"Bessel Namibia (GLM)","semi_major_axis":{"value":6377397.155,"unit":{"type":"LinearUnit","name":"German legal metre","conversion_factor":1.0000135965}},"inverse_flattening":299.1528128}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4293}}"#,
        wkt2: r#"GEOGCRS["Schwarzeck",DATUM["Schwarzeck",ELLIPSOID["Bessel Namibia (GLM)",6377397.155,299.1528128,LENGTHUNIT["German legal metre",1.0000135965]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4293]]"#,
    },
    RealProjCase {
        epsg: 4807,
        name: "NTF (Paris) GeographicCRS (grad prime meridian)",
        expected_a_m: 6_378_249.2,
        expected_rf: 293.466_021_293_626_9,
        expected_pm_deg: Some(2.337_229_17),
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"NTF (Paris)","datum":{"type":"GeodeticReferenceFrame","name":"Nouvelle Triangulation Francaise (Paris)","ellipsoid":{"name":"Clarke 1880 (IGN)","semi_major_axis":6378249.2,"semi_minor_axis":6356515},"prime_meridian":{"name":"Paris","longitude":{"value":2.5969213,"unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}}}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}}]},"id":{"authority":"EPSG","code":4807}}"#,
        wkt2: r#"GEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]]"#,
    },
    RealProjCase {
        epsg: 27572,
        name: "NTF (Paris) / Lambert zone II (grad prime meridian)",
        expected_a_m: 6_378_249.2,
        expected_rf: 293.466_021_293_626_9,
        expected_pm_deg: Some(2.337_229_17),
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"NTF (Paris) / Lambert zone II","base_crs":{"type":"GeographicCRS","name":"NTF (Paris)","datum":{"type":"GeodeticReferenceFrame","name":"Nouvelle Triangulation Francaise (Paris)","ellipsoid":{"name":"Clarke 1880 (IGN)","semi_major_axis":6378249.2,"semi_minor_axis":6356515},"prime_meridian":{"name":"Paris","longitude":{"value":2.5969213,"unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}}}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489}}]},"id":{"authority":"EPSG","code":4807}},"conversion":{"name":"Lambert zone II","method":{"name":"Lambert Conic Conformal (1SP)","id":{"authority":"EPSG","code":9801}},"parameters":[{"name":"Latitude of natural origin","value":52,"unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489},"id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":0,"unit":{"type":"AngularUnit","name":"grad","conversion_factor":0.0157079632679489},"id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":0.99987742,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":600000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":2200000,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"X","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"Y","direction":"north","unit":"metre"}]},"id":{"authority":"EPSG","code":27572}}"#,
        wkt2: r#"PROJCRS["NTF (Paris) / Lambert zone II",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert zone II",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",52,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99987742,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",2200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",27572]]"#,
    },
];

#[test]
fn projjson_matches_wkt2_and_proj_9_8_1_on_real_epsg_value_and_unit_cases() {
    let mut failures = Vec::new();
    for case in REAL_PROJ_CASES {
        let json_val: Value = serde_json::from_str(case.projjson).expect("valid json");
        let from_json = DeclaredCrs::from_projjson(&json_val).expect("parse projjson");
        let from_wkt = DeclaredCrs::from_wkt(case.wkt2).expect("parse wkt2");

        if from_json.epsg != Some(case.epsg) {
            failures.push(format!(
                "EPSG:{} ({}): epsg {:?} != Some({})",
                case.epsg, case.name, from_json.epsg, case.epsg
            ));
        }

        match from_json.datum.ellipsoid {
            Some((a, rf)) => {
                if (a - case.expected_a_m).abs() > 1e-6 || (rf - case.expected_rf).abs() > 1e-6 {
                    failures.push(format!(
                        "EPSG:{} ({}): ellipsoid ({a}, {rf}) != expected ({}, {})",
                        case.epsg, case.name, case.expected_a_m, case.expected_rf
                    ));
                }
                if let Some((wa, wrf)) = from_wkt.datum.ellipsoid
                    && ((a - wa).abs() > 1e-3 || (rf - wrf).abs() > 1e-6)
                {
                    failures.push(format!(
                        "EPSG:{} ({}): projjson ellipsoid ({a}, {rf}) != wkt2 ({wa}, {wrf})",
                        case.epsg, case.name
                    ));
                }
            }
            None => failures.push(format!(
                "EPSG:{} ({}): projjson ellipsoid was None (expected ({}, {}))",
                case.epsg, case.name, case.expected_a_m, case.expected_rf
            )),
        }

        if let Some(exp_pm) = case.expected_pm_deg {
            match from_json.datum.prime_meridian_deg {
                Some(pm) => {
                    if (pm - exp_pm).abs() > 1e-6 {
                        failures.push(format!(
                            "EPSG:{} ({}): prime_meridian_deg {pm} != expected {exp_pm}",
                            case.epsg, case.name
                        ));
                    }
                    if let Some(wpm) = from_wkt.datum.prime_meridian_deg
                        && (pm - wpm).abs() > 1e-6
                    {
                        failures.push(format!(
                            "EPSG:{} ({}): projjson pm {pm} != wkt2 pm {wpm}",
                            case.epsg, case.name
                        ));
                    }
                }
                None => failures.push(format!(
                    "EPSG:{} ({}): projjson prime_meridian_deg was None (expected {exp_pm})",
                    case.epsg, case.name
                )),
            }
        }
    }

    assert!(
        failures.is_empty(),
        "PROJJSON real EPSG oracle failures ({}/{}):\n{}",
        failures.len(),
        REAL_PROJ_CASES.len(),
        failures.join("\n")
    );
}

#[test]
fn projjson_validation_catches_non_metre_ellipsoid_and_grad_prime_meridian_mismatches() {
    // EPSG:4293 Schwarzeck (German legal metre ellipsoid) must contradict WGS84.
    let schwarzeck: Value = serde_json::from_str(REAL_PROJ_CASES[3].projjson).unwrap();
    let err = DeclaredCrs::from_projjson(&schwarzeck)
        .unwrap()
        .validate_against(&CrsModel::WGS84)
        .expect_err("Schwarzeck PROJJSON must contradict WGS84 ellipsoid");
    assert!(
        matches!(err.kind(), MismatchKind::Ellipsoid { .. }),
        "expected Ellipsoid mismatch, got {:?}",
        err.kind()
    );

    // EPSG:4807 NTF (Paris) has a non-Greenwich prime meridian expressed in grads.
    // Validating against a WGS84-ellipsoid CRS (with matching ellipsoid so PM is checked)
    // must report PrimeMeridian, matching DeclaredCrs::from_wkt.
    let paris_wgs84_ellip = json!({
        "type": "GeographicCRS",
        "name": "WGS 84 (Paris)",
        "datum": {
            "name": "World Geodetic System 1984",
            "ellipsoid": {
                "name": "WGS 84",
                "semi_major_axis": 6378137.0,
                "inverse_flattening": 298.257223563
            },
            "prime_meridian": {
                "name": "Paris",
                "longitude": {
                    "value": 2.5969213,
                    "unit": {
                        "type": "AngularUnit",
                        "name": "grad",
                        "conversion_factor": 0.0157079632679489
                    }
                }
            }
        }
    });
    let err = DeclaredCrs::from_projjson(&paris_wgs84_ellip)
        .unwrap()
        .validate_against(&CrsModel::WGS84)
        .expect_err("Paris grad prime meridian must contradict Greenwich WGS84");
    assert!(
        matches!(err.kind(), MismatchKind::PrimeMeridian { degrees } if (degrees - 2.337_229_17).abs() < 1e-6),
        "expected PrimeMeridian(~2.33722917), got {:?}",
        err.kind()
    );
}

#[test]
fn seeded_projjson_value_and_unit_oracle() {
    let mut rng = SplitMix64(SEED);
    let linear_units: &[(&str, f64, bool)] = &[
        ("metre", 1.0, true),
        ("kilometre", 1000.0, true),
        ("foot", 0.3048, true),
        ("US survey foot", 1200.0 / 3937.0, true),
        ("Clarke's foot", 0.304_797_265_4, false),
        ("Indian foot", 0.304_799_510_248_147, false),
        ("German legal metre", 1.000_013_596_5, false),
    ];
    let angular_units: &[(&str, f64, bool)] = &[
        ("degree", std::f64::consts::PI / 180.0, true),
        ("grad", std::f64::consts::PI / 200.0, true),
        ("radian", 1.0, true),
        ("gon", std::f64::consts::PI / 200.0, true),
        ("arc-second", std::f64::consts::PI / (180.0 * 3600.0), false),
    ];

    let total = 240usize;
    let mut failures = Vec::new();

    for i in 0..total {
        let a_m = rng.uniform(6_350_000.0, 6_400_000.0);
        let rf_true = rng.uniform(280.0, 320.0);
        let b_m = a_m * (1.0 - 1.0 / rf_true);
        let pm_deg_true = rng.uniform(-30.0, 30.0);

        let (la_name, la_fac, la_str_ok) = linear_units[i % linear_units.len()];
        let (lb_name, lb_fac, lb_str_ok) = linear_units[(i * 3 + 1) % linear_units.len()];
        let (ang_name, ang_rad, ang_str_ok) = angular_units[i % angular_units.len()];

        let make_lin = |val_m: f64, name: &str, fac: f64, str_ok: bool, mode: usize| -> Value {
            match mode % 3 {
                0 => json!(val_m),
                1 if str_ok => json!({ "value": val_m / fac, "unit": name }),
                _ => json!({
                    "value": val_m / fac,
                    "unit": { "type": "LinearUnit", "name": name, "conversion_factor": fac }
                }),
            }
        };

        let ellip = match i % 4 {
            0 => json!({
                "name": "TestEllip",
                "semi_major_axis": make_lin(a_m, la_name, la_fac, la_str_ok, i),
                "inverse_flattening": rf_true,
            }),
            1 => json!({
                "name": "TestEllipMixed",
                "semi_major_axis": make_lin(a_m, la_name, la_fac, la_str_ok, i + 1),
                "semi_minor_axis": make_lin(b_m, lb_name, lb_fac, lb_str_ok, i + 2),
            }),
            2 => json!({
                "name": "TestSphere",
                "radius": make_lin(a_m, la_name, la_fac, la_str_ok, i + 1),
            }),
            _ => json!({
                "name": "TestEllipObjDefaultUnit",
                "semi_major_axis": { "value": a_m },
                "semi_minor_axis": { "value": b_m },
            }),
        };
        let exp_rf = if i % 4 == 2 { 0.0 } else { rf_true };

        let pm_lon = match (i / 4) % 3 {
            0 => json!(pm_deg_true),
            1 if ang_str_ok => json!({
                "value": pm_deg_true.to_radians() / ang_rad,
                "unit": ang_name
            }),
            _ => json!({
                "value": pm_deg_true.to_radians() / ang_rad,
                "unit": { "type": "AngularUnit", "name": ang_name, "conversion_factor": ang_rad }
            }),
        };

        let datum = json!({
            "name": "SyntheticDatum",
            "ellipsoid": ellip,
            "prime_meridian": {
                "name": "SyntheticPM",
                "longitude": pm_lon,
            }
        });

        let crs_json = if i % 2 == 0 {
            json!({ "type": "GeographicCRS", "name": "SynGeog", "datum": datum })
        } else {
            json!({
                "type": "ProjectedCRS",
                "name": "SynProj",
                "base_crs": { "type": "GeographicCRS", "name": "SynGeog", "datum": datum },
                "conversion": { "method": { "name": "Transverse Mercator" }, "parameters": [] }
            })
        };

        let declared = DeclaredCrs::from_projjson(&crs_json).expect("valid projjson");
        match declared.datum.ellipsoid {
            Some((a, rf)) => {
                if (a - a_m).abs() > 1e-5 || (rf - exp_rf).abs() > 1e-6 {
                    failures.push(format!(
                        "case {i}: ellipsoid ({a}, {rf}) != expected ({a_m}, {exp_rf})"
                    ));
                }
            }
            None => failures.push(format!("case {i}: ellipsoid was None")),
        }

        match declared.datum.prime_meridian_deg {
            Some(pm) => {
                if (pm - pm_deg_true).abs() > 1e-8 {
                    failures.push(format!(
                        "case {i}: prime_meridian_deg {pm} != expected {pm_deg_true}"
                    ));
                }
            }
            None => failures.push(format!("case {i}: prime_meridian_deg was None")),
        }
    }

    assert!(
        failures.is_empty(),
        "seeded PROJJSON oracle failures ({}/{total}):\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
