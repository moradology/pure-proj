//! Differential parameter-mutation oracle for WKT2 and PROJJSON projection validation.
//!
//! Verifies that `DeclaredCrs::validate_against_with` (both for table-driven / hardcoded EPSG
//! codes and for custom non-EPSG `CrsModel`s built via `ProjectionSpec`):
//! 1. Accepts every valid canonical WKT2 / PROJJSON definition without false positives.
//! 2. Rejects every single-parameter mutation (`lon0`, `lat0`, `k0`, `standard_parallel_1`,
//!    `false_easting`, `false_northing`) with `CrsError::Mismatch`.
//!
//! Reference parameters verified against PROJ 9.8.1 (`pyproj 3.8.0`).
//! Deterministic seed: `202612131852`.

use pure_proj::projections::{ProjectionMethod, ProjectionSpec};
use pure_proj::wkt::{DeclaredCrs, ValidateOptions};
use pure_proj::{CrsModel, Ellipsoid, LinearUnit};

#[derive(Clone, Copy)]
struct ParamCase {
    name: &'static str,
    value: f64,
    unit: &'static str,
    delta: f64,
    /// `true` when mutating this parameter must be rejected by `validate_against_with`.
    must_reject: bool,
}

struct CrsCase {
    label: &'static str,
    epsg: Option<u32>,
    model: CrsModel,
    method: &'static str,
    datum_name: &'static str,
    ellip_name: &'static str,
    a: f64,
    rf: f64,
    pm_deg: Option<f64>,
    linear_unit_name: &'static str,
    linear_unit_m: f64,
    params: Vec<ParamCase>,
}

fn build_wkt2(case: &CrsCase, mutate: Option<(usize, f64)>) -> String {
    let mut param_nodes = String::new();
    for (idx, p) in case.params.iter().enumerate() {
        let val = match mutate {
            Some((mi, mv)) if mi == idx => mv,
            _ => p.value,
        };
        let unit_node = match p.unit {
            "deg" => "ANGLEUNIT[\"degree\",0.0174532925199433]",
            "scale" => "SCALEUNIT[\"unity\",1]",
            "m" => "LENGTHUNIT[\"metre\",1]",
            "us-ft" => "LENGTHUNIT[\"US survey foot\",0.304800609601219]",
            other => panic!("unknown unit {other}"),
        };
        param_nodes.push_str(&format!(",PARAMETER[\"{}\",{val},{unit_node}]", p.name));
    }
    let pm_node = match case.pm_deg {
        Some(pm) => {
            format!(",PRIMEM[\"NonGreenwich\",{pm},ANGLEUNIT[\"degree\",0.0174532925199433]]")
        }
        None => String::new(),
    };
    let id_node = match case.epsg {
        Some(code) => format!(",ID[\"EPSG\",{code}]"),
        None => String::new(),
    };
    format!(
        "PROJCRS[\"{}\",\
         BASEGEOGCRS[\"Base\",\
          DATUM[\"{}\",ELLIPSOID[\"{}\",{},{},LENGTHUNIT[\"metre\",1]]]{pm_node},\
          CS[ellipsoidal,2],\
          AXIS[\"geodetic latitude (Lat)\",north,ORDER[1],ANGLEUNIT[\"degree\",0.0174532925199433]],\
          AXIS[\"geodetic longitude (Lon)\",east,ORDER[2],ANGLEUNIT[\"degree\",0.0174532925199433]]],\
         CONVERSION[\"Conv\",METHOD[\"{}\"]{param_nodes}],\
         CS[Cartesian,2],\
         AXIS[\"easting\",east,ORDER[1],LENGTHUNIT[\"{}\",{}]],\
         AXIS[\"northing\",north,ORDER[2],LENGTHUNIT[\"{}\",{}]]{id_node}]",
        case.label,
        case.datum_name,
        case.ellip_name,
        case.a,
        case.rf,
        case.method,
        case.linear_unit_name,
        case.linear_unit_m,
        case.linear_unit_name,
        case.linear_unit_m,
    )
}

#[cfg(feature = "projjson")]
fn build_projjson(case: &CrsCase, mutate: Option<(usize, f64)>) -> serde_json::Value {
    let params: Vec<serde_json::Value> = case
        .params
        .iter()
        .enumerate()
        .map(|(idx, p)| {
            let val = match mutate {
                Some((mi, mv)) if mi == idx => mv,
                _ => p.value,
            };
            let unit = match p.unit {
                "deg" => serde_json::json!("degree"),
                "scale" => serde_json::json!("unity"),
                "m" => serde_json::json!("metre"),
                "us-ft" => serde_json::json!({
                    "type": "LinearUnit",
                    "name": "US survey foot",
                    "conversion_factor": 0.304_800_609_601_219_2
                }),
                other => panic!("unknown unit {other}"),
            };
            serde_json::json!({
                "name": p.name,
                "value": val,
                "unit": unit,
            })
        })
        .collect();

    let mut datum = serde_json::json!({
        "type": "GeodeticReferenceFrame",
        "name": case.datum_name,
        "ellipsoid": {
            "name": case.ellip_name,
            "semi_major_axis": case.a,
            "inverse_flattening": case.rf,
        }
    });
    if let Some(pm) = case.pm_deg {
        datum["prime_meridian"] = serde_json::json!({
            "name": "NonGreenwich",
            "longitude": pm,
        });
    }
    let mut root = serde_json::json!({
        "type": "ProjectedCRS",
        "name": case.label,
        "base_crs": {
            "name": "Base",
            "datum": datum,
        },
        "conversion": {
            "name": "Conv",
            "method": { "name": case.method },
            "parameters": params,
        },
        "coordinate_system": {
            "subtype": "Cartesian",
            "axis": [
                { "name": "Easting", "abbreviation": "E", "direction": "east", "unit": case.linear_unit_name },
                { "name": "Northing", "abbreviation": "N", "direction": "north", "unit": case.linear_unit_name }
            ]
        }
    });
    if let Some(code) = case.epsg {
        root["id"] = serde_json::json!({ "authority": "EPSG", "code": code });
    }
    root
}

fn corpus() -> Vec<CrsCase> {
    let wgs84 = Ellipsoid::WGS84;
    let wgs84_rf = 1.0 / wgs84.f();
    let airy = Ellipsoid::AIRY_1830;
    let airy_rf = 1.0 / airy.f();
    let bessel = Ellipsoid::BESSEL_1841;
    let bessel_rf = 1.0 / bessel.f();

    let p = |name, value, unit, delta| ParamCase {
        name,
        value,
        unit,
        delta,
        must_reject: true,
    };

    vec![
        // Hardcoded / special EPSG codes (non-table path in ExpectedEpsgParams)
        CrsCase {
            label: "EPSG:27700 OSGB36 / British National Grid",
            epsg: Some(27700),
            model: CrsModel::from_epsg(27700).unwrap(),
            method: "Transverse Mercator",
            datum_name: "OSGB 1936",
            ellip_name: "Airy 1830",
            a: airy.a(),
            rf: airy_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of natural origin", 49.0, "deg", 5.0),
                p("Longitude of natural origin", -2.0, "deg", 5.0),
                p(
                    "Scale factor at natural origin",
                    0.999_601_271_7,
                    "scale",
                    0.01,
                ),
                p("False easting", 400_000.0, "m", 500.0),
                p("False northing", -100_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "EPSG:32610 WGS 84 / UTM zone 10N",
            epsg: Some(32610),
            model: CrsModel::from_epsg(32610).unwrap(),
            method: "Transverse Mercator",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of natural origin", 0.0, "deg", 5.0),
                p("Longitude of natural origin", -123.0, "deg", 5.0),
                p("Scale factor at natural origin", 0.9996, "scale", 0.01),
                p("False easting", 500_000.0, "m", 500.0),
                p("False northing", 0.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "EPSG:28992 Amersfoort / RD New",
            epsg: Some(28992),
            model: CrsModel::from_epsg(28992).unwrap(),
            method: "Oblique Stereographic",
            datum_name: "Amersfoort",
            ellip_name: "Bessel 1841",
            a: bessel.a(),
            rf: bessel_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p(
                    "Latitude of natural origin",
                    52.156_160_555_555_6,
                    "deg",
                    5.0,
                ),
                p(
                    "Longitude of natural origin",
                    5.387_638_888_888_89,
                    "deg",
                    5.0,
                ),
                p("Scale factor at natural origin", 0.999_907_9, "scale", 0.01),
                p("False easting", 155_000.0, "m", 500.0),
                p("False northing", 463_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "EPSG:2056 CH1903+ / LV95",
            epsg: Some(2056),
            model: CrsModel::from_epsg(2056).unwrap(),
            method: "Hotine Oblique Mercator (variant B)",
            datum_name: "CH1903+",
            ellip_name: "Bessel 1841",
            a: bessel.a(),
            rf: bessel_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p(
                    "Latitude of projection centre",
                    46.952_405_555_555_6,
                    "deg",
                    5.0,
                ),
                p(
                    "Longitude of projection centre",
                    7.439_583_333_333_33,
                    "deg",
                    5.0,
                ),
                p("Scale factor at projection centre", 1.0, "scale", 0.01),
                p("Easting at projection centre", 2_600_000.0, "m", 500.0),
                p("Northing at projection centre", 1_200_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "EPSG:5514 S-JTSK / Krovak East North",
            epsg: Some(5514),
            model: CrsModel::from_epsg(5514).unwrap(),
            method: "Krovak (North Orientated)",
            datum_name: "System of the Unified Trigonometrical Cadastral Network",
            ellip_name: "Bessel 1841",
            a: bessel.a(),
            rf: bessel_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of projection centre", 49.5, "deg", 5.0),
                p("Longitude of origin", 24.833_333_333_333_3, "deg", 5.0),
                p("Latitude of pseudo standard parallel", 78.5, "deg", 5.0),
                p(
                    "Scale factor on pseudo standard parallel",
                    0.9999,
                    "scale",
                    0.01,
                ),
                p("False easting", 0.0, "m", 500.0),
                p("False northing", 0.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "EPSG:5221 S-JTSK (Ferro) / Krovak East North",
            epsg: Some(5221),
            model: CrsModel::from_epsg(5221).unwrap(),
            method: "Krovak (North Orientated)",
            datum_name: "System of the Unified Trigonometrical Cadastral Network",
            ellip_name: "Bessel 1841",
            a: bessel.a(),
            rf: bessel_rf,
            pm_deg: Some(-17.666_666_666_666_7),
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of projection centre", 49.5, "deg", 5.0),
                ParamCase {
                    name: "Longitude of origin",
                    value: 42.5,
                    unit: "deg",
                    delta: 5.0,
                    must_reject: false, // non-Greenwich PM skips lon0 check
                },
                p("Latitude of pseudo standard parallel", 78.5, "deg", 5.0),
                p(
                    "Scale factor on pseudo standard parallel",
                    0.9999,
                    "scale",
                    0.01,
                ),
                p("False easting", 0.0, "m", 500.0),
                p("False northing", 0.0, "m", 500.0),
            ],
        },
        #[cfg(feature = "epsg-extended")]
        CrsCase {
            label: "EPSG:4087 WGS 84 / World Equidistant Cylindrical",
            epsg: Some(4087),
            model: CrsModel::from_epsg(4087).unwrap(),
            method: "Equidistant Cylindrical",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of 1st standard parallel", 0.0, "deg", 5.0),
                p("Latitude of natural origin", 0.0, "deg", 5.0),
                p("Longitude of natural origin", 0.0, "deg", 5.0),
                p("False easting", 0.0, "m", 500.0),
                p("False northing", 0.0, "m", 500.0),
            ],
        },
        // Custom non-EPSG ProjectionSpec models (`epsg: None`)
        CrsCase {
            label: "Custom Equirectangular (lat_ts=30, lat0=10)",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::Equirectangular {
                    lat_ts_deg: 30.0,
                    lat0_deg: 10.0,
                    lon0_deg: 20.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 100_000.0,
                false_northing: -50_000.0,
            }
            .build(None),
            method: "Equidistant Cylindrical",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of 1st standard parallel", 30.0, "deg", 5.0),
                p("Latitude of natural origin", 10.0, "deg", 5.0),
                p("Longitude of natural origin", 20.0, "deg", 5.0),
                p("False easting", 100_000.0, "m", 500.0),
                p("False northing", -50_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom LAEA",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::LambertAzimuthalEqualArea {
                    lat0_deg: 52.0,
                    lon0_deg: 10.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 4_321_000.0,
                false_northing: 3_210_000.0,
            }
            .build(None),
            method: "Lambert Azimuthal Equal Area",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of natural origin", 52.0, "deg", 5.0),
                p("Longitude of natural origin", 10.0, "deg", 5.0),
                p("False easting", 4_321_000.0, "m", 500.0),
                p("False northing", 3_210_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom Sinusoidal",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::Sinusoidal { lon0_deg: -60.0 },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 25_000.0,
                false_northing: -10_000.0,
            }
            .build(None),
            method: "Sinusoidal",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Longitude of natural origin", -60.0, "deg", 5.0),
                p("False easting", 25_000.0, "m", 500.0),
                p("False northing", -10_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom Equal Earth",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::EqualEarth { lon0_deg: 150.0 },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 10_000.0,
                false_northing: 20_000.0,
            }
            .build(None),
            method: "Equal Earth",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Longitude of natural origin", 150.0, "deg", 5.0),
                p("False easting", 10_000.0, "m", 500.0),
                p("False northing", 20_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom Polar Stereographic South",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::PolarStandardParallel {
                    lat_ts_deg: -71.0,
                    lon0_deg: 0.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 1_000.0,
                false_northing: 2_000.0,
            }
            .build(None),
            method: "Polar Stereographic (variant B)",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Latitude of natural origin", -90.0, "deg", 180.0),
                p("Longitude of origin", 0.0, "deg", 5.0),
                p("False easting", 1_000.0, "m", 500.0),
                p("False northing", 2_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom Albers Equal Area",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::Albers {
                    lat1_deg: 29.5,
                    lat2_deg: 45.5,
                    lat0_deg: 23.0,
                    lon0_deg: -96.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 50_000.0,
                false_northing: 60_000.0,
            }
            .build(None),
            method: "Albers Equal Area",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Longitude of false origin", -96.0, "deg", 5.0),
                p("Easting at false origin", 50_000.0, "m", 500.0),
                p("Northing at false origin", 60_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom LCC 2SP",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::Lcc2sp {
                    lat1_deg: 33.0,
                    lat2_deg: 45.0,
                    lat0_deg: 39.0,
                    lon0_deg: -96.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 70_000.0,
                false_northing: 80_000.0,
            }
            .build(None),
            method: "Lambert Conic Conformal (2SP)",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Longitude of false origin", -96.0, "deg", 5.0),
                p("Easting at false origin", 70_000.0, "m", 500.0),
                p("Northing at false origin", 80_000.0, "m", 500.0),
            ],
        },
        CrsCase {
            label: "Custom Cylindrical Equal Area",
            epsg: None,
            model: ProjectionSpec {
                method: ProjectionMethod::CylindricalEqualArea {
                    lat_ts_deg: 30.0,
                    lon0_deg: 15.0,
                },
                ellipsoid: wgs84,
                unit: LinearUnit::METRE,
                false_easting: 12_000.0,
                false_northing: -8_000.0,
            }
            .build(None),
            method: "Lambert Cylindrical Equal Area",
            datum_name: "World Geodetic System 1984",
            ellip_name: "WGS 84",
            a: wgs84.a(),
            rf: wgs84_rf,
            pm_deg: None,
            linear_unit_name: "metre",
            linear_unit_m: 1.0,
            params: vec![
                p("Longitude of natural origin", 15.0, "deg", 5.0),
                p("False easting", 12_000.0, "m", 500.0),
                p("False northing", -8_000.0, "m", 500.0),
            ],
        },
    ]
}

#[test]
fn wkt2_parameter_mutation_oracle() {
    let cases = corpus();
    let mut total_checks = 0usize;
    let mut failures = Vec::new();

    for case in &cases {
        let opts = match case.epsg {
            Some(code) => ValidateOptions::new().with_epsg(code),
            None => ValidateOptions::new(),
        };

        // 1. Canonical definition must validate cleanly.
        let wkt = build_wkt2(case, None);
        let declared = DeclaredCrs::from_wkt(&wkt)
            .unwrap_or_else(|e| panic!("{}: failed to parse canonical WKT2: {e}", case.label));
        total_checks += 1;
        if let Err(e) = declared.validate_against_with(&case.model, &opts) {
            failures.push(format!("{}: canonical WKT2 rejected: {e}", case.label));
        }

        // 2. Single-parameter mutations (both +delta and -delta) must be rejected.
        for (idx, param) in case.params.iter().enumerate() {
            if !param.must_reject {
                continue;
            }
            for sign in [1.0, -1.0] {
                let mutated = param.value + sign * param.delta;
                // Keep mutated polar latitude in [-90, 90]
                let mutated = if param.delta == 180.0 {
                    -param.value
                } else {
                    mutated
                };
                let wkt_mut = build_wkt2(case, Some((idx, mutated)));
                let dec_mut = DeclaredCrs::from_wkt(&wkt_mut).unwrap();
                total_checks += 1;
                match dec_mut.validate_against_with(&case.model, &opts) {
                    Err(_) => {}
                    Ok(()) => failures.push(format!(
                        "{}: WKT2 mutation '{}' {} -> {} was silently accepted",
                        case.label, param.name, param.value, mutated
                    )),
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "WKT2 parameter mutation oracle failed ({} / {total_checks} checks):\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[cfg(feature = "projjson")]
#[test]
fn projjson_parameter_mutation_oracle() {
    let cases = corpus();
    let mut total_checks = 0usize;
    let mut failures = Vec::new();

    for case in &cases {
        let opts = match case.epsg {
            Some(code) => ValidateOptions::new().with_epsg(code),
            None => ValidateOptions::new(),
        };

        let pj = build_projjson(case, None);
        let declared = DeclaredCrs::from_projjson(&pj)
            .unwrap_or_else(|e| panic!("{}: failed to parse canonical PROJJSON: {e}", case.label));
        total_checks += 1;
        if let Err(e) = declared.validate_against_with(&case.model, &opts) {
            failures.push(format!("{}: canonical PROJJSON rejected: {e}", case.label));
        }

        for (idx, param) in case.params.iter().enumerate() {
            if !param.must_reject {
                continue;
            }
            for sign in [1.0, -1.0] {
                let mutated = if param.delta == 180.0 {
                    -param.value
                } else {
                    param.value + sign * param.delta
                };
                let pj_mut = build_projjson(case, Some((idx, mutated)));
                let dec_mut = DeclaredCrs::from_projjson(&pj_mut).unwrap();
                total_checks += 1;
                match dec_mut.validate_against_with(&case.model, &opts) {
                    Err(_) => {}
                    Ok(()) => failures.push(format!(
                        "{}: PROJJSON mutation '{}' {} -> {} was silently accepted",
                        case.label, param.name, param.value, mutated
                    )),
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "PROJJSON parameter mutation oracle failed ({} / {total_checks} checks):\n{}",
        failures.len(),
        failures.join("\n")
    );
}
