//! Differential oracle for Krovak (`EPSG:5514`, `EPSG:5513`, `EPSG:5221`, `EPSG:2065`)
//! WKT1, WKT2, and PROJJSON parameter extraction and validation.
//!
//! Authentic CRS definitions exported from PROJ 9.8.1 (`pyproj 3.8.0`).
//! Seed for deterministic sweep: `2026_1213_1345` (SplitMix64, 200 cases).

use pure_proj::wkt::{DeclaredCrs, ValidateOptions};
use pure_proj::{CrsError, CrsModel};

const EPSG_5514_WKT2: &str = r#"PROJCRS["S-JTSK / Krovak East North",BASEGEOGCRS["S-JTSK",DATUM["System of the Unified Trigonometrical Cadastral Network",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4156]],CONVERSION["Krovak East North (Greenwich)",METHOD["Krovak (North Orientated)",ID["EPSG",1041]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",24.8333333333333,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",5514]]"#;

const EPSG_5514_WKT1: &str = r#"PROJCS["S-JTSK / Krovak East North",GEOGCS["S-JTSK",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","6156"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4156"]],PROJECTION["Krovak"],PARAMETER["latitude_of_center",49.5],PARAMETER["longitude_of_center",24.8333333333333],PARAMETER["azimuth",30.2881397527778],PARAMETER["pseudo_standard_parallel_1",78.5],PARAMETER["scale_factor",0.9999],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","5514"]]"#;

const EPSG_5513_WKT2: &str = r#"PROJCRS["S-JTSK / Krovak",BASEGEOGCRS["S-JTSK",DATUM["System of the Unified Trigonometrical Cadastral Network",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4156]],CONVERSION["Krovak (Greenwich)",METHOD["Krovak",ID["EPSG",9819]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",24.8333333333333,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["southing (X)",south,ORDER[1],LENGTHUNIT["metre",1]],AXIS["westing (Y)",west,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",5513]]"#;

const EPSG_5221_WKT2: &str = r#"PROJCRS["S-JTSK (Ferro) / Krovak East North",BASEGEOGCRS["S-JTSK (Ferro)",DATUM["System of the Unified Trigonometrical Cadastral Network (Ferro)",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Ferro",-17.6666666666667,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4818]],CONVERSION["Krovak East North",METHOD["Krovak (North Orientated)",ID["EPSG",1041]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",42.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",5221]]"#;

const EPSG_2065_WKT2: &str = r#"PROJCRS["S-JTSK (Ferro) / Krovak",BASEGEOGCRS["S-JTSK (Ferro)",DATUM["System of the Unified Trigonometrical Cadastral Network (Ferro)",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Ferro",-17.6666666666667,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4818]],CONVERSION["Krovak",METHOD["Krovak",ID["EPSG",9819]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",42.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["southing (X)",south,ORDER[1],LENGTHUNIT["metre",1]],AXIS["westing (Y)",west,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",2065]]"#;

#[derive(Clone)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

fn build_krovak_wkt2(
    code: u32,
    ferro: bool,
    lat0: f64,
    lon0: f64,
    k0: f64,
    fe: f64,
    fn_: f64,
) -> String {
    let (geog_name, datum_name, pm_name, pm_val, geog_epsg) = if ferro {
        (
            "S-JTSK (Ferro)",
            "System of the Unified Trigonometrical Cadastral Network (Ferro)",
            "Ferro",
            -17.6666666666667,
            4818,
        )
    } else {
        (
            "S-JTSK",
            "System of the Unified Trigonometrical Cadastral Network",
            "Greenwich",
            0.0,
            4156,
        )
    };
    // Keep orientation consistent with the authentic fixtures so the sweep
    // varies only the intended numeric parameter.
    let (method, method_id, x, y) = match code {
        5513 | 2065 => ("Krovak", 9819, "south", "west"),
        _ => ("Krovak (North Orientated)", 1041, "east", "north"),
    };
    format!(
        r#"PROJCRS["S-JTSK / Krovak",BASEGEOGCRS["{geog_name}",DATUM["{datum_name}",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["{pm_name}",{pm_val},ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",{geog_epsg}]],CONVERSION["Krovak",METHOD["{method}",ID["EPSG",{method_id}]],PARAMETER["Latitude of projection centre",{lat0},ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",{lon0},ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",{k0},SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",{fe},LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",{fn_},LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["{x}ing (X)",{x},ORDER[1],LENGTHUNIT["metre",1]],AXIS["{y}ing (Y)",{y},ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",{code}]]"#
    )
}

#[test]
fn krovak_authentic_proj_9_8_1_wkt1_and_wkt2_accepted() {
    for (name, code, wkt, expected_lon0) in [
        ("5514_wkt2", 5514u32, EPSG_5514_WKT2, 24.8333333333333),
        ("5514_wkt1", 5514u32, EPSG_5514_WKT1, 24.8333333333333),
        ("5513_wkt2", 5513u32, EPSG_5513_WKT2, 24.8333333333333),
        ("5221_wkt2", 5221u32, EPSG_5221_WKT2, 42.5),
        ("2065_wkt2", 2065u32, EPSG_2065_WKT2, 42.5),
    ] {
        let declared =
            DeclaredCrs::from_wkt(wkt).unwrap_or_else(|e| panic!("{name} parse failed: {e}"));
        let proj = declared
            .projection()
            .unwrap_or_else(|| panic!("{name} missing projection"));
        assert!(
            proj.k0.is_some_and(|v| (v - 0.9999).abs() < 1e-9),
            "{name}: expected k0 = Some(0.9999), got {:?}",
            proj.k0
        );
        assert!(
            proj.lat0_deg.is_some_and(|v| (v - 49.5).abs() < 1e-9),
            "{name}: expected lat0_deg = Some(49.5), got {:?}",
            proj.lat0_deg
        );
        assert!(
            proj.lon0_deg
                .is_some_and(|v| (v - expected_lon0).abs() < 1e-6),
            "{name}: expected lon0_deg = Some({expected_lon0}), got {:?}",
            proj.lon0_deg
        );
        assert_eq!(proj.false_easting_m, Some(0.0), "{name} false_easting_m");
        assert_eq!(proj.false_northing_m, Some(0.0), "{name} false_northing_m");

        let (model, epsg) = CrsModel::from_wkt_with_authority(wkt)
            .unwrap_or_else(|e| panic!("{name} from_wkt failed: {e}"));
        assert_eq!(epsg, Some(code), "{name} resolved EPSG");
        declared
            .validate_against_with(&model, &ValidateOptions::new().with_epsg(code))
            .unwrap_or_else(|e| panic!("{name} validate_against_with failed: {e}"));
    }
}

#[test]
fn krovak_tampered_wkt1_and_wkt2_rejected() {
    let cases: &[(&str, u32, String)] = &[
        (
            "5514_wkt2_tampered_lon0",
            5514,
            EPSG_5514_WKT2.replace("24.8333333333333", "0.0"),
        ),
        (
            "5514_wkt2_tampered_lat0",
            5514,
            EPSG_5514_WKT2.replace(
                r#"PARAMETER["Latitude of projection centre",49.5"#,
                r#"PARAMETER["Latitude of projection centre",10.0"#,
            ),
        ),
        (
            "5514_wkt2_tampered_k0",
            5514,
            EPSG_5514_WKT2.replace("0.9999", "0.5"),
        ),
        (
            "5514_wkt2_tampered_fe",
            5514,
            EPSG_5514_WKT2.replace(
                r#"PARAMETER["False easting",0"#,
                r#"PARAMETER["False easting",999999"#,
            ),
        ),
        (
            "5514_wkt2_tampered_fn",
            5514,
            EPSG_5514_WKT2.replace(
                r#"PARAMETER["False northing",0"#,
                r#"PARAMETER["False northing",-888888"#,
            ),
        ),
        (
            "5514_wkt1_tampered_lon0",
            5514,
            EPSG_5514_WKT1.replace("24.8333333333333", "0.0"),
        ),
        (
            "5514_wkt1_tampered_lat0",
            5514,
            EPSG_5514_WKT1.replace(
                r#"PARAMETER["latitude_of_center",49.5]"#,
                r#"PARAMETER["latitude_of_center",10.0]"#,
            ),
        ),
        (
            "5514_wkt1_tampered_k0",
            5514,
            EPSG_5514_WKT1.replace("0.9999", "0.5"),
        ),
        (
            "5514_wkt1_tampered_fe",
            5514,
            EPSG_5514_WKT1.replace(
                r#"PARAMETER["false_easting",0]"#,
                r#"PARAMETER["false_easting",500000]"#,
            ),
        ),
        (
            "5514_wkt1_tampered_fn",
            5514,
            EPSG_5514_WKT1.replace(
                r#"PARAMETER["false_northing",0]"#,
                r#"PARAMETER["false_northing",500000]"#,
            ),
        ),
        (
            "5221_wkt2_tampered_lat0",
            5221,
            EPSG_5221_WKT2.replace(
                r#"PARAMETER["Latitude of projection centre",49.5"#,
                r#"PARAMETER["Latitude of projection centre",20.0"#,
            ),
        ),
        (
            "5221_wkt2_tampered_k0",
            5221,
            EPSG_5221_WKT2.replace("0.9999", "0.8"),
        ),
        (
            "5221_wkt2_tampered_fe",
            5221,
            EPSG_5221_WKT2.replace(
                r#"PARAMETER["False easting",0"#,
                r#"PARAMETER["False easting",123456"#,
            ),
        ),
        (
            "5221_wkt2_tampered_fn",
            5221,
            EPSG_5221_WKT2.replace(
                r#"PARAMETER["False northing",0"#,
                r#"PARAMETER["False northing",-123456"#,
            ),
        ),
    ];

    let mut failures = Vec::new();
    for (name, code, wkt) in cases {
        let model = CrsModel::from_epsg(*code).unwrap();
        let declared = DeclaredCrs::from_wkt(wkt).unwrap();
        let err_from_wkt = CrsModel::from_wkt_with_authority(wkt);
        let err_validate =
            declared.validate_against_with(&model, &ValidateOptions::new().with_epsg(*code));
        if !matches!(err_from_wkt, Err(CrsError::Mismatch { .. })) {
            failures.push(format!(
                "{name}: CrsModel::from_wkt_with_authority expected WktMismatch, got {err_from_wkt:?}"
            ));
        }
        if err_validate.is_ok() {
            failures.push(format!(
                "{name}: validate_against_with expected WktMismatch, got {err_validate:?}"
            ));
        }
    }

    assert!(
        failures.is_empty(),
        "Krovak tampered WKT oracle failed {}/{} checks:\n{}",
        failures.len(),
        cases.len() * 2,
        failures.join("\n")
    );
}

#[cfg(feature = "projjson")]
#[test]
fn krovak_authentic_and_tampered_projjson() {
    let base_5514: serde_json::Value = serde_json::from_str(r#"{"type":"ProjectedCRS","name":"S-JTSK / Krovak East North","base_crs":{"type":"GeographicCRS","name":"S-JTSK","datum":{"type":"GeodeticReferenceFrame","name":"System of the Unified Trigonometrical Cadastral Network","ellipsoid":{"name":"Bessel 1841","semi_major_axis":6377397.155,"inverse_flattening":299.1528128}},"id":{"authority":"EPSG","code":4156}},"conversion":{"name":"Krovak East North (Greenwich)","method":{"name":"Krovak (North Orientated)","id":{"authority":"EPSG","code":1041}},"parameters":[{"name":"Latitude of projection centre","value":49.5,"unit":"degree","id":{"authority":"EPSG","code":8811}},{"name":"Longitude of origin","value":24.8333333333333,"unit":"degree","id":{"authority":"EPSG","code":8833}},{"name":"Co-latitude of cone axis","value":30.2881397527778,"unit":"degree","id":{"authority":"EPSG","code":1036}},{"name":"Latitude of pseudo standard parallel","value":78.5,"unit":"degree","id":{"authority":"EPSG","code":8818}},{"name":"Scale factor on pseudo standard parallel","value":0.9999,"unit":"unity","id":{"authority":"EPSG","code":8819}},{"name":"False easting","value":0,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"X","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"Y","direction":"north","unit":"metre"}]},"id":{"authority":"EPSG","code":5514}}"#).unwrap();

    let model = CrsModel::from_epsg(5514).unwrap();
    let declared = DeclaredCrs::from_projjson(&base_5514).unwrap();
    assert!(
        declared
            .projection()
            .unwrap()
            .k0
            .is_some_and(|v| (v - 0.9999).abs() < 1e-9),
        "PROJJSON k0 must parse Scale factor on pseudo standard parallel"
    );
    declared
        .validate_against_with(&model, &ValidateOptions::new().with_epsg(5514))
        .expect("authentic EPSG:5514 PROJJSON must pass");

    let tampers: &[(&str, usize, f64)] = &[
        ("lat0", 0, 12.0),
        ("lon0", 1, -5.0),
        ("k0", 4, 0.75),
        ("fe", 5, 250_000.0),
        ("fn", 6, -250_000.0),
    ];
    let mut failures = Vec::new();
    for &(label, param_idx, bad_val) in tampers {
        let mut doc = base_5514.clone();
        doc["conversion"]["parameters"][param_idx]["value"] = serde_json::json!(bad_val);
        let d = DeclaredCrs::from_projjson(&doc).unwrap();
        let r = d.validate_against_with(&model, &ValidateOptions::new().with_epsg(5514));
        if r.is_ok() {
            failures.push(format!("{label}: expected WktMismatch, got {r:?}"));
        }
    }
    assert!(
        failures.is_empty(),
        "Krovak PROJJSON tamper oracle failed {}/{} cases:\n{}",
        failures.len(),
        tampers.len(),
        failures.join("\n")
    );
}

#[test]
fn krovak_seeded_tamper_sweep() {
    let mut rng = SplitMix64(2026_1213_1345);
    let total = 200usize;
    let mut failures = Vec::new();

    for idx in 0..total {
        let (code, ferro) = match idx % 4 {
            0 => (5514u32, false),
            1 => (5513u32, false),
            2 => (5221u32, true),
            _ => (2065u32, true),
        };
        let mut lat0 = 49.5;
        let mut lon0 = if ferro { 42.5 } else { 24.8333333333333 };
        let mut k0 = 0.9999;
        let mut fe = 0.0;
        let mut fn_ = 0.0;

        let should_reject = !idx.is_multiple_of(5);
        if should_reject {
            let sign = if rng.next_u64() & 1 == 0 { 1.0 } else { -1.0 };
            let field = (rng.next_u64() as usize) % (if ferro { 4 } else { 5 });
            match field {
                0 => lat0 += sign * (0.05 + rng.next_f64() * 20.0),
                1 => k0 += sign * (0.001 + rng.next_f64() * 0.2),
                2 => fe += sign * (50.0 + rng.next_f64() * 500_000.0),
                3 => fn_ += sign * (50.0 + rng.next_f64() * 500_000.0),
                _ => lon0 += sign * (0.05 + rng.next_f64() * 30.0),
            }
        }

        let wkt = build_krovak_wkt2(code, ferro, lat0, lon0, k0, fe, fn_);
        let res = CrsModel::from_wkt_with_authority(&wkt);
        if should_reject && !matches!(res, Err(CrsError::Mismatch { .. })) {
            failures.push(format!(
                "case {idx} (EPSG:{code}): expected WktMismatch, got {res:?}"
            ));
        } else if !should_reject && res.is_err() {
            failures.push(format!(
                "case {idx} (EPSG:{code}): expected Ok, got {res:?}"
            ));
        }
    }

    assert!(
        failures.is_empty(),
        "Krovak seeded sweep failed {}/{total} cases (first 5):\n{}",
        failures.len(),
        failures
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
