//! Differential and parametric oracle for Hotine Oblique Mercator WKT1, WKT2, and PROJJSON
//! validation against `CrsModel`.
//!
//! Reference pin: `pyproj 3.8.0` / `PROJ 9.8.1` (EPSG:3168, EPSG:26931, EPSG:3078).
//! Deterministic sweep seed: `202612130818`.
//!
//! Hotine Oblique Mercator (`+proj=omerc`, EPSG Variants A & B) declares `lonc` ("Longitude of
//! projection centre" / `longitude_of_center`), whereas `HotineObliqueMercator::lon0` is the
//! derived aposphere equator-crossing longitude `lambda0`. Validation must compare the declared
//! centre longitude against `lonc`, not `lambda0`.

use pure_proj::projections::{HotineObliqueMercator, HotineObliqueMercatorParams};
use pure_proj::wkt::{DeclaredCrs, MismatchKind, ValidateOptions, extract_epsg};
use pure_proj::{CrsModel, Ellipsoid, Projection};

// Pinned verbatim from pyproj 3.8.0 / PROJ 9.8.1: pyproj.CRS.from_epsg(3168).to_wkt("WKT2_2019")
const WKT2_EPSG_3168: &str = r#"PROJCRS["Kertau (RSO) / RSO Malaya (m)",BASEGEOGCRS["Kertau (RSO)",DATUM["Kertau (RSO)",ELLIPSOID["Everest 1830 (RSO 1969)",6377295.664,300.8017,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4751]],CONVERSION["Rectified Skew Orthomorphic Malaya Grid (metre)",METHOD["Hotine Oblique Mercator (variant A)",ID["EPSG",9812]],PARAMETER["Latitude of projection centre",4,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of projection centre",102.25,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8812]],PARAMETER["Azimuth at projection centre",323.0257905,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8813]],PARAMETER["Angle from Rectified to Skew Grid",323.130102361111,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8814]],PARAMETER["Scale factor at projection centre",0.99984,SCALEUNIT["unity",1],ID["EPSG",8815]],PARAMETER["False easting",804670.24,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Malaysia - West Malaysia onshore."],BBOX[1.21,99.59,6.72,104.6]],ID["EPSG",3168]]"#;

// Pinned verbatim from pyproj 3.8.0 / PROJ 9.8.1: pyproj.CRS.from_epsg(3168).to_wkt("WKT1_GDAL")
const WKT1_EPSG_3168: &str = r#"PROJCS["Kertau (RSO) / RSO Malaya (m)",GEOGCS["Kertau (RSO)",DATUM["Kertau_RSO",SPHEROID["Everest 1830 (RSO 1969)",6377295.664,300.8017,AUTHORITY["EPSG","7056"]],AUTHORITY["EPSG","6751"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4751"]],PROJECTION["Hotine_Oblique_Mercator"],PARAMETER["latitude_of_center",4],PARAMETER["longitude_of_center",102.25],PARAMETER["azimuth",323.0257905],PARAMETER["rectified_grid_angle",323.130102361111],PARAMETER["scale_factor",0.99984],PARAMETER["false_easting",804670.24],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","3168"]]"#;

#[cfg(feature = "projjson")]
const PROJJSON_EPSG_3168: &str = r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"Kertau (RSO) / RSO Malaya (m)","base_crs":{"type":"GeographicCRS","name":"Kertau (RSO)","datum":{"type":"GeodeticReferenceFrame","name":"Kertau (RSO)","ellipsoid":{"name":"Everest 1830 (RSO 1969)","semi_major_axis":6377295.664,"inverse_flattening":300.8017}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4751}},"conversion":{"name":"Rectified Skew Orthomorphic Malaya Grid (metre)","method":{"name":"Hotine Oblique Mercator (variant A)","id":{"authority":"EPSG","code":9812}},"parameters":[{"name":"Latitude of projection centre","value":4,"unit":"degree","id":{"authority":"EPSG","code":8811}},{"name":"Longitude of projection centre","value":102.25,"unit":"degree","id":{"authority":"EPSG","code":8812}},{"name":"Azimuth at projection centre","value":323.0257905,"unit":"degree","id":{"authority":"EPSG","code":8813}},{"name":"Angle from Rectified to Skew Grid","value":323.130102361111,"unit":"degree","id":{"authority":"EPSG","code":8814}},{"name":"Scale factor at projection centre","value":0.99984,"unit":"unity","id":{"authority":"EPSG","code":8815}},{"name":"False easting","value":804670.24,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"N","direction":"north","unit":"metre"}]},"id":{"authority":"EPSG","code":3168}}"#;

#[cfg(feature = "epsg-extended")]
const WKT2_EPSG_26931: &str = r#"PROJCRS["NAD83 / Alaska zone 1",BASEGEOGCRS["NAD83",DATUM["North American Datum 1983",ELLIPSOID["GRS 1980",6378137,298.257222101,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4269]],CONVERSION["SPCS83 Alaska zone 1 (meter)",METHOD["Hotine Oblique Mercator (variant A)",ID["EPSG",9812]],PARAMETER["Latitude of projection centre",57,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of projection centre",-133.666666666667,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8812]],PARAMETER["Azimuth at projection centre",323.130102361111,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8813]],PARAMETER["Angle from Rectified to Skew Grid",323.130102361111,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8814]],PARAMETER["Scale factor at projection centre",0.9999,SCALEUNIT["unity",1],ID["EPSG",8815]],PARAMETER["False easting",5000000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",-5000000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",26931]]"#;

#[cfg(feature = "epsg-extended")]
const WKT2_EPSG_3078: &str = r#"PROJCRS["NAD83 / Michigan Oblique Mercator",BASEGEOGCRS["NAD83",DATUM["North American Datum 1983",ELLIPSOID["GRS 1980",6378137,298.257222101,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4269]],CONVERSION["Michigan Oblique Mercator (meter)",METHOD["Hotine Oblique Mercator (variant A)",ID["EPSG",9812]],PARAMETER["Latitude of projection centre",45.3091666666667,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of projection centre",-86,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8812]],PARAMETER["Azimuth at projection centre",337.25556,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8813]],PARAMETER["Angle from Rectified to Skew Grid",337.25556,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8814]],PARAMETER["Scale factor at projection centre",0.9996,SCALEUNIT["unity",1],ID["EPSG",8815]],PARAMETER["False easting",2546731.496,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",-4354009.816,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",3078]]"#;

#[test]
fn epsg_3168_official_wkt2_wkt1_and_projjson_validate() {
    let model = CrsModel::from_epsg(3168).expect("EPSG:3168 built-in");
    let opts = ValidateOptions::new().with_epsg(3168);

    // WKT2: extract_epsg, CrsModel::from_wkt_with_authority, and DeclaredCrs::validate_against
    assert_eq!(extract_epsg(WKT2_EPSG_3168), Some(3168));
    let (parsed_wkt2, code_wkt2) =
        CrsModel::from_wkt_with_authority(WKT2_EPSG_3168).expect("EPSG:3168 WKT2 must parse");
    assert_eq!(code_wkt2, Some(3168));
    assert_eq!(parsed_wkt2, model);

    let decl_wkt2 = DeclaredCrs::from_wkt(WKT2_EPSG_3168).expect("parse WKT2");
    decl_wkt2
        .validate_against(&model)
        .expect("EPSG:3168 WKT2 must validate without EPSG override");
    decl_wkt2
        .validate_against_with(&model, &opts)
        .expect("EPSG:3168 WKT2 must validate with EPSG override");

    // WKT1: extract_epsg, CrsModel::from_wkt_with_authority, and DeclaredCrs::validate_against
    assert_eq!(extract_epsg(WKT1_EPSG_3168), Some(3168));
    let (parsed_wkt1, code_wkt1) =
        CrsModel::from_wkt_with_authority(WKT1_EPSG_3168).expect("EPSG:3168 WKT1 must parse");
    assert_eq!(code_wkt1, Some(3168));
    assert_eq!(parsed_wkt1, model);

    let decl_wkt1 = DeclaredCrs::from_wkt(WKT1_EPSG_3168).expect("parse WKT1");
    decl_wkt1
        .validate_against(&model)
        .expect("EPSG:3168 WKT1 must validate without EPSG override");
    decl_wkt1
        .validate_against_with(&model, &opts)
        .expect("EPSG:3168 WKT1 must validate with EPSG override");

    // Tampered WKT2 using derived equator-crossing lambda0 (~105.2364°) instead of lonc (102.25°)
    // MUST still be rejected as CentralMeridian.
    let tampered = WKT2_EPSG_3168.replace("102.25", "105.23644288274969");
    let err = DeclaredCrs::from_wkt(&tampered)
        .expect("parse tampered WKT2")
        .validate_against(&model)
        .expect_err("tampered lonc must fail validation");
    assert!(
        matches!(err.kind(), MismatchKind::CentralMeridian { .. }),
        "expected CentralMeridian mismatch, got {err:?}"
    );
    assert_eq!(extract_epsg(&tampered), None);

    #[cfg(feature = "projjson")]
    {
        let val: serde_json::Value =
            serde_json::from_str(PROJJSON_EPSG_3168).expect("parse PROJJSON");
        let decl_pj = DeclaredCrs::from_projjson(&val).expect("DeclaredCrs::from_projjson");
        decl_pj
            .validate_against(&model)
            .expect("EPSG:3168 PROJJSON must validate without EPSG override");
        decl_pj
            .validate_against_with(&model, &opts)
            .expect("EPSG:3168 PROJJSON must validate with EPSG override");
    }
}

#[cfg(feature = "epsg-extended")]
#[test]
fn extended_hom_epsg_models_validate_directly_without_epsg_override() {
    for (code, wkt2, true_lonc, wrong_lonc) in [
        (26931u32, WKT2_EPSG_26931, "-133.666666666667", "-101.51384"),
        (3078u32, WKT2_EPSG_3078, "-86", "-69.43098"),
    ] {
        let model = CrsModel::from_epsg(code).expect("extended HOM EPSG");
        let decl = DeclaredCrs::from_wkt(wkt2).expect("parse WKT2");
        decl.validate_against(&model)
            .unwrap_or_else(|e| panic!("EPSG:{code} validate_against failed: {e:?}"));

        let tampered = wkt2.replace(
            &format!(r#"PARAMETER["Longitude of projection centre",{true_lonc}"#),
            &format!(r#"PARAMETER["Longitude of projection centre",{wrong_lonc}"#),
        );
        let err = DeclaredCrs::from_wkt(&tampered)
            .expect("parse tampered WKT2")
            .validate_against(&model)
            .expect_err("tampered lonc must fail validation");
        assert!(
            matches!(err.kind(), MismatchKind::CentralMeridian { .. }),
            "EPSG:{code} expected CentralMeridian mismatch, got {err:?}"
        );
    }
}

#[test]
fn deterministic_parametric_hom_wkt_oracle_sweep() {
    let mut state: u64 = 2026_1213_0818;
    let mut next_u64 = || -> u64 {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        state
    };

    let lats = [-50.0, -30.0, -15.0, 4.0, 25.0, 45.0, 57.0, 70.0];
    let alphas = [15.0, 35.0, 60.0, 300.0, 323.025_790_5, 337.255_56];

    let mut checked = 0usize;
    let mut failures = Vec::new();

    for i in 0..96usize {
        let lat0_deg = lats[i % lats.len()];
        let alpha_deg = alphas[(i / lats.len()) % alphas.len()];
        let gamma_deg = alpha_deg;
        let no_uoff = (i & 1) == 0;
        let u = (next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        let lonc_deg = -170.0 + 340.0 * u;
        let fe = ((next_u64() % 10) as f64) * 500_000.0;
        let fn_ = -2_000_000.0 + ((next_u64() % 10) as f64) * 500_000.0;
        let k0 = 0.9996;

        let hom = HotineObliqueMercator::new(HotineObliqueMercatorParams {
            ellip: Ellipsoid::WGS84,
            lat0_deg,
            lonc_deg,
            alpha_deg,
            gamma_deg,
            k0,
            false_easting: fe,
            false_northing: fn_,
            no_uoff,
        });
        let model = CrsModel::new(Projection::HotineObliqueMercator(hom));

        let method = if no_uoff {
            "Hotine Oblique Mercator (variant A)"
        } else {
            "Hotine Oblique Mercator (variant B)"
        };
        let wkt2 = format!(
            r#"PROJCRS["Synthetic HOM {i}",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]]],CONVERSION["Synthetic",METHOD["{method}"],PARAMETER["Latitude of projection centre",{lat0_deg},ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Longitude of projection centre",{lonc_deg},ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Azimuth at projection centre",{alpha_deg},ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Angle from Rectified to Skew Grid",{gamma_deg},ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Scale factor at projection centre",{k0},SCALEUNIT["unity",1]],PARAMETER["False easting",{fe},LENGTHUNIT["metre",1]],PARAMETER["False northing",{fn_},LENGTHUNIT["metre",1]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]]]"#
        );

        checked += 1;
        let decl = DeclaredCrs::from_wkt(&wkt2).expect("parse synthetic HOM WKT2");
        if let Err(e) = decl.validate_against(&model) {
            failures.push(format!(
                "case {i} (lat0={lat0_deg}, lonc={lonc_deg:.4}, alpha={alpha_deg}, no_uoff={no_uoff}): {e:?}"
            ));
        }

        // Tamper check: shifting lonc by +0.5 deg MUST be rejected as CentralMeridian.
        let bad_lonc = lonc_deg + 0.5;
        let bad_wkt2 = wkt2.replace(
            &format!(r#"PARAMETER["Longitude of projection centre",{lonc_deg}"#),
            &format!(r#"PARAMETER["Longitude of projection centre",{bad_lonc}"#),
        );
        let err = DeclaredCrs::from_wkt(&bad_wkt2)
            .expect("parse tampered synthetic HOM WKT2")
            .validate_against(&model)
            .expect_err("tampered lonc must fail");
        assert!(
            matches!(err.kind(), MismatchKind::CentralMeridian { .. }),
            "case {i}: expected CentralMeridian on tampered lonc, got {err:?}"
        );
    }

    assert!(
        failures.is_empty(),
        "{}/{} synthetic HOM WKT2 cases failed validate_against:\n{}",
        failures.len(),
        checked,
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
