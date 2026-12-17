#![cfg(feature = "epsg-extended")]
//! Differential oracle for WKT1, WKT2:2019, and PROJJSON parsing and validation of
//! EPSG Geographic CRSes whose top-level code collides with a unit-of-measure code
//! (`EPSG:9003` = `IGS97` vs unit `9003` = US survey foot) or whose datum belongs to
//! the S-JTSK family (`EPSG:5228` = `S-JTSK/05` datum `1052`, `EPSG:8351` = `S-JTSK [JTSK03]`
//! datum `1201`).
//!
//! Reference definitions were captured verbatim from `pyproj 3.8.0` / `PROJ 9.8.1`.
//!
//! Reproduce:
//! `cargo test --all-features --test wkt_epsg_roundtrip_oracle`

use pure_proj::wkt::extract_epsg;
#[cfg(feature = "projjson")]
use pure_proj::wkt::{DeclaredCrs, ValidateOptions};
use pure_proj::{CrsError, CrsModel};

struct SplitMix64(u64);

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn pick<'a, T>(&mut self, slice: &'a [T]) -> &'a T {
        let idx = (self.next_u64() as usize) % slice.len();
        &slice[idx]
    }
}

struct ProjReference {
    epsg: u32,
    name: &'static str,
    wkt2: &'static str,
    wkt1: &'static str,
    #[cfg_attr(not(feature = "projjson"), allow(dead_code))]
    projjson: &'static str,
}

// Verbatim outputs from `pyproj 3.8.0` / `PROJ 9.8.1`.
const PROJ_REFS: &[ProjReference] = &[
    ProjReference {
        epsg: 5228,
        name: "S-JTSK/05",
        wkt2: r#"GEOGCRS["S-JTSK/05",DATUM["System of the Unified Trigonometrical Cadastral Network/05",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],USAGE[SCOPE["Geodesy."],AREA["Czechia."],BBOX[48.58,12.09,51.06,18.86]],ID["EPSG",5228],REMARK["Derived through projCRS 5515 to improve the scale and homogeneity of CRS 4156 within Czechia as a scientific working system, but CRS 4156 remains the legal system. See CRS code 5229 for Ferro-referenced alternative."]]"#,
        wkt1: r#"GEOGCS["S-JTSK/05",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network_05",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","1052"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","5228"]]"#,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"S-JTSK/05","datum":{"type":"GeodeticReferenceFrame","name":"System of the Unified Trigonometrical Cadastral Network/05","ellipsoid":{"name":"Bessel 1841","semi_major_axis":6377397.155,"inverse_flattening":299.1528128}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"scope":"Geodesy.","area":"Czechia.","bbox":{"south_latitude":48.58,"west_longitude":12.09,"north_latitude":51.06,"east_longitude":18.86},"id":{"authority":"EPSG","code":5228},"remarks":"Derived through projCRS 5515 to improve the scale and homogeneity of CRS 4156 within Czechia as a scientific working system, but CRS 4156 remains the legal system. See CRS code 5229 for Ferro-referenced alternative."}"#,
    },
    ProjReference {
        epsg: 8351,
        name: "S-JTSK [JTSK03]",
        wkt2: r#"GEOGCRS["S-JTSK [JTSK03]",DATUM["System of the Unified Trigonometrical Cadastral Network [JTSK03]",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],USAGE[SCOPE["Geodesy."],AREA["Slovakia."],BBOX[47.73,16.84,49.61,22.56]],ID["EPSG",8351],REMARK["Defined by transformation from ETRS89 (ETRF2000 realization) (transformation code 8365) to improve the scale and homogeneity of S-JTSK (CRS 4156) within Slovakia."]]"#,
        wkt1: r#"GEOGCS["S-JTSK [JTSK03]",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network_JTSK03",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","1201"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","8351"]]"#,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"S-JTSK [JTSK03]","datum":{"type":"GeodeticReferenceFrame","name":"System of the Unified Trigonometrical Cadastral Network [JTSK03]","ellipsoid":{"name":"Bessel 1841","semi_major_axis":6377397.155,"inverse_flattening":299.1528128}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"scope":"Geodesy.","area":"Slovakia.","bbox":{"south_latitude":47.73,"west_longitude":16.84,"north_latitude":49.61,"east_longitude":22.56},"id":{"authority":"EPSG","code":8351},"remarks":"Defined by transformation from ETRS89 (ETRF2000 realization) (transformation code 8365) to improve the scale and homogeneity of S-JTSK (CRS 4156) within Slovakia."}"#,
    },
    ProjReference {
        epsg: 9003,
        name: "IGS97",
        wkt2: r#"GEOGCRS["IGS97",DYNAMIC[FRAMEEPOCH[1997]],DATUM["IGS97",ELLIPSOID["GRS 1980",6378137,298.257222101,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],USAGE[SCOPE["Geodesy."],AREA["World."],BBOX[-90,-180,90,180]],ID["EPSG",9003],REMARK["Adopted by the International GNSS Service (IGS) from 2000-06-04 through 2001-12-01. Replaced by IGS00 (CRS code 9006). For all practical purposes IGS97 is equivalent to ITRF97."]]"#,
        wkt1: r#"GEOGCS["IGS97",DATUM["IGS97",SPHEROID["GRS 1980",6378137,298.257222101,AUTHORITY["EPSG","7019"]],AUTHORITY["EPSG","1244"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","9003"]]"#,
        projjson: r#"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"GeographicCRS","name":"IGS97","datum":{"type":"DynamicGeodeticReferenceFrame","name":"IGS97","frame_reference_epoch":1997,"ellipsoid":{"name":"GRS 1980","semi_major_axis":6378137,"inverse_flattening":298.257222101}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"scope":"Geodesy.","area":"World.","bbox":{"south_latitude":-90,"west_longitude":-180,"north_latitude":90,"east_longitude":180},"id":{"authority":"EPSG","code":9003},"remarks":"Adopted by the International GNSS Service (IGS) from 2000-06-04 through 2001-12-01. Replaced by IGS00 (CRS code 9006). For all practical purposes IGS97 is equivalent to ITRF97."}"#,
    },
];

#[test]
fn authentic_proj981_wkt1_and_wkt2_roundtrip() {
    let mut failures = Vec::new();
    for r in PROJ_REFS {
        let expected_model = CrsModel::from_epsg(r.epsg).expect("supported EPSG");

        for (kind, wkt) in [("WKT2", r.wkt2), ("WKT1", r.wkt1)] {
            if extract_epsg(wkt) != Some(r.epsg) {
                failures.push(format!(
                    "EPSG:{} ({}) {kind}: extract_epsg returned {:?}, expected Some({})",
                    r.epsg,
                    r.name,
                    extract_epsg(wkt),
                    r.epsg
                ));
            }
            match CrsModel::from_wkt_with_authority(wkt) {
                Ok((model, code)) => {
                    if code != Some(r.epsg) || model != expected_model {
                        failures.push(format!(
                            "EPSG:{} ({}) {kind}: model/code mismatch (code={code:?})",
                            r.epsg, r.name
                        ));
                    }
                }
                Err(err) => {
                    failures.push(format!(
                        "EPSG:{} ({}) {kind}: from_wkt failed: {err}",
                        r.epsg, r.name
                    ));
                }
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} WKT1/WKT2 oracle failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[cfg(feature = "projjson")]
#[test]
fn authentic_proj981_projjson_roundtrip() {
    let mut failures = Vec::new();
    for r in PROJ_REFS {
        let expected_model = CrsModel::from_epsg(r.epsg).expect("supported EPSG");
        let val: serde_json::Value = serde_json::from_str(r.projjson).expect("valid PROJJSON");
        match DeclaredCrs::from_projjson(&val) {
            Ok(declared) => {
                if declared.epsg != Some(r.epsg) {
                    failures.push(format!(
                        "EPSG:{} ({}) PROJJSON: epsg={:?}",
                        r.epsg, r.name, declared.epsg
                    ));
                }
                if let Err(err) = declared.validate_against_with(
                    &expected_model,
                    &ValidateOptions::new().with_epsg(r.epsg),
                ) {
                    failures.push(format!(
                        "EPSG:{} ({}) PROJJSON: validation failed: {err}",
                        r.epsg, r.name
                    ));
                }
            }
            Err(err) => {
                failures.push(format!(
                    "EPSG:{} ({}) PROJJSON: from_projjson failed: {err}",
                    r.epsg, r.name
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} PROJJSON oracle failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn bare_unit_9003_still_rejected_while_tampered_datums_fail_validation() {
    // Bare inner component fragments must still never be mistaken for top-level CRSes.
    let unit_fragments = [
        r#"UNIT["US survey foot",0.3048006096012192,AUTHORITY["EPSG","9003"]]"#,
        r#"LENGTHUNIT["US survey foot",0.3048006096012192,ID["EPSG",9003]]"#,
        r#"UNIT["metre",1,AUTHORITY["EPSG","9001"]]"#,
        r#"DATUM["WGS_1984",AUTHORITY["EPSG","6326"]]"#,
        r#"SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]]"#,
        r#"PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]]"#,
    ];
    for frag in unit_fragments {
        assert_eq!(
            extract_epsg(frag),
            None,
            "bare inner fragment must return None: {frag}"
        );
        assert!(
            CrsModel::from_wkt(frag).is_err(),
            "bare inner fragment must fail from_wkt: {frag}"
        );
    }

    // Tampered S-JTSK/05 (5228) and S-JTSK [JTSK03] (8351) declaring WGS 84 or NAD27 must fail.
    for code in [5228u32, 8351u32] {
        let tampered_wgs84 = format!(
            r#"GEOGCS["Tampered",DATUM["WGS_1984",SPHEROID["Bessel 1841",6377397.155,299.1528128]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","{code}"]]"#
        );
        assert!(
            matches!(
                CrsModel::from_wkt_with_authority(&tampered_wgs84),
                Err(CrsError::Mismatch { .. })
            ),
            "WGS 84 datum claiming EPSG:{code} must fail with Mismatch"
        );
        assert_eq!(extract_epsg(&tampered_wgs84), None);

        let tampered_nad27 = format!(
            r#"GEOGCS["Tampered",DATUM["North_American_Datum_1927",SPHEROID["Bessel 1841",6377397.155,299.1528128]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","{code}"]]"#
        );
        assert!(
            matches!(
                CrsModel::from_wkt_with_authority(&tampered_nad27),
                Err(CrsError::Mismatch { .. })
            ),
            "NAD27 datum claiming EPSG:{code} must fail with Mismatch"
        );
    }

    // Tampered IGS97 (9003) declaring Bessel 1841 or NAD27 must fail.
    let tampered_9003 = r#"GEOGCS["IGS97",DATUM["North_American_Datum_1927",SPHEROID["Clarke 1866",6378206.4,294.978698213898]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","9003"]]"#;
    assert!(
        matches!(
            CrsModel::from_wkt_with_authority(tampered_9003),
            Err(CrsError::Mismatch { .. })
        ),
        "NAD27/Clarke 1866 claiming EPSG:9003 must fail with Mismatch"
    );
    assert_eq!(extract_epsg(tampered_9003), None);
}

#[test]
fn seeded_sjtsk_and_igs97_wkt_validation_sweep() {
    // Deterministic SplitMix64 sweep (seed 2026_1213_1505): 200 WKT1/WKT2 variants
    // checking both valid formulations and tampered datum/ellipsoid rejection.
    let mut rng = SplitMix64::new(2026_1213_1505);
    let sjtsk_cases: &[(u32, u32, &[&str])] = &[
        (
            5228,
            1052,
            &[
                "System of the Unified Trigonometrical Cadastral Network/05",
                "System_of_the_Unified_Trigonometrical_Cadastral_Network_05",
                "S-JTSK/05",
            ],
        ),
        (
            8351,
            1201,
            &[
                "System of the Unified Trigonometrical Cadastral Network [JTSK03]",
                "System_of_the_Unified_Trigonometrical_Cadastral_Network_JTSK03",
                "S-JTSK [JTSK03]",
            ],
        ),
    ];
    let bad_datums = [
        ("WGS_1984", 6326u32),
        ("North_American_Datum_1927", 6267u32),
        ("OSGB_1936", 6277u32),
        ("Amersfoort", 6289u32),
    ];
    let root_kws = ["GEOGCS", "GEOGCRS", "GEOGRAPHICCRS"];

    let mut failures = Vec::new();
    for i in 0..200usize {
        if i % 4 == 0 {
            // IGS97 (EPSG:9003) valid or tampered
            let kw = *rng.pick(&root_kws);
            let use_id = (rng.next_u64() & 1) == 0;
            let tampered = (rng.next_u64() & 1) == 0;
            let auth = if use_id {
                r#"ID["EPSG",9003]"#
            } else {
                r#"AUTHORITY["EPSG","9003"]"#
            };
            let wkt = if tampered {
                format!(
                    r#"{kw}["IGS97",DATUM["North_American_Datum_1927",SPHEROID["GRS 1980",6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],{auth}]"#
                )
            } else {
                format!(
                    r#"{kw}["IGS97",DATUM["IGS97",ELLIPSOID["GRS 1980",6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],{auth}]"#
                )
            };
            let res = CrsModel::from_wkt_with_authority(&wkt);
            if tampered {
                if !matches!(res, Err(CrsError::Mismatch { .. })) {
                    failures.push(format!("case {i}: tampered 9003 got {res:?}"));
                }
            } else if !matches!(res, Ok((_, Some(9003)))) {
                failures.push(format!("case {i}: valid 9003 got {res:?}"));
            }
        } else {
            let &(code, datum_epsg, names) = rng.pick(sjtsk_cases);
            let kw = *rng.pick(&root_kws);
            let use_id = (rng.next_u64() & 1) == 0;
            let tampered = (rng.next_u64() & 1) == 0;
            let auth = if use_id {
                format!(r#"ID["EPSG",{code}]"#)
            } else {
                format!(r#"AUTHORITY["EPSG","{code}"]"#)
            };
            let (dname, dauth) = if tampered {
                let &(bd, bd_code) = rng.pick(&bad_datums);
                (bd, format!(r#",AUTHORITY["EPSG","{bd_code}"]"#))
            } else {
                let name = *rng.pick(names);
                let da = if (rng.next_u64() & 1) == 0 {
                    format!(r#",AUTHORITY["EPSG","{datum_epsg}"]"#)
                } else {
                    String::new()
                };
                (name, da)
            };
            let wkt = format!(
                r#"{kw}["S-JTSK",DATUM["{dname}",ELLIPSOID["Bessel 1841",6377397.155,299.1528128]{dauth}],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],{auth}]"#
            );
            let res = CrsModel::from_wkt_with_authority(&wkt);
            if tampered {
                if !matches!(res, Err(CrsError::Mismatch { .. })) {
                    failures.push(format!("case {i}: tampered {code} got {res:?}"));
                }
            } else if !matches!(res, Ok((_, Some(c))) if c == code) {
                failures.push(format!("case {i}: valid {code} got {res:?}"));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} / 200 seeded checks failed:\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
