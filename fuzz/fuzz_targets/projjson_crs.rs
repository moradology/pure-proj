//! Fuzz PROJJSON extraction (`projjson` feature): `DeclaredCrs::from_projjson`.
//!
//! Input layout: the first byte selects the mode.
//! - even: the remaining bytes are arbitrary JSON text. Seeds use this mode.
//! - odd: the remaining bytes drive a structured generator that emits an equivalent
//!   Transverse Mercator CRS as both PROJJSON and WKT1.
//!
//! Invariants:
//! - never panics on arbitrary JSON;
//! - every extracted parameter is finite;
//! - EPSG `id` codes round-trip;
//! - for an equivalent CRS, validating the PROJJSON declaration against an EPSG code agrees
//!   with validating the WKT declaration.

#![no_main]

use arbitrary::{Arbitrary, Unstructured};
use libfuzzer_sys::fuzz_target;
use pure_proj::wkt::{DeclaredCrs, ValidateOptions};
use pure_proj::{CrsError, CrsModel};
use serde_json::{Value, json};

fn assert_params_finite(d: &DeclaredCrs) {
    let mut scalars = vec![("prime_meridian_deg", d.datum.prime_meridian_deg)];
    if let Some(p) = d.projection() {
        scalars.extend([
            ("lon0_deg", p.lon0_deg),
            ("lat0_deg", p.lat0_deg),
            ("k0", p.k0),
            ("std_parallel_1_deg", p.std_parallel_1_deg),
            ("std_parallel_2_deg", p.std_parallel_2_deg),
            ("false_easting_m", p.false_easting_m),
            ("false_northing_m", p.false_northing_m),
            ("linear_unit_m", p.linear_unit_m),
            ("satellite_height_m", p.satellite_height_m),
        ]);
        if let Some(u) = p.linear_unit_m {
            assert!(u > 0.0, "linear unit {u} must be > 0");
        }
    }
    for (name, v) in scalars {
        if let Some(v) = v {
            assert!(v.is_finite(), "{name} = {v} is not finite");
        }
    }
    if let Some((a, rf)) = d.datum.ellipsoid {
        assert!(a.is_finite() && rf.is_finite(), "ellipsoid ({a}, {rf})");
    }
    if let Some(t) = d.datum.towgs84 {
        assert!(t.iter().all(|v| v.is_finite()), "towgs84 {t:?}");
    }
}

fn check_value(v: &Value) {
    match DeclaredCrs::from_projjson(v) {
        Ok(declared) => {
            assert!(v.is_object(), "non-object accepted: {v}");
            assert_params_finite(&declared);
            if let Some(code) = declared.epsg {
                assert!(code > 0);
                if let Ok(model) = CrsModel::from_epsg(code) {
                    let opts = ValidateOptions::new().with_epsg(code);
                    let _ = declared.validate_against_with(&model, &opts);
                }
            }
        }
        Err(CrsError::Invalid { input, .. }) => {
            assert!(input.chars().count() <= 257, "error echoes oversized input");
        }
        Err(other) => panic!("unexpected error variant from from_projjson: {other:?}"),
    }
    // Recurse into nested objects too: base_crs, etc. must also be safe on their own.
    if let Some(obj) = v.as_object() {
        for child in obj.values().take(8) {
            let _ = DeclaredCrs::from_projjson(child);
        }
    }
}

const KNOWN_UTM: &[u16] = &[32601, 32610, 32632, 32633, 32718, 32760, 2056, 27700, 3857];

#[derive(Arbitrary, Debug)]
struct TmSpec {
    code_idx: u8,
    raw_code: Option<u16>,
    code_as_string: bool,
    /// Offsets (in milli-units) from the canonical UTM parameters, so both matching and
    /// contradicting CRSs are generated.
    d_lon0_milli: i32,
    d_k0_micro: i32,
    d_fe_milli: i32,
    d_fn_milli: i32,
    unit_idx: u8,
    datum_idx: u8,
}

fn build_tm(spec: &TmSpec) -> (u16, Value, String) {
    let code = spec
        .raw_code
        .filter(|c| *c > 0)
        .unwrap_or(KNOWN_UTM[spec.code_idx as usize % KNOWN_UTM.len()]);
    let zone_lon0 = if (32601..=32660).contains(&code) {
        f64::from(code - 32600) * 6.0 - 183.0
    } else if (32701..=32760).contains(&code) {
        f64::from(code - 32700) * 6.0 - 183.0
    } else {
        0.0
    };
    let fn0 = if (32701..=32760).contains(&code) {
        10_000_000.0
    } else {
        0.0
    };
    let lon0 = zone_lon0 + f64::from(spec.d_lon0_milli) / 1000.0;
    let k0 = 0.9996 + f64::from(spec.d_k0_micro) / 1e6;
    let fe = 500_000.0 + f64::from(spec.d_fe_milli) / 1000.0;
    let fnn = fn0 + f64::from(spec.d_fn_milli) / 1000.0;
    const UNITS: &[(&str, f64)] = &[("metre", 1.0), ("foot", 0.3048), ("kilometre", 1000.0)];
    let (uname, ufac) = UNITS[spec.unit_idx as usize % UNITS.len()];
    const DATUMS: &[(&str, f64, f64)] = &[
        ("WGS_1984", 6378137.0, 298.257223563),
        ("NAD27", 6378206.4, 294.978698213898),
        ("European_Datum_1950", 6378388.0, 297.0),
    ];
    let (dname, a, rf) = DATUMS[spec.datum_idx as usize % DATUMS.len()];

    let id = if spec.code_as_string {
        json!({"authority": "EPSG", "code": code.to_string()})
    } else {
        json!({"authority": "EPSG", "code": code})
    };
    let projjson = json!({
        "type": "ProjectedCRS",
        "name": "fuzz",
        "base_crs": {
            "name": "base",
            "datum": {
                "type": "GeodeticReferenceFrame",
                "name": dname,
                "ellipsoid": {"name": "e", "semi_major_axis": a, "inverse_flattening": rf}
            }
        },
        "conversion": {
            "name": "tm",
            "method": {"name": "Transverse Mercator"},
            "parameters": [
                {"name": "Latitude of natural origin", "value": 0.0},
                {"name": "Longitude of natural origin", "value": lon0},
                {"name": "Scale factor at natural origin", "value": k0},
                {"name": "False easting", "value": fe},
                {"name": "False northing", "value": fnn}
            ]
        },
        "coordinate_system": {
            "subtype": "Cartesian",
            "axis": [
                {"name": "E", "direction": "east", "unit": {"type": "LinearUnit", "name": uname, "conversion_factor": ufac}},
                {"name": "N", "direction": "north", "unit": {"type": "LinearUnit", "name": uname, "conversion_factor": ufac}}
            ]
        },
        "id": id
    });
    // WKT1 equivalent. GEOGCS carries no UNIT so angular parameters are plain degrees, exactly
    // like the unit-less PROJJSON parameters above. `{:?}` prints shortest round-trip floats.
    let wkt = format!(
        "PROJCS[\"fuzz\",GEOGCS[\"base\",DATUM[\"{dname}\",SPHEROID[\"e\",{a:?},{rf:?}]],PRIMEM[\"Greenwich\",0]],PROJECTION[\"Transverse_Mercator\"],PARAMETER[\"latitude_of_origin\",0],PARAMETER[\"central_meridian\",{lon0:?}],PARAMETER[\"scale_factor\",{k0:?}],PARAMETER[\"false_easting\",{fe:?}],PARAMETER[\"false_northing\",{fnn:?}],UNIT[\"{uname}\",{ufac:?}],AUTHORITY[\"EPSG\",\"{code}\"]]"
    );
    (code, projjson, wkt)
}

fn check_consistency(spec: &TmSpec) {
    let (code, projjson, wkt) = build_tm(spec);
    let code = u32::from(code);
    check_value(&projjson);
    let Ok(model) = CrsModel::from_epsg(code) else {
        let declared = DeclaredCrs::from_projjson(&projjson).expect("PROJJSON object");
        assert_eq!(declared.epsg, Some(code));
        return;
    };
    let opts = ValidateOptions::new().with_epsg(code);
    // Known south-west Krovak EPSG codes (e.g. 2065, 5513) reject east/north axes during
    // parsing, just as WKT validation fails for a Transverse Mercator declaration against them.
    let via_json = DeclaredCrs::from_projjson(&projjson)
        .map_err(|e| e.to_string())
        .and_then(|d| {
            assert_eq!(d.epsg, Some(code));
            d.validate_against_with(&model, &opts)
                .map_err(|e| e.to_string())
        });
    let via_wkt = DeclaredCrs::from_wkt(&wkt)
        .map_err(|e| e.to_string())
        .and_then(|d| {
            d.validate_against_with(&model, &opts)
                .map_err(|e| e.to_string())
        });
    assert_eq!(
        via_json.is_ok(),
        via_wkt.is_ok(),
        "PROJJSON and WKT validation disagree for EPSG:{code}\n  json: {via_json:?}\n  wkt:  {via_wkt:?}\n  {wkt}"
    );
}

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    if mode & 1 == 0 {
        if let Ok(v) = serde_json::from_slice::<Value>(rest) {
            check_value(&v);
        }
    } else {
        let mut u = Unstructured::new(rest);
        if let Ok(spec) = TmSpec::arbitrary(&mut u) {
            check_consistency(&spec);
        }
    }
});
