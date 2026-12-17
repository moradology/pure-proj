//! Fuzz `CrsModel::from_wkt_with_authority` / `wkt::extract_epsg` / `DeclaredCrs::validate_against_with`.
//!
//! Input layout: the first byte selects the mode.
//! - even: the remaining bytes are WKT text (UTF-8, lossily decoded). Seeds use this mode.
//! - odd: the remaining bytes drive a structured generator that mutates authority, unit factor,
//!   quoting, nesting depth and sibling width of known-good WKT templates.
//!
//! Invariants:
//! - never panics or aborts;
//! - inputs over `MAX_WKT_BYTES` fail fast with `CrsError::WktLimitExceeded { Bytes }`;
//! - on `Ok`, the model's linear unit factor is finite and `> 0`;
//! - an explicitly invalid unit factor (`0`, negative, NaN, inf) is always rejected;
//! - EPSG authority codes round-trip: `from_wkt` returns the top-level EPSG code that
//!   `wkt::extract_epsg` reports, with the same model as `CrsModel::from_epsg`.

#![no_main]

use arbitrary::{Arbitrary, Unstructured};
use libfuzzer_sys::fuzz_target;
use pure_proj::wkt::{
    DeclaredCrs, MAX_WKT_BYTES, MAX_WKT_DEPTH, MAX_WKT_NODE_ARGS, ValidateOptions, WktLimit,
    extract_epsg,
};
use pure_proj::{CrsError, CrsModel};

#[derive(Arbitrary, Debug, Clone, Copy)]
enum Template {
    Wkt1Utm,
    Wkt1Geog,
    Wkt2Utm,
    Wkt1MollweideNoAuthority,
}

#[derive(Arbitrary, Debug)]
enum Authority {
    None,
    Epsg(u16),
    EpsgKnown(u8),
    EpsgString(String),
    Esri(u16),
    Other(String, u16),
    Inner(u8),
}

#[derive(Arbitrary, Debug)]
enum UnitFactor {
    Valid(u8),
    Zero,
    NegZero,
    Negative(u16),
    NaN,
    Inf,
    NegInf,
    Huge,
    Tiny,
    Any(f64),
    Text(String),
}

impl UnitFactor {
    /// `(text, definitely_invalid)`
    fn render(&self) -> (String, bool) {
        const VALID: &[&str] = &["1", "0.3048", "0.304800609601219", "1000", "1.0", "1e0"];
        match self {
            Self::Valid(i) => (VALID[*i as usize % VALID.len()].to_string(), false),
            Self::Zero => ("0".into(), true),
            Self::NegZero => ("-0.0".into(), true),
            Self::Negative(n) => (format!("-{}", u32::from(*n) + 1), true),
            Self::NaN => ("NaN".into(), true),
            Self::Inf => ("inf".into(), true),
            Self::NegInf => ("-inf".into(), true),
            Self::Huge => ("1e308".into(), false),
            Self::Tiny => ("5e-324".into(), false),
            Self::Any(f) => {
                let invalid = !(f.is_finite() && *f > 0.0);
                (format!("{f:?}"), invalid)
            }
            Self::Text(s) => (sanitize(s), false),
        }
    }
}

#[derive(Arbitrary, Debug, Clone, Copy)]
enum Quoting {
    Plain,
    DoubledQuote,
    Backslash,
    Unicode,
    Unterminated,
}

#[derive(Arbitrary, Debug)]
struct Spec {
    template: Template,
    authority: Authority,
    authority_code_quoted: bool,
    unit: UnitFactor,
    quoting: Quoting,
    parens: bool,
    lowercase: bool,
    nesting: u8,
    width: u16,
    pad_over_limit: bool,
}

const KNOWN_EPSG: &[u16] = &[
    4326, 3857, 32632, 32610, 2056, 27700, 3035, 5070, 2154, 3413,
];
const INNER: &[u16] = &[6326, 7030, 8901, 9001, 9002, 9003, 9102, 9122];

/// Strip characters that would trivially break the template structure.
fn sanitize(s: &str) -> String {
    s.chars()
        .filter(|c| !matches!(c, '"' | '[' | ']' | '(' | ')' | ','))
        .take(64)
        .collect()
}

fn quote_name(name: &str, q: Quoting) -> String {
    match q {
        Quoting::Plain => format!("\"{name}\""),
        Quoting::DoubledQuote => format!("\"{name} \"\"x\"\"\""),
        Quoting::Backslash => format!("\"{name}\\\"y\""),
        Quoting::Unicode => format!("\"{name} \u{00e9}\u{1F30D}\""),
        Quoting::Unterminated => format!("\"{name}"),
    }
}

fn authority_clause(a: &Authority, quoted: bool, wkt2: bool) -> String {
    let (auth, code): (String, String) = match a {
        Authority::None => return String::new(),
        Authority::Epsg(c) => ("EPSG".into(), c.to_string()),
        Authority::EpsgKnown(i) => (
            "EPSG".into(),
            KNOWN_EPSG[*i as usize % KNOWN_EPSG.len()].to_string(),
        ),
        Authority::EpsgString(s) => ("EPSG".into(), sanitize(s)),
        Authority::Esri(c) => ("ESRI".into(), c.to_string()),
        Authority::Other(name, c) => (sanitize(name), c.to_string()),
        Authority::Inner(i) => ("EPSG".into(), INNER[*i as usize % INNER.len()].to_string()),
    };
    let code = if quoted || code.is_empty() {
        format!("\"{code}\"")
    } else {
        code
    };
    if wkt2 {
        format!(",ID[\"{auth}\",{code}]")
    } else {
        format!(",AUTHORITY[\"{auth}\",{code}]")
    }
}

fn build(spec: &Spec) -> (String, bool) {
    let (unit, unit_invalid) = spec.unit.render();
    let name = quote_name("Fuzz CRS", spec.quoting);
    let wkt2 = matches!(spec.template, Template::Wkt2Utm);
    let auth = authority_clause(&spec.authority, spec.authority_code_quoted, wkt2);

    // Nesting: wrap an extra child `EXTENSION["k",EXTENSION["k",...]]` `nesting` levels deep.
    let depth = usize::from(spec.nesting) % (MAX_WKT_DEPTH + 8);
    let mut nest = String::new();
    if depth > 0 {
        nest.push(',');
        for _ in 0..depth {
            nest.push_str("EXTENSION[\"k\",");
        }
        nest.push('1');
        for _ in 0..depth {
            nest.push(']');
        }
    }
    // Sibling width: extra numeric atoms appended to a TOWGS84-like node.
    let width = usize::from(spec.width) % (MAX_WKT_NODE_ARGS * 2);
    let wide = if width > 0 {
        let mut w = String::from(",REMARK[\"w\"");
        for i in 0..width {
            w.push(',');
            w.push_str(&(i % 10).to_string());
        }
        w.push(']');
        w
    } else {
        String::new()
    };

    let wkt = match spec.template {
        Template::Wkt1Utm => format!(
            "PROJCS[{name},GEOGCS[\"WGS 84\",DATUM[\"WGS_1984\",SPHEROID[\"WGS 84\",6378137,298.257223563]],PRIMEM[\"Greenwich\",0],UNIT[\"degree\",0.0174532925199433]],PROJECTION[\"Transverse_Mercator\"],PARAMETER[\"latitude_of_origin\",0],PARAMETER[\"central_meridian\",9],PARAMETER[\"scale_factor\",0.9996],PARAMETER[\"false_easting\",500000],PARAMETER[\"false_northing\",0],UNIT[\"metre\",{unit}]{nest}{wide}{auth}]"
        ),
        Template::Wkt1Geog => format!(
            "GEOGCS[{name},DATUM[\"WGS_1984\",SPHEROID[\"WGS 84\",6378137,298.257223563]],PRIMEM[\"Greenwich\",0],UNIT[\"degree\",{unit}]{nest}{wide}{auth}]"
        ),
        Template::Wkt2Utm => format!(
            "PROJCRS[{name},BASEGEOGCRS[\"WGS 84\",DATUM[\"World Geodetic System 1984\",ELLIPSOID[\"WGS 84\",6378137,298.257223563,LENGTHUNIT[\"metre\",1]]]],CONVERSION[\"UTM zone 32N\",METHOD[\"Transverse Mercator\"],PARAMETER[\"Longitude of natural origin\",9,ANGLEUNIT[\"degree\",0.0174532925199433]],PARAMETER[\"Scale factor at natural origin\",0.9996,SCALEUNIT[\"unity\",1]],PARAMETER[\"False easting\",500000,LENGTHUNIT[\"metre\",1]]],CS[Cartesian,2],AXIS[\"(E)\",east,ORDER[1],LENGTHUNIT[\"metre\",{unit}]],AXIS[\"(N)\",north,ORDER[2],LENGTHUNIT[\"metre\",1]]{nest}{wide}{auth}]"
        ),
        Template::Wkt1MollweideNoAuthority => format!(
            "PROJCS[{name},GEOGCS[\"GCS_WGS_1984\",DATUM[\"D_WGS_1984\",SPHEROID[\"WGS_1984\",6378137.0,298.257223563]],PRIMEM[\"Greenwich\",0.0],UNIT[\"Degree\",0.0174532925199433]],PROJECTION[\"Mollweide\"],PARAMETER[\"False_Easting\",0.0],PARAMETER[\"False_Northing\",0.0],PARAMETER[\"Central_Meridian\",0.0],UNIT[\"Meter\",{unit}]{nest}{wide}{auth}]"
        ),
    };
    let mut wkt = if spec.lowercase {
        wkt.to_ascii_lowercase()
    } else {
        wkt
    };
    if spec.parens {
        wkt = wkt.replace('[', "(").replace(']', ")");
    }
    if spec.pad_over_limit {
        let pad = MAX_WKT_BYTES + 1 - wkt.len().min(MAX_WKT_BYTES);
        wkt.push_str(&" ".repeat(pad));
    }
    (wkt, unit_invalid)
}

fn check(wkt: &str, unit_invalid: bool) {
    let res = CrsModel::from_wkt_with_authority(wkt);
    let extracted = extract_epsg(wkt);

    if wkt.len() > MAX_WKT_BYTES {
        assert!(
            matches!(
                res,
                Err(CrsError::WktLimitExceeded {
                    limit: WktLimit::Bytes
                })
            ),
            "oversized input not rejected by byte budget: {res:?}"
        );
        assert_eq!(extracted, None);
        return;
    }

    if unit_invalid {
        assert!(res.is_err(), "invalid unit factor accepted: {wkt}");
        assert_eq!(extracted, None, "invalid unit factor accepted: {wkt}");
    }

    if let Err(CrsError::Invalid { input, .. }) = &res {
        assert!(input.chars().count() <= 257, "error echoes oversized input");
    }

    if let Ok((model, code)) = &res {
        let u = model.linear_unit().metres();
        assert!(u.is_finite() && u > 0.0, "non-positive unit {u} for {wkt}");

        if let Some(c) = extracted {
            assert_eq!(Some(c), *code, "EPSG code did not round-trip");
            let direct = CrsModel::from_epsg(c).expect("from_wkt accepted an unknown EPSG code");
            assert_eq!(
                &direct, model,
                "model differs from CrsModel::from_epsg({c})"
            );
            let declared = DeclaredCrs::from_wkt(wkt).expect("from_wkt accepted unparseable WKT");
            assert_eq!(declared.epsg, Some(c));
            assert!(
                declared
                    .validate_against_with(model, &ValidateOptions::new().with_epsg(c))
                    .is_ok()
            );
        }

        // Transforms on parsed models must not panic.
        let wgs84 = CrsModel::WGS84;
        let _ = model.transformer_to(&wgs84).point(500_000.0, 5_000_000.0);
        let _ = wgs84.transformer_to(model).point(9.0, 45.0);
    }

    // Converse: if a top-level EPSG code is accepted by both extraction and the table,
    // `from_wkt` must succeed with that code.
    if let Some(c) = extracted
        && CrsModel::from_epsg(c).is_ok()
    {
        match &res {
            Ok((_, code)) => assert_eq!(*code, Some(c)),
            Err(e) => panic!("extract_epsg -> {c} but from_wkt failed: {e}"),
        }
    }
}

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    if mode & 1 == 0 {
        let wkt = String::from_utf8_lossy(rest);
        check(&wkt, false);
    } else {
        let mut u = Unstructured::new(rest);
        let Ok(spec) = Spec::arbitrary(&mut u) else {
            return;
        };
        let (wkt, unit_invalid) = build(&spec);
        check(&wkt, unit_invalid);
    }
});
