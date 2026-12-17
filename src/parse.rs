//! Canonical user CRS-string parsing and WKT EPSG extraction.

use crate::crs::Projection;
use crate::ellipsoid::{Ellipsoid, SweepAxis};
use crate::{CrsError, CrsModel};

/// Maximum number of input characters echoed back in a [`CrsError::Invalid`].
const MAX_ERROR_INPUT_CHARS: usize = 256;

/// Copy at most [`MAX_ERROR_INPUT_CHARS`] characters of `input` into an error message so that
/// oversized hostile inputs are not duplicated wholesale into error values.
pub(crate) fn truncate_for_error(input: &str) -> String {
    match input.char_indices().nth(MAX_ERROR_INPUT_CHARS) {
        Some((idx, _)) => format!("{}…", &input[..idx]),
        None => input.to_string(),
    }
}

impl CrsModel {
    /// Resolve a CRS identifier, URI, or PROJ string.
    /// See [Self::from_user_str_with_authority] for validation rules and the input authority code.
    pub fn from_user_str(raw: &str) -> Result<Self, CrsError> {
        Self::from_user_str_with_authority(raw).map(|(model, _)| model)
    }

    /// Parse a user CRS string (`EPSG:32610`, `EPSG:900913`, `CRS84`, `http://.../EPSG/0/32610`,
    /// `urn:ogc:def:crs:EPSG::32610`, `ESRI:54009`, common PROJ4 fragments, etc.) into the model
    /// and its authority code (the EPSG code, or `54009` for ESRI World Mollweide).
    ///
    /// # Errors
    ///
    /// [`CrsError::Invalid`] for malformed or unsupported strings.
    pub fn from_user_str_with_authority(raw: &str) -> Result<(Self, Option<u32>), CrsError> {
        let invalid = |reason: String| CrsError::Invalid {
            input: truncate_for_error(raw),
            reason,
        };
        let raw_trimmed = raw.trim();
        let trimmed = raw_trimmed
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .unwrap_or(raw_trimmed)
            .trim();
        let lower = trimmed.to_ascii_lowercase();

        // 1. Canonical short aliases (`CRS84`, `CRS:84`, `OGC:CRS84`).
        if matches!(lower.as_str(), "crs84" | "crs:84" | "ogc:crs84") {
            return Ok((Self::WGS84, Some(4326)));
        }

        // 2. Bounded OGC URN (`urn:ogc:def:crs:<authority>:<version>:<code>`).
        if lower.starts_with("urn:") {
            let (authority, code) =
                parse_ogc_urn(&lower).ok_or_else(|| invalid("malformed OGC CRS URN".into()))?;
            return resolve_authority_code(authority, code, &invalid);
        }

        // 3. Bounded OGC HTTP(S) URI (`http(s)://[www.]opengis.net/def/crs/<authority>/<version>/<code>`).
        if lower.starts_with("http://") || lower.starts_with("https://") {
            let (authority, code) =
                parse_ogc_uri(&lower).ok_or_else(|| invalid("malformed OGC CRS URI".into()))?;
            return resolve_authority_code(authority, code, &invalid);
        }

        // 4. Common PROJ4 strings (both `%2Bproj=...` and raw `+proj=...` where `+` was decoded as space).
        if iter_proj_tokens(&lower)
            .any(|tok| tok.starts_with("proj=") || tok.starts_with("init=epsg:"))
        {
            let tokens: Vec<&str> = iter_proj_tokens(&lower).collect();
            return parse_proj4(&tokens, &invalid);
        }

        // 5. Bounded `AUTHORITY:CODE` pair (`EPSG:<code>`, `ESRI:<code>`).
        if let Some((authority, rest)) = lower.split_once(':')
            && matches!(authority, "epsg" | "esri")
        {
            return resolve_authority_code(authority, rest.trim(), &invalid);
        }

        Err(invalid(
            "expected EPSG:<code>, CRS84, or PROJ string".into(),
        ))
    }
    /// Resolve a WKT1 or WKT2 definition.
    /// See [Self::from_wkt_with_authority] for validation rules and the input authority code.
    pub fn from_wkt(wkt: &str) -> Result<Self, CrsError> {
        Self::from_wkt_with_authority(wkt).map(|(model, _)| model)
    }

    /// Parse a WKT1 or WKT2 CRS string into the model and its authority code (the top-level
    /// EPSG code, `54009` for ESRI World Mollweide, or `None` for an authority-free
    /// Mollweide/Geostationary definition or a custom datum shift). An explicit WKT1 `TOWGS84`
    /// that differs from the authority's Helmert shift replaces it. All other explicit
    /// parameters (CRS kind, datum/ellipsoid, prime meridian, projection method and parameters,
    /// linear unit) must agree with the code's definition. East/north axes use the usual x/y
    /// order even when listed north first. Unsupported west/south directions are rejected.
    ///
    /// # Errors
    ///
    /// [`CrsError::WktLimitExceeded`] for oversized input, [`CrsError::Invalid`] for malformed
    /// WKT or WKT without a usable authority code, [`CrsError::Mismatch`] when declared
    /// parameters contradict the EPSG definition, and [`CrsError::UnsupportedEpsg`] for an
    /// unknown code.
    pub fn from_wkt_with_authority(wkt: &str) -> Result<(Self, Option<u32>), CrsError> {
        let root = crate::wkt::parse_wkt_typed(wkt).map_err(|e| e.into_crs_error(wkt))?;
        let declared = crate::wkt::DeclaredCrs::from_wkt_node_for_model(&root)
            .map_err(|e| e.into_crs_error(wkt))?;
        if matches!(declared.kind, crate::wkt::DeclaredKind::Unknown) {
            return Err(CrsError::Invalid {
                input: truncate_for_error(wkt),
                reason: format!(
                    "WKT root '{}' is not a supported horizontal geographic or projected CRS",
                    root.keyword()
                ),
            });
        }
        if let Some(code) = root.top_level_epsg_code() {
            let code = u32::from(code);
            let model = Self::from_epsg(code)?;
            if let Some(shift) = declared.validate_with_towgs84_override(
                &model,
                &crate::wkt::ValidateOptions::new().with_epsg(code),
            )? {
                return Ok((model.with_helmert(shift), None));
            }
            return Ok((model, Some(code)));
        }
        if let Some(54009) = root.top_level_esri_code() {
            let model = Self::world_mollweide();
            declared.validate_against(&model)?;
            return Ok((model, Some(54009)));
        }
        match crate::wkt::model_from_wkt_node(&root, &declared) {
            Ok(Some(resolved)) => Ok(resolved),
            Ok(None) => Err(CrsError::Invalid {
                input: truncate_for_error(wkt),
                reason: "WKT does not contain a top-level EPSG authority code".into(),
            }),
            Err(e) => Err(e.into_crs_error(wkt)),
        }
    }
}

/// Valid OGC URN / URI version token: ASCII alphanumeric, `.`, `_`, or `-`.
fn is_valid_version_token(s: &str) -> bool {
    !s.is_empty()
        && s.bytes()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
}

/// Strict unsigned decimal integer (ASCII digits only; rejects leading `+`/`-` or whitespace).
fn parse_ascii_u32(s: &str) -> Option<u32> {
    if s.is_empty() || !s.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<u32>().ok()
}

/// Parse a bounded OGC URN: `urn:ogc:def:crs:<authority>:<version>:<code>`
/// (or legacy `urn:x-ogc:def:crs:<authority>:<version>:<code>`).
fn parse_ogc_urn(lower: &str) -> Option<(&str, &str)> {
    let rest = lower
        .strip_prefix("urn:ogc:def:crs:")
        .or_else(|| lower.strip_prefix("urn:x-ogc:def:crs:"))?;
    let mut parts = rest.split(':');
    let authority = parts.next()?;
    let version = parts.next()?;
    let code = parts.next()?;
    if parts.next().is_some() || authority.is_empty() || code.is_empty() {
        return None;
    }
    if !version.is_empty() && !is_valid_version_token(version) {
        return None;
    }
    Some((authority, code))
}

/// Parse a bounded OGC HTTP(S) URI:
/// `http(s)://[www.]opengis.net/def/crs/<authority>/<version>/<code>`.
fn parse_ogc_uri(lower: &str) -> Option<(&str, &str)> {
    let rest = lower
        .strip_prefix("http://www.opengis.net/def/crs/")
        .or_else(|| lower.strip_prefix("https://www.opengis.net/def/crs/"))
        .or_else(|| lower.strip_prefix("http://opengis.net/def/crs/"))
        .or_else(|| lower.strip_prefix("https://opengis.net/def/crs/"))?;
    let mut parts = rest.split('/');
    let authority = parts.next()?;
    let version = parts.next()?;
    let code = parts.next()?;
    if parts.next().is_some()
        || authority.is_empty()
        || !is_valid_version_token(version)
        || code.is_empty()
    {
        return None;
    }
    Some((authority, code))
}

/// Resolve an `(authority, code)` pair parsed by the bounded identifier grammar.
fn resolve_authority_code(
    authority: &str,
    code: &str,
    invalid: &impl Fn(String) -> CrsError,
) -> Result<(CrsModel, Option<u32>), CrsError> {
    match authority {
        "ogc" => match code {
            "crs84" => Ok((CrsModel::WGS84, Some(4326))),
            _ => Err(invalid(format!("unsupported OGC CRS code '{code}'"))),
        },
        "esri" => match code {
            "102100" | "102113" => Ok((CrsModel::WEB_MERCATOR, Some(3857))),
            "54009" => Ok((CrsModel::world_mollweide(), Some(54009))),
            _ => Err(invalid(format!("unsupported ESRI CRS code '{code}'"))),
        },
        "epsg" => {
            if code == "900913" {
                return Ok((CrsModel::WEB_MERCATOR, Some(3857)));
            }
            let Some(num) = parse_ascii_u32(code) else {
                return Err(invalid("expected EPSG:<code> or CRS84".into()));
            };
            let model = CrsModel::from_epsg(num).map_err(|e| match e {
                e @ CrsError::UnsupportedEpsg { .. } => e,
                e => invalid(e.to_string()),
            })?;
            Ok((model, Some(num)))
        }
        _ => Err(invalid(format!("unsupported CRS authority '{authority}'"))),
    }
}

/// Returns `true` when `s` begins with an ASCII WKT keyword immediately followed by `[`
/// (e.g. `PROJCS[`, `GEOGCRS[`, `BOUNDCRS[`), distinguishing WKT from bracketed user
/// strings like `[EPSG:4326]`.
fn looks_like_wkt(s: &str) -> bool {
    let trimmed = s.trim_start();
    let Some(open) = trimmed.find('[') else {
        return false;
    };
    let head = trimmed[..open].trim_end();
    !head.is_empty()
        && head.as_bytes()[0].is_ascii_alphabetic()
        && head.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

impl TryFrom<u32> for CrsModel {
    type Error = CrsError;

    fn try_from(code: u32) -> Result<Self, Self::Error> {
        Self::from_epsg(code)
    }
}

impl TryFrom<&str> for CrsModel {
    type Error = CrsError;

    fn try_from(input: &str) -> Result<Self, Self::Error> {
        input.parse()
    }
}

impl std::str::FromStr for CrsModel {
    type Err = CrsError;

    /// Parse any supported CRS string — WKT1/WKT2, `EPSG:<code>`, `CRS84`, `ESRI:54009`,
    /// OGC URI/URN, or common PROJ4 fragments — into a [`CrsModel`].
    ///
    /// Use [`CrsModel::from_user_str_with_authority`] or [`CrsModel::from_wkt_with_authority`] when you also need the
    /// declared authority code.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if looks_like_wkt(s) {
            Self::from_wkt(s)
        } else {
            Self::from_user_str(s)
        }
    }
}

impl std::fmt::Display for CrsModel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(code) = self.epsg() {
            return write!(f, "EPSG:{code}");
        }
        if *self == Self::world_mollweide() {
            return f.write_str("ESRI:54009");
        }
        let proj = match self.projection() {
            Projection::Geographic => "Geographic",
            Projection::WebMercator => "WebMercator",
            Projection::WorldMercator => "WorldMercator",
            Projection::TransverseMercator(_) => "TransverseMercator",
            Projection::LambertConformalConic(_) => "LambertConformalConic",
            Projection::Albers(_) => "AlbersEqualArea",
            Projection::PolarStereographic(_) => "PolarStereographic",
            Projection::Laea(_) => "LambertAzimuthalEqualArea",
            Projection::Sinusoidal(_) => "Sinusoidal",
            Projection::CylindricalEqualArea(_) => "CylindricalEqualArea",
            Projection::EqualEarth(_) => "EqualEarth",
            Projection::Mollweide(_) => "Mollweide",
            Projection::Equirectangular(_) => "Equirectangular",
            Projection::Mercator(_) => "Mercator",
            Projection::Geostationary(_) => "Geostationary",
            Projection::RotatedPole(_) => "RotatedPole",
            Projection::ObliqueStereographic(_) => "ObliqueStereographic",
            Projection::SwissObliqueMercator(_) => "SwissObliqueMercator",
            Projection::Krovak(_) => "Krovak",
            Projection::HotineObliqueMercator(_) => "HotineObliqueMercator",
        };
        if self.datum_bridge().is_wgs84() {
            write!(f, "Custom({proj})")
        } else {
            write!(f, "Custom({proj}, shifted)")
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ProjDatum {
    Wgs84,
    Nad83,
    Nad27,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ProjEllps {
    Wgs84Like,
    Clarke1866,
}

/// Split a lowercased PROJ4 string into bare tokens with leading `+` stripped.
pub(crate) fn iter_proj_tokens(lower: &str) -> impl Iterator<Item = &str> {
    lower
        .split_whitespace()
        .map(|t| t.trim_start_matches('+'))
        .filter(|t| !t.is_empty())
}

/// Parse a PROJ4 `+sweep=` value (`"x"` or `"y"`, already lowercased).
pub(crate) fn parse_proj_sweep(val: &str) -> Option<SweepAxis> {
    match val {
        "x" => Some(SweepAxis::X),
        "y" => Some(SweepAxis::Y),
        _ => None,
    }
}

fn canonical_proj_unit(u: &str) -> &str {
    match u {
        "m" | "metre" | "meter" => "m",
        "km" | "kilometre" | "kilometer" => "km",
        "ft" | "foot" => "ft",
        other => other,
    }
}

fn set_unique<T: PartialEq>(
    slot: &mut Option<T>,
    val: T,
    label: &str,
    invalid: &impl Fn(String) -> CrsError,
) -> Result<(), CrsError> {
    if let Some(prev) = slot.as_ref()
        && *prev != val
    {
        return Err(invalid(format!(
            "conflicting +{label} parameters in PROJ string"
        )));
    }
    *slot = Some(val);
    Ok(())
}

fn parse_proj_unit_metres(u: &str, invalid: &impl Fn(String) -> CrsError) -> Result<f64, CrsError> {
    match u {
        "m" | "metre" | "meter" => Ok(1.0),
        "km" | "kilometre" | "kilometer" => Ok(1000.0),
        "dm" => Ok(0.1),
        "cm" => Ok(0.01),
        "mm" => Ok(0.001),
        "ft" | "foot" => Ok(0.3048),
        "us-ft" => Ok(1200.0 / 3937.0),
        "yd" => Ok(0.9144),
        "mi" => Ok(1609.344),
        _ => Err(invalid(format!(
            "unsupported linear units '+units={u}' in PROJ string"
        ))),
    }
}

fn resolve_proj_linear_unit(
    units: Option<&str>,
    to_meter: Option<f64>,
    invalid: &impl Fn(String) -> CrsError,
) -> Result<f64, CrsError> {
    let named_unit_m = units
        .map(|u| parse_proj_unit_metres(u, invalid))
        .transpose()?;
    match (named_unit_m, to_meter) {
        (Some(u), Some(tm)) => {
            if (u - tm).abs() / u.max(tm) > 1e-6 {
                return Err(invalid(format!(
                    "conflicting '+units=' ({u} m) and '+to_meter={tm}' in PROJ string"
                )));
            }
            Ok(tm)
        }
        (Some(u), None) => Ok(u),
        (None, Some(tm)) => Ok(tm),
        (None, None) => Ok(1.0),
    }
}

fn parse_proj4(
    tokens: &[&str],
    invalid: &impl Fn(String) -> CrsError,
) -> Result<(CrsModel, Option<u32>), CrsError> {
    let parse_finite = |label: &str, val: &str| -> Result<f64, CrsError> {
        val.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| invalid(format!("invalid '+{label}={val}' in PROJ string")))
    };
    let set_finite = |slot: &mut Option<f64>, label: &str, val: &str| -> Result<(), CrsError> {
        set_unique(slot, parse_finite(label, val)?, label, invalid)
    };
    let mut init_epsg: Option<&str> = None;
    let mut proj_name: Option<&str> = None;
    let mut zone: Option<&str> = None;
    let mut is_south = false;
    let mut datum: Option<ProjDatum> = None;
    let mut ellps: Option<ProjEllps> = None;
    let mut has_zero_towgs84 = false;
    let mut nadgrids: Option<&str> = None;
    let mut a: Option<f64> = None;
    let mut b: Option<f64> = None;
    let mut r: Option<f64> = None;
    let mut rf: Option<f64> = None;
    let mut units: Option<&str> = None;
    let mut to_meter: Option<f64> = None;
    let mut lon_0: Option<f64> = None;
    let mut lat_ts: Option<f64> = None;
    let mut x_0: Option<f64> = None;
    let mut y_0: Option<f64> = None;
    let mut k: Option<f64> = None;
    let mut h: Option<f64> = None;
    let mut sweep: Option<SweepAxis> = None;

    for &tok in tokens {
        let Some((key, val)) = tok.split_once('=') else {
            match tok {
                "south" => is_south = true,
                // Standard harmless metadata flags.
                "no_defs" | "wktext" => {}
                other => {
                    return Err(invalid(format!(
                        "unsupported PROJ flag '+{other}' in PROJ string"
                    )));
                }
            }
            continue;
        };
        match key {
            "init" => {
                let digits = val
                    .strip_prefix("epsg:")
                    .ok_or_else(|| invalid(format!("unsupported '+init={val}' in PROJ string")))?;
                set_unique(&mut init_epsg, digits, "init", invalid)?;
            }
            "proj" => set_unique(&mut proj_name, val, "proj", invalid)?,
            "zone" => set_unique(&mut zone, val, "zone", invalid)?,
            "type" => {
                if val != "crs" {
                    return Err(invalid(format!(
                        "unsupported PROJ parameter '+type={val}' in PROJ string"
                    )));
                }
            }
            "datum" => {
                let parsed = match val {
                    "wgs84" => ProjDatum::Wgs84,
                    "nad83" => ProjDatum::Nad83,
                    "nad27" => ProjDatum::Nad27,
                    other => {
                        return Err(invalid(format!("unsupported PROJ datum '+datum={other}'")));
                    }
                };
                set_unique(&mut datum, parsed, "datum", invalid)?;
            }
            "ellps" => {
                let parsed = match val {
                    "wgs84" | "grs80" => ProjEllps::Wgs84Like,
                    "clrk66" => ProjEllps::Clarke1866,
                    other => {
                        return Err(invalid(format!(
                            "unsupported PROJ ellipsoid '+ellps={other}'"
                        )));
                    }
                };
                set_unique(&mut ellps, parsed, "ellps", invalid)?;
            }
            "towgs84" => {
                let parts: Vec<&str> = val.split(',').collect();
                if parts.is_empty()
                    || parts.iter().any(|p| {
                        p.trim()
                            .parse::<f64>()
                            .map(|v| !v.is_finite() || v != 0.0)
                            .unwrap_or(true)
                    })
                {
                    return Err(invalid(format!(
                        "unsupported non-zero '+towgs84={val}' in PROJ string"
                    )));
                }
                has_zero_towgs84 = true;
            }
            "nadgrids" => set_unique(&mut nadgrids, val, "nadgrids", invalid)?,
            "pm" => {
                let is_greenwich = val == "greenwich"
                    || val
                        .strip_suffix('d')
                        .unwrap_or(val)
                        .parse::<f64>()
                        .is_ok_and(|v| v.is_finite() && v == 0.0);
                if !is_greenwich {
                    return Err(invalid(format!(
                        "unsupported prime meridian '+pm={val}' in PROJ string"
                    )));
                }
            }
            "a" => set_finite(&mut a, "a", val)?,
            "b" => set_finite(&mut b, "b", val)?,
            "r" => set_finite(&mut r, "R", val)?,
            "rf" => set_finite(&mut rf, "rf", val)?,
            "units" => set_unique(&mut units, canonical_proj_unit(val), "units", invalid)?,
            "to_meter" => {
                let v = val
                    .parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite() && *v > 0.0)
                    .ok_or_else(|| invalid(format!("invalid '+to_meter={val}' in PROJ string")))?;
                set_unique(&mut to_meter, v, "to_meter", invalid)?;
            }
            "h" => set_finite(&mut h, "h", val)?,
            "sweep" => {
                let parsed = parse_proj_sweep(val).ok_or_else(|| {
                    invalid(format!(
                        "unsupported '+sweep={val}' in PROJ string (expected 'x' or 'y')"
                    ))
                })?;
                set_unique(&mut sweep, parsed, "sweep", invalid)?;
            }
            "lon_0" => set_finite(&mut lon_0, "lon_0", val)?,
            "lat_ts" => set_finite(&mut lat_ts, "lat_ts", val)?,
            "x_0" => set_finite(&mut x_0, "x_0", val)?,
            "y_0" => set_finite(&mut y_0, "y_0", val)?,
            "k" | "k_0" => set_finite(&mut k, key, val)?,
            other => {
                return Err(invalid(format!(
                    "unsupported PROJ parameter '+{other}={val}' in PROJ string"
                )));
            }
        }
    }

    if let Some(digits) = init_epsg {
        if !tokens.iter().all(|&token| {
            matches!(token, "no_defs" | "wktext")
                || matches!(token.split_once('='), Some(("init" | "units" | "type", _)))
        }) {
            return Err(invalid(
                "+init=epsg: with semantic parameter overrides is not supported".into(),
            ));
        }
        let (model, code) = if digits == "900913" {
            (CrsModel::WEB_MERCATOR, 3857)
        } else {
            let code = digits
                .parse::<u32>()
                .map_err(|_| invalid(format!("invalid EPSG code in '+init=epsg:{digits}'")))?;
            let model = CrsModel::from_epsg(code).map_err(|e| invalid(e.to_string()))?;
            (model, code)
        };
        if let Some(u) = units {
            if model.is_geographic() || matches!(model.projection(), Projection::RotatedPole(_)) {
                return Err(invalid(format!(
                    "linear units '+units={u}' cannot be used with geographic EPSG:{code}"
                )));
            }
            let unit_m = parse_proj_unit_metres(u, invalid)?;
            let expected_unit = model.linear_unit().metres();
            if (unit_m - expected_unit).abs() / expected_unit.max(unit_m) > 1e-6 {
                return Err(invalid(format!(
                    "linear units '+units={u}' ({unit_m} m) contradict EPSG:{code} (expected {expected_unit} m)"
                )));
            }
        }
        return Ok((model, Some(code)));
    }

    let check_metre_units = || -> Result<(), CrsError> {
        if let Some(u) = units
            && !matches!(u, "m" | "metre" | "meter")
        {
            return Err(invalid(format!(
                "unsupported linear units '+units={u}' in PROJ string"
            )));
        }
        Ok(())
    };

    let resolve_datum = || -> Result<ProjDatum, CrsError> {
        if nadgrids.is_some() {
            return Err(invalid("unsupported '+nadgrids' in PROJ string".into()));
        }
        if a.is_some() || b.is_some() || r.is_some() || rf.is_some() {
            return Err(invalid(
                "custom ellipsoid/sphere parameters (+a/+b/+rf/+R) are not supported in PROJ string"
                    .into(),
            ));
        }
        match (datum, ellps) {
            (None, None) | (None, Some(ProjEllps::Wgs84Like)) => Ok(ProjDatum::Wgs84),
            (Some(ProjDatum::Wgs84), None | Some(ProjEllps::Wgs84Like)) => Ok(ProjDatum::Wgs84),
            (Some(ProjDatum::Nad83), None | Some(ProjEllps::Wgs84Like)) => Ok(ProjDatum::Nad83),
            (Some(ProjDatum::Nad27), None | Some(ProjEllps::Clarke1866)) => {
                if has_zero_towgs84 {
                    return Err(invalid(
                        "conflicting '+towgs84=0,...' with '+datum=NAD27' in PROJ string".into(),
                    ));
                }
                Ok(ProjDatum::Nad27)
            }
            (None, Some(ProjEllps::Clarke1866)) => Err(invalid(
                "'+ellps=clrk66' without a supported '+datum=' is not supported in PROJ string"
                    .into(),
            )),
            (Some(_), Some(_)) => Err(invalid(
                "conflicting '+datum=' and '+ellps=' in PROJ string".into(),
            )),
        }
    };

    let check_common_proj_unsupported =
        |proj_label: &str, allow_geos_params: bool| -> Result<(), CrsError> {
            if zone.is_some() || is_south || lat_ts.is_some() || k.is_some() {
                return Err(invalid(format!(
                    "unsupported parameters (+zone/+south/+lat_ts/+k) for '{proj_label}'"
                )));
            }
            if !allow_geos_params && (h.is_some() || sweep.is_some() || to_meter.is_some()) {
                return Err(invalid(format!(
                    "unsupported parameters (+h/+sweep/+to_meter) for '{proj_label}'"
                )));
            }
            if nadgrids.is_some() {
                return Err(invalid(format!(
                    "unsupported '+nadgrids' for '{proj_label}' in PROJ string"
                )));
            }
            Ok(())
        };

    let resolve_wgs84_or_sphere_ellipsoid = |proj_label: &str,
                                             allow_explicit_ab_rf: bool|
     -> Result<Ellipsoid, CrsError> {
        if let Some(radius) = r {
            if a.is_some() || b.is_some() || rf.is_some() {
                return Err(invalid(format!(
                    "conflicting ellipsoid parameters with '+R=' for '{proj_label}'"
                )));
            }
            if !Ellipsoid::is_earth_sphere_radius(radius) {
                return Err(invalid(format!(
                    "sphere radius '+R={radius}' is outside Earth range"
                )));
            }
            if datum.is_some_and(|d| d != ProjDatum::Wgs84)
                || ellps.is_some_and(|e| e != ProjEllps::Wgs84Like)
            {
                return Err(invalid(format!(
                    "conflicting datum/ellipsoid on '{proj_label}' PROJ string"
                )));
            }
            Ok(Ellipsoid::sphere(radius))
        } else if allow_explicit_ab_rf && (a.is_some() || b.is_some() || rf.is_some()) {
            if datum.is_some_and(|d| !matches!(d, ProjDatum::Wgs84 | ProjDatum::Nad83))
                || ellps.is_some_and(|e| e != ProjEllps::Wgs84Like)
            {
                return Err(invalid(format!(
                    "conflicting datum/ellipsoid on '{proj_label}' PROJ string"
                )));
            }
            let a_val = a.ok_or_else(|| {
                invalid(format!(
                    "incomplete ellipsoid for '{proj_label}': missing '+a='"
                ))
            })?;
            if !a_val.is_finite() || a_val <= 0.0 {
                return Err(invalid(format!("invalid '+a={a_val}' for '{proj_label}'")));
            }
            let inv_f = match (b, rf) {
                (Some(_), Some(_)) => {
                    return Err(invalid(format!(
                        "conflicting '+b=' and '+rf=' for '{proj_label}'"
                    )));
                }
                (None, Some(rf_val)) => {
                    if !rf_val.is_finite() || (rf_val != 0.0 && rf_val <= 1.0) {
                        return Err(invalid(format!(
                            "invalid '+rf={rf_val}' for '{proj_label}'"
                        )));
                    }
                    rf_val
                }
                (Some(b_val), None) => {
                    if !b_val.is_finite() || b_val <= 0.0 || b_val > a_val {
                        return Err(invalid(format!("invalid '+b={b_val}' for '{proj_label}'")));
                    }
                    if (a_val - b_val).abs() < 1e-6 {
                        0.0
                    } else {
                        a_val / (a_val - b_val)
                    }
                }
                (None, None) => {
                    return Err(invalid(format!(
                        "incomplete ellipsoid for '{proj_label}': missing '+b=' or '+rf='"
                    )));
                }
            };
            Ellipsoid::resolve_wgs84_or_sphere(a_val, inv_f, &format!("'{proj_label}'"))
                .map_err(invalid)
        } else {
            let eff_datum = resolve_datum()?;
            if !matches!(eff_datum, ProjDatum::Wgs84 | ProjDatum::Nad83) {
                return Err(invalid(format!(
                    "unsupported datum for '{proj_label}' in PROJ string"
                )));
            }
            Ok(Ellipsoid::WGS84)
        }
    };

    match proj_name {
        Some("longlat" | "latlong") => {
            if zone.is_some()
                || is_south
                || units.is_some()
                || to_meter.is_some()
                || lon_0.is_some()
                || lat_ts.is_some()
                || x_0.is_some()
                || y_0.is_some()
                || k.is_some()
                || h.is_some()
                || sweep.is_some()
            {
                return Err(invalid(
                    "projected/UTM parameters are not supported with '+proj=longlat'".into(),
                ));
            }
            let eff_datum = resolve_datum()?;
            let code = match eff_datum {
                ProjDatum::Wgs84 => 4326,
                ProjDatum::Nad83 => 4269,
                ProjDatum::Nad27 => 4267,
            };
            let model = CrsModel::from_epsg(code).map_err(|e| invalid(e.to_string()))?;
            Ok((model, Some(code)))
        }
        Some("utm") => {
            check_metre_units()?;
            if lon_0.is_some()
                || lat_ts.is_some()
                || x_0.is_some()
                || y_0.is_some()
                || k.is_some()
                || h.is_some()
                || sweep.is_some()
                || to_meter.is_some()
            {
                return Err(invalid(
                    "non-default projection overrides (+lon_0/+lat_ts/+x_0/+y_0/+k) are not supported with '+proj=utm'".into(),
                ));
            }
            let eff_datum = resolve_datum()?;
            let zone_num = zone
                .and_then(|z| z.parse::<u32>().ok())
                .filter(|&z| (1..=60).contains(&z))
                .ok_or_else(|| invalid("missing or invalid '+zone=' for '+proj=utm'".into()))?;
            let code = match eff_datum {
                ProjDatum::Wgs84 => {
                    if is_south {
                        32700 + zone_num
                    } else {
                        32600 + zone_num
                    }
                }
                ProjDatum::Nad27 => {
                    if is_south || !(1..=22).contains(&zone_num) {
                        return Err(invalid(format!(
                            "NAD27 UTM is only supported for northern zones 1..=22 (got zone={zone_num}, south={is_south})"
                        )));
                    }
                    26700 + zone_num
                }
                ProjDatum::Nad83 => {
                    if is_south || !(1..=23).contains(&zone_num) {
                        return Err(invalid(format!(
                            "NAD83 UTM is only supported for northern zones 1..=23 (got zone={zone_num}, south={is_south})"
                        )));
                    }
                    26900 + zone_num
                }
            };
            let model = CrsModel::from_epsg(code).map_err(|e| invalid(e.to_string()))?;
            Ok((model, Some(code)))
        }
        Some("merc") => {
            check_metre_units()?;
            if zone.is_some() || is_south || h.is_some() || sweep.is_some() || to_meter.is_some() {
                return Err(invalid(
                    "UTM/geostationary/custom-unit parameters are not supported with '+proj=merc'"
                        .into(),
                ));
            }
            if lon_0.is_some_and(|v| v != 0.0)
                || lat_ts.is_some_and(|v| v != 0.0)
                || x_0.is_some_and(|v| v != 0.0)
                || y_0.is_some_and(|v| v != 0.0)
                || k.is_some_and(|v| (v - 1.0).abs() > 1e-12)
            {
                return Err(invalid(
                    "non-default Mercator parameters (+lon_0/+lat_ts/+x_0/+y_0/+k) are not supported in PROJ string"
                        .into(),
                ));
            }
            const WEB_MERC_R: f64 = 6_378_137.0;
            let is_web_merc_sphere = rf.is_none()
                && ((a.is_some_and(|v| (v - WEB_MERC_R).abs() <= 1e-6)
                    && b.is_some_and(|v| (v - WEB_MERC_R).abs() <= 1e-6)
                    && r.is_none())
                    || (r.is_some_and(|v| (v - WEB_MERC_R).abs() <= 1e-6)
                        && a.is_none()
                        && b.is_none()));
            if is_web_merc_sphere {
                if datum.is_some_and(|d| d != ProjDatum::Wgs84)
                    || ellps.is_some_and(|e| e != ProjEllps::Wgs84Like)
                {
                    return Err(invalid(
                        "conflicting datum/ellipsoid on Web Mercator PROJ string".into(),
                    ));
                }
                if let Some(grid) = nadgrids
                    && grid != "@null"
                {
                    return Err(invalid(format!(
                        "unsupported '+nadgrids={grid}' on Web Mercator PROJ string"
                    )));
                }
                return Ok((CrsModel::WEB_MERCATOR, Some(3857)));
            }
            let eff_datum = resolve_datum()?;
            if eff_datum == ProjDatum::Wgs84 {
                return Ok((CrsModel::WORLD_MERCATOR, Some(3395)));
            }
            Err(invalid(
                "unsupported datum for '+proj=merc' in PROJ string".into(),
            ))
        }
        Some("moll") => {
            check_common_proj_unsupported("+proj=moll", false)?;
            let unit_m = resolve_proj_linear_unit(units, None, invalid)?;
            let ellip = resolve_wgs84_or_sphere_ellipsoid("+proj=moll", false)?;
            let lon0_deg = lon_0.unwrap_or(0.0);
            let fe_m = x_0.unwrap_or(0.0);
            let fn_m = y_0.unwrap_or(0.0);
            Ok(crate::crs::build_mollweide_from_metres(
                ellip, lon0_deg, fe_m, fn_m, unit_m,
            ))
        }
        Some("geos") => {
            check_common_proj_unsupported("+proj=geos", true)?;
            let h_m = h.ok_or_else(|| invalid("missing required '+h=' for '+proj=geos'".into()))?;
            if !h_m.is_finite() || h_m <= 0.0 {
                return Err(invalid(format!(
                    "invalid '+h={h_m}' for '+proj=geos' (must be finite and > 0)"
                )));
            }
            let unit_m = resolve_proj_linear_unit(units, to_meter, invalid)?;
            let ellip = resolve_wgs84_or_sphere_ellipsoid("+proj=geos", true)?;
            let lon0_deg = lon_0.unwrap_or(0.0);
            let fe_m = x_0.unwrap_or(0.0);
            let fn_m = y_0.unwrap_or(0.0);
            let sweep_axis = sweep.unwrap_or(SweepAxis::Y);
            Ok(crate::crs::build_geostationary_from_metres(
                ellip, h_m, lon0_deg, sweep_axis, fe_m, fn_m, unit_m,
            ))
        }
        _ => Err(invalid(format!(
            "unsupported PROJ projection '{}'",
            proj_name.unwrap_or("")
        ))),
    }
}

#[cfg(test)]
mod tests;
