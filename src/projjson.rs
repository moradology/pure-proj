//! PROJJSON parameter and identifier extraction (unit-normalised), behind
//! [`DeclaredCrs::from_projjson`](crate::wkt::DeclaredCrs::from_projjson).
//!
//! Linear parameters are converted to metres, angular parameters to degrees, and scale
//! parameters to dimensionless unity via [`crate::claims::CrsClaims`].

use serde_json::Value;

use crate::claims::{
    AngularUnit, CrsClaims, ParameterKind, ScaleUnit, classify_parameter_name,
    linear_to_metres_saturating, saturate_finite,
};
use crate::wkt::{DeclaredCrs, DeclaredKind, DeclaredProjection};
use crate::{CrsModel, LinearUnit};

/// Parse a finite positive `conversion_factor` from a PROJJSON unit object.
///
/// Distinguishes absent (`Ok(None)`) from present-but-malformed (`Err`).
fn parse_conversion_factor(
    obj: &serde_json::Map<String, Value>,
    kind: &str,
) -> Result<Option<f64>, String> {
    let Some(cf_val) = obj.get("conversion_factor") else {
        return Ok(None);
    };
    let factor = cf_val
        .as_f64()
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or_else(|| {
            format!(
                "invalid PROJJSON {kind} unit conversion_factor {cf_val} (must be finite and > 0)"
            )
        })?;
    Ok(Some(factor))
}

/// Parse a PROJJSON linear `unit` (name or `{conversion_factor}`) as a [`LinearUnit`].
///
/// Returns `Ok(None)` when the unit name is unrecognized (e.g. `"unknown_unit"`), and `Err`
/// when `conversion_factor` is present but malformed or the unit has an invalid JSON type.
fn projjson_linear_unit(unit: &Value) -> Result<Option<LinearUnit>, String> {
    match unit {
        Value::String(s) => Ok(LinearUnit::from_name(s)),
        Value::Object(obj) => {
            if let Some(factor) = parse_conversion_factor(obj, "linear")? {
                Ok(LinearUnit::new(factor))
            } else if let Some(name) = obj.get("name").and_then(Value::as_str) {
                Ok(LinearUnit::from_name(name))
            } else {
                Ok(None)
            }
        }
        _ => Err(format!("invalid PROJJSON linear unit {unit}")),
    }
}

/// Parse a PROJJSON angular `unit` (name or `{conversion_factor}`) as an [`AngularUnit`].
fn projjson_angular_unit(unit: &Value) -> Result<Option<AngularUnit>, String> {
    match unit {
        Value::String(s) => Ok(AngularUnit::from_name(s)),
        Value::Object(obj) => {
            if let Some(factor) = parse_conversion_factor(obj, "angular")? {
                Ok(AngularUnit::from_radians(factor))
            } else if let Some(name) = obj.get("name").and_then(Value::as_str) {
                Ok(AngularUnit::from_name(name))
            } else {
                Ok(None)
            }
        }
        _ => Err(format!("invalid PROJJSON angular unit {unit}")),
    }
}

/// Parse a PROJJSON scale `unit` (name or `{conversion_factor}`) as a [`ScaleUnit`].
fn projjson_scale_unit(unit: &Value, allow_metre: bool) -> Result<Option<ScaleUnit>, String> {
    let (name, factor, kind) = match unit {
        Value::String(s) => (Some(s.as_str()), None, None),
        Value::Object(obj) => (
            obj.get("name").and_then(Value::as_str),
            parse_conversion_factor(obj, "scale")?,
            obj.get("type").and_then(Value::as_str),
        ),
        _ => return Err(format!("invalid PROJJSON scale unit {unit}")),
    };
    if name == Some("metre") || kind == Some("LinearUnit") {
        return Ok((allow_metre
            && name == Some("metre")
            && factor.unwrap_or(1.0) == 1.0
            && matches!(kind, None | Some("LinearUnit")))
        .then_some(ScaleUnit::UNITY));
    }
    Ok(match factor {
        Some(f) => ScaleUnit::from_factor(f),
        None => name.and_then(ScaleUnit::from_name),
    })
}

/// Convert a PROJJSON linear measure (bare number in metres or `{"value", "unit"}` object)
/// to metres.
///
/// Returns `Err` for malformed numeric values or malformed unit `conversion_factor`, and
/// `Ok(None)` for an unrecognized unit name so callers do not silently substitute a default.
fn projjson_linear_value_to_metres(
    val: &Value,
    field: &str,
    unit_overflow: &mut bool,
) -> Result<Option<f64>, String> {
    match val {
        Value::Number(n) => {
            let v = n
                .as_f64()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("non-finite PROJJSON {field} value {val}"))?;
            Ok(Some(v))
        }
        Value::Object(obj) => {
            let raw_val = obj
                .get("value")
                .ok_or_else(|| format!("PROJJSON {field} measure object is missing 'value'"))?;
            let raw = raw_val
                .as_f64()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("invalid PROJJSON {field} value {raw_val}"))?;
            let unit = match obj.get("unit") {
                Some(u) => match projjson_linear_unit(u)? {
                    Some(lu) => lu,
                    None => return Ok(None),
                },
                None => LinearUnit::METRE,
            };
            let (m, ov) = linear_to_metres_saturating(raw, unit);
            if ov {
                *unit_overflow = true;
            }
            Ok(Some(m))
        }
        _ => Err(format!("invalid PROJJSON {field} value {val}")),
    }
}

/// Convert a PROJJSON angular measure (bare number in degrees or `{"value", "unit"}` object)
/// to degrees.
fn projjson_angle_value_to_degrees(
    val: &Value,
    field: &str,
    unit_overflow: &mut bool,
) -> Result<Option<f64>, String> {
    match val {
        Value::Number(n) => {
            let v = n
                .as_f64()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("non-finite PROJJSON {field} value {val}"))?;
            Ok(Some(v))
        }
        Value::Object(obj) => {
            let raw_val = obj
                .get("value")
                .ok_or_else(|| format!("PROJJSON {field} measure object is missing 'value'"))?;
            let raw = raw_val
                .as_f64()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("invalid PROJJSON {field} value {raw_val}"))?;
            let unit = match obj.get("unit") {
                Some(u) => projjson_angular_unit(u)?.unwrap_or(AngularUnit::DEGREE),
                None => AngularUnit::DEGREE,
            };
            let (deg, ov) = unit.to_degrees_saturating(raw);
            if ov {
                *unit_overflow = true;
            }
            Ok(Some(deg))
        }
        _ => Err(format!("invalid PROJJSON {field} value {val}")),
    }
}

/// Extract a [`DeclaredCrs`] from a PROJJSON object, converting units into canonical
/// [`CrsClaims`].
pub(crate) fn declared_from_projjson(val: &Value) -> Result<DeclaredCrs, String> {
    let obj = val
        .as_object()
        .ok_or_else(|| "PROJJSON CRS must be a JSON object".to_string())?;
    let mut claims = CrsClaims {
        epsg: extract_epsg_from_projjson(val),
        ..CrsClaims::default()
    };
    let mut proj = DeclaredProjection::default();
    let crs_type = obj.get("type").and_then(Value::as_str).unwrap_or("");
    let is_proj = crs_type.eq_ignore_ascii_case("ProjectedCRS");
    let is_geog = crs_type.eq_ignore_ascii_case("GeographicCRS")
        || crs_type.eq_ignore_ascii_case("GeodeticCRS");
    if is_geog {
        claims.kind = DeclaredKind::Geographic;
    }

    let geog_obj = if is_proj {
        obj.get("base_crs").and_then(Value::as_object)
    } else {
        Some(obj)
    };
    if let Some(geog) = geog_obj {
        if is_proj {
            proj.base_geog_epsg = geog.get("id").and_then(extract_epsg_from_projjson_id);
        }
        let datum_obj = geog
            .get("datum")
            .or_else(|| geog.get("datum_ensemble"))
            .and_then(Value::as_object);
        if let Some(datum) = datum_obj {
            claims.datum.name = datum.get("name").and_then(Value::as_str).map(String::from);
            claims.datum.epsg = datum.get("id").and_then(extract_epsg_from_projjson_id);
            if let Some(ellip) = datum.get("ellipsoid").and_then(Value::as_object) {
                claims.datum.ellipsoid_name =
                    ellip.get("name").and_then(Value::as_str).map(String::from);
                let a_opt = if let Some(a_val) = ellip.get("semi_major_axis") {
                    projjson_linear_value_to_metres(
                        a_val,
                        "ellipsoid.semi_major_axis",
                        &mut claims.meta.unit_overflow,
                    )?
                } else if let Some(r_val) = ellip.get("radius") {
                    projjson_linear_value_to_metres(
                        r_val,
                        "ellipsoid.radius",
                        &mut claims.meta.unit_overflow,
                    )?
                } else {
                    None
                };

                if let Some(a) = a_opt {
                    // Distinguish absent `inverse_flattening` from present-but-malformed:
                    // malformed values must fail parsing instead of silently defaulting to a
                    // sphere, while explicit `inverse_flattening: 0` or `radius` remain valid
                    // sphere definitions.
                    let rf_opt = if let Some(rf_val) = ellip.get("inverse_flattening") {
                        let rf = rf_val
                            .as_f64()
                            .filter(|v| v.is_finite() && *v >= 0.0)
                            .ok_or_else(|| {
                                format!(
                                    "invalid PROJJSON ellipsoid inverse_flattening {rf_val} (must be a finite non-negative number)"
                                )
                            })?;
                        Some(rf)
                    } else if let Some(b_val) = ellip.get("semi_minor_axis") {
                        projjson_linear_value_to_metres(
                            b_val,
                            "ellipsoid.semi_minor_axis",
                            &mut claims.meta.unit_overflow,
                        )?
                        .map(|b| {
                            if (a - b).abs() < 1e-9 {
                                0.0
                            } else {
                                // Guard against overflow for degenerate axes (e.g. `a` huge,
                                // `a - b` subnormal or `inf`): saturate so the value stays
                                // finite while recording overflow.
                                let (rf, ov) = saturate_finite(a / (a - b));
                                if ov {
                                    claims.meta.unit_overflow = true;
                                }
                                rf
                            }
                        })
                    } else {
                        Some(0.0)
                    };
                    if let Some(rf) = rf_opt {
                        claims.datum.ellipsoid = Some((a, rf));
                    }
                }
            }
            if let Some(pm) = datum.get("prime_meridian").and_then(Value::as_object)
                && let Some(lon_val) = pm.get("longitude")
                && let Some(lon) = projjson_angle_value_to_degrees(
                    lon_val,
                    "prime_meridian.longitude",
                    &mut claims.meta.unit_overflow,
                )?
            {
                claims.datum.prime_meridian_deg = Some(lon);
            }
        }
    }

    let conversion = obj.get("conversion").and_then(Value::as_object);
    let method = conversion.and_then(|conv| conv.get("method"));
    let method_epsg = method.and_then(extract_epsg_from_projjson);
    let axes = obj
        .get("coordinate_system")
        .and_then(|cs| cs.get("axis"))
        .and_then(Value::as_array);
    // Unit extraction can stop at the first usable unit. Check every declared
    // direction independently, including on authority-backed CRSs.
    if let Some(axes) = axes {
        let model = claims.epsg.and_then(|code| CrsModel::from_epsg(code).ok());
        fn direction(axis: &Value) -> Option<&str> {
            axis.get("direction")?.as_str().map(str::trim)
        }
        let polar_pair = CrsClaims::south_meridian_pair(axes.iter().map(|axis| {
            axis.get("meridian")?.as_object()?;
            direction(axis)
        }));
        for (i, axis) in axes.iter().enumerate() {
            let direction = direction(axis)
                .filter(|d| !d.is_empty())
                .ok_or_else(|| format!("invalid PROJJSON AXIS direction at position {}", i + 1))?;
            claims.validate_axis_direction(
                model.as_ref().map(CrsModel::projection),
                method_epsg,
                i,
                direction,
                polar_pair,
            )?;
        }
    }

    if is_geog {
        if let Some(axes) = axes {
            let mut found: Option<AngularUnit> = None;
            for axis in axes {
                let Some(axis_obj) = axis.as_object() else {
                    continue;
                };
                if axis_obj
                    .get("direction")
                    .and_then(Value::as_str)
                    .is_some_and(|d| d.eq_ignore_ascii_case("up") || d.eq_ignore_ascii_case("down"))
                {
                    continue;
                }
                let Some(unit_val) = axis_obj.get("unit") else {
                    continue;
                };
                if unit_val
                    .as_object()
                    .and_then(|u| u.get("type"))
                    .and_then(Value::as_str)
                    .is_some_and(|t| t.eq_ignore_ascii_case("LinearUnit"))
                {
                    continue;
                }
                if let Some(u) = projjson_angular_unit(unit_val)? {
                    if !u.matches_degrees() {
                        found = Some(u);
                        break;
                    }
                    if found.is_none() {
                        found = Some(u);
                    }
                }
            }
            claims.meta.geographic_angular_unit_rad = found.map(AngularUnit::radians);
        }
        return Ok(claims.into_declared());
    }

    if !is_proj {
        return Ok(claims.into_declared());
    }

    let mut crs_unit = LinearUnit::METRE;
    if let Some(axes) = axes {
        for axis in axes {
            if let Some(unit_val) = axis.get("unit")
                && let Some(u) = projjson_linear_unit(unit_val)?
            {
                proj.linear_unit_m = Some(u.metres());
                crs_unit = u;
                break;
            }
        }
    }

    if let Some(conv) = conversion {
        if let Some(method) = method {
            CrsClaims::validate_method_epsg(method_epsg)?;
            proj.method = method.get("name").and_then(Value::as_str).map(String::from);
        }
        if let Some(params) = conv.get("parameters").and_then(Value::as_array) {
            for p in params {
                let Some(pobj) = p.as_object() else { continue };
                let Some(name) = pobj.get("name").and_then(Value::as_str) else {
                    continue;
                };
                let norm = name.trim().to_ascii_lowercase().replace(['_', '-'], " ");
                let Some(kind) = classify_parameter_name(&norm) else {
                    continue;
                };
                let Some(raw_val) = pobj.get("value") else {
                    continue;
                };
                let raw = raw_val.as_f64().filter(|v| v.is_finite()).ok_or_else(|| {
                    format!("invalid PROJJSON parameter '{name}' value {raw_val}")
                })?;
                let unit_val = pobj.get("unit");
                let (angle_unit, linear_unit, scale_unit) = match kind {
                    ParameterKind::Lon0
                    | ParameterKind::Lat0
                    | ParameterKind::StdParallel1
                    | ParameterKind::StdParallel2
                    | ParameterKind::Azimuth
                    | ParameterKind::RectifiedGridAngle => {
                        let au = match unit_val {
                            Some(u) => projjson_angular_unit(u)?.unwrap_or(AngularUnit::DEGREE),
                            None => AngularUnit::DEGREE,
                        };
                        (au, crs_unit, ScaleUnit::UNITY)
                    }
                    ParameterKind::ScaleFactor => {
                        // In PROJ 9.8.1, EPSG conversions 19880 and 17725 record
                        // parameter 8805 in metres (9001). The raw scale is unity-based.
                        let allow_metre = matches!(claims.epsg, Some(3143 | 3778 | 3782))
                            && norm == "scale factor at natural origin";
                        let su = match unit_val {
                            Some(u) => projjson_scale_unit(u, allow_metre)?.ok_or_else(|| {
                                format!(
                                    "unrecognized PROJJSON ScaleUnit {u} for parameter '{name}'"
                                )
                            })?,
                            None => ScaleUnit::UNITY,
                        };
                        (AngularUnit::DEGREE, crs_unit, su)
                    }
                    ParameterKind::FalseEasting
                    | ParameterKind::FalseNorthing
                    | ParameterKind::SatelliteHeight => {
                        let lu = match unit_val {
                            Some(u) => projjson_linear_unit(u)?.unwrap_or(crs_unit),
                            None => crs_unit,
                        };
                        (AngularUnit::DEGREE, lu, ScaleUnit::UNITY)
                    }
                };
                CrsClaims::apply_parameter(
                    &mut proj,
                    &mut claims.meta,
                    kind,
                    raw,
                    angle_unit,
                    linear_unit,
                    scale_unit,
                );
            }
        }
    }

    claims.kind = DeclaredKind::Projected(proj);
    Ok(claims.into_declared())
}

/// EPSG code from a PROJJSON `{"authority","code"}` id object.
fn extract_epsg_from_projjson_id(id: &Value) -> Option<u32> {
    let obj = id.as_object()?;
    let authority = obj.get("authority")?.as_str()?.trim();
    if !authority.eq_ignore_ascii_case("EPSG") {
        return None;
    }
    match obj.get("code")? {
        Value::Number(n) => n
            .as_u64()
            .and_then(|v| u16::try_from(v).ok())
            .filter(|&c| c > 0)
            .map(u32::from),
        Value::String(s) => s
            .trim()
            .parse::<u16>()
            .ok()
            .filter(|&c| c > 0)
            .map(u32::from),
        _ => None,
    }
}

/// EPSG code from a PROJJSON `id` or the first EPSG entry of `ids`.
fn extract_epsg_from_projjson(val: &Value) -> Option<u32> {
    let obj = val.as_object()?;
    if let Some(id) = obj.get("id")
        && let Some(code) = extract_epsg_from_projjson_id(id)
    {
        return Some(code);
    }
    if let Some(ids) = obj.get("ids").and_then(Value::as_array) {
        for id in ids {
            if let Some(code) = extract_epsg_from_projjson_id(id) {
                return Some(code);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn declared(v: &Value) -> DeclaredCrs {
        DeclaredCrs::from_projjson(v).unwrap()
    }

    #[test]
    fn angular_conversion_does_not_clamp_factor_before_multiplying() {
        let v = json!({
            "type": "ProjectedCRS",
            "conversion": {"method": {"name": "Transverse Mercator"}, "parameters": [
                {"name": "Longitude of natural origin", "value": 1e-308,
                 "unit": {"type": "AngularUnit", "name": "x", "conversion_factor": 1e308}}
            ]}
        });
        let p = declared(&v);
        let lon0 = p.projection().unwrap().lon0_deg.expect("lon0");
        assert!((lon0 - 57.29577951308232).abs() < 1e-6, "got {lon0}");
    }

    fn all_finite(d: &DeclaredCrs) -> bool {
        let p = d.projection().cloned().unwrap_or_default();
        let opts = [
            d.datum.prime_meridian_deg,
            p.lon0_deg,
            p.lat0_deg,
            p.k0,
            p.std_parallel_1_deg,
            p.std_parallel_2_deg,
            p.false_easting_m,
            p.false_northing_m,
            p.linear_unit_m,
            p.satellite_height_m,
        ];
        opts.iter().flatten().all(|v| v.is_finite())
            && d.datum
                .ellipsoid
                .is_none_or(|(a, rf)| a.is_finite() && rf.is_finite())
    }

    #[test]
    fn extracted_params_stay_finite_under_overflowing_units() {
        let v = json!({
            "type": "ProjectedCRS",
            "base_crs": {"datum": {"ellipsoid": {"semi_major_axis": 1e308, "semi_minor_axis": 1e-308}}},
            "coordinate_system": {"axis": [{"direction": "east", "unit": {"conversion_factor": 1e308}}]},
            "conversion": {"parameters": [
                {"name": "Longitude of natural origin", "value": 1e308,
                 "unit": {"conversion_factor": 1e307}},
                {"name": "False easting", "value": 1e308},
                {"name": "False northing", "value": -1e308,
                 "unit": {"conversion_factor": 1e308}}
            ]}
        });
        let d = declared(&v);
        assert!(all_finite(&d), "{d:?}");
        let p = d.projection().unwrap();
        assert_eq!(p.lon0_deg, Some(f64::MAX));
        assert_eq!(p.false_northing_m, Some(-f64::MAX));
    }

    #[test]
    fn epsg_id_round_trips() {
        for code in [1u16, 4326, 32632, u16::MAX] {
            let v = json!({"id": {"authority": "EPSG", "code": code}});
            assert_eq!(declared(&v).epsg, Some(u32::from(code)));
        }
        assert_eq!(
            declared(&json!({"id": {"authority": "EPSG", "code": 0}})).epsg,
            None
        );
        assert_eq!(
            declared(&json!({"id": {"authority": "EPSG", "code": 65536}})).epsg,
            None
        );
        assert!(DeclaredCrs::from_projjson(&json!([1, 2])).is_err());
    }

    #[test]
    fn ellipsoid_and_prime_meridian_value_and_unit_objects() {
        let v = json!({
            "type": "GeographicCRS",
            "datum": {
                "name": "Test",
                "ellipsoid": {
                    "name": "Clarke 1858",
                    "semi_major_axis": {
                        "value": 20_926_348.0,
                        "unit": {"type": "LinearUnit", "name": "Clarke's foot", "conversion_factor": 0.304_797_265_4}
                    },
                    "semi_minor_axis": {
                        "value": 20_855_233.0,
                        "unit": {"type": "LinearUnit", "name": "Clarke's foot", "conversion_factor": 0.304_797_265_4}
                    }
                },
                "prime_meridian": {
                    "name": "Paris",
                    "longitude": {
                        "value": 2.596_921_3,
                        "unit": {"type": "AngularUnit", "name": "grad", "conversion_factor": 0.015_707_963_267_948_9}
                    }
                }
            }
        });
        let d = declared(&v);
        let (a, rf) = d.datum.ellipsoid.expect("ellipsoid");
        assert!((a - 6_378_293.645_208_759).abs() < 1e-6, "a={a}");
        assert!((rf - 294.260_676_369_260_64).abs() < 1e-6, "rf={rf}");
        let pm = d.datum.prime_meridian_deg.expect("prime meridian");
        assert!((pm - 2.337_229_17).abs() < 1e-6, "pm={pm}");

        // Unrecognized semi_minor_axis unit must not silently misclassify ellipsoid as a sphere.
        let bad_minor = json!({
            "type": "GeographicCRS",
            "datum": {
                "ellipsoid": {
                    "semi_major_axis": 6_378_137.0,
                    "semi_minor_axis": {"value": 6_356_752.0, "unit": "unknown_unit"}
                }
            }
        });
        assert_eq!(declared(&bad_minor).datum.ellipsoid, None);

        // Overflowing value_and_unit objects stay finite.
        let overflow = json!({
            "type": "GeographicCRS",
            "datum": {
                "ellipsoid": {
                    "semi_major_axis": {"value": 1e308, "unit": {"conversion_factor": 1e308}},
                    "inverse_flattening": 298.257_223_563
                },
                "prime_meridian": {
                    "longitude": {"value": 1e308, "unit": {"conversion_factor": 1e308}}
                }
            }
        });
        assert!(all_finite(&declared(&overflow)));
    }

    #[test]
    fn projjson_sphere_vs_malformed_inverse_flattening() {
        // Explicit sphere via `inverse_flattening: 0.0` is preserved.
        let sphere_rf0 = json!({
            "type": "GeographicCRS",
            "datum": {
                "ellipsoid": {
                    "name": "Sphere",
                    "semi_major_axis": 6_371_000.0,
                    "inverse_flattening": 0.0
                }
            }
        });
        assert_eq!(
            declared(&sphere_rf0).datum.ellipsoid,
            Some((6_371_000.0, 0.0))
        );

        // Explicit sphere via `radius` is preserved.
        let sphere_radius = json!({
            "type": "GeographicCRS",
            "datum": {
                "ellipsoid": {
                    "name": "Sphere",
                    "radius": 6_371_000.0
                }
            }
        });
        assert_eq!(
            declared(&sphere_radius).datum.ellipsoid,
            Some((6_371_000.0, 0.0))
        );

        // Present-but-malformed `inverse_flattening` must fail parsing.
        for bad in [json!("not_a_number"), json!(null), json!(true), json!(-1.0)] {
            let v = json!({
                "type": "GeographicCRS",
                "datum": {
                    "ellipsoid": {
                        "semi_major_axis": 6_378_137.0,
                        "inverse_flattening": bad
                    }
                }
            });
            assert!(
                DeclaredCrs::from_projjson(&v).is_err(),
                "expected error for inverse_flattening={bad}"
            );
        }
    }

    #[test]
    fn projjson_scale_unit_and_geographic_angular_unit_validation() {
        use crate::CrsModel;
        use crate::wkt::MismatchKind;

        // Wrong ScaleUnit factor must contradict EPSG:32632.
        let wrong_scale = json!({
            "type": "ProjectedCRS",
            "conversion": {
                "method": {"name": "Transverse Mercator"},
                "parameters": [
                    {"name": "Longitude of natural origin", "value": 9.0, "unit": "degree"},
                    {
                        "name": "Scale factor at natural origin",
                        "value": 999_600.0,
                        "unit": {"type": "ScaleUnit", "name": "wrong", "conversion_factor": 1e-5}
                    }
                ]
            },
            "id": {"authority": "EPSG", "code": 32632}
        });
        let utm32 = CrsModel::from_epsg(32632).unwrap();
        let err = declared(&wrong_scale).validate_against(&utm32).unwrap_err();
        assert!(matches!(err.kind(), MismatchKind::ScaleFactor { .. }));

        // GeographicCRS with radian axis unit must contradict degree-based WGS84.
        let geog_rad = json!({
            "type": "GeographicCRS",
            "coordinate_system": {
                "subtype": "ellipsoidal",
                "axis": [
                    {"name": "Lat", "direction": "north", "unit": "radian"},
                    {"name": "Lon", "direction": "east", "unit": "radian"}
                ]
            },
            "id": {"authority": "EPSG", "code": 4326}
        });
        let err = declared(&geog_rad)
            .validate_against(&CrsModel::WGS84)
            .unwrap_err();
        assert!(matches!(err.kind(), MismatchKind::AngularUnit { .. }));
    }
}
