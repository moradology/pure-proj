//! PROJJSON parameter and identifier extraction (unit-normalised), behind
//! [`DeclaredCrs::from_projjson`](crate::wkt::DeclaredCrs::from_projjson).
//!
//! Linear parameters are converted to metres and angular parameters to degrees.

use serde_json::Value;

use crate::LinearUnit;
use crate::wkt::{DeclaredCrs, DeclaredKind, DeclaredProjection};

/// Linear PROJJSON `unit` (name or `{conversion_factor}`) as metres per unit.
fn projjson_unit_to_metres(unit: Option<&Value>) -> Option<f64> {
    match unit? {
        Value::String(s) => LinearUnit::from_name(s).map(LinearUnit::metres),
        Value::Object(obj) => obj
            .get("conversion_factor")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0),
        _ => None,
    }
}

/// Angular PROJJSON `unit` as degrees per unit (defaults to 1.0).
fn projjson_unit_to_degrees(unit: Option<&Value>) -> f64 {
    match unit {
        Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
            "radian" | "rad" | "radians" => 180.0 / std::f64::consts::PI,
            "grad" | "gon" => 0.9,
            _ => 1.0,
        },
        Some(Value::Object(obj)) => obj
            .get("conversion_factor")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
            // Saturate: `to_degrees()` of a huge radian factor overflows to `inf`.
            .map(|r| r.to_degrees().min(f64::MAX))
            .unwrap_or(1.0),
        _ => 1.0,
    }
}

/// Convert an angle `value` expressed in PROJJSON `unit` to degrees.
///
/// For `{conversion_factor}` units the value is scaled to radians *before* converting to
/// degrees, so a huge factor paired with a tiny value does not overflow in the intermediate.
fn projjson_angle_to_degrees(value: f64, unit: Option<&Value>) -> f64 {
    if let Some(Value::Object(obj)) = unit
        && let Some(f) = obj
            .get("conversion_factor")
            .and_then(Value::as_f64)
            .filter(|v| v.is_finite() && *v > 0.0)
    {
        return (value * f).to_degrees();
    }
    value * projjson_unit_to_degrees(unit)
}

/// Clamp a non-finite overflow result to `±f64::MAX` while preserving sign.
fn saturate_finite(v: f64) -> f64 {
    if v.is_finite() {
        v
    } else {
        f64::MAX.copysign(v)
    }
}

/// Convert a PROJJSON linear measure (bare number in metres or `{"value", "unit"}` object)
/// to metres.
fn projjson_linear_value_to_metres(val: &Value) -> Option<f64> {
    match val {
        Value::Number(n) => n.as_f64().filter(|v| v.is_finite()),
        Value::Object(obj) => {
            let raw = obj.get("value")?.as_f64().filter(|v| v.is_finite())?;
            let factor = match obj.get("unit") {
                Some(u) => projjson_unit_to_metres(Some(u))?,
                None => 1.0,
            };
            Some(saturate_finite(raw * factor))
        }
        _ => None,
    }
}

/// Convert a PROJJSON angular measure (bare number in degrees or `{"value", "unit"}` object)
/// to degrees.
fn projjson_angle_value_to_degrees(val: &Value) -> Option<f64> {
    match val {
        Value::Number(n) => n.as_f64().filter(|v| v.is_finite()),
        Value::Object(obj) => {
            let raw = obj.get("value")?.as_f64().filter(|v| v.is_finite())?;
            Some(saturate_finite(projjson_angle_to_degrees(
                raw,
                obj.get("unit"),
            )))
        }
        _ => None,
    }
}

/// Extract a [`DeclaredCrs`] from a PROJJSON object, converting units; `None` when `val` is
/// not an object.
pub(crate) fn declared_from_projjson(val: &Value) -> Option<DeclaredCrs> {
    let obj = val.as_object()?;
    let mut out = DeclaredCrs {
        epsg: extract_epsg_from_projjson(val),
        ..DeclaredCrs::default()
    };
    let mut proj = DeclaredProjection::default();
    let crs_type = obj.get("type").and_then(Value::as_str).unwrap_or("");
    let is_proj = crs_type.eq_ignore_ascii_case("ProjectedCRS");
    let is_geog = crs_type.eq_ignore_ascii_case("GeographicCRS")
        || crs_type.eq_ignore_ascii_case("GeodeticCRS");
    if is_geog {
        out.kind = DeclaredKind::Geographic;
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
            out.datum.name = datum.get("name").and_then(Value::as_str).map(String::from);
            out.datum.epsg = datum.get("id").and_then(extract_epsg_from_projjson_id);
            if let Some(ellip) = datum.get("ellipsoid").and_then(Value::as_object) {
                out.datum.ellipsoid_name =
                    ellip.get("name").and_then(Value::as_str).map(String::from);
                if let Some(a) = ellip
                    .get("semi_major_axis")
                    .or_else(|| ellip.get("radius"))
                    .and_then(projjson_linear_value_to_metres)
                {
                    let rf = if let Some(rf) = ellip
                        .get("inverse_flattening")
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite())
                    {
                        Some(rf)
                    } else if let Some(b_val) = ellip.get("semi_minor_axis") {
                        projjson_linear_value_to_metres(b_val).map(|b| {
                            if (a - b).abs() < 1e-9 {
                                0.0
                            } else {
                                // Guard against overflow for degenerate axes (e.g. `a` huge, `a - b`
                                // subnormal or `inf`): saturate so the value stays finite.
                                saturate_finite(a / (a - b))
                            }
                        })
                    } else {
                        Some(0.0)
                    };
                    if let Some(rf) = rf {
                        out.datum.ellipsoid = Some((a, rf));
                    }
                }
            }
            if let Some(pm) = datum.get("prime_meridian").and_then(Value::as_object)
                && let Some(lon) = pm
                    .get("longitude")
                    .and_then(projjson_angle_value_to_degrees)
            {
                out.datum.prime_meridian_deg = Some(lon);
            }
        }
    }

    if !is_proj {
        return Some(out);
    }

    if let Some(cs) = obj.get("coordinate_system").and_then(Value::as_object)
        && let Some(axes) = cs.get("axis").and_then(Value::as_array)
    {
        for axis in axes {
            if let Some(u) = projjson_unit_to_metres(axis.get("unit")) {
                proj.linear_unit_m = Some(u);
                break;
            }
        }
    }
    let crs_unit_m = proj.linear_unit_m.unwrap_or(1.0);

    if let Some(conv) = obj.get("conversion").and_then(Value::as_object) {
        if let Some(method) = conv.get("method").and_then(Value::as_object) {
            proj.method = method.get("name").and_then(Value::as_str).map(String::from);
        }
        if let Some(params) = conv.get("parameters").and_then(Value::as_array) {
            for p in params {
                let Some(pobj) = p.as_object() else { continue };
                let Some(name) = pobj.get("name").and_then(Value::as_str) else {
                    continue;
                };
                let Some(raw) = pobj
                    .get("value")
                    .and_then(Value::as_f64)
                    .filter(|v| v.is_finite())
                else {
                    continue;
                };
                let norm = name.trim().to_ascii_lowercase().replace(['_', '-'], " ");
                let m_per_unit = projjson_unit_to_metres(pobj.get("unit")).unwrap_or(crs_unit_m);
                let unit = pobj.get("unit");
                proj.apply_named_parameter_with(
                    &norm,
                    raw,
                    |v| projjson_angle_to_degrees(v, unit),
                    m_per_unit,
                );
            }
        }
    }

    out.kind = DeclaredKind::Projected(proj);
    Some(out)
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
            "coordinate_system": {"axis": [{"unit": {"conversion_factor": 1e308}}]},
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
}
