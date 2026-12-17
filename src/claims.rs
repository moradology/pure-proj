//! Internal normalized CRS validation claims (`CrsClaims`) and checked unit conversions.
//!
//! Both WKT ([`crate::wkt`]) and PROJJSON ([`crate::projjson`]) extractors feed into this shared
//! representation so angular, linear, and scale unit conversions, overflow handling, and
//! geographic angular-unit validation behave identically across input formats.

use crate::wkt::{DeclaredCrs, DeclaredDatum, DeclaredKind, DeclaredProjection};
use crate::{LinearUnit, Projection};

/// Saturation helper for a unit conversion that overflowed finite `f64` range.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct UnitOverflow {
    sign: f64,
}

impl UnitOverflow {
    #[inline]
    pub(crate) fn from_non_finite(v: f64) -> Self {
        Self {
            sign: if v.is_sign_negative() { -1.0 } else { 1.0 },
        }
    }

    /// Finite saturated value (`±f64::MAX`) preserving the sign of the overflow.
    #[inline]
    pub(crate) fn saturated(self) -> f64 {
        f64::MAX.copysign(self.sign)
    }
}

/// Validated angular unit expressed as radians per unit (always finite and strictly positive).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct AngularUnit(f64);

impl AngularUnit {
    /// One degree (`π / 180` rad).
    pub(crate) const DEGREE: Self = Self(std::f64::consts::PI / 180.0);
    /// One radian (`1.0` rad).
    pub(crate) const RADIAN: Self = Self(1.0);
    /// One grad / gon (`π / 200` rad = `0.9°`).
    pub(crate) const GRAD: Self = Self(std::f64::consts::PI / 200.0);

    /// Construct from a `radians_per_unit` conversion factor; `None` unless finite and `> 0`.
    #[inline]
    pub(crate) fn from_radians(rad_per_unit: f64) -> Option<Self> {
        (rad_per_unit.is_finite() && rad_per_unit > 0.0).then_some(Self(rad_per_unit))
    }

    /// Parse a WKT/PROJJSON angular unit name (case-, whitespace-, underscore-, and
    /// hyphen-insensitive). Returns `None` for unknown or non-angular unit names.
    pub(crate) fn from_name(raw: &str) -> Option<Self> {
        let norm = normalize_unit_name(raw)?;
        let rad = match norm.as_str() {
            "deg" | "degree" | "degrees" => Self::DEGREE.0,
            "rad" | "radian" | "radians" => Self::RADIAN.0,
            "grad" | "grads" | "gon" | "gons" => Self::GRAD.0,
            "arc second" | "arcsecond" | "arc seconds" | "arcseconds" => {
                std::f64::consts::PI / (180.0 * 3600.0)
            }
            "arc minute" | "arcminute" | "arc minutes" | "arcminutes" => {
                std::f64::consts::PI / (180.0 * 60.0)
            }
            _ => return None,
        };
        Some(Self(rad))
    }

    /// Radians per coordinate/parameter unit.
    #[inline]
    pub(crate) const fn radians(self) -> f64 {
        self.0
    }

    /// Convert `value` (in this angular unit) to degrees, scaling to radians *before* converting
    /// to degrees so a large factor paired with a small value avoids intermediate overflow, and
    /// `0.0 * huge` stays `0.0` instead of `NaN`.
    #[inline]
    pub(crate) fn to_degrees_checked(self, value: f64) -> Result<f64, UnitOverflow> {
        if !value.is_finite() {
            return Err(UnitOverflow::from_non_finite(value));
        }
        let deg = (value * self.0).to_degrees();
        if deg.is_finite() {
            Ok(deg)
        } else {
            Err(UnitOverflow::from_non_finite(deg))
        }
    }

    /// Convert `value` to degrees, returning `(finite_degrees, did_overflow)`.
    #[inline]
    pub(crate) fn to_degrees_saturating(self, value: f64) -> (f64, bool) {
        match self.to_degrees_checked(value) {
            Ok(v) => (v, false),
            Err(ov) => (ov.saturated(), true),
        }
    }

    /// `true` when this unit represents degrees within relative tolerance `1e-6` and its
    /// degree conversion factor is finite.
    #[inline]
    pub(crate) fn matches_degrees(self) -> bool {
        let exp = Self::DEGREE.0;
        self.0.to_degrees().is_finite() && ((self.0 - exp).abs() / exp) <= 1e-6
    }

    /// `true` when this unit represents grads (`π / 200` rad = `0.9°`) within relative
    /// tolerance `1e-6`.
    #[inline]
    pub(crate) fn is_grad(self) -> bool {
        let exp = Self::GRAD.0;
        ((self.0 - exp).abs() / exp) <= 1e-6
    }
}

/// Validated dimensionless scale unit (always finite and strictly positive).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ScaleUnit(f64);

impl ScaleUnit {
    /// Unity scale (`1.0`).
    pub(crate) const UNITY: Self = Self(1.0);
    /// Parts per million (`1e-6`).
    pub(crate) const PARTS_PER_MILLION: Self = Self(1e-6);

    /// Construct from a dimensionless conversion factor; `None` unless finite and `> 0`.
    #[inline]
    pub(crate) fn from_factor(factor: f64) -> Option<Self> {
        (factor.is_finite() && factor > 0.0).then_some(Self(factor))
    }

    /// Parse a WKT/PROJJSON scale unit name (e.g. `"unity"`, `"parts per million"`, `"ppm"`).
    pub(crate) fn from_name(raw: &str) -> Option<Self> {
        let trimmed = raw.trim();
        if trimmed == "%" {
            return Some(Self(1e-2));
        }
        let norm = normalize_unit_name(trimmed)?;
        let factor = match norm.as_str() {
            "unity" | "1" | "scale" | "dimensionless" => Self::UNITY.0,
            "parts per million" | "ppm" => Self::PARTS_PER_MILLION.0,
            "parts per billion" | "ppb" => 1e-9,
            "percent" | "per cent" => 1e-2,
            "parts per thousand" | "per mille" | "permille" => 1e-3,
            _ => return None,
        };
        Some(Self(factor))
    }

    /// Apply this scale unit to `value`, returning `Err` if the product overflows to non-finite.
    #[inline]
    pub(crate) fn apply_checked(self, value: f64) -> Result<f64, UnitOverflow> {
        if !value.is_finite() {
            return Err(UnitOverflow::from_non_finite(value));
        }
        let scaled = value * self.0;
        if scaled.is_finite() {
            Ok(scaled)
        } else {
            Err(UnitOverflow::from_non_finite(scaled))
        }
    }

    /// Apply this scale unit to `value`, returning `(finite_scale, did_overflow)`.
    #[inline]
    pub(crate) fn apply_saturating(self, value: f64) -> (f64, bool) {
        match self.apply_checked(value) {
            Ok(v) => (v, false),
            Err(ov) => (ov.saturated(), true),
        }
    }
}

/// Convert a linear `value` in `unit` to metres, rejecting non-finite overflow.
#[inline]
pub(crate) fn linear_to_metres_checked(value: f64, unit: LinearUnit) -> Result<f64, UnitOverflow> {
    if !value.is_finite() {
        return Err(UnitOverflow::from_non_finite(value));
    }
    let m = value * unit.metres();
    if m.is_finite() {
        Ok(m)
    } else {
        Err(UnitOverflow::from_non_finite(m))
    }
}

/// Convert a linear `value` in `unit` to metres, returning `(finite_metres, did_overflow)`.
#[inline]
pub(crate) fn linear_to_metres_saturating(value: f64, unit: LinearUnit) -> (f64, bool) {
    match linear_to_metres_checked(value, unit) {
        Ok(v) => (v, false),
        Err(ov) => (ov.saturated(), true),
    }
}

/// Clamp a non-finite overflow result to `±f64::MAX` while preserving sign.
#[cfg(feature = "projjson")]
#[inline]
pub(crate) fn saturate_finite(v: f64) -> (f64, bool) {
    if v.is_finite() {
        (v, false)
    } else {
        (UnitOverflow::from_non_finite(v).saturated(), true)
    }
}

/// Recognised projection parameter slots normalized into [`DeclaredProjection`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ParameterKind {
    /// Central meridian / longitude of origin (angular).
    Lon0,
    /// Latitude of origin / center (angular).
    Lat0,
    /// Scale factor at origin / initial line / pseudo standard parallel (scale).
    ScaleFactor,
    /// First / sole standard parallel (angular).
    StdParallel1,
    /// Second standard parallel (angular).
    StdParallel2,
    /// False easting (linear).
    FalseEasting,
    /// False northing (linear).
    FalseNorthing,
    /// Geostationary satellite height (linear).
    SatelliteHeight,
    /// Azimuth of the initial line at the projection centre (angular).
    Azimuth,
    /// Angle from the rectified grid to the skew grid (angular).
    RectifiedGridAngle,
}

/// Classify a lower-case, space-separated WKT/PROJJSON parameter name.
pub(crate) fn classify_parameter_name(normalized_name: &str) -> Option<ParameterKind> {
    match normalized_name {
        "central meridian"
        | "longitude of natural origin"
        | "longitude of false origin"
        | "longitude of origin"
        | "longitude of projection centre"
        | "longitude of projection center"
        | "longitude of center" => Some(ParameterKind::Lon0),
        "latitude of origin"
        | "latitude of natural origin"
        | "latitude of false origin"
        | "latitude of projection centre"
        | "latitude of projection center"
        | "latitude of center" => Some(ParameterKind::Lat0),
        "scale factor"
        | "scale factor at natural origin"
        | "scale factor on initial line"
        | "scale factor at projection centre"
        | "scale factor at projection center"
        | "scale factor on pseudo standard parallel" => Some(ParameterKind::ScaleFactor),
        "standard parallel 1"
        | "latitude of 1st standard parallel"
        | "latitude of standard parallel"
        | "latitude of pseudo standard parallel"
        | "pseudo standard parallel 1"
        | "standard parallel" => Some(ParameterKind::StdParallel1),
        "standard parallel 2" | "latitude of 2nd standard parallel" => {
            Some(ParameterKind::StdParallel2)
        }
        "false easting"
        | "easting at false origin"
        | "easting at projection centre"
        | "easting at projection center" => Some(ParameterKind::FalseEasting),
        "false northing"
        | "northing at false origin"
        | "northing at projection centre"
        | "northing at projection center" => Some(ParameterKind::FalseNorthing),
        "satellite height" | "perspective point height" | "height" => {
            Some(ParameterKind::SatelliteHeight)
        }
        "azimuth"
        | "azimuth of initial line"
        | "azimuth at projection centre"
        | "azimuth at projection center" => Some(ParameterKind::Azimuth),
        "rectified grid angle" | "angle from rectified to skew grid" | "xy plane rotation" => {
            Some(ParameterKind::RectifiedGridAngle)
        }
        _ => None,
    }
}

/// Extra internal validation claims carried alongside [`DeclaredCrs`] without altering its
/// public representation.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub(crate) struct ClaimsMeta {
    /// Coordinate angular unit (radians per unit) explicitly declared on a geographic CRS
    /// (`GEOGCS` / `GEOGCRS` / `GeographicCRS`).
    pub(crate) geographic_angular_unit_rad: Option<f64>,
    /// `true` if any angular, linear, or scale unit conversion overflowed finite `f64` range
    /// while normalizing this declaration.
    pub(crate) unit_overflow: bool,
    /// Whether explicit axes require native Krovak southing/westing output.
    pub(crate) south_west_axes: Option<bool>,
}

/// Canonical unit-normalized CRS validation claims constructed by WKT and PROJJSON parsers.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct CrsClaims {
    pub(crate) epsg: Option<u32>,
    pub(crate) kind: DeclaredKind,
    pub(crate) datum: DeclaredDatum,
    pub(crate) meta: ClaimsMeta,
}

impl CrsClaims {
    /// Modified Krovak requires an additional correction even when the name
    /// and parameters otherwise look like standard Krovak.
    pub(crate) fn validate_method_epsg(method: Option<u32>) -> Result<(), String> {
        if let Some(code @ (1042 | 1043)) = method {
            return Err(format!("unsupported Krovak Modified method (EPSG:{code})"));
        }
        Ok(())
    }

    // North is already supported. Only a pair of meridian-qualified south
    // axes needs an exception to the usual orientation check.
    pub(crate) fn south_meridian_pair<'a>(axes: impl Iterator<Item = Option<&'a str>>) -> bool {
        axes.take(2)
            .map(|direction| direction.is_some_and(|d| d.eq_ignore_ascii_case("south")))
            .eq([true, true])
    }

    /// Both formats normalize axis order, but the model has no general axis sign transform.
    pub(crate) fn validate_axis_direction(
        &mut self,
        projection: Option<&Projection>,
        method_epsg: Option<u32>,
        index: usize,
        direction: &str,
        polar_pair: bool,
    ) -> Result<(), String> {
        // Without a CRS ID, EPSG method 9819 still identifies native Krovak
        // unambiguously. The north-orientated variant uses method 1041.
        let south_west = match projection {
            Some(Projection::Krovak(k)) => !k.east_north,
            None if self.epsg.is_none() => method_epsg == Some(9819),
            _ => false,
        };
        let south = direction.eq_ignore_ascii_case("south");
        let west = direction.eq_ignore_ascii_case("west");
        let supported = if south_west {
            (index == 0 && south) || (index == 1 && west)
        } else {
            // Polar axes can both point south along different meridians.
            !west && (!south || (polar_pair && index < 2))
        };
        if !supported {
            return Err(format!(
                "unsupported AXIS direction '{direction}' at position {}",
                index + 1
            ));
        }
        self.meta.south_west_axes = Some(south_west);
        Ok(())
    }

    /// Apply a classified projection parameter with checked unit conversions, saturating any
    /// overflow for [`DeclaredProjection`] storage while recording `meta.unit_overflow`.
    pub(crate) fn apply_parameter(
        proj: &mut DeclaredProjection,
        meta: &mut ClaimsMeta,
        kind: ParameterKind,
        raw: f64,
        angle_unit: AngularUnit,
        linear_unit: LinearUnit,
        scale_unit: ScaleUnit,
    ) {
        let (val, overflowed) = match kind {
            ParameterKind::Lon0
            | ParameterKind::Lat0
            | ParameterKind::StdParallel1
            | ParameterKind::StdParallel2
            | ParameterKind::Azimuth
            | ParameterKind::RectifiedGridAngle => angle_unit.to_degrees_saturating(raw),
            ParameterKind::ScaleFactor => scale_unit.apply_saturating(raw),
            ParameterKind::FalseEasting
            | ParameterKind::FalseNorthing
            | ParameterKind::SatelliteHeight => linear_to_metres_saturating(raw, linear_unit),
        };
        if overflowed {
            meta.unit_overflow = true;
        }
        match kind {
            ParameterKind::Lon0 => proj.lon0_deg = Some(val),
            ParameterKind::Lat0 => proj.lat0_deg = Some(val),
            ParameterKind::ScaleFactor => proj.k0 = Some(val),
            ParameterKind::StdParallel1 => proj.std_parallel_1_deg = Some(val),
            ParameterKind::StdParallel2 => proj.std_parallel_2_deg = Some(val),
            ParameterKind::FalseEasting => proj.false_easting_m = Some(val),
            ParameterKind::FalseNorthing => proj.false_northing_m = Some(val),
            ParameterKind::SatelliteHeight => proj.satellite_height_m = Some(val),
            ParameterKind::Azimuth => proj.azimuth_deg = Some(val),
            ParameterKind::RectifiedGridAngle => proj.rectified_grid_angle_deg = Some(val),
        }
    }

    /// Convert these normalized claims into the public [`DeclaredCrs`] representation.
    pub(crate) fn into_declared(self) -> DeclaredCrs {
        DeclaredCrs {
            epsg: self.epsg,
            kind: self.kind,
            datum: self.datum,
            claims: self.meta,
        }
    }
}

/// Borrowed view of [`CrsClaims`] from a [`DeclaredCrs`] for zero-allocation validation.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CrsClaimsRef<'a> {
    pub(crate) kind: &'a DeclaredKind,
    pub(crate) datum: &'a DeclaredDatum,
    pub(crate) meta: ClaimsMeta,
}

impl<'a> CrsClaimsRef<'a> {
    #[inline]
    pub(crate) fn from_declared(declared: &'a DeclaredCrs) -> Self {
        Self {
            kind: &declared.kind,
            datum: &declared.datum,
            meta: declared.claims,
        }
    }

    #[inline]
    pub(crate) fn projection(&self) -> Option<&'a DeclaredProjection> {
        match self.kind {
            DeclaredKind::Projected(p) => Some(p),
            _ => None,
        }
    }

    #[inline]
    pub(crate) fn is_geographic(&self) -> Option<bool> {
        match self.kind {
            DeclaredKind::Unknown => None,
            DeclaredKind::Geographic => Some(true),
            DeclaredKind::Projected(_) => Some(false),
        }
    }
}

fn normalize_unit_name(raw: &str) -> Option<String> {
    let mut out = String::with_capacity(raw.len().min(32));
    let mut prev_space = true;
    for ch in raw.chars() {
        if ch.is_whitespace() || ch == '_' || ch == '-' {
            if !prev_space {
                out.push(' ');
                prev_space = true;
            }
        } else if ch.is_ascii() {
            out.push(ch.to_ascii_lowercase());
            prev_space = false;
        } else {
            return None;
        }
    }
    if out.ends_with(' ') {
        out.pop();
    }
    (!out.is_empty()).then_some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CrsModel;
    use crate::wkt::{DeclaredCrs, MismatchKind, ValidateOptions};

    #[test]
    fn angular_unit_checked_conversions_avoid_nan_and_detect_overflow() {
        let huge = AngularUnit::from_radians(1e308).unwrap();
        assert!(!huge.matches_degrees());
        assert_eq!(huge.to_degrees_checked(0.0).unwrap(), 0.0);
        let tiny_deg = huge.to_degrees_checked(1e-308).unwrap();
        assert!((tiny_deg - 1.0_f64.to_degrees()).abs() < 1e-6);
        assert!(huge.to_degrees_checked(1.0).is_err());

        assert!(AngularUnit::DEGREE.matches_degrees());
        assert!(
            AngularUnit::from_radians(0.017_453_292_519_943_3)
                .unwrap()
                .matches_degrees()
        );
        assert!(!AngularUnit::RADIAN.matches_degrees());
        assert!(!AngularUnit::GRAD.matches_degrees());
        assert!(AngularUnit::GRAD.is_grad());
    }

    #[test]
    fn scale_unit_conversions_and_overflow() {
        assert_eq!(ScaleUnit::from_name("unity"), Some(ScaleUnit::UNITY));
        assert_eq!(
            ScaleUnit::from_name("parts per million"),
            Some(ScaleUnit::PARTS_PER_MILLION)
        );
        assert_eq!(
            ScaleUnit::from_name("ppm"),
            Some(ScaleUnit::PARTS_PER_MILLION)
        );
        let k0 = ScaleUnit::PARTS_PER_MILLION
            .apply_checked(999_600.0)
            .unwrap();
        assert!((k0 - 0.9996).abs() < 1e-12);
        let huge = ScaleUnit::from_factor(1e308).unwrap();
        assert!(huge.apply_checked(1e10).is_err());
    }

    #[test]
    fn wkt2_geographic_axis_angular_unit_validation() {
        let wkt2_rad = r#"GEOGCRS["WGS 84",
            DATUM["World Geodetic System 1984",
                ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],
            PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],
            CS[ellipsoidal,2],
            AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["radian",1]],
            AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["radian",1]],
            ID["EPSG",4326]]"#;
        let err = DeclaredCrs::from_wkt(wkt2_rad)
            .unwrap()
            .validate_against_with(&CrsModel::WGS84, &ValidateOptions::new().with_epsg(4326))
            .unwrap_err();
        assert!(matches!(err.kind(), MismatchKind::AngularUnit { .. }));

        // 3D geographic CRS (EPSG:4979) with degree horizontal axes + metre height axis must pass.
        let wkt2_3d = r#"GEOGCRS["WGS 84",
            DATUM["World Geodetic System 1984",
                ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],
            PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],
            CS[ellipsoidal,3],
            AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],
            AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],
            AXIS["ellipsoidal height (h)",up,ORDER[3],LENGTHUNIT["metre",1]],
            ID["EPSG",4979]]"#;
        let (model, code) = CrsModel::from_wkt_with_authority(wkt2_3d).unwrap();
        assert_eq!(code, Some(4979));
        assert!(model.is_geographic());
    }

    #[test]
    fn nan_claims_never_silently_pass_validation() {
        let mut declared = DeclaredCrs {
            kind: DeclaredKind::Geographic,
            ..DeclaredCrs::default()
        };
        declared.datum.prime_meridian_deg = Some(f64::NAN);
        let err = declared.validate_against(&CrsModel::WGS84).unwrap_err();
        assert!(matches!(err.kind(), MismatchKind::PrimeMeridian { .. }));
    }
}
