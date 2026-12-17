//! WKT1 / WKT2 (and PROJJSON) CRS declarations and their consistency with resolved CRSs.
//!
//! When a WKT or PROJJSON CRS definition carries both an authority code and explicit CRS
//! parameters (datum/ellipsoid, prime meridian, projection method, projection parameters, linear
//! units), [`DeclaredCrs::validate_against`] checks that the declared parameters agree with the
//! resolved [`CrsModel`] rather than silently trusting the code alone.
//!
//! ```
//! use pure_proj::CrsModel;
//! use pure_proj::wkt::{DeclaredCrs, DeclaredKind, ValidateOptions};
//!
//! let wkt = r#"GEOGCS["NAD27",DATUM["North_American_Datum_1927",
//!     SPHEROID["Clarke 1866",6378206.4,294.978698213898]],AUTHORITY["EPSG","4267"]]"#;
//! let declared = DeclaredCrs::from_wkt(wkt).unwrap();
//! assert_eq!(declared.epsg, Some(4267));
//! assert!(matches!(declared.kind, DeclaredKind::Geographic));
//!
//! // Consistent with EPSG:4267, inconsistent with WGS84.
//! let nad27 = CrsModel::from_epsg(4267).unwrap();
//! declared.validate_against_with(&nad27, &ValidateOptions::new().with_epsg(4267)).unwrap();
//! assert!(declared.validate_against(&CrsModel::WGS84).is_err());
//! ```

use std::fmt;

use crate::claims::{
    AngularUnit, ClaimsMeta, CrsClaims, CrsClaimsRef, ParameterKind, ScaleUnit,
    classify_parameter_name, linear_to_metres_saturating,
};
use crate::crs::{CrsModel, Projection};
use crate::datum::{
    DatumClass, ExpectedDatum, classify_datum_epsg, classify_datum_name, classify_geog_epsg,
    normalize_label,
};
use crate::ellipsoid::{Ellipsoid, HelmertTransform, SweepAxis};
use crate::epsg_def::{Method, unit_metres};
use crate::{CrsError, LinearUnit};

pub use crate::datum::{CfDatumDeclaration, resolve_cf_datum};

/// A CRS as declared by a WKT1, WKT2, or PROJJSON definition: its authority code, kind, datum,
/// and (for projected CRSs) projection parameters, normalised to metres and degrees.
///
/// Only parameters the definition states explicitly are `Some`; validation skips the rest.
#[derive(Debug, Default, Clone)]
#[non_exhaustive]
pub struct DeclaredCrs {
    /// Top-level EPSG authority code (`AUTHORITY["EPSG", ...]`, `ID["EPSG", ...]`, or PROJJSON
    /// `id`/`ids`). Inner datum/ellipsoid/unit codes are never reported here.
    pub epsg: Option<u32>,
    /// Geographic or projected, with projection parameters.
    pub kind: DeclaredKind,
    /// Datum, ellipsoid, `TOWGS84`, and prime meridian.
    pub datum: DeclaredDatum,
    /// Internal normalized validation metadata (units, overflow, axis directions).
    pub(crate) claims: ClaimsMeta,
}

impl PartialEq for DeclaredCrs {
    fn eq(&self, other: &Self) -> bool {
        self.epsg == other.epsg && self.kind == other.kind && self.datum == other.datum
    }
}

/// Kind of a [`DeclaredCrs`].
#[derive(Debug, Default, Clone, PartialEq)]
#[non_exhaustive]
#[allow(clippy::large_enum_variant)]
pub enum DeclaredKind {
    /// Neither geographic nor projected (e.g. vertical, compound, or an unrecognised root).
    #[default]
    Unknown,
    /// `GEOGCS` / `GEOGCRS` / `GeographicCRS`.
    Geographic,
    /// `PROJCS` / `PROJCRS` / `ProjectedCRS`.
    Projected(DeclaredProjection),
}

/// Explicit projection parameters of a projected [`DeclaredCrs`].
#[derive(Debug, Default, Clone, PartialEq)]
#[non_exhaustive]
pub struct DeclaredProjection {
    /// Base geographic CRS EPSG authority code (e.g. `4267`, `4326`).
    pub base_geog_epsg: Option<u32>,
    /// Projection method name (WKT1 `PROJECTION[...]` or WKT2 `CONVERSION[..., METHOD[...]]`).
    pub method: Option<String>,
    /// Central meridian / longitude of origin in degrees.
    pub lon0_deg: Option<f64>,
    /// Latitude of origin / center in degrees.
    pub lat0_deg: Option<f64>,
    /// Scale factor at natural origin.
    pub k0: Option<f64>,
    /// Standard parallel 1 in degrees.
    pub std_parallel_1_deg: Option<f64>,
    /// Standard parallel 2 in degrees.
    pub std_parallel_2_deg: Option<f64>,
    /// False easting in metres.
    pub false_easting_m: Option<f64>,
    /// False northing in metres.
    pub false_northing_m: Option<f64>,
    /// Linear unit in metres (`1.0` for metre, `0.3048` for foot, etc.).
    pub linear_unit_m: Option<f64>,
    /// Geostationary satellite height above the ellipsoid equator in metres.
    pub satellite_height_m: Option<f64>,
    /// Geostationary scan sweep axis, when declared by method name, `EXTENSION["PROJ4", ...]`,
    /// or the ESRI `Option` parameter.
    pub sweep_axis: Option<SweepAxis>,
    /// Azimuth of the initial line at the projection centre in degrees (Hotine Oblique Mercator).
    pub azimuth_deg: Option<f64>,
    /// Angle from the rectified grid to the skew grid in degrees (Hotine Oblique Mercator).
    pub rectified_grid_angle_deg: Option<f64>,
}

/// Declared geodetic datum of a [`DeclaredCrs`].
#[derive(Debug, Default, Clone, PartialEq)]
#[non_exhaustive]
pub struct DeclaredDatum {
    /// Datum or ensemble name (e.g. `"North_American_Datum_1927"`, `"WGS_1984"`).
    pub name: Option<String>,
    /// Datum or ensemble EPSG authority code (e.g. `6267`, `6326`).
    pub epsg: Option<u32>,
    /// Ellipsoid `(semi_major_axis_m, inverse_flattening)` (`rf == 0.0` for a sphere).
    pub ellipsoid: Option<(f64, f64)>,
    /// Ellipsoid name (e.g. `"Clarke 1866"`, `"WGS 84"`).
    pub ellipsoid_name: Option<String>,
    /// WKT1 `TOWGS84` as `[dx, dy, dz, rx, ry, rz, ds]` (metres, arc-seconds, ppm); missing
    /// rotation/scale terms are zero.
    pub towgs84: Option<[f64; 7]>,
    /// Prime meridian longitude in degrees (e.g. `0.0` for Greenwich).
    pub prime_meridian_deg: Option<f64>,
}

impl DeclaredProjection {
    /// Apply a single named WKT/PROJJSON projection parameter.
    ///
    /// `normalized_name` must be lower-case, space-separated (e.g. `"central meridian"`,
    /// `"false easting"`). Angular values are scaled by `degrees_per_unit`; linear values (false
    /// easting/northing, satellite height) are scaled by `metres_per_unit`; dimensionless scale
    /// factors are stored as-is; unrecognized parameter names are ignored. Results that would
    /// overflow to `±inf` are saturated to `±f64::MAX` so stored values are always finite for
    /// finite input.
    pub fn apply_named_parameter(
        &mut self,
        normalized_name: &str,
        raw: f64,
        degrees_per_unit: f64,
        metres_per_unit: f64,
    ) {
        let degrees_per_unit = degrees_per_unit.clamp(-f64::MAX, f64::MAX);
        self.apply_named_parameter_with(
            normalized_name,
            raw,
            |v| v * degrees_per_unit,
            metres_per_unit,
        );
    }

    /// Like [`Self::apply_named_parameter`], but angular values are converted by `to_degrees`
    /// (applied to the already-finite raw value), so callers can scale in an order that avoids
    /// intermediate overflow.
    pub(crate) fn apply_named_parameter_with(
        &mut self,
        normalized_name: &str,
        raw: f64,
        to_degrees: impl Fn(f64) -> f64,
        metres_per_unit: f64,
    ) {
        // Saturate overflowing products (e.g. a huge value times a large unit factor) to
        // `±f64::MAX` so extracted parameters stay finite yet still contradict any real CRS.
        let sat = |v: f64| {
            if v.is_nan() {
                v
            } else {
                v.clamp(-f64::MAX, f64::MAX)
            }
        };
        let metres_per_unit = sat(metres_per_unit);
        let raw = sat(raw);
        let ang = |v: f64| Some(sat(to_degrees(v)));
        let lin = |v: f64| Some(sat(v * metres_per_unit));
        match normalized_name {
            "central meridian"
            | "longitude of natural origin"
            | "longitude of false origin"
            | "longitude of origin"
            | "longitude of projection centre"
            | "longitude of projection center"
            | "longitude of center" => self.lon0_deg = ang(raw),
            "latitude of origin"
            | "latitude of natural origin"
            | "latitude of false origin"
            | "latitude of projection centre"
            | "latitude of projection center"
            | "latitude of center" => self.lat0_deg = ang(raw),
            "scale factor"
            | "scale factor at natural origin"
            | "scale factor on initial line"
            | "scale factor at projection centre"
            | "scale factor at projection center"
            | "scale factor on pseudo standard parallel" => self.k0 = Some(raw),
            "standard parallel 1"
            | "latitude of 1st standard parallel"
            | "latitude of standard parallel"
            | "latitude of pseudo standard parallel"
            | "pseudo standard parallel 1"
            | "standard parallel" => {
                self.std_parallel_1_deg = ang(raw);
            }
            "standard parallel 2" | "latitude of 2nd standard parallel" => {
                self.std_parallel_2_deg = ang(raw);
            }
            "false easting"
            | "easting at false origin"
            | "easting at projection centre"
            | "easting at projection center" => self.false_easting_m = lin(raw),
            "false northing"
            | "northing at false origin"
            | "northing at projection centre"
            | "northing at projection center" => self.false_northing_m = lin(raw),
            "satellite height" | "perspective point height" | "height" => {
                self.satellite_height_m = lin(raw);
            }
            "azimuth"
            | "azimuth of initial line"
            | "azimuth at projection centre"
            | "azimuth at projection center" => {
                self.azimuth_deg = ang(raw);
            }
            "rectified grid angle" | "angle from rectified to skew grid" => {
                self.rectified_grid_angle_deg = ang(raw);
            }
            _ => {}
        }
    }
}

/// Extra expectations for [`DeclaredCrs::validate_against_with`].
#[derive(Debug, Default, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct ValidateOptions {
    /// The EPSG code the model was resolved from. Enables exact per-code checks (table
    /// ellipsoid and parameters, codes with a non-Greenwich prime meridian such as `5221`).
    pub epsg: Option<u32>,
    /// An explicitly expected ellipsoid (for example a CF `grid_mapping` declaring a sphere on
    /// a geographic grid), overriding the one implied by the model.
    pub ellipsoid: Option<Ellipsoid>,
}

impl ValidateOptions {
    /// No extra expectations.
    pub const fn new() -> Self {
        Self {
            epsg: None,
            ellipsoid: None,
        }
    }

    /// Validate against `EPSG:<code>`'s definition.
    #[must_use]
    pub const fn with_epsg(mut self, code: u32) -> Self {
        self.epsg = Some(code);
        self
    }

    /// Expect exactly `ellipsoid`.
    #[must_use]
    pub const fn with_ellipsoid(mut self, ellipsoid: Ellipsoid) -> Self {
        self.ellipsoid = Some(ellipsoid);
        self
    }
}

/// A declared CRS parameter that contradicts the CRS it was validated against.
#[derive(Debug, Clone, PartialEq)]
pub struct CrsMismatch {
    target_epsg: Option<u32>,
    kind: MismatchKind,
}

/// What contradicted the target CRS in a [`CrsMismatch`]. Angles are degrees, lengths metres.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MismatchKind {
    /// The declared linear unit is not finite and positive.
    InvalidLinearUnit {
        /// Declared unit in metres.
        metres: f64,
    },
    /// Geographic declared for a projected target, or vice versa.
    Kind {
        /// Whether the declaration is geographic.
        declared_geographic: bool,
    },
    /// The datum name names a different datum.
    Datum {
        /// Declared datum name.
        name: String,
        /// Recognised datum family of the name.
        declared: String,
        /// Datum family of the target.
        expected: &'static str,
    },
    /// The datum EPSG code names a different datum.
    DatumEpsg {
        /// Declared datum code.
        code: u32,
        /// Recognised datum family of the code.
        declared: String,
        /// Datum family of the target.
        expected: &'static str,
    },
    /// The datum EPSG code differs from the target's datum code.
    DatumCode {
        /// Declared datum code.
        code: u32,
        /// The target's datum code.
        expected: u32,
    },
    /// The base geographic CRS is on a different datum.
    BaseGeographic {
        /// Declared base geographic CRS code.
        code: u32,
        /// Datum family of that code.
        declared: String,
        /// Datum family of the target.
        expected: &'static str,
    },
    /// Different ellipsoid.
    Ellipsoid {
        /// Declared ellipsoid name.
        name: Option<String>,
        /// Declared `(a, 1/f)`.
        declared: (f64, f64),
        /// Expected `(a, 1/f)`.
        expected: (f64, f64),
    },
    /// A `TOWGS84` shift that contradicts the target datum bridge.
    Towgs84 {
        /// Declared `[dx, dy, dz, rx, ry, rz, ds]`.
        towgs84: [f64; 7],
    },
    /// A non-Greenwich prime meridian.
    PrimeMeridian {
        /// Declared prime meridian.
        degrees: f64,
    },
    /// Declared axis directions require a different output convention.
    AxisDirection,
    /// Different projection method.
    Method {
        /// Declared method name.
        declared: String,
        /// Expected method.
        expected: &'static str,
    },
    /// Different linear unit.
    LinearUnit {
        /// Declared metres per unit.
        declared: f64,
        /// Expected metres per unit.
        expected: f64,
    },
    /// Different central meridian.
    CentralMeridian {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Different latitude of origin.
    LatitudeOfOrigin {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Polar stereographic latitude of origin in the wrong hemisphere.
    Hemisphere {
        /// Declared latitude of origin.
        declared: f64,
        /// Whether the target is north polar.
        expected_north: bool,
    },
    /// Different scale factor.
    ScaleFactor {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Standard parallels not matching the target's (in either order).
    StandardParallels {
        /// Declared first and second standard parallels.
        declared: [Option<f64>; 2],
        /// Expected standard parallels.
        expected: [f64; 2],
    },
    /// Different false easting.
    FalseEasting {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Different false northing.
    FalseNorthing {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Different geostationary satellite height.
    SatelliteHeight {
        /// Declared value.
        declared: f64,
        /// Expected value.
        expected: f64,
    },
    /// Different geostationary sweep axis.
    SweepAxis {
        /// Declared axis.
        declared: SweepAxis,
        /// Expected axis.
        expected: SweepAxis,
    },
    /// Different azimuth of the initial line (Hotine Oblique Mercator).
    Azimuth {
        /// Declared azimuth in degrees.
        declared: f64,
        /// Expected azimuth in degrees.
        expected: f64,
    },
    /// Different angle from the rectified grid to the skew grid (Hotine Oblique Mercator).
    RectifiedGridAngle {
        /// Declared angle in degrees.
        declared: f64,
        /// Expected angle in degrees.
        expected: f64,
    },
    /// Different or invalid geographic angular unit (radians per unit).
    AngularUnit {
        /// Declared radians per unit.
        declared: f64,
        /// Expected radians per unit (degrees = `π / 180`).
        expected: f64,
    },
    /// A declared unit conversion overflowed finite floating-point range.
    UnitOverflow,
}

impl CrsMismatch {
    fn new(target_epsg: Option<u32>, kind: MismatchKind) -> Self {
        Self { target_epsg, kind }
    }

    /// The EPSG code validated against, when one was given.
    pub fn target_epsg(&self) -> Option<u32> {
        self.target_epsg
    }

    /// What contradicted the target.
    pub fn kind(&self) -> &MismatchKind {
        &self.kind
    }
}

impl fmt::Display for CrsMismatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let t = match self.target_epsg {
            Some(code) => format!("EPSG:{code}"),
            None => "the target CRS".to_string(),
        };
        match &self.kind {
            MismatchKind::InvalidLinearUnit { metres } => {
                write!(
                    f,
                    "invalid linear unit ({metres} m): must be finite and > 0"
                )
            }
            MismatchKind::Kind {
                declared_geographic: true,
            } => write!(f, "CRS defines a geographic CRS, but {t} is projected"),
            MismatchKind::Kind {
                declared_geographic: false,
            } => write!(f, "CRS defines a projected CRS, but {t} is geographic"),
            MismatchKind::Datum {
                name,
                declared,
                expected,
            } => write!(
                f,
                "datum '{name}' ({declared}) contradicts {t} ({expected})"
            ),
            MismatchKind::DatumEpsg {
                code,
                declared,
                expected,
            } => write!(
                f,
                "datum EPSG:{code} ({declared}) contradicts {t} ({expected})"
            ),
            MismatchKind::DatumCode { code, expected } => write!(
                f,
                "datum EPSG:{code} contradicts {t} (expected datum EPSG:{expected})"
            ),
            MismatchKind::BaseGeographic {
                code,
                declared,
                expected,
            } => write!(
                f,
                "base geographic CRS EPSG:{code} ({declared}) contradicts {t} ({expected})"
            ),
            MismatchKind::Ellipsoid {
                name,
                declared: (a, rf),
                expected: (ea, erf),
            } => write!(
                f,
                "ellipsoid '{}' (a={a}, 1/f={rf}) contradicts {t} (expected a={ea}, 1/f={erf})",
                name.as_deref().unwrap_or("ellipsoid")
            ),
            MismatchKind::Towgs84 { towgs84 } => {
                write!(f, "TOWGS84{towgs84:?} datum shift contradicts {t}")
            }
            MismatchKind::PrimeMeridian { degrees } => {
                write!(f, "prime meridian ({degrees}°) contradicts {t}")
            }
            MismatchKind::AxisDirection => write!(f, "axis directions contradict {t}"),
            MismatchKind::Method { declared, expected } => write!(
                f,
                "projection method '{declared}' contradicts {t} (expected {expected})"
            ),
            MismatchKind::LinearUnit { declared, expected } => write!(
                f,
                "linear unit {declared} m contradicts {t} (expected {expected} m)"
            ),
            MismatchKind::CentralMeridian { declared, expected } => write!(
                f,
                "central meridian {declared}° contradicts {t} (expected {expected}°)"
            ),
            MismatchKind::LatitudeOfOrigin { declared, expected } => write!(
                f,
                "latitude of origin {declared}° contradicts {t} (expected {expected}°)"
            ),
            MismatchKind::Hemisphere {
                declared,
                expected_north,
            } => write!(
                f,
                "latitude of origin {declared}° has wrong hemisphere for {t} (expected {})",
                if *expected_north { "north" } else { "south" }
            ),
            MismatchKind::ScaleFactor { declared, expected } => write!(
                f,
                "scale factor {declared} contradicts {t} (expected {expected})"
            ),
            MismatchKind::StandardParallels {
                declared,
                expected: [p1, p2],
            } => match declared {
                [Some(w1), Some(w2)] => write!(
                    f,
                    "standard parallels ({w1}°, {w2}°) contradict {t} (expected ({p1}°, {p2}°))"
                ),
                [Some(w), None] | [None, Some(w)] => write!(
                    f,
                    "standard parallel {w}° contradicts {t} (expected ({p1}°, {p2}°))"
                ),
                [None, None] => write!(f, "standard parallels contradict {t}"),
            },
            MismatchKind::FalseEasting { declared, expected } => write!(
                f,
                "false easting {declared} m contradicts {t} (expected {expected} m)"
            ),
            MismatchKind::FalseNorthing { declared, expected } => write!(
                f,
                "false northing {declared} m contradicts {t} (expected {expected} m)"
            ),
            MismatchKind::SatelliteHeight { declared, expected } => write!(
                f,
                "satellite height {declared} m contradicts {t} (expected {expected} m)"
            ),
            MismatchKind::SweepAxis { declared, expected } => write!(
                f,
                "geostationary sweep axis {declared:?} contradicts {t} (expected {expected:?})"
            ),
            MismatchKind::Azimuth { declared, expected } => write!(
                f,
                "azimuth {declared}° contradicts {t} (expected {expected}°)"
            ),
            MismatchKind::RectifiedGridAngle { declared, expected } => write!(
                f,
                "rectified grid angle {declared}° contradicts {t} (expected {expected}°)"
            ),
            MismatchKind::AngularUnit { declared, expected } => write!(
                f,
                "angular unit {declared} rad contradicts {t} (expected {expected} rad)"
            ),
            MismatchKind::UnitOverflow => {
                write!(f, "unit conversion overflowed finite range for {t}")
            }
        }
    }
}

impl std::error::Error for CrsMismatch {}

/// `true` when `diff` is non-finite (`NaN`/`±inf`) or strictly exceeds `tol`.
#[inline]
fn exceeds_tol(diff: f64, tol: f64) -> bool {
    !diff.is_finite() || diff > tol
}

fn towgs84_translation_is_large(t: &[f64; 7]) -> bool {
    exceeds_tol(t[0].abs(), 10.0) || exceeds_tol(t[1].abs(), 10.0) || exceeds_tol(t[2].abs(), 10.0)
}

fn towgs84_rotation_is_nonzero(t: &[f64; 7]) -> bool {
    t[3..].iter().any(|v| exceeds_tol(v.abs(), 1e-6))
}

impl DeclaredCrs {
    /// Parse a WKT1/WKT2 CRS string and extract its declared parameters.
    ///
    /// # Errors
    ///
    /// [`CrsError::WktLimitExceeded`] for oversized or too deeply nested input and
    /// [`CrsError::Invalid`] for malformed WKT (including invalid unit factors and
    /// contradictory `EXTENSION["PROJ4", ...]` or ESRI `Option` parameters).
    pub fn from_wkt(wkt: &str) -> Result<Self, CrsError> {
        let root = parse_wkt_typed(wkt).map_err(|e| e.into_crs_error(wkt))?;
        Self::from_wkt_node(&root).map_err(|e| e.into_crs_error(wkt))
    }

    /// Extract declared parameters from a PROJJSON object, converting units.
    ///
    /// # Examples
    ///
    /// ```
    /// use pure_proj::{CrsModel, wkt::DeclaredCrs};
    ///
    /// let json = serde_json::json!({
    ///     "type": "GeographicCRS",
    ///     "name": "WGS 84",
    ///     "datum": {
    ///         "name": "World Geodetic System 1984",
    ///         "ellipsoid": { "name": "WGS 84", "semi_major_axis": 6378137, "inverse_flattening": 298.257223563 }
    ///     }
    /// });
    /// let declared = DeclaredCrs::from_projjson(&json)?;
    /// declared.validate_against(&CrsModel::WGS84)?;
    /// # Ok::<(), pure_proj::CrsError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`CrsError::Invalid`] when `value` is not a JSON object or contains malformed numeric
    /// fields, malformed unit conversion factors or unsupported axis directions.
    #[cfg(feature = "projjson")]
    #[cfg_attr(docsrs, doc(cfg(feature = "projjson")))]
    pub fn from_projjson(value: &serde_json::Value) -> Result<Self, CrsError> {
        crate::projjson::declared_from_projjson(value).map_err(|reason| CrsError::Invalid {
            input: crate::parse::truncate_for_error(&value.to_string()),
            reason,
        })
    }

    /// The projection parameters, when the declaration is projected.
    pub fn projection(&self) -> Option<&DeclaredProjection> {
        match &self.kind {
            DeclaredKind::Projected(p) => Some(p),
            _ => None,
        }
    }

    #[cfg(test)]
    fn is_geographic(&self) -> Option<bool> {
        CrsClaimsRef::from_declared(self).is_geographic()
    }

    /// Check that every explicitly declared parameter agrees with `model`.
    ///
    /// Equivalent to [`Self::validate_against_with`] with [`ValidateOptions::new`]. When `model`
    /// is plain WGS84 geographic, Earth-radius spheres are accepted too (as CF `grid_mapping`s
    /// commonly declare).
    ///
    /// # Errors
    ///
    /// The first contradicting parameter, as a [`CrsMismatch`].
    pub fn validate_against(&self, model: &CrsModel) -> Result<(), CrsMismatch> {
        self.validate_against_with(model, &ValidateOptions::new())
    }

    /// Check that every explicitly declared parameter (CRS kind, datum name/code, base
    /// geographic CRS, ellipsoid, `TOWGS84`, prime meridian, projection method and parameters,
    /// linear unit) agrees with `model` and the extra expectations in `opts`.
    ///
    /// # Errors
    ///
    /// The first contradicting parameter, as a [`CrsMismatch`].
    pub fn validate_against_with(
        &self,
        model: &CrsModel,
        opts: &ValidateOptions,
    ) -> Result<(), CrsMismatch> {
        let replacement = self.validate_with_towgs84_override(model, opts)?;
        if let (Some(towgs84), Some(_)) = (self.datum.towgs84, replacement) {
            return Err(CrsMismatch::new(
                opts.epsg,
                MismatchKind::Towgs84 { towgs84 },
            ));
        }
        Ok(())
    }

    /// Validate the underlying CRS before applying any explicit WKT1 datum operation.
    /// Only a model with an existing Helmert bridge can supply the local ellipsoid.
    pub(crate) fn validate_with_towgs84_override(
        &self,
        model: &CrsModel,
        opts: &ValidateOptions,
    ) -> Result<Option<HelmertTransform>, CrsMismatch> {
        // The two Krovak orientations otherwise share the same method family
        // and parameters, including when the declaration omits its CRS ID.
        if let Some(south_west) = self.claims.south_west_axes
            && south_west != matches!(model.projection(), Projection::Krovak(k) if !k.east_north)
        {
            return Err(CrsMismatch::new(opts.epsg, MismatchKind::AxisDirection));
        }
        let inferred_epsg = opts.epsg.or_else(|| model.epsg());
        let mut code = inferred_epsg
            .and_then(|c| u16::try_from(c).ok())
            .unwrap_or(0);
        // `CrsModel` represents Ferro S-JTSK (`2065` / `5221`) identically to Greenwich S-JTSK
        // (`5513` / `5514`). When the caller did not pin an explicit EPSG code in `opts`, accept
        // a Ferro prime meridian (`-17°40'`) against the matching S-JTSK model.
        if opts.epsg.is_none()
            && matches!(code, 5513 | 5514)
            && self
                .datum
                .prime_meridian_deg
                .is_some_and(|pm| (pm + 17.666_666_666_666_668).abs() < 1e-4)
        {
            code = if code == 5513 { 2065 } else { 5221 };
        }
        let mut expected = ExpectedEpsgParams::from_epsg_and_model(code, model);
        if let Some(ellip) = opts.ellipsoid {
            expected.ellipsoid = Some(ellipsoid_to_a_rf(ellip));
            expected.allow_earth_sphere = false;
        } else if opts.epsg.is_none() && model.is_wgs84_degrees() && model.shift_grid().is_none() {
            expected.allow_earth_sphere = true;
        }
        self.validate_expected(&expected, model.projection())
            .map_err(|kind| CrsMismatch::new(opts.epsg, kind))?;

        let (Some(towgs84), Some(h)) = (self.datum.towgs84, model.helmert()) else {
            return Ok(None);
        };
        // WKT1 often rounds metres, signed arc-seconds and ppm to three decimals.
        let built_in = [
            h.dx,
            h.dy,
            h.dz,
            h.rx.to_degrees() * 3600.0,
            h.ry.to_degrees() * 3600.0,
            h.rz.to_degrees() * 3600.0,
            (h.scale - 1.0) * 1e6,
        ];
        if towgs84
            .iter()
            .zip(built_in)
            .all(|(a, b)| (a - b).abs() <= 0.0005 + 1e-9)
        {
            return Ok(None);
        }
        let [dx, dy, dz, rx, ry, rz, ds] = towgs84;
        HelmertTransform::try_position_vector(h.local_ellipsoid(), [dx, dy, dz], [rx, ry, rz], ds)
            .map(Some)
            .ok_or_else(|| CrsMismatch::new(opts.epsg, MismatchKind::Towgs84 { towgs84 }))
    }

    fn validate_expected(
        &self,
        expected: &ExpectedEpsgParams,
        projection: &Projection,
    ) -> Result<(), MismatchKind> {
        let claims = CrsClaimsRef::from_declared(self);
        let datum = claims.datum;
        let proj = claims.projection();

        // 0. Declared linear unit factor must be finite and strictly positive.
        if let Some(unit) = proj.and_then(|p| p.linear_unit_m)
            && (!unit.is_finite() || unit <= 0.0)
        {
            return Err(MismatchKind::InvalidLinearUnit { metres: unit });
        }

        // 1. Geographic vs projected CRS kind
        if let Some(declared_geographic) = claims.is_geographic()
            && declared_geographic != expected.is_geographic
        {
            return Err(MismatchKind::Kind {
                declared_geographic,
            });
        }

        // 2. Datum name & datum EPSG authority
        if let Some(ref name) = datum.name
            && let Some(declared) = classify_datum_name(name)
            && !declared.matches(expected.datum)
        {
            return Err(MismatchKind::Datum {
                name: name.clone(),
                declared: declared.label().to_string(),
                expected: expected.datum.label(),
            });
        }
        if let Some(code) = datum.epsg {
            if let Some(declared) = u16::try_from(code).ok().and_then(classify_datum_epsg) {
                if !declared.matches(expected.datum) {
                    return Err(MismatchKind::DatumEpsg {
                        code,
                        declared: declared.label().to_string(),
                        expected: expected.datum.label(),
                    });
                }
            } else if let ExpectedDatum::ShiftedEpsg(exp_datum) = expected.datum
                && exp_datum != 0
                && code != u32::from(exp_datum)
            {
                return Err(MismatchKind::DatumCode {
                    code,
                    expected: u32::from(exp_datum),
                });
            }
        }

        // 3. Base geographic CRS EPSG code (for projected CRSes)
        if let Some(code) = proj.and_then(|p| p.base_geog_epsg)
            && let Some(d) = declared_base_geog_datum(code)
            && !d.matches(expected.datum)
        {
            return Err(MismatchKind::BaseGeographic {
                code,
                declared: d.label().to_string(),
                expected: expected.datum.label(),
            });
        }

        // 4. Ellipsoid / Spheroid semi-major axis and inverse flattening
        if let (Some((wkt_a, wkt_rf)), Some((exp_a, exp_rf))) =
            (datum.ellipsoid, expected.ellipsoid)
        {
            let sphere_ok = wkt_a.is_finite()
                && wkt_rf.is_finite()
                && ((expected.allow_sphere && wkt_rf == 0.0 && (wkt_a - exp_a).abs() <= 1.0)
                    || (expected.allow_earth_sphere
                        && wkt_rf == 0.0
                        && Ellipsoid::is_earth_sphere_radius(wkt_a)));
            if !sphere_ok {
                let a_mismatch = exceeds_tol((wkt_a - exp_a).abs(), 1.0);
                let rf_mismatch = if exp_rf == 0.0 {
                    wkt_rf != 0.0
                } else {
                    wkt_rf == 0.0 || exceeds_tol((wkt_rf - exp_rf).abs(), 0.01)
                };
                if a_mismatch || rf_mismatch {
                    return Err(MismatchKind::Ellipsoid {
                        name: datum.ellipsoid_name.clone(),
                        declared: (wkt_a, wkt_rf),
                        expected: (exp_a, exp_rf),
                    });
                }
            }
        }

        // 5. Large TOWGS84 datum shift on a WGS84-like CRS
        if expected.datum == ExpectedDatum::Wgs84Like
            && let Some(towgs84) = datum.towgs84
            && (towgs84_translation_is_large(&towgs84) || towgs84_rotation_is_nonzero(&towgs84))
        {
            return Err(MismatchKind::Towgs84 { towgs84 });
        }
        // 6. Prime meridian
        if let Some(degrees) = datum.prime_meridian_deg {
            let tol = if expected.expected_pm_deg == 0.0 {
                1e-6
            } else {
                1e-4
            };
            if exceeds_tol((degrees - expected.expected_pm_deg).abs(), tol) {
                return Err(MismatchKind::PrimeMeridian { degrees });
            }
        }

        // 6b. Geographic CRS coordinate angular unit: all geographic `CrsModel`s operate in
        // degrees, so non-degree or overflowing geographic angular units (e.g. radians, grads,
        // `1e308`) contradict a degree-based geographic target.
        if expected.is_geographic
            && let Some(rad_per_unit) = claims.meta.geographic_angular_unit_rad
        {
            let exp_rad = AngularUnit::DEGREE.radians();
            let ok =
                AngularUnit::from_radians(rad_per_unit).is_some_and(AngularUnit::matches_degrees);
            if !ok {
                return Err(MismatchKind::AngularUnit {
                    declared: rad_per_unit,
                    expected: exp_rad,
                });
            }
        }

        let Some(proj) = proj else {
            if claims.meta.unit_overflow {
                return Err(MismatchKind::UnitOverflow);
            }
            return Ok(());
        };

        // 7. Projection method
        if let Some(ref method_name) = proj.method
            && let Some(expected_method) = expected.method
            && !expected_method.matches(method_name, proj, projection)
        {
            return Err(MismatchKind::Method {
                declared: method_name.clone(),
                expected: expected_method.label(),
            });
        }

        // 8. Linear unit
        if let (Some(declared), Some(exp)) = (proj.linear_unit_m, expected.linear_unit_m)
            && exceeds_tol((declared - exp).abs() / exp, 1e-6)
        {
            return Err(MismatchKind::LinearUnit {
                declared,
                expected: exp,
            });
        }

        // 9. Central meridian (shifted by expected prime meridian when non-Greenwich)
        if let (Some(declared), Some(exp)) = (proj.lon0_deg, expected.lon0_deg) {
            let declared_greenwich = declared + expected.expected_pm_deg;
            if exceeds_tol(angular_diff_deg(declared_greenwich, exp), 1e-3) {
                return Err(MismatchKind::CentralMeridian {
                    declared,
                    expected: exp - expected.expected_pm_deg,
                });
            }
        }

        // 10. Latitude of origin
        if let (Some(declared), Some(exp)) = (proj.lat0_deg, expected.lat0_deg) {
            if expected.method == Some(ExpectedMethod::PolarStereographic) {
                // Polar Stereographic WKT1 often writes lat_ts (e.g. ±71°) in latitude_of_origin
                // instead of ±90°; check hemisphere first, then validate against ±90° or lat_ts.
                if !declared.is_finite() || (declared >= 0.0) != (exp >= 0.0) {
                    return Err(MismatchKind::Hemisphere {
                        declared,
                        expected_north: exp >= 0.0,
                    });
                }
                if let Some((lat_ts, _)) = expected.standard_parallels
                    && exceeds_tol((declared - exp).abs(), 1e-3)
                    && exceeds_tol((declared - lat_ts).abs(), 1e-3)
                {
                    return Err(MismatchKind::LatitudeOfOrigin {
                        declared,
                        expected: exp,
                    });
                }
            } else if exceeds_tol((declared - exp).abs(), 1e-3) {
                return Err(MismatchKind::LatitudeOfOrigin {
                    declared,
                    expected: exp,
                });
            }
        }

        // 11. Scale factor
        if let (Some(declared), Some(exp)) = (proj.k0, expected.k0)
            && exceeds_tol((declared - exp).abs(), 1e-5)
        {
            return Err(MismatchKind::ScaleFactor {
                declared,
                expected: exp,
            });
        }

        // 12. Standard parallels (unordered pair comparison; Cea and Merc2sp depend only on |lat_ts|)
        if let Some((p1, p2)) = expected.standard_parallels {
            let symmetric = matches!(
                expected.method,
                Some(
                    ExpectedMethod::CylindricalEqualArea
                        | ExpectedMethod::Mercator
                        | ExpectedMethod::Equirectangular
                )
            );
            let near = |a: f64, b: f64| {
                if symmetric {
                    (a.abs() - b.abs()).abs() <= 1e-3
                } else {
                    (a - b).abs() <= 1e-3
                }
            };
            let ok = match (proj.std_parallel_1_deg, proj.std_parallel_2_deg) {
                (Some(w1), Some(w2)) => {
                    (near(w1, p1) && near(w2, p2)) || (near(w1, p2) && near(w2, p1))
                }
                (Some(w), None) | (None, Some(w)) => near(w, p1) || near(w, p2),
                (None, None) => true,
            };
            if !ok {
                return Err(MismatchKind::StandardParallels {
                    declared: [proj.std_parallel_1_deg, proj.std_parallel_2_deg],
                    expected: [p1, p2],
                });
            }
        }

        // 13. False easting & false northing (compared in metres)
        if let (Some(declared), Some(exp)) = (proj.false_easting_m, expected.false_easting_m)
            && exceeds_tol((declared - exp).abs(), 1.0)
        {
            return Err(MismatchKind::FalseEasting {
                declared,
                expected: exp,
            });
        }
        if let (Some(declared), Some(exp)) = (proj.false_northing_m, expected.false_northing_m)
            && exceeds_tol((declared - exp).abs(), 1.0)
        {
            return Err(MismatchKind::FalseNorthing {
                declared,
                expected: exp,
            });
        }

        // 14. Geostationary satellite height & sweep axis
        if let (Some(declared), Some(exp)) = (proj.satellite_height_m, expected.satellite_height_m)
            && exceeds_tol((declared - exp).abs(), 1.0)
        {
            return Err(MismatchKind::SatelliteHeight {
                declared,
                expected: exp,
            });
        }
        if let (Some(declared), Some(exp)) = (proj.sweep_axis, expected.sweep_axis)
            && declared != exp
        {
            return Err(MismatchKind::SweepAxis {
                declared,
                expected: exp,
            });
        }

        // 15. Hotine Oblique Mercator azimuth & rectified grid angle
        if let (Some(declared), Some(exp)) = (proj.azimuth_deg, expected.azimuth_deg)
            && exceeds_tol(angular_diff_deg(declared, exp), 1e-3)
        {
            return Err(MismatchKind::Azimuth {
                declared,
                expected: exp,
            });
        }
        if let (Some(declared), Some(exp)) = (
            proj.rectified_grid_angle_deg,
            expected.rectified_grid_angle_deg,
        ) && exceeds_tol(angular_diff_deg(declared, exp), 1e-3)
        {
            return Err(MismatchKind::RectifiedGridAngle {
                declared,
                expected: exp,
            });
        }

        if claims.meta.unit_overflow {
            return Err(MismatchKind::UnitOverflow);
        }

        Ok(())
    }
}

/// Extract the top-level EPSG code from a WKT1/WKT2 CRS string, or `None` when the WKT is
/// malformed, has no top-level EPSG authority, or declares parameters contradicting that code.
pub fn extract_epsg(wkt: &str) -> Option<u32> {
    let root = parse_wkt_typed(wkt).ok()?;
    let code = u32::from(root.top_level_epsg_code()?);
    if let Ok(model) = CrsModel::from_epsg(code) {
        let declared = DeclaredCrs::from_wkt_node(&root).ok()?;
        if matches!(declared.kind, DeclaredKind::Unknown) {
            return None;
        }
        declared
            .validate_against_with(&model, &ValidateOptions::new().with_epsg(code))
            .ok()?;
    }
    Some(code)
}

fn declared_base_geog_datum(code: u32) -> Option<DatumClass> {
    let code = u16::try_from(code).ok()?;
    if let Ok(geog_model) = CrsModel::from_epsg(u32::from(code)) {
        Some(DatumClass::Known(datum_from_model(code, &geog_model)))
    } else {
        classify_geog_epsg(code)
    }
}

fn angular_diff_deg(a: f64, b: f64) -> f64 {
    if !a.is_finite() || !b.is_finite() || a.abs() > 1e12 || b.abs() > 1e12 {
        return f64::INFINITY;
    }
    let mut d = (a - b) % 360.0;
    if d > 180.0 {
        d -= 360.0;
    } else if d < -180.0 {
        d += 360.0;
    }
    d.abs()
}

// ---------------------------------------------------------------------------
// Expected EPSG parameters derived from CrsModel + EpsgDef
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ExpectedMethod {
    PseudoMercator,
    Mercator,
    TransverseMercator,
    Albers,
    LambertConformalConic,
    PolarStereographic,
    Laea,
    Sinusoidal,
    CylindricalEqualArea,
    EqualEarth,
    Mollweide,
    Equirectangular,
    ObliqueStereographic,
    SwissObliqueMercator,
    HotineObliqueMercator,
    Krovak,
    Geostationary,
}

impl ExpectedMethod {
    fn label(self) -> &'static str {
        match self {
            Self::PseudoMercator => "Pseudo-Mercator",
            Self::Mercator => "Mercator",
            Self::TransverseMercator => "Transverse Mercator",
            Self::Albers => "Albers Equal Area",
            Self::LambertConformalConic => "Lambert Conformal Conic",
            Self::PolarStereographic => "Polar Stereographic",
            Self::Laea => "Lambert Azimuthal Equal Area",
            Self::Sinusoidal => "Sinusoidal",
            Self::CylindricalEqualArea => "Cylindrical Equal Area",
            Self::EqualEarth => "Equal Earth",
            Self::Mollweide => "Mollweide",
            Self::Equirectangular => "Equirectangular",
            Self::ObliqueStereographic => "Oblique Stereographic",
            Self::SwissObliqueMercator => "Swiss Oblique Cylindrical",
            Self::HotineObliqueMercator => "Hotine Oblique Mercator",
            Self::Krovak => "Krovak",
            Self::Geostationary => "Geostationary",
        }
    }

    fn matches(self, name: &str, params: &DeclaredProjection, projection: &Projection) -> bool {
        let norm = normalize_label(name);
        // These ESRI names carry constraints beyond the projection family.
        match norm.as_str() {
            "stereographic north pole" => {
                return matches!(projection, Projection::PolarStereographic(p) if !p.south);
            }
            "stereographic south pole" => {
                return matches!(projection, Projection::PolarStereographic(p) if p.south);
            }
            // ESRI uses Double_Stereographic for EPSG Oblique Stereographic.
            "stereographic" => {
                return self == Self::PolarStereographic
                    && params
                        .lat0_deg
                        .is_some_and(|lat| (lat.abs() - 90.0).abs() <= 1e-3);
            }
            "hotine oblique mercator azimuth center" => {
                return matches!(projection, Projection::SwissObliqueMercator(_))
                    || matches!(projection, Projection::HotineObliqueMercator(p) if !p.no_uoff);
            }
            "rectified skew orthomorphic natural origin" => {
                return matches!(projection, Projection::HotineObliqueMercator(p) if p.no_uoff);
            }
            _ => {}
        }
        let Some(declared) = classify_normalized_method(&norm) else {
            return false;
        };
        self == declared
            || matches!(
                (self, declared),
                (Self::PseudoMercator, Self::Mercator)
                    | (Self::SwissObliqueMercator, Self::HotineObliqueMercator)
                    | (Self::HotineObliqueMercator, Self::SwissObliqueMercator)
            )
    }
}

#[derive(Debug, Clone)]
struct ExpectedEpsgParams {
    is_geographic: bool,
    datum: ExpectedDatum,
    ellipsoid: Option<(f64, f64)>,
    allow_sphere: bool,
    allow_earth_sphere: bool,
    expected_pm_deg: f64,
    method: Option<ExpectedMethod>,
    lon0_deg: Option<f64>,
    lat0_deg: Option<f64>,
    k0: Option<f64>,
    standard_parallels: Option<(f64, f64)>,
    false_easting_m: Option<f64>,
    false_northing_m: Option<f64>,
    linear_unit_m: Option<f64>,
    satellite_height_m: Option<f64>,
    sweep_axis: Option<SweepAxis>,
    azimuth_deg: Option<f64>,
    rectified_grid_angle_deg: Option<f64>,
}

fn datum_from_model(code: u16, model: &CrsModel) -> ExpectedDatum {
    match model.helmert() {
        Some(helmert) => {
            if *helmert == HelmertTransform::NAD27_TO_WGS84 {
                ExpectedDatum::Nad27
            } else if *helmert == HelmertTransform::OSGB36_TO_WGS84 {
                ExpectedDatum::Osgb36
            } else if *helmert == HelmertTransform::AMERSFOORT_TO_WGS84 {
                ExpectedDatum::Amersfoort
            } else if *helmert == HelmertTransform::CH1903_TO_WGS84 {
                ExpectedDatum::Ch1903
            } else if *helmert == HelmertTransform::SJTSK_TO_WGS84 {
                ExpectedDatum::Sjtsk
            } else if *helmert == HelmertTransform::KERTAU_TO_WGS84 {
                ExpectedDatum::Kertau
            } else if *helmert == HelmertTransform::TANANARIVE_TO_WGS84 {
                ExpectedDatum::Tananarive
            } else {
                match crate::epsg_extended::lookup_datum_epsg(code).unwrap_or(0) {
                    6267 => ExpectedDatum::Nad27,
                    6277 => ExpectedDatum::Osgb36,
                    6289 => ExpectedDatum::Amersfoort,
                    6149 | 6150 => ExpectedDatum::Ch1903,
                    6156 | 1052 | 1201 => ExpectedDatum::Sjtsk,
                    6245 => ExpectedDatum::Kertau,
                    6297 => ExpectedDatum::Tananarive,
                    other => ExpectedDatum::ShiftedEpsg(other),
                }
            }
        }
        None => ExpectedDatum::Wgs84Like,
    }
}

fn ellipsoid_to_a_rf(ellip: Ellipsoid) -> (f64, f64) {
    let rf = if ellip.f == 0.0 { 0.0 } else { 1.0 / ellip.f };
    (ellip.a, rf)
}

impl ExpectedEpsgParams {
    fn from_epsg_and_model(code: u16, model: &CrsModel) -> Self {
        // Grid-shifted models validate as the CRS they were attached to.
        let base = model
            .shift_grid()
            .map(|_| model.clone().without_shift_grid());
        let model = base.as_ref().unwrap_or(model);
        let is_geographic = model.is_geographic();
        let datum = datum_from_model(code, model);
        let expected_pm_deg = match code {
            // Ferro prime meridian (-17°40' = -17.666666666666668°): S-JTSK (Ferro).
            2065 | 5221 => -17.0 - 40.0 / 60.0,
            // Paris prime meridian (2°20'14.025" = 2.3372291666666667°): Tananarive (Paris).
            29702 => 2.0 + 20.0 / 60.0 + 14.025 / 3600.0,
            _ => 0.0,
        };

        let method = match model.projection() {
            Projection::Geographic | Projection::RotatedPole(_) => None,
            Projection::WebMercator => Some(ExpectedMethod::PseudoMercator),
            Projection::WorldMercator | Projection::Mercator(_) => Some(ExpectedMethod::Mercator),
            Projection::TransverseMercator(_) => Some(ExpectedMethod::TransverseMercator),
            Projection::Albers(_) => Some(ExpectedMethod::Albers),
            Projection::LambertConformalConic(_) => Some(ExpectedMethod::LambertConformalConic),
            Projection::PolarStereographic(_) => Some(ExpectedMethod::PolarStereographic),
            Projection::Laea(_) => Some(ExpectedMethod::Laea),
            Projection::Sinusoidal(_) => Some(ExpectedMethod::Sinusoidal),
            Projection::CylindricalEqualArea(_) => Some(ExpectedMethod::CylindricalEqualArea),
            Projection::EqualEarth(_) => Some(ExpectedMethod::EqualEarth),
            Projection::Mollweide(_) => Some(ExpectedMethod::Mollweide),
            Projection::Equirectangular(_) => Some(ExpectedMethod::Equirectangular),
            Projection::ObliqueStereographic(_) => Some(ExpectedMethod::ObliqueStereographic),
            Projection::SwissObliqueMercator(_) => Some(ExpectedMethod::SwissObliqueMercator),
            Projection::HotineObliqueMercator(_) => Some(ExpectedMethod::HotineObliqueMercator),
            Projection::Krovak(_) => Some(ExpectedMethod::Krovak),
            Projection::Geostationary(_) => Some(ExpectedMethod::Geostationary),
        };

        let linear_unit_m = if is_geographic {
            None
        } else {
            Some(model.linear_unit().metres())
        };

        // Fast path: table-driven projected EPSG codes (core or extended) carry exact ellipsoid
        // and projection parameters.
        let table_params = crate::epsg::lookup(code)
            .map(|def| (def.method, def.a, def.rf, def.p, def.unit))
            .or_else(|| crate::epsg_extended::lookup_proj_params(code));

        if let Some((ext_method, a, rf, p, unit)) = table_params {
            let u = unit_metres(unit);
            let (lon0_deg, lat0_deg, k0, standard_parallels, fe, fn_) = match ext_method {
                Method::Tm | Method::Lcc1sp | Method::ObliqueStere => (
                    Some(p[1]),
                    Some(p[0]),
                    Some(p[2]),
                    None,
                    Some(p[3] * u),
                    Some(p[4] * u),
                ),
                Method::Lcc2sp | Method::Albers => (
                    Some(p[3]),
                    Some(p[2]),
                    None,
                    Some((p[0], p[1])),
                    Some(p[4] * u),
                    Some(p[5] * u),
                ),
                Method::PolarTs => (
                    Some(p[1]),
                    Some(if p[0] >= 0.0 { 90.0 } else { -90.0 }),
                    None,
                    Some((p[0], p[0])),
                    Some(p[2] * u),
                    Some(p[3] * u),
                ),
                Method::PolarK => (
                    Some(p[2]),
                    Some(if p[0] >= 0.0 { 90.0 } else { -90.0 }),
                    Some(p[1]),
                    None,
                    Some(p[3] * u),
                    Some(p[4] * u),
                ),
                Method::Laea | Method::Somerc => (
                    Some(p[1]),
                    Some(p[0]),
                    None,
                    None,
                    Some(p[2] * u),
                    Some(p[3] * u),
                ),
                Method::Sinusoidal | Method::EqualEarth => {
                    (Some(p[0]), None, None, None, Some(p[1] * u), Some(p[2] * u))
                }
                Method::Cea | Method::Merc2sp => (
                    Some(p[1]),
                    None,
                    None,
                    Some((p[0], p[0])),
                    Some(p[2] * u),
                    Some(p[3] * u),
                ),
                Method::Merc1sp => (
                    Some(p[0]),
                    None,
                    Some(p[1]),
                    None,
                    Some(p[2] * u),
                    Some(p[3] * u),
                ),
                Method::Eqc => (
                    Some(p[2]),
                    Some(p[1]),
                    None,
                    Some((p[0], p[0])),
                    Some(p[3] * u),
                    Some(p[4] * u),
                ),
                Method::OmercA | Method::OmercB => (
                    Some(p[1]),
                    Some(p[0]),
                    Some(p[4]),
                    None,
                    Some(p[5] * u),
                    Some(p[6] * u),
                ),
            };
            let (azimuth_deg, rectified_grid_angle_deg) = match ext_method {
                Method::OmercA | Method::OmercB => (Some(p[2]), Some(p[3])),
                _ => (None, None),
            };
            return Self {
                is_geographic,
                datum,
                ellipsoid: Some((a, rf)),
                allow_sphere: false,
                allow_earth_sphere: false,
                expected_pm_deg,
                method,
                lon0_deg,
                lat0_deg,
                k0,
                standard_parallels,
                false_easting_m: fe,
                false_northing_m: fn_,
                linear_unit_m,
                satellite_height_m: None,
                sweep_axis: None,
                azimuth_deg,
                rectified_grid_angle_deg,
            };
        }

        // Special & geographic EPSG codes (or non-EPSG models when `code == 0`).
        let ellipsoid = match (model.helmert(), model.projection()) {
            (Some(helmert), _) => Some(ellipsoid_to_a_rf(helmert.local_ellip)),
            (
                None,
                Projection::Geographic | Projection::WorldMercator | Projection::WebMercator,
            ) => Some(ellipsoid_to_a_rf(Ellipsoid::WGS84)),
            (None, Projection::Mollweide(m)) => Some(if (m.a - Ellipsoid::WGS84.a).abs() <= 1.0 {
                ellipsoid_to_a_rf(Ellipsoid::WGS84)
            } else {
                (m.a, 0.0)
            }),
            (None, Projection::Geostationary(g)) => Some(if (g.a - g.b).abs() < 1e-6 {
                (g.a, 0.0)
            } else {
                (g.a, g.a / (g.a - g.b))
            }),
            _ if code != 0 => Some(ellipsoid_to_a_rf(Ellipsoid::WGS84)),
            _ => None,
        };
        let allow_sphere = matches!(
            model.projection(),
            Projection::WebMercator | Projection::Mollweide(_)
        );

        let proj_basic = |lon0: f64,
                          lat0_deg: Option<f64>,
                          fe: f64,
                          fn_: f64,
                          unit: f64,
                          k0: Option<f64>,
                          standard_parallels: Option<(f64, f64)>| {
            (
                Some(lon0.to_degrees()),
                lat0_deg,
                k0,
                standard_parallels,
                Some(fe * unit),
                Some(fn_ * unit),
                None,
                None,
            )
        };
        let (lon0_deg, lat0_deg, k0, standard_parallels, fe, fn_, satellite_height_m, sweep_axis) =
            match model.projection() {
                Projection::WebMercator | Projection::WorldMercator => (
                    Some(0.0),
                    Some(0.0),
                    Some(1.0),
                    None,
                    Some(0.0),
                    Some(0.0),
                    None,
                    None,
                ),
                Projection::Mollweide(m) => proj_basic(
                    m.lon0,
                    None,
                    m.false_easting,
                    m.false_northing,
                    m.unit,
                    None,
                    None,
                ),
                Projection::Geostationary(g) => (
                    Some(g.lon0.to_degrees()),
                    None,
                    None,
                    None,
                    Some(g.false_easting * g.unit),
                    Some(g.false_northing * g.unit),
                    Some(g.h),
                    Some(g.sweep),
                ),
                Projection::TransverseMercator(tm) => {
                    let lat0 = tm
                        .inverse(tm.false_easting, tm.false_northing)
                        .1
                        .to_degrees();
                    proj_basic(
                        tm.lon0,
                        lat0.is_finite().then_some(lat0),
                        tm.false_easting,
                        tm.false_northing,
                        tm.unit,
                        Some(tm.k0),
                        None,
                    )
                }
                Projection::Mercator(m) => proj_basic(
                    m.lon0,
                    None,
                    m.false_easting,
                    m.false_northing,
                    m.unit,
                    None,
                    None,
                ),
                Projection::Equirectangular(eq) => {
                    let lat_ts = eq.cos_lat_ts.clamp(-1.0, 1.0).acos().to_degrees();
                    proj_basic(
                        eq.lon0,
                        Some(eq.lat0.to_degrees()),
                        eq.false_easting,
                        eq.false_northing,
                        eq.unit,
                        None,
                        Some((lat_ts, lat_ts)),
                    )
                }
                Projection::ObliqueStereographic(os) => {
                    let lat0 = os
                        .inverse(os.false_easting, os.false_northing)
                        .1
                        .to_degrees();
                    proj_basic(
                        os.lon0,
                        lat0.is_finite().then_some(lat0),
                        os.false_easting,
                        os.false_northing,
                        os.unit,
                        Some(os.k0),
                        None,
                    )
                }
                Projection::SwissObliqueMercator(som) => {
                    let lat0 = som
                        .inverse(som.false_easting, som.false_northing)
                        .1
                        .to_degrees();
                    proj_basic(
                        som.lon0,
                        lat0.is_finite().then_some(lat0),
                        som.false_easting,
                        som.false_northing,
                        som.unit,
                        Some(1.0),
                        None,
                    )
                }
                Projection::Krovak(k) => {
                    let s0_deg = k.s0.to_degrees();
                    proj_basic(
                        k.lon0,
                        Some(k.lat0.to_degrees()),
                        k.false_easting,
                        k.false_northing,
                        k.unit,
                        Some(k.k0),
                        Some((s0_deg, s0_deg)),
                    )
                }
                Projection::Laea(laea) => proj_basic(
                    laea.lon0,
                    Some(laea.lat0.to_degrees()),
                    laea.false_easting,
                    laea.false_northing,
                    laea.unit,
                    None,
                    None,
                ),
                Projection::PolarStereographic(ps) => proj_basic(
                    ps.lon0,
                    Some(if ps.south { -90.0 } else { 90.0 }),
                    ps.false_easting,
                    ps.false_northing,
                    ps.unit,
                    None,
                    None,
                ),
                Projection::Albers(a) => proj_basic(
                    a.lon0,
                    None,
                    a.false_easting,
                    a.false_northing,
                    a.unit,
                    None,
                    None,
                ),
                Projection::LambertConformalConic(lcc) => proj_basic(
                    lcc.lon0,
                    None,
                    lcc.false_easting,
                    lcc.false_northing,
                    lcc.unit,
                    None,
                    None,
                ),
                Projection::Sinusoidal(s) => proj_basic(
                    s.lon0,
                    None,
                    s.false_easting,
                    s.false_northing,
                    s.unit,
                    None,
                    None,
                ),
                Projection::EqualEarth(ee) => proj_basic(
                    ee.lon0,
                    None,
                    ee.false_easting,
                    ee.false_northing,
                    ee.unit,
                    None,
                    None,
                ),
                Projection::CylindricalEqualArea(cea) => proj_basic(
                    cea.lon0,
                    None,
                    cea.false_easting,
                    cea.false_northing,
                    cea.unit,
                    None,
                    None,
                ),
                Projection::HotineObliqueMercator(hom) => proj_basic(
                    hom.lon_c,
                    Some(hom.lat_c.to_degrees()),
                    hom.false_easting,
                    hom.false_northing,
                    hom.unit,
                    Some(hom.k0),
                    None,
                ),
                Projection::Geographic | Projection::RotatedPole(_) => {
                    (None, None, None, None, None, None, None, None)
                }
            };
        let (azimuth_deg, rectified_grid_angle_deg) = match model.projection() {
            Projection::HotineObliqueMercator(hom) => (
                Some(hom.alpha_c.to_degrees()),
                Some(hom.gamma_c.to_degrees()),
            ),
            _ => (None, None),
        };

        Self {
            is_geographic,
            datum,
            ellipsoid,
            allow_sphere,
            allow_earth_sphere: false,
            expected_pm_deg,
            method,
            lon0_deg,
            lat0_deg,
            k0,
            standard_parallels,
            false_easting_m: fe,
            false_northing_m: fn_,
            linear_unit_m,
            satellite_height_m,
            sweep_axis,
            azimuth_deg,
            rectified_grid_angle_deg,
        }
    }
}

// ---------------------------------------------------------------------------
// Classification helpers (projection method)
// ---------------------------------------------------------------------------

fn classify_projection_method(name: &str) -> Option<ExpectedMethod> {
    classify_normalized_method(&normalize_label(name))
}

fn classify_normalized_method(norm: &str) -> Option<ExpectedMethod> {
    if norm.contains("pseudo mercator") || norm.contains("mercator auxiliary sphere") {
        Some(ExpectedMethod::PseudoMercator)
    } else if norm.contains("transverse mercator") || matches!(norm, "tmerc" | "gauss kruger") {
        Some(ExpectedMethod::TransverseMercator)
    } else if norm.contains("swiss oblique")
        || norm.contains("hotine oblique mercator azimuth center")
    {
        Some(ExpectedMethod::SwissObliqueMercator)
    } else if norm.contains("oblique mercator") || norm.contains("laborde") {
        Some(ExpectedMethod::HotineObliqueMercator)
    } else if norm == "mercator"
        || norm.starts_with("mercator ")
        || norm.contains("mercator variant")
    {
        Some(ExpectedMethod::Mercator)
    } else if norm.contains("lambert conformal conic") || norm.contains("lambert conic conformal") {
        Some(ExpectedMethod::LambertConformalConic)
    } else if norm.contains("albers") {
        Some(ExpectedMethod::Albers)
    } else if norm.contains("polar stereographic") {
        Some(ExpectedMethod::PolarStereographic)
    } else if norm.contains("oblique stereographic") || norm == "double stereographic" {
        Some(ExpectedMethod::ObliqueStereographic)
    } else if norm.contains("lambert azimuthal equal area") {
        Some(ExpectedMethod::Laea)
    } else if norm.contains("sinusoidal") {
        Some(ExpectedMethod::Sinusoidal)
    } else if norm.contains("cylindrical equal area") || norm == "behrmann" {
        Some(ExpectedMethod::CylindricalEqualArea)
    } else if norm.contains("equal earth") {
        Some(ExpectedMethod::EqualEarth)
    } else if norm.contains("mollweide") || norm == "moll" {
        Some(ExpectedMethod::Mollweide)
    } else if norm.contains("equirectangular")
        || norm.contains("equidistant cylindrical")
        || norm.contains("plate carree")
    {
        Some(ExpectedMethod::Equirectangular)
    } else if norm.contains("krovak") && !norm.contains("modified") {
        Some(ExpectedMethod::Krovak)
    } else if norm.contains("geostationary") {
        Some(ExpectedMethod::Geostationary)
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// WKT1 / WKT2 lightweight recursive-descent node parser
// ---------------------------------------------------------------------------

/// Maximum WKT node nesting depth accepted by the parser.
pub const MAX_WKT_DEPTH: usize = 64;
/// Maximum total WKT input length in bytes accepted by the parser (256 KiB).
///
/// Real-world WKT2 definitions (including `BOUNDCRS` wrappers) are a few tens of kilobytes at
/// most; larger inputs are rejected up front with [`WktLimit::Bytes`] before any parsing.
pub const MAX_WKT_BYTES: usize = 256 * 1024;
/// Maximum total number of WKT nodes and arguments (summed over the whole tree).
pub const MAX_WKT_ITEMS: usize = 16_384;
/// Maximum number of arguments (siblings) inside a single WKT node.
pub const MAX_WKT_NODE_ARGS: usize = 1_024;

/// Resource budget exceeded while parsing WKT. See [`CrsError::WktLimitExceeded`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum WktLimit {
    /// Input exceeds [`MAX_WKT_BYTES`].
    Bytes,
    /// Node nesting exceeds [`MAX_WKT_DEPTH`].
    Depth,
    /// Total node/argument count exceeds [`MAX_WKT_ITEMS`].
    Items,
    /// A single node has more than [`MAX_WKT_NODE_ARGS`] arguments.
    NodeArgs,
}

impl WktLimit {
    /// The configured maximum for this limit.
    pub const fn max(self) -> usize {
        match self {
            Self::Bytes => MAX_WKT_BYTES,
            Self::Depth => MAX_WKT_DEPTH,
            Self::Items => MAX_WKT_ITEMS,
            Self::NodeArgs => MAX_WKT_NODE_ARGS,
        }
    }
}

impl std::fmt::Display for WktLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let what = match self {
            Self::Bytes => "input size in bytes",
            Self::Depth => "nesting depth",
            Self::Items => "total node/argument count",
            Self::NodeArgs => "arguments per node",
        };
        write!(f, "WKT {what} exceeds limit of {}", self.max())
    }
}

/// Internal typed WKT parse failure.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum WktParseError {
    /// A resource budget was exceeded.
    Limit(WktLimit),
    /// Syntax or semantic error with a human-readable reason.
    Invalid(String),
}

impl std::fmt::Display for WktParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Limit(l) => l.fmt(f),
            Self::Invalid(s) => f.write_str(s),
        }
    }
}

impl From<String> for WktParseError {
    fn from(reason: String) -> Self {
        Self::Invalid(reason)
    }
}

impl WktParseError {
    /// The public error for this failure on `input`.
    pub(crate) fn into_crs_error(self, input: &str) -> CrsError {
        match self {
            Self::Limit(limit) => CrsError::WktLimitExceeded { limit },
            Self::Invalid(reason) => CrsError::Invalid {
                input: crate::parse::truncate_for_error(input),
                reason,
            },
        }
    }
}

type PResult<T> = Result<T, WktParseError>;

fn malformed<T>() -> PResult<T> {
    Err(WktParseError::Invalid(
        "malformed or incomplete WKT node".to_string(),
    ))
}

#[derive(Debug)]
pub(crate) struct WktNode<'a> {
    keyword: &'a str,
    args: Vec<WktArg<'a>>,
}

#[derive(Debug)]
enum WktArg<'a> {
    Str(String),
    Atom(&'a str),
    Node(WktNode<'a>),
}

impl<'a> WktNode<'a> {
    pub(crate) fn keyword(&self) -> &'a str {
        self.keyword
    }

    fn first_str(&self) -> Option<&str> {
        self.args.first().and_then(|a| match a {
            WktArg::Str(s) => Some(s.as_str()),
            _ => None,
        })
    }

    fn arg_f64(&self, idx: usize) -> Option<f64> {
        self.args.get(idx).and_then(|a| match a {
            WktArg::Atom(s) => s.parse::<f64>().ok().filter(|v| v.is_finite()),
            _ => None,
        })
    }

    fn towgs84_params(&self, require_finite: bool) -> PResult<Option<[f64; 7]>> {
        let invalid = || WktParseError::Invalid("TOWGS84 requires 3 or 7 finite parameters".into());
        if !matches!(self.args.len(), 3 | 7) {
            return Err(invalid());
        }
        let mut params = [0.0; 7];
        for (arg, param) in self.args.iter().zip(&mut params) {
            let WktArg::Atom(raw) = arg else {
                return Err(invalid());
            };
            *param = raw.parse().map_err(|_| invalid())?;
        }
        if params.into_iter().all(f64::is_finite) {
            Ok(Some(params))
        } else if require_finite {
            Err(invalid())
        } else {
            Ok(None)
        }
    }

    /// Conversion factor of a unit node: accepts quoted or unquoted numerics, matching
    /// [`validate_unit_factors`], so a quoted factor is never silently treated as absent.
    fn unit_factor(&self) -> Option<f64> {
        self.args
            .get(1)
            .and_then(|a| match a {
                WktArg::Atom(s) => s.trim().parse::<f64>().ok(),
                WktArg::Str(s) => s.trim().parse::<f64>().ok(),
                WktArg::Node(_) => None,
            })
            .filter(|v| v.is_finite())
    }

    fn children(&self) -> impl Iterator<Item = &WktNode<'a>> + Clone {
        self.args.iter().filter_map(|a| match a {
            WktArg::Node(n) => Some(n),
            _ => None,
        })
    }

    fn find_child(&self, keywords: &[&str]) -> Option<&WktNode<'a>> {
        self.children()
            .find(|n| keywords.iter().any(|kw| n.keyword.eq_ignore_ascii_case(kw)))
    }

    fn axis_direction(&self) -> PResult<&str> {
        match self.args.get(1) {
            Some(WktArg::Atom(s)) => Ok(*s),
            Some(WktArg::Str(s)) => Ok(s.trim()),
            _ => Err("missing AXIS direction".to_string().into()),
        }
    }

    // The model normalizes east/north order but has no general axis sign transform.
    // Check before discarding AXIS nodes, including on authority-backed paths.
    fn validate_axes(&self, claims: &mut CrsClaims, proj: &DeclaredProjection) -> PResult<()> {
        let mut axes = self
            .children()
            .filter(|c| c.keyword.eq_ignore_ascii_case("AXIS"))
            .peekable();
        if axes.peek().is_none() {
            return Ok(());
        }
        let model = claims.epsg.and_then(|code| CrsModel::from_epsg(code).ok());
        let projection = model.as_ref().map(CrsModel::projection);
        // GDAL WKT1 omits the meridians distinguishing the two southward
        // axes at the north pole. South-polar NORTH axes already pass below.
        let north_polar = match projection {
            Some(Projection::PolarStereographic(p)) => !p.south,
            Some(Projection::Laea(p)) => p.pole == 1,
            None => match proj.method.as_deref().and_then(classify_projection_method) {
                Some(ExpectedMethod::PolarStereographic) => {
                    proj.lat0_deg.is_some_and(|lat| lat > 0.0)
                }
                Some(ExpectedMethod::Laea) => {
                    proj.lat0_deg.is_some_and(|lat| (lat - 90.0).abs() < 1e-10)
                }
                _ => false,
            },
            _ => false,
        };
        let polar_pair = north_polar
            && self.keyword.eq_ignore_ascii_case("PROJCS")
            && axes
                .clone()
                .take(2)
                .map(|axis| {
                    axis.axis_direction()
                        .is_ok_and(|d| d.eq_ignore_ascii_case("south"))
                })
                .eq([true, true]);
        let method_epsg = self
            .find_child(&["CONVERSION"])
            .and_then(|conv| conv.find_child(&["METHOD"]))
            .and_then(Self::epsg_code)
            .map(u32::from);
        for (i, axis) in axes.enumerate() {
            if polar_pair && i < 2 {
                continue;
            }
            claims.validate_axis_direction(
                projection,
                method_epsg,
                i,
                axis.axis_direction()?,
                axis.find_child(&["MERIDIAN"]).is_some(),
            )?;
        }
        Ok(())
    }

    fn authority_code(&self, authority: &str, exclude_inner: bool) -> Option<u16> {
        let mut last = None;
        for child in self.children() {
            if child.keyword.eq_ignore_ascii_case("AUTHORITY")
                || child.keyword.eq_ignore_ascii_case("ID")
            {
                let Some(auth) = child.first_str() else {
                    continue;
                };
                if !auth.eq_ignore_ascii_case(authority) {
                    continue;
                }
                let code = match child.args.get(1) {
                    Some(WktArg::Str(s)) => s.trim().parse::<u16>().ok(),
                    Some(WktArg::Atom(s)) => s.trim().parse::<u16>().ok(),
                    _ => None,
                };
                let is_crs_root = is_crs_root_keyword(self.keyword);
                if let Some(c) = code.filter(|&c| {
                    c > 0 && (!exclude_inner || !is_inner_epsg_component(c, is_crs_root))
                }) {
                    last = Some(c);
                }
            }
        }
        last
    }

    fn projection_method_name(&self) -> PResult<Option<String>> {
        CrsClaims::validate_method_epsg(self.epsg_code().map(u32::from))?;
        Ok(self.first_str().map(str::to_owned))
    }

    fn epsg_code(&self) -> Option<u16> {
        self.authority_code("EPSG", false)
    }

    pub(crate) fn top_level_epsg_code(&self) -> Option<u16> {
        self.authority_code("EPSG", true)
    }

    pub(crate) fn top_level_esri_code(&self) -> Option<u16> {
        self.authority_code("ESRI", true)
    }
}

/// Extract geostationary scan sweep axis from a WKT projection/method name
/// (e.g. `"Geostationary Satellite (Sweep X)"` or `"Geostationary_Satellite (Sweep Y)"`).
fn sweep_from_method_name(name: &str) -> Option<SweepAxis> {
    let norm = normalize_label(name);
    if norm.contains("sweep x") {
        Some(SweepAxis::X)
    } else if norm.contains("sweep y") {
        Some(SweepAxis::Y)
    } else {
        None
    }
}

#[derive(Debug, Default, Clone)]
struct Proj4ExtensionHints {
    proj: Option<String>,
    sweep: Option<SweepAxis>,
    h_m: Option<f64>,
    lon0_deg: Option<f64>,
    x0_m: Option<f64>,
    y0_m: Option<f64>,
}

/// Inspect `EXTENSION["PROJ4", "..."]` children of a WKT1 `PROJCS` node for geostationary
/// parameters that WKT1 lacks standard parameter names for (notably `+sweep=x|y`), and
/// cross-check `+proj`, `+h`, `+lon_0`, `+x_0`, `+y_0` for contradictions.
fn parse_proj4_extension(root: &WktNode<'_>) -> Result<Proj4ExtensionHints, String> {
    let mut hints = Proj4ExtensionHints::default();
    let set_num = |slot: &mut Option<f64>,
                   key: &str,
                   val: &str,
                   diff: fn(f64, f64) -> f64,
                   tol: f64|
     -> Result<(), String> {
        let v = val
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| format!("invalid '+{key}={val}' in EXTENSION[\"PROJ4\"]"))?;
        if let Some(prev) = *slot
            && diff(prev, v) > tol
        {
            return Err(format!(
                "conflicting +{key} parameters in EXTENSION[\"PROJ4\"]"
            ));
        }
        *slot = Some(v);
        Ok(())
    };
    let abs_diff = |a: f64, b: f64| (a - b).abs();

    for child in root.children() {
        if !child.keyword.eq_ignore_ascii_case("EXTENSION")
            || !child
                .first_str()
                .is_some_and(|n| n.eq_ignore_ascii_case("PROJ4"))
        {
            continue;
        }
        let Some(WktArg::Str(proj4)) = child.args.get(1) else {
            continue;
        };
        let lower = proj4.to_ascii_lowercase();
        for tok in crate::parse::iter_proj_tokens(&lower) {
            let Some((key, val)) = tok.split_once('=') else {
                continue;
            };
            match key {
                "axis" if val.contains(['w', 's']) => {
                    return Err(format!("unsupported +axis={val} in PROJ4 extension"));
                }
                "proj" => {
                    if hints.proj.as_deref().is_some_and(|prev| prev != val) {
                        return Err(
                            "conflicting +proj parameters in EXTENSION[\"PROJ4\"]".to_string()
                        );
                    }
                    hints.proj = Some(val.to_string());
                }
                "sweep" => {
                    let parsed = crate::parse::parse_proj_sweep(val).ok_or_else(|| {
                        format!(
                            "unsupported '+sweep={val}' in EXTENSION[\"PROJ4\"] (expected 'x' or 'y')"
                        )
                    })?;
                    if hints.sweep.is_some_and(|prev| prev != parsed) {
                        return Err(
                            "conflicting +sweep parameters in EXTENSION[\"PROJ4\"]".to_string()
                        );
                    }
                    hints.sweep = Some(parsed);
                }
                "h" => set_num(&mut hints.h_m, "h", val, abs_diff, 1.0)?,
                "lon_0" => set_num(&mut hints.lon0_deg, "lon_0", val, angular_diff_deg, 1e-3)?,
                "x_0" => set_num(&mut hints.x0_m, "x_0", val, abs_diff, 1.0)?,
                "y_0" => set_num(&mut hints.y0_m, "y_0", val, abs_diff, 1.0)?,
                _ => {}
            }
        }
    }
    Ok(hints)
}

/// Parse ESRI Geostationary `PARAMETER["Option", 0|1]` (`0` => sweep Y, `1` => sweep X).
fn parse_esri_geostationary_option(root: &WktNode<'_>) -> Result<Option<SweepAxis>, String> {
    let mut opt_sweep: Option<SweepAxis> = None;
    let check_param = |child: &WktNode<'_>,
                       opt_sweep: &mut Option<SweepAxis>|
     -> Result<(), String> {
        if !child.keyword.eq_ignore_ascii_case("PARAMETER") {
            return Ok(());
        }
        let Some(name) = child.first_str() else {
            return Ok(());
        };
        if normalize_label(name) != "option" {
            return Ok(());
        }
        let Some(raw) = child.arg_f64(1) else {
            return Err("invalid non-numeric Geostationary Option parameter".to_string());
        };
        let parsed = if raw.abs() < 1e-9 {
            SweepAxis::Y
        } else if (raw - 1.0).abs() < 1e-9 {
            SweepAxis::X
        } else {
            return Err(format!(
                "unsupported ESRI Geostationary Option={raw} (expected 0 for sweep=y or 1 for sweep=x)"
            ));
        };
        if let Some(prev) = *opt_sweep
            && prev != parsed
        {
            return Err("conflicting Geostationary Option parameters".to_string());
        }
        *opt_sweep = Some(parsed);
        Ok(())
    };
    for child in root.children() {
        check_param(child, &mut opt_sweep)?;
    }
    if let Some(conv) = root.find_child(&["CONVERSION"]) {
        for child in conv.children() {
            check_param(child, &mut opt_sweep)?;
        }
    }
    Ok(opt_sweep)
}

fn check_wgs84_towgs84_and_pm(datum: &DeclaredDatum, reason: &str) -> Result<(), String> {
    if let Some(t) = datum.towgs84 {
        let [dx, dy, dz, rx, ry, rz, ds] = t;
        if towgs84_translation_is_large(&t) {
            return Err(format!(
                "non-zero TOWGS84[{dx}, {dy}, {dz}] datum shift {reason}"
            ));
        }
        if towgs84_rotation_is_nonzero(&t) {
            return Err(format!(
                "non-zero TOWGS84 rotation/scale [{rx}, {ry}, {rz}, {ds}] {reason}"
            ));
        }
    }
    if let Some(pm_deg) = datum.prime_meridian_deg
        && pm_deg.abs() > 1e-4
    {
        return Err(format!("non-Greenwich prime meridian ({pm_deg}°) {reason}"));
    }
    Ok(())
}

/// Validate that an authority-free WKT projected CRS (such as Mollweide or Geostationary)
/// uses a WGS84-compatible ellipsoid/datum with no non-zero 7-parameter `TOWGS84` shift
/// and a Greenwich prime meridian.
fn validate_wgs84_compatible_wkt_params(
    declared: &DeclaredCrs,
    proj_label: &str,
) -> Result<Ellipsoid, String> {
    let params = &declared.datum;
    // Resolve ellipsoid (WGS84/GRS80 or Earth-radius sphere).
    let is_sphere = matches!(params.ellipsoid, Some((_, rf)) if rf == 0.0);
    let ellip = match params.ellipsoid {
        Some((a, rf)) => {
            Ellipsoid::resolve_wgs84_or_sphere(a, rf, &format!("{proj_label} projection"))?
        }
        None => Ellipsoid::WGS84,
    };

    // Validate positive datum compatibility with WGS84: any named datum must be recognized as
    // WGS84-compatible, except explicit `"unknown"`/`"unnamed"` datums (or GDAL's writer-generated
    // `"Unknown based on WGS 84 ellipsoid"` / `"Unknown based on GRS 1980 ellipsoid"`) whose
    // ellipsoid has already been verified above as WGS84/GRS80 or an Earth-radius sphere.
    if let Some(ref datum_name) = params.name {
        let norm = normalize_label(datum_name);
        let allow_unknown_compatible = matches!(
            norm.as_str(),
            "unknown"
                | "unnamed"
                | ""
                | "unknown based on wgs 84 ellipsoid"
                | "unknown based on wgs84 ellipsoid"
                | "unknown based on grs 1980 ellipsoid"
                | "unknown based on grs80 ellipsoid"
        ) && (is_sphere || params.ellipsoid.is_some());
        if !allow_unknown_compatible {
            match classify_datum_name(datum_name) {
                Some(declared_datum) if declared_datum.matches(ExpectedDatum::Wgs84Like) => {}
                Some(declared_datum) => {
                    return Err(format!(
                        "unsupported non-WGS84 datum '{}' ({}) for {proj_label} projection",
                        datum_name,
                        declared_datum.label()
                    ));
                }
                None => {
                    return Err(format!(
                        "unrecognized datum '{}' cannot be treated as WGS84 for {proj_label} projection",
                        datum_name
                    ));
                }
            }
        }
    }
    if let Some(datum_epsg) = params.epsg {
        let wgs84_like = u16::try_from(datum_epsg).is_ok_and(|code| {
            classify_datum_epsg(code).is_some_and(|d| d.matches(ExpectedDatum::Wgs84Like))
                || crate::epsg_table::WGS84_LIKE_DATUM
                    .binary_search(&code)
                    .is_ok()
        });
        if !wgs84_like {
            return Err(format!(
                "unsupported non-WGS84 datum EPSG:{datum_epsg} for {proj_label} projection"
            ));
        }
    }
    if let Some(base_geog) = declared.projection().and_then(|p| p.base_geog_epsg)
        && !declared_base_geog_datum(base_geog).is_some_and(|d| d.matches(ExpectedDatum::Wgs84Like))
    {
        return Err(format!(
            "unsupported base geographic CRS EPSG:{base_geog} for {proj_label} projection"
        ));
    }
    check_wgs84_towgs84_and_pm(params, &format!("for {proj_label} projection"))?;

    Ok(ellip)
}

/// Construct a [`CrsModel`] directly from a parsed WKT node for projection methods
/// that commonly appear without an EPSG authority code (such as `PROJECTION["Mollweide"]`
/// / `METHOD["Mollweide"]` and `PROJECTION["Geostationary_Satellite"]` /
/// `METHOD["Geostationary Satellite (Sweep X|Y)"]` in GDAL's `ESRI PE String` or WKT1/WKT2).
///
/// Returns `Ok(None)` if the WKT is not a supported authority-free projection method,
/// `Err(reason)` if it is a recognized method (e.g. Mollweide or Geostationary) with invalid or
/// unsupported datum/ellipsoid/prime-meridian/unit/sweep parameters.
pub(crate) fn model_from_wkt_node(
    root: &WktNode<'_>,
    declared: &DeclaredCrs,
) -> PResult<Option<(CrsModel, Option<u32>)>> {
    let Some(params) = declared.projection() else {
        return Ok(None);
    };
    let Some(method_name) = params.method.as_deref() else {
        return Ok(None);
    };
    match classify_projection_method(method_name) {
        Some(ExpectedMethod::Mollweide) => {
            let ellip = validate_wgs84_compatible_wkt_params(declared, "Mollweide")?;

            let unit = params.linear_unit_m.unwrap_or(1.0);
            if !unit.is_finite() || unit <= 0.0 {
                return Err(format!("invalid linear unit ({unit} m)").into());
            }

            let lon0 = params.lon0_deg.unwrap_or(0.0);
            let fe_m = params.false_easting_m.unwrap_or(0.0);
            let fn_m = params.false_northing_m.unwrap_or(0.0);
            if !lon0.is_finite() || !fe_m.is_finite() || !fn_m.is_finite() {
                return Err("non-finite Mollweide projection parameter"
                    .to_string()
                    .into());
            }

            Ok(Some(crate::crs::build_mollweide_from_metres(
                ellip, lon0, fe_m, fn_m, unit,
            )))
        }
        Some(ExpectedMethod::Geostationary) => {
            let ellip = validate_wgs84_compatible_wkt_params(declared, "Geostationary")?;
            let ext = parse_proj4_extension(root)?;
            if let Some(ref ext_proj) = ext.proj
                && ext_proj != "geos"
            {
                return Err(format!(
                    "conflicting '+proj={ext_proj}' in EXTENSION[\"PROJ4\"] for Geostationary projection"
                )
                .into());
            }
            let option_sweep = parse_esri_geostationary_option(root)?;

            let method_sweep = sweep_from_method_name(method_name);
            let mut sweep_opt = method_sweep;
            for (source, candidate) in [
                ("EXTENSION[\"PROJ4\"]", ext.sweep),
                ("PARAMETER[\"Option\"]", option_sweep),
            ] {
                if let Some(cand) = candidate {
                    if let Some(prev) = sweep_opt
                        && prev != cand
                    {
                        return Err(format!(
                            "conflicting sweep axis ({prev:?}) and {source} ({cand:?}) for Geostationary projection"
                        ).into());
                    }
                    sweep_opt = Some(cand);
                }
            }
            let sweep = sweep_opt.unwrap_or(SweepAxis::Y);

            if let (Some(wh), Some(eh)) = (params.satellite_height_m, ext.h_m)
                && (wh - eh).abs() > 1.0
            {
                return Err(format!(
                    "conflicting satellite_height ({wh} m) and EXTENSION[\"PROJ4\"] +h={eh}"
                )
                .into());
            }
            if let (Some(wlon), Some(elon)) = (params.lon0_deg, ext.lon0_deg)
                && angular_diff_deg(wlon, elon) > 1e-3
            {
                return Err(format!(
                    "conflicting central meridian ({wlon}°) and EXTENSION[\"PROJ4\"] +lon_0={elon}"
                )
                .into());
            }
            if let (Some(wfe), Some(efe)) = (params.false_easting_m, ext.x0_m)
                && (wfe - efe).abs() > 1.0
            {
                return Err(format!(
                    "conflicting false_easting ({wfe} m) and EXTENSION[\"PROJ4\"] +x_0={efe}"
                )
                .into());
            }
            if let (Some(wfn), Some(efn)) = (params.false_northing_m, ext.y0_m)
                && (wfn - efn).abs() > 1.0
            {
                return Err(format!(
                    "conflicting false_northing ({wfn} m) and EXTENSION[\"PROJ4\"] +y_0={efn}"
                )
                .into());
            }

            let h = params.satellite_height_m.or(ext.h_m).ok_or_else(|| {
                WktParseError::Invalid(
                    "missing satellite_height parameter for Geostationary projection".to_string(),
                )
            })?;
            if !h.is_finite() || h <= 0.0 {
                return Err(format!(
                    "invalid satellite_height ({h} m) for Geostationary projection (must be finite and > 0)"
                ).into());
            }

            let unit = params.linear_unit_m.unwrap_or(1.0);
            if !unit.is_finite() || unit <= 0.0 {
                return Err(format!("invalid linear unit ({unit} m)").into());
            }

            let lon0 = params.lon0_deg.or(ext.lon0_deg).unwrap_or(0.0);
            let fe_m = params.false_easting_m.or(ext.x0_m).unwrap_or(0.0);
            let fn_m = params.false_northing_m.or(ext.y0_m).unwrap_or(0.0);
            if !lon0.is_finite() || !fe_m.is_finite() || !fn_m.is_finite() {
                return Err("non-finite Geostationary projection parameter"
                    .to_string()
                    .into());
            }

            Ok(Some(crate::crs::build_geostationary_from_metres(
                ellip, h, lon0, sweep, fe_m, fn_m, unit,
            )))
        }
        _ => Ok(None),
    }
}

fn is_crs_root_keyword(kw: &str) -> bool {
    kw.eq_ignore_ascii_case("GEOGCS")
        || kw.eq_ignore_ascii_case("GEOGCRS")
        || kw.eq_ignore_ascii_case("GEOGRAPHICCRS")
        || kw.eq_ignore_ascii_case("GEODCRS")
        || kw.eq_ignore_ascii_case("GEODETICCRS")
        || kw.eq_ignore_ascii_case("PROJCS")
        || kw.eq_ignore_ascii_case("PROJCRS")
        || kw.eq_ignore_ascii_case("PROJECTEDCRS")
        || kw.eq_ignore_ascii_case("BOUNDCRS")
        || kw.eq_ignore_ascii_case("COMPOUNDCRS")
        || kw.eq_ignore_ascii_case("COMPD_CS")
}

fn is_inner_epsg_component(code: u16, is_crs_root: bool) -> bool {
    // Reject inner-only unit/ellipsoid/datum/prime-meridian codes if passed as a bare fragment
    // (6326=WGS84 datum, 7030=WGS84 ellip, 8901=Greenwich, 9001=metre, 9002=foot,
    // 9003=US survey foot, 9102=degree, 9122=degree).
    //
    // EPSG codes are scoped by entity type: 9003 is also the Geographic 2D CRS "IGS97", so
    // allow 9003 when attached to a top-level CRS node while still rejecting bare UNIT[...].
    if code == 9003 {
        return !is_crs_root;
    }
    matches!(code, 6326 | 7030 | 8901 | 9001 | 9002 | 9102 | 9122)
}

struct WktParser<'a> {
    src: &'a str,
    bytes: &'a [u8],
    pos: usize,
    items: usize,
}

impl<'a> WktParser<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            src,
            bytes: src.as_bytes(),
            pos: 0,
            items: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn bump_items(&mut self) -> PResult<()> {
        self.items += 1;
        if self.items > MAX_WKT_ITEMS {
            return Err(WktParseError::Limit(WktLimit::Items));
        }
        Ok(())
    }

    fn parse_node(&mut self, depth: usize) -> PResult<WktNode<'a>> {
        if depth > MAX_WKT_DEPTH {
            return Err(WktParseError::Limit(WktLimit::Depth));
        }
        self.bump_items()?;
        self.skip_ws();
        let kw_start = self.pos;
        while self.pos < self.bytes.len()
            && (self.bytes[self.pos].is_ascii_alphanumeric() || self.bytes[self.pos] == b'_')
        {
            self.pos += 1;
        }
        if self.pos == kw_start {
            return malformed();
        }
        let Some(keyword) = self.src.get(kw_start..self.pos) else {
            return malformed();
        };
        self.skip_ws();
        let close = match self.bytes.get(self.pos).copied() {
            Some(b'[') => b']',
            Some(b'(') => b')',
            _ => return malformed(),
        };
        self.pos += 1;

        let mut args = Vec::new();
        self.skip_ws();
        if self.pos >= self.bytes.len() {
            return malformed();
        }
        if self.bytes[self.pos] == close {
            self.pos += 1;
        } else {
            loop {
                if args.len() >= MAX_WKT_NODE_ARGS {
                    return Err(WktParseError::Limit(WktLimit::NodeArgs));
                }
                let arg = self.parse_arg(depth + 1)?;
                args.push(arg);
                self.skip_ws();
                match self.bytes.get(self.pos).copied() {
                    Some(b',') => {
                        self.pos += 1;
                    }
                    Some(b) if b == close => {
                        self.pos += 1;
                        break;
                    }
                    _ => return malformed(),
                }
            }
        }

        Ok(WktNode { keyword, args })
    }

    fn parse_arg(&mut self, depth: usize) -> PResult<WktArg<'a>> {
        self.skip_ws();
        let Some(b) = self.bytes.get(self.pos).copied() else {
            return malformed();
        };
        if b == b'"' {
            self.bump_items()?;
            return self
                .parse_quoted_string()
                .map(WktArg::Str)
                .map_or_else(malformed, Ok);
        }

        // Look ahead to distinguish child node `IDENT[` / `IDENT(` from bare atom.
        let saved = self.pos;
        let mut scan = self.pos;
        while scan < self.bytes.len()
            && (self.bytes[scan].is_ascii_alphanumeric() || self.bytes[scan] == b'_')
        {
            scan += 1;
        }
        if scan > self.pos {
            let mut ws = scan;
            while ws < self.bytes.len() && self.bytes[ws].is_ascii_whitespace() {
                ws += 1;
            }
            if matches!(self.bytes.get(ws), Some(b'[' | b'(')) {
                return self.parse_node(depth).map(WktArg::Node);
            }
        }

        self.bump_items()?;
        self.pos = saved;
        let start = self.pos;
        while self.pos < self.bytes.len() && !matches!(self.bytes[self.pos], b',' | b']' | b')') {
            if matches!(self.bytes[self.pos], b'[' | b'(' | b'"') {
                return malformed();
            }
            self.pos += 1;
        }
        let Some(atom) = self.src.get(start..self.pos).map(str::trim) else {
            return malformed();
        };
        if atom.is_empty() {
            return malformed();
        }
        Ok(WktArg::Atom(atom))
    }

    fn parse_quoted_string(&mut self) -> Option<String> {
        if self.bytes.get(self.pos) != Some(&b'"') {
            return None;
        }
        self.pos += 1;
        let mut out = String::new();
        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            if b == b'"' {
                // WKT2 escaped quote `""`
                if self.bytes.get(self.pos + 1) == Some(&b'"') {
                    out.push('"');
                    self.pos += 2;
                    continue;
                }
                self.pos += 1;
                return Some(out);
            }
            if b == b'\\' && self.pos + 1 < self.bytes.len() {
                let next_ch = self.src.get(self.pos + 1..)?.chars().next()?;
                out.push(next_ch);
                self.pos += 1 + next_ch.len_utf8();
                continue;
            }
            let ch = self.src.get(self.pos..)?.chars().next()?;
            out.push(ch);
            self.pos += ch.len_utf8();
        }
        None
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum WktRootKind {
    Projected,
    Geographic,
    /// WKT2 `GEODCRS` / `GEODETICCRS`: geographic when ellipsoidal (or no `CS` is present),
    /// geocentric (not a horizontal 2D CRS) when `CS[Cartesian,...]` / `CS[spherical,...]`.
    Geodetic,
    /// Syntactically valid WKT CRS root that is not a standalone horizontal CRS
    /// (vertical, geocentric, compound, bound, engineering, local, fitted, parametric, time).
    OtherCrs,
}

fn classify_wkt_root_keyword(kw: &str) -> Option<WktRootKind> {
    if kw.eq_ignore_ascii_case("PROJCS")
        || kw.eq_ignore_ascii_case("PROJCRS")
        || kw.eq_ignore_ascii_case("PROJECTEDCRS")
    {
        Some(WktRootKind::Projected)
    } else if kw.eq_ignore_ascii_case("GEOGCS")
        || kw.eq_ignore_ascii_case("GEOGCRS")
        || kw.eq_ignore_ascii_case("GEOGRAPHICCRS")
    {
        Some(WktRootKind::Geographic)
    } else if kw.eq_ignore_ascii_case("GEODCRS") || kw.eq_ignore_ascii_case("GEODETICCRS") {
        Some(WktRootKind::Geodetic)
    } else if [
        // WKT1
        "GEOCCS",
        "VERT_CS",
        "COMPD_CS",
        "LOCAL_CS",
        "FITTED_CS",
        // WKT2 (ISO 19162:2015 / 2019)
        "VERTCRS",
        "VERTICALCRS",
        "COMPOUNDCRS",
        "BOUNDCRS",
        "ENGCRS",
        "ENGINEERINGCRS",
        "PARAMETRICCRS",
        "TIMECRS",
    ]
    .iter()
    .any(|&v| kw.eq_ignore_ascii_case(v))
    {
        Some(WktRootKind::OtherCrs)
    } else {
        None
    }
}

fn cs_is_ellipsoidal(cs: &WktNode<'_>) -> bool {
    let is_ellip = match cs.args.first() {
        Some(WktArg::Atom(s)) => s.eq_ignore_ascii_case("ellipsoidal"),
        Some(WktArg::Str(s)) => s.eq_ignore_ascii_case("ellipsoidal"),
        _ => false,
    };
    let valid_dim = cs.args.get(1).is_some_and(|a| match a {
        WktArg::Atom(s) => matches!(s.trim(), "2" | "3"),
        _ => false,
    });
    is_ellip && valid_dim
}

/// `true` for WKT1/WKT2 unit keywords whose second argument is a conversion factor.
fn is_unit_keyword(kw: &str) -> bool {
    const UNIT_KEYWORDS: &[&str] = &[
        "UNIT",
        "LENGTHUNIT",
        "ANGLEUNIT",
        "SCALEUNIT",
        "TIMEUNIT",
        "TEMPORALUNIT",
        "PARAMETRICUNIT",
    ];
    UNIT_KEYWORDS.iter().any(|&u| kw.eq_ignore_ascii_case(u))
}

/// Reject any unit node whose conversion factor is non-numeric, non-finite, zero, or negative.
///
/// Runs once at parse time so every downstream consumer (EPSG validation, authority-free model
/// building, parameter extraction) can rely on unit factors being finite and `> 0`.
fn validate_unit_factors(node: &WktNode<'_>) -> PResult<()> {
    if is_unit_keyword(node.keyword) {
        let raw = match node.args.get(1) {
            Some(WktArg::Atom(s)) => Some(*s),
            Some(WktArg::Str(s)) => Some(s.as_str()),
            Some(WktArg::Node(_)) => {
                let name = node.first_str().unwrap_or("");
                return Err(WktParseError::Invalid(format!(
                    "invalid {} conversion factor for unit '{name}' (expected a number, found a nested node)",
                    node.keyword
                )));
            }
            None => None,
        };
        if let Some(raw) = raw {
            let factor = raw.trim().parse::<f64>().ok();
            if !factor.is_some_and(|f| f.is_finite() && f > 0.0) {
                let name = node.first_str().unwrap_or("");
                return Err(WktParseError::Invalid(format!(
                    "invalid {} conversion factor '{raw}' for unit '{name}' (must be finite and > 0)",
                    node.keyword
                )));
            }
        }
    }
    for child in node.children() {
        validate_unit_factors(child)?;
    }
    Ok(())
}

/// Parse a WKT1/WKT2 CRS string into a node tree, enforcing [`MAX_WKT_BYTES`],
/// [`MAX_WKT_DEPTH`], [`MAX_WKT_ITEMS`] and [`MAX_WKT_NODE_ARGS`] and validating unit factors.
pub(crate) fn parse_wkt_typed(wkt: &str) -> PResult<WktNode<'_>> {
    if wkt.len() > MAX_WKT_BYTES {
        return Err(WktParseError::Limit(WktLimit::Bytes));
    }
    let mut parser = WktParser::new(wkt);
    let root = parser.parse_node(0)?;
    parser.skip_ws();
    if parser.pos != parser.bytes.len() {
        return Err(WktParseError::Invalid(
            "unexpected trailing characters after WKT root node".to_string(),
        ));
    }
    if classify_wkt_root_keyword(root.keyword).is_none() {
        return Err(WktParseError::Invalid(format!(
            "unsupported or unrecognized WKT root keyword '{}'",
            root.keyword
        )));
    }
    validate_unit_factors(&root)?;
    Ok(root)
}

fn extract_wkt_angular_unit(node: &WktNode<'_>) -> Option<AngularUnit> {
    node.unit_factor()
        .and_then(AngularUnit::from_radians)
        .or_else(|| node.first_str().and_then(AngularUnit::from_name))
}

fn extract_wkt_linear_unit(node: &WktNode<'_>) -> Option<LinearUnit> {
    node.unit_factor()
        .and_then(LinearUnit::new)
        .or_else(|| node.first_str().and_then(LinearUnit::from_name))
}

fn extract_wkt_scale_unit(node: &WktNode<'_>) -> Option<ScaleUnit> {
    node.unit_factor()
        .and_then(ScaleUnit::from_factor)
        .or_else(|| node.first_str().and_then(ScaleUnit::from_name))
}

impl DeclaredCrs {
    fn from_wkt_node(root: &WktNode<'_>) -> PResult<Self> {
        // Parameter extraction tolerates non-finite numbers in authority-free WKT.
        Self::extract_wkt(root, false)
    }

    pub(crate) fn from_wkt_node_for_model(root: &WktNode<'_>) -> PResult<Self> {
        // Resolving a model must never turn an invalid shift into an absent one.
        Self::extract_wkt(root, true)
    }

    fn extract_wkt(root: &WktNode<'_>, for_model: bool) -> PResult<Self> {
        let mut claims = CrsClaims {
            epsg: root.top_level_epsg_code().map(u32::from),
            ..CrsClaims::default()
        };

        let (is_proj, is_geog) = match classify_wkt_root_keyword(root.keyword) {
            Some(WktRootKind::Projected) => (true, false),
            Some(WktRootKind::Geographic) => (false, true),
            Some(WktRootKind::Geodetic) => {
                // In WKT2, GEODCRS/GEODETICCRS is geographic only when ellipsoidal (2D/3D) or CS
                // is omitted; Cartesian/spherical CS denotes a 3D geocentric CRS.
                let is_ellipsoidal = root.find_child(&["CS"]).is_none_or(cs_is_ellipsoidal);
                (false, is_ellipsoidal)
            }
            Some(WktRootKind::OtherCrs) | None => (false, false),
        };
        if !is_proj && !is_geog {
            return Ok(claims.into_declared());
        }
        let mut proj = DeclaredProjection::default();

        // Geographic node: the root itself (GEOGCS/GEOGCRS) or nested GEOGCS/BASEGEOGCRS.
        let geog_node = if is_geog {
            Some(root)
        } else {
            root.find_child(&[
                "GEOGCS",
                "BASEGEOGCRS",
                "BASEGEOGCS",
                "BASEGEODCRS",
                "BASEGEODETICCRS",
            ])
        };

        let mut geog_angle_unit = AngularUnit::DEGREE;

        if let Some(geog) = geog_node {
            if is_proj {
                proj.base_geog_epsg = geog.epsg_code().map(u32::from);
            }
            let declared_geog_unit = geog
                .find_child(&["UNIT", "ANGLEUNIT"])
                .and_then(extract_wkt_angular_unit)
                .or_else(|| {
                    // WKT2: ANGLEUNIT may live on CS[...] or AXIS[...] children.
                    // Prefer any non-degree axis unit if axes disagree, otherwise the first found.
                    let mut found: Option<AngularUnit> = None;
                    for child in geog.children() {
                        if (child.keyword.eq_ignore_ascii_case("CS")
                            || child.keyword.eq_ignore_ascii_case("AXIS"))
                            && let Some(u) = child
                                .find_child(&["ANGLEUNIT"])
                                .and_then(extract_wkt_angular_unit)
                        {
                            if !u.matches_degrees() {
                                return Some(u);
                            }
                            if found.is_none() {
                                found = Some(u);
                            }
                        }
                    }
                    found
                });
            if let Some(u) = declared_geog_unit {
                geog_angle_unit = u;
                if is_geog {
                    claims.meta.geographic_angular_unit_rad = Some(u.radians());
                }
            }
            if let Some(datum) = geog.find_child(&["DATUM", "ENSEMBLE", "TRF"]) {
                if let Some(name) = datum.first_str() {
                    claims.datum.name = Some(name.to_string());
                }
                claims.datum.epsg = datum.epsg_code().map(u32::from);
                if let Some(ellip) = datum.find_child(&["SPHEROID", "ELLIPSOID"]) {
                    if let Some(ename) = ellip.first_str() {
                        claims.datum.ellipsoid_name = Some(ename.to_string());
                    }
                    if let (Some(a), Some(rf)) = (ellip.arg_f64(1), ellip.arg_f64(2)) {
                        let a_unit = ellip
                            .find_child(&["LENGTHUNIT", "UNIT"])
                            .and_then(extract_wkt_linear_unit)
                            .unwrap_or(LinearUnit::METRE);
                        let (a_m, ov) = linear_to_metres_saturating(a, a_unit);
                        if ov {
                            claims.meta.unit_overflow = true;
                        }
                        claims.datum.ellipsoid = Some((a_m, rf));
                    }
                }
                if let Some(tw) = datum.find_child(&["TOWGS84"]) {
                    claims.datum.towgs84 = tw.towgs84_params(for_model || claims.epsg.is_some())?;
                }
            }
            if let Some(pm) = geog.find_child(&["PRIMEM"])
                && let Some(val) = pm.arg_f64(1)
            {
                let pm_unit = if let Some(u) = pm
                    .find_child(&["ANGLEUNIT", "UNIT"])
                    .and_then(extract_wkt_angular_unit)
                {
                    u
                } else {
                    // GDAL and ESRI WKT1 (and unitless WKT2 PRIMEM) emit the Paris meridian in
                    // degrees (2.33722917°) inside grad-based geographic CRSs (EPSG:4807/4810/
                    // 4811/4816/4821/22300/27561..27574/29701/29702). Match PROJ's WKT1Parser:
                    // keep ~2.33722917 as degrees instead of multiplying by 0.9 again, while
                    // still scaling OGC 01-009 grad values (2.5969213) and arbitrary longitudes.
                    let is_paris = pm
                        .first_str()
                        .is_some_and(|n| n.eq_ignore_ascii_case("Paris"))
                        || pm.epsg_code() == Some(8903);
                    if is_paris && geog_angle_unit.is_grad() && (val - 2.337_229_17).abs() < 1e-4 {
                        AngularUnit::DEGREE
                    } else {
                        geog_angle_unit
                    }
                };
                let (pm_deg, ov) = pm_unit.to_degrees_saturating(val);
                if ov {
                    claims.meta.unit_overflow = true;
                }
                claims.datum.prime_meridian_deg = Some(pm_deg);
            }
        }

        if !is_proj {
            root.validate_axes(&mut claims, &proj)?;
            claims.kind = DeclaredKind::Geographic;
            return Ok(claims.into_declared());
        }

        // Projected linear unit: direct UNIT/LENGTHUNIT child of PROJCS/PROJCRS, or AXIS/CS
        // LENGTHUNIT.
        proj.linear_unit_m = root
            .find_child(&["UNIT", "LENGTHUNIT"])
            .and_then(|u| u.unit_factor())
            .or_else(|| {
                root.children()
                    .filter(|c| {
                        c.keyword.eq_ignore_ascii_case("AXIS")
                            || c.keyword.eq_ignore_ascii_case("CS")
                    })
                    .find_map(|c| {
                        c.find_child(&["LENGTHUNIT", "UNIT"])
                            .and_then(|u| u.unit_factor())
                    })
            });

        let crs_unit = proj
            .linear_unit_m
            .and_then(LinearUnit::new)
            .unwrap_or(LinearUnit::METRE);

        // WKT1: direct PROJECTION[...] and PARAMETER[...] children of PROJCS.
        if let Some(p) = root.find_child(&["PROJECTION"]) {
            proj.method = p.projection_method_name()?;
        }
        for child in root.children() {
            if child.keyword.eq_ignore_ascii_case("PARAMETER") {
                apply_wkt_parameter(
                    child,
                    geog_angle_unit,
                    crs_unit,
                    &mut proj,
                    &mut claims.meta,
                );
            }
        }

        // WKT2: CONVERSION[..., METHOD[...], PARAMETER[...], ...]
        if let Some(conv) = root.find_child(&["CONVERSION"]) {
            if let Some(method) = conv.find_child(&["METHOD"]) {
                proj.method = method.projection_method_name()?;
            }
            for child in conv.children() {
                if child.keyword.eq_ignore_ascii_case("PARAMETER") {
                    apply_wkt_parameter(
                        child,
                        AngularUnit::DEGREE,
                        crs_unit,
                        &mut proj,
                        &mut claims.meta,
                    );
                }
            }
        }

        // Behrmann fixes the standard parallel even when ESRI omits it.
        if proj
            .method
            .as_deref()
            .is_some_and(|name| normalize_label(name) == "behrmann")
        {
            proj.std_parallel_1_deg.get_or_insert(30.0);
        }

        root.validate_axes(&mut claims, &proj)?;

        // Geostationary sweep axis from the WKT2 method name, WKT1 EXTENSION["PROJ4", ...], or
        // the ESRI Option parameter.
        let method_sweep = proj.method.as_deref().and_then(sweep_from_method_name);
        let ext_sweep = parse_proj4_extension(root)?.sweep;
        let opt_sweep =
            if proj.method.as_deref().is_some_and(|m| {
                classify_projection_method(m) == Some(ExpectedMethod::Geostationary)
            }) {
                parse_esri_geostationary_option(root)?
            } else {
                None
            };
        proj.sweep_axis = method_sweep.or(ext_sweep).or(opt_sweep);

        claims.kind = DeclaredKind::Projected(proj);
        Ok(claims.into_declared())
    }
}

fn apply_wkt_parameter(
    param: &WktNode<'_>,
    default_angle_unit: AngularUnit,
    default_len_unit: LinearUnit,
    out: &mut DeclaredProjection,
    meta: &mut ClaimsMeta,
) {
    let Some(name) = param.first_str() else {
        return;
    };
    let Some(raw_val) = param.arg_f64(1) else {
        return;
    };
    let norm = normalize_label(name);
    let Some(kind) = classify_parameter_name(&norm) else {
        return;
    };
    let (angle_unit, linear_unit, scale_unit) = match kind {
        ParameterKind::Lon0
        | ParameterKind::Lat0
        | ParameterKind::StdParallel1
        | ParameterKind::StdParallel2
        | ParameterKind::Azimuth
        | ParameterKind::RectifiedGridAngle => {
            let au = param
                .find_child(&["ANGLEUNIT", "UNIT"])
                .and_then(extract_wkt_angular_unit)
                .unwrap_or(default_angle_unit);
            (au, default_len_unit, ScaleUnit::UNITY)
        }
        ParameterKind::ScaleFactor => {
            let su = param
                .find_child(&["SCALEUNIT", "UNIT"])
                .and_then(extract_wkt_scale_unit)
                .unwrap_or(ScaleUnit::UNITY);
            (default_angle_unit, default_len_unit, su)
        }
        ParameterKind::FalseEasting
        | ParameterKind::FalseNorthing
        | ParameterKind::SatelliteHeight => {
            let lu = param
                .find_child(&["LENGTHUNIT", "UNIT"])
                .and_then(extract_wkt_linear_unit)
                .unwrap_or(default_len_unit);
            (default_angle_unit, lu, ScaleUnit::UNITY)
        }
    };
    CrsClaims::apply_parameter(
        out,
        meta,
        kind,
        raw_val,
        angle_unit,
        linear_unit,
        scale_unit,
    );
}

/// String-error shims over the typed API, kept so the validation tests read like the cases
/// they were written as.
#[cfg(test)]
pub(crate) fn validate_wkt_against_epsg(
    wkt: &str,
    code: u32,
    model: &CrsModel,
) -> Result<(), String> {
    DeclaredCrs::from_wkt(wkt)
        .map_err(|e| e.to_string())?
        .validate_against_with(model, &ValidateOptions::new().with_epsg(code))
        .map_err(|e| e.to_string())
}

#[cfg(test)]
pub(crate) fn validate_wkt_against_model(wkt: &str, model: &CrsModel) -> Result<(), String> {
    DeclaredCrs::from_wkt(wkt)
        .map_err(|e| e.to_string())?
        .validate_against(model)
        .map_err(|e| e.to_string())
}

#[cfg(test)]
pub(crate) fn validate_wkt_against_model_with_ellipsoid(
    wkt: &str,
    model: &CrsModel,
    ellipsoid: Option<Ellipsoid>,
) -> Result<(), String> {
    let mut opts = ValidateOptions::new();
    opts.ellipsoid = ellipsoid;
    DeclaredCrs::from_wkt(wkt)
        .map_err(|e| e.to_string())?
        .validate_against_with(model, &opts)
        .map_err(|e| e.to_string())
}

#[cfg(test)]
mod tests;
