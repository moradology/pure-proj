//! Structured error types: [`CrsError`] for CRS construction and validation, and
//! [`TransformError`] for coordinate transforms.

use crate::grids::DatumCode;
use crate::wkt::{CrsMismatch, WktLimit};

/// Errors raised while constructing, parsing, or validating a CRS.
#[derive(Debug, Clone, PartialEq, thiserror::Error)]
#[non_exhaustive]
pub enum CrsError {
    /// The EPSG code is not in the built-in tables.
    #[cfg_attr(
        feature = "epsg-extended",
        error("EPSG:{code} is not in the supported list")
    )]
    #[cfg_attr(
        not(feature = "epsg-extended"),
        error(
            "EPSG:{code} is not in the supported list (enable the `epsg-extended` feature for 912 additional datum-shifted codes)"
        )
    )]
    UnsupportedEpsg {
        /// The requested EPSG code.
        code: u32,
    },
    /// The CRS (or one of its components) is understood but not supported.
    #[error("unsupported CRS: {reason}")]
    Unsupported {
        /// Why the CRS is unsupported.
        reason: String,
    },
    /// A CRS string (EPSG code, URI, PROJ string, WKT, or PROJJSON) is malformed.
    #[error("invalid CRS '{input}': {reason}")]
    Invalid {
        /// The offending input, truncated to a few hundred characters.
        input: String,
        /// Why it was rejected.
        reason: String,
    },
    /// A WKT input exceeded a parser resource budget (size, depth, or node count).
    #[error("{limit}")]
    WktLimitExceeded {
        /// Which budget was exceeded; [`WktLimit::max`] gives the configured maximum.
        limit: WktLimit,
    },
    /// A linear unit factor was not finite and strictly positive.
    #[error("linear unit must be finite and positive")]
    InvalidUnit,
    /// Shift-grid geometry or sample planes are inconsistent.
    #[error("invalid shift grid: {reason}")]
    InvalidGrid {
        /// Why the grid was rejected.
        reason: &'static str,
    },
    /// RPC00B sensor model coefficients failed validation.
    #[error("invalid RPC model: {reason}")]
    InvalidRpc {
        /// Why the RPC coefficients were rejected.
        reason: &'static str,
    },
    /// Ground control points could not be fitted to a valid affine or polynomial warp.
    #[error("invalid GCP tiepoints: {reason}")]
    InvalidGcp {
        /// Why the GCP fit failed.
        reason: &'static str,
    },
    /// GeoTIFF GeoKeys could not be resolved to a supported CRS.
    #[error(transparent)]
    GeoKey(#[from] crate::geotiff::GeoKeyError),
    /// A shift grid's source datum differs from the datum of the CRS it is attached to.
    #[error("shift grid source datum {grid} does not match the CRS datum {}", crs.map_or_else(|| "(unknown)".to_string(), |c| c.to_string()))]
    DatumMismatch {
        /// Source datum of the grid.
        grid: DatumCode,
        /// Datum of the CRS, when known.
        crs: Option<DatumCode>,
    },
    /// Declared CRS parameters contradict the CRS they were validated against.
    #[error("declared CRS parameters contradict the target CRS: {0}")]
    Mismatch(CrsMismatch),
}

impl From<CrsMismatch> for CrsError {
    fn from(m: CrsMismatch) -> Self {
        Self::Mismatch(m)
    }
}

/// Why a checked point or bounding-box transform failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, thiserror::Error)]
#[non_exhaustive]
pub enum TransformError {
    /// An input coordinate was NaN or infinite.
    #[error("non-finite input coordinate")]
    NonFiniteInput,
    /// A geographic latitude (input or intermediate) was outside `[-90°, +90°]`.
    #[error("latitude outside [-90, 90] degrees")]
    LatitudeOutOfRange,
    /// The source CRS inverse produced a non-finite longitude or latitude.
    #[error("source CRS inverse produced a non-finite coordinate")]
    InverseNotFinite,
    /// The destination projection rejected the point (outside its domain or non-finite output).
    #[error("point outside the destination projection domain")]
    OutsideDestinationDomain,
    /// No sampled bounding-box point transformed to finite coordinates.
    #[error("no sampled bounding-box point transformed to finite values")]
    NoFiniteSamples,
    /// The point lies outside a strict shift grid (see [`crate::GridFallback::Fail`]).
    #[error("point outside the datum shift grid")]
    OutsideShiftGrid,
    /// An iterative inverse did not converge.
    #[error("iterative inverse did not converge")]
    NotConverged,
}
