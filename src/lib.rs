#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(missing_docs, missing_debug_implementations)]
#![warn(unreachable_pub)]
#![cfg_attr(not(test), warn(clippy::unwrap_used, clippy::expect_used))]

//! Pure-Rust coordinate reference system (CRS) transformations: EPSG lookups, WKT/PROJJSON
//! parsing, closed-form map projections, ellipsoid and geodesic math, Helmert and grid datum
//! shifts, and RPC00B / GCP sensor models. No C, no `libproj`, no `unsafe`.
//!
//! # Conventions
//!
//! - **Units:** angles are always degrees; projected coordinates are in the CRS's
//!   [`LinearUnit`] (metres unless the CRS says otherwise).
//! - **Axis order:** always `(x, y)` / `(lon, lat)`, whatever order the authority declares.
//! - **Failures:** the raw hot-path methods ([`CrsModel::from_lonlat_deg_raw`],
//!   [`CrsModel::to_lonlat_deg_raw`], [`Transformer::points`], [`Transformer::points_soa`]) signal
//!   failure with NaN; everything else returns a [`Result`] with a [`CrsError`] or
//!   [`TransformError`].
//! - **Web Mercator latitude clamping:** [`CrsModel::from_lonlat_deg_raw`] clamps `EPSG:3857`
//!   latitudes to `±85.05112878°` ([`tiles::WEB_MERCATOR_MAX_LAT`]) for tile-matrix use,
//!   whereas [`Transformer::point`], [`Transformer::points`], and [`Transformer::points_soa`] do
//!   **not** clamp and project the open interval `(-90°, +90°)` (returning
//!   [`TransformError::OutsideDestinationDomain`] at `±90°`). Calling both on `lat = 87.0°` in
//!   `EPSG:3857` returns different `y` coordinates.
//!
//! # Where to find things
//!
//! | Operation | Where |
//! |---|---|
//! | Resolve an EPSG code, URI, PROJ string, or WKT | [`CrsModel::from_epsg`], [`CrsModel::from_user_str`], [`CrsModel::from_wkt`], [`epsg_codes`] |
//! | Transform points and boxes between CRSs | [`CrsModel::transformer_to`], [`Transformer`] |
//! | Inspect a CRS | [`CrsModel::projection`], [`CrsModel::datum_bridge`], [`CrsModel::epsg`] |
//! | Raster footprints and longitude wrapping | [`CrsModel::wgs84_bounds`], [`GeoBounds`], [`LonDomain`] |
//! | Validate declared WKT/PROJJSON parameters | [`wkt::DeclaredCrs`] |
//! | Projection parameter structs | [`projections`] |
//! | Datum shift and geoid grids | [`grids`] |
//! | Geodesics and local frames | [`geodesic`] |
//! | RPC00B and GCP sensor models | [`sensor`] |
//! | GeoTIFF GeoKeys | [`geotiff`] |
//! | Web Mercator tiles | [`tiles`] |
//!
//! # Example
//!
//! ```
//! use pure_proj::CrsModel;
//!
//! let mercator = CrsModel::from_epsg(3857)?;
//! assert!(mercator.is_web_mercator());
//! let (x, y) = CrsModel::WGS84
//!     .transformer_to(&mercator)
//!     .point(-122.4194, 37.7749)?;
//! let (lon, lat) = mercator.to_lonlat_deg_raw(x, y);
//! assert!((lon - (-122.4194)).abs() < 1e-6);
//! assert!((lat - 37.7749).abs() < 1e-6);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod affine;
mod claims;
mod crs;
mod datum;
pub(crate) mod edge_bounds;
mod ellipsoid;
mod epsg;
mod epsg_def;
mod epsg_extended;
#[cfg(feature = "epsg-extended")]
mod epsg_extended_table;
mod epsg_table;
mod error;
mod gcp;
pub mod geodesic;
pub mod geotiff;
pub mod grids;
mod local_frame;
mod parse;
mod projection_spec;
#[cfg(feature = "projjson")]
mod projjson;
mod rpc;
pub mod tiles;
mod transform;
mod unit;

pub mod wkt;

#[cfg(test)]
mod table_tests;

/// Compiles and runs the README example.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;

/// Map projection parameter structs (one per [`Projection`] family) and the
/// [`ProjectionSpec`](projections::ProjectionSpec) builder.
///
/// Constructors take angles in degrees and false origins in CRS linear units; the raw
/// `forward` / `inverse` kernels work in radians.
pub mod projections {
    pub use crate::ellipsoid::{
        AlbersEqualArea, CylindricalEqualArea, EqualEarth, Equirectangular, Geostationary,
        HotineObliqueMercator, HotineObliqueMercatorParams, Krovak, KrovakParams,
        LambertAzimuthalEqualArea, LambertConformalConic, Mercator, Mollweide,
        ObliqueStereographic, PolarStereographic, RotatedPole, Sinusoidal, SweepAxis,
        SwissObliqueMercator, TransverseMercator,
    };
    pub use crate::projection_spec::{ProjectionMethod, ProjectionSpec};
}

/// Sensor models: RPC00B rational polynomial coefficients and GCP polynomial warps.
pub mod sensor {
    pub use crate::gcp::{GcpFit, GcpPoly, fit_gcps};
    pub use crate::rpc::{RpcCoeffs, RpcModel};
    pub use pure_proj_sensor::RpcError;
}

pub use affine::Affine2D;
pub use crs::{CrsModel, DatumBridge, GeoBounds, GridFallback, LonDomain, Poles, Projection};
pub use ellipsoid::{Ellipsoid, HelmertTransform};
pub use error::{CrsError, TransformError};
pub use pure_proj_core::{Bounds, InversionPolicy, LonSpan};
pub use transform::{Transformer, Warp};
pub use unit::LinearUnit;

/// Every official EPSG code [`CrsModel::from_epsg`] resolves, in ascending order.
///
/// The legacy non-EPSG Web Mercator alias `900913` is also accepted by
/// [`CrsModel::from_epsg`] (mapping to `EPSG:3857`) and is intentionally omitted from
/// this list.
pub fn epsg_codes() -> impl Iterator<Item = u32> {
    let mut codes: Vec<u16> = [4326, 4979, 3857, 3785, 3395]
        .into_iter()
        .chain(geotiff::WGS84_LIKE_GCS.iter().copied())
        .chain(crs::SPECIAL_EPSG_CODES.iter().copied())
        .chain(26701..=26722)
        .chain(epsg_table::EPSG_TABLE.iter().map(|d| d.code))
        .chain(epsg_extended::codes())
        .collect();
    codes.sort_unstable();
    codes.dedup();
    codes.into_iter().map(u32::from)
}

/// Wrap a finite angle into `[-180, 180]`, preserving both endpoints.
#[inline]
pub(crate) fn wrap_degrees(angle: f64) -> f64 {
    if (-180.0..=180.0).contains(&angle) {
        return angle;
    }
    let w = angle % 360.0;
    if w > 180.0 {
        w - 360.0
    } else if w < -180.0 {
        w + 360.0
    } else {
        w
    }
}

const _: () = {
    const fn assert_error<T: std::error::Error + Send + Sync + 'static>() {}
    assert_error::<CrsError>();
    assert_error::<TransformError>();
    assert_error::<geotiff::GeoKeyError>();
    assert_error::<wkt::CrsMismatch>();

    const fn assert_hash<T: std::hash::Hash>() {}
    assert_hash::<projections::SweepAxis>();
    assert_hash::<geotiff::GeoKeyError>();
};

#[cfg(test)]
mod lon_norm_tests;
