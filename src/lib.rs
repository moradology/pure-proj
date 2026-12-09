#![forbid(unsafe_code)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![warn(missing_docs, missing_debug_implementations)]
#![warn(unreachable_pub)]
#![cfg_attr(not(test), warn(clippy::unwrap_used, clippy::expect_used))]

//! Pure-Rust coordinate reference system (CRS) transformations: EPSG lookups, WKT/PROJJSON
//! parsing, closed-form map projections, ellipsoid and geodesic math, Helmert datum shifts,
//! and RPC00B / GCP sensor models. No C, no `libproj`, no `unsafe`.
//!
//! # Where to Find Common Operations
//!
//! | Operation | Where to find it |
//! |---|---|
//! | Resolve or validate an EPSG code, URI, or WKT string | [`CrsModel::from_epsg`], [`CrsModel::from_user_str`], [`parse_coord_crs_with_epsg`], [`extract_epsg_from_wkt`], [`validate_wkt_against_epsg`], [`DeclaredCrsParams`] |
//! | Transform between CRSs and WGS84 lon/lat | [`CrsModel::transform_point`], [`CrsModel::from_lonlat_deg`], [`CrsModel::to_lonlat_deg`], [`LonDomain`], [`normalize_geographic_lon`] |
//! | Look up built-in EPSG projection definitions | [`lookup_epsg`], [`EpsgDef`], [`epsg_table`] |
//! | Use closed-form map projections directly | [`TransverseMercator`], [`LambertConformalConic`], [`AlbersEqualArea`], [`PolarStereographic`], [`HotineObliqueMercator`], [`Krovak`] |
//! | Apply ellipsoid & 7-parameter Helmert datum shifts | [`Ellipsoid`], [`HelmertTransform`] |
//! | Solve WGS84 forward & inverse geodesics | [`geodesic_inverse`], [`geodesic_direct`], [`unwrap_lon_near`] |
//! | RPC00B sensor models and GCP polynomial warps | [`sensor`], [`RpcModel`], [`fit_gcps`], [`GcpPoly`] |
//! | Web Mercator helpers | [`mercator`] |
//!
//! # Example
//!
//! ```
//! use pure_proj::CrsModel;
//!
//! let mercator = CrsModel::from_epsg(3857)?;
//! assert!(mercator.is_web_mercator());
//! let (x, y) = CrsModel::Geographic
//!     .transform_point(&mercator, -122.4194, 37.7749)
//!     .expect("valid WGS84 coordinate");
//! let (lon, lat) = mercator.to_lonlat_deg(x, y);
//! assert!((lon - (-122.4194)).abs() < 1e-6);
//! assert!((lat - 37.7749).abs() < 1e-6);
//! # Ok::<(), pure_proj::ProjError>(())
//! ```

mod affine;
/// The [`CrsModel`] enum, EPSG/GeoKeys resolution, point and bbox transforms, and [`ProjError`].
pub mod crs;
pub mod datum;
mod edge_bounds;
pub(crate) mod ellipsoid;
pub mod epsg;
mod epsg_def;
pub mod epsg_extended;
#[cfg(feature = "epsg-extended")]
#[cfg_attr(docsrs, doc(cfg(feature = "epsg-extended")))]
/// Generated datum-shifted EPSG tables (PROJ 9.8.1 / EPSG v12.029) backing [`epsg_extended`].
///
/// Requires the default-on `epsg-extended` feature. Regenerate with
/// `scripts/gen_epsg_table.py --extended-only`; do not edit by hand.
pub mod epsg_extended_table;
/// Generated core projected EPSG table (PROJ 9.8.1 / EPSG v12.029) backing [`lookup_epsg`].
///
/// Regenerate with `scripts/gen_epsg_table.py --core-only`; do not edit by hand.
pub mod epsg_table;
pub(crate) mod gcp;
pub mod geodesic;
mod georef;
mod local_frame;
pub mod mercator;
pub(crate) mod parse;
mod projection_spec;
#[cfg(feature = "projjson")]
#[cfg_attr(docsrs, doc(cfg(feature = "projjson")))]
pub mod projjson;
pub mod rpc;
pub mod shift_grid;
mod vocab;
mod wkt;

/// Sensor models: RPC00B rational polynomial coefficients and GCP polynomial warps.
pub mod sensor {
    pub use crate::gcp::{GcpPolyExt, gcp_crs_to_pixel, gcp_pixel_to_crs, gcp_scaled_for_overview};
    pub use crate::georef::{GcpFit, GcpPoly, RpcCoeffs, fit_gcps};
    pub use crate::rpc::{ElevationSampler, RpcModel};
}

pub use affine::{Affine2D, DEFAULT_SUBPIXEL_TOLERANCE};
pub use georef::{GeoKeys, SHIFTED_GCS, WGS84_LIKE_GCS, is_geographic_epsg};
pub use vocab::{Bounds, Crs, LonSpan, ParseEnumError, Size, ValueRange};

pub use crs::{
    CrsModel, EdgeBoundsAcc, ErrorKind, LonDomain, ProjError, TransformFailure,
    geodetic_datum_epsg, parse_linear_unit_metres, walk_edge_bounds,
};
pub use ellipsoid::{
    AlbersEqualArea, CylindricalEqualArea, Ellipsoid, EqualEarth, Equirectangular, Geostationary,
    HelmertTransform, HotineObliqueMercator, HotineObliqueMercatorParams, Krovak, KrovakParams,
    LambertAzimuthalEqualArea, LambertConformalConic, Mercator, Mollweide, ObliqueStereographic,
    PolarStereographic, RotatedPole, Sinusoidal, SweepAxis, SwissObliqueMercator,
    TransverseMercator,
};
pub use epsg::{EpsgDef, lookup as lookup_epsg};
pub use geodesic::{
    GeodesicDirect, GeodesicInverse, WGS84_A, WGS84_B, WGS84_E2, WGS84_F, geodesic_direct,
    geodesic_inverse, unwrap_lon_near,
};
pub use local_frame::LocalFrame;
pub use mercator::{
    MAX_TILE_ZOOM, ORIGIN_SHIFT, TileCoord, WEB_MERCATOR_MAX_LAT, WEB_MERCATOR_R,
    lonlat_deg_to_mercator_checked, mercator_cos_lat, mercator_to_lonlat_deg,
    mercator_to_lonlat_rad, tile_bounds_3857, tile_bounds_3857_checked, tile_ground_dxy_3857,
};
pub use parse::{extract_epsg_from_wkt, parse_coord_crs_with_epsg};
pub use projection_spec::{ProjectionMethod, ProjectionSpec};
pub use sensor::{
    ElevationSampler, GcpFit, GcpPoly, GcpPolyExt, RpcCoeffs, RpcModel, fit_gcps, gcp_crs_to_pixel,
    gcp_pixel_to_crs, gcp_scaled_for_overview,
};
pub use shift_grid::{
    GeoidGrid, Lattice as GridLattice, ShiftGrid, VerticalDatum, metres_to_degrees,
};
pub use wkt::{
    DeclaredCrsParams, MAX_WKT_BYTES, MAX_WKT_DEPTH, MAX_WKT_ITEMS, MAX_WKT_NODE_ARGS, WktLimit,
    validate_crs_params_against_epsg, validate_crs_params_against_model,
    validate_crs_params_against_model_with_ellipsoid, validate_wkt_against_epsg,
    validate_wkt_against_model, validate_wkt_against_model_with_ellipsoid,
};

/// Symmetric longitude normalisation for geographic (`EPSG:4326` / CRS84) coordinates.
///
/// Accepts finite longitudes within ±2 full turns (`[-720°, +720°]`) and wraps them
/// symmetrically into `[-180°, +180°]` (preserving `-180.0` and `+180.0`). Returns `None`
/// for non-finite or out-of-range values (`|lon| > 720°`), identically in both directions.
#[inline]
pub fn normalize_geographic_lon(lon: f64) -> Option<f64> {
    if !lon.is_finite() || lon.abs() > 720.0 {
        return None;
    }
    Some(wrap_degrees(lon))
}

#[inline]
fn wrap_degrees(angle: f64) -> f64 {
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

#[cfg(test)]
mod lon_norm_tests;
