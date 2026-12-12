//! Shared raster geometry without a TIFF parser, CRS engine or EPSG tables.
//! Pick a module to keep the same inversion policy across affine, GCP
//! and RPC operations. Each exports concrete structs for downstream re-export.
#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
// Both modules must declare concrete public structs with distinct inversion
// semantics. A type alias to a generic struct breaks downstream semver checks.
#![allow(clippy::duplicate_mod)]
extern crate alloc;
/// Use an absolute determinant threshold of 1e-30.
pub mod absolute;
mod math;
/// Normalize the linear matrix by its largest entry before testing against 1e-12.
pub mod normalized;

/// Reason an RPC camera cannot be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RpcError {
    NonFiniteParameter,
    ZeroScale,
    NonFiniteCoefficient,
    ZeroDenominator,
    SingularTangent,
}

/// Declare the GeoTIFF field set locally so callers can retain inherent
/// methods (such as CRS resolution) without a dependency cycle.
/// The caller supplies the owned string type for citation keys.
#[macro_export]
macro_rules! define_geo_keys {
    ($string:ty) => {
        /// Decoded GeoTIFF GeoKey directory (tags 34735 / 34736 / 34737). Field names follow the GeoKey
        /// names; `None` means absent. `#[non_exhaustive]` so more keys can be decoded later: start from
        /// [`GeoKeys::default`] and assign fields to build one.
        #[derive(Debug, Clone, Default, PartialEq)]
        #[non_exhaustive]
        pub struct GeoKeys {
            /// GTModelTypeGeoKey (1024): 1 projected, 2 geographic, 3 geocentric.
            pub model_type: Option<u16>,
            /// GTRasterTypeGeoKey (1025): 1 PixelIsArea, 2 PixelIsPoint.
            pub raster_type: Option<u16>,
            /// GeographicTypeGeoKey (2048): geographic CRS EPSG code.
            pub geographic_type: Option<u16>,
            /// VerticalGeoKey (4096), including the 3D geographic CRS for ellipsoidal height.
            pub vertical_type: Option<u16>,
            /// VerticalUnitsGeoKey (4099): 9001 metre, 9002 foot, 9003 US survey foot.
            pub vertical_units: Option<u16>,
            /// ProjectedCSTypeGeoKey (3072): projected CRS EPSG code; `32767` is user-defined.
            pub projected_cs_type: Option<u16>,
            /// ProjectionGeoKey (3074); `32767` is user-defined.
            pub projection_code: Option<u16>,
            /// ProjCoordTransGeoKey (3075): coordinate transformation method.
            pub proj_coord_trans: Option<u16>,
            /// ProjLinearUnitsGeoKey (3076): linear unit code (9001 metre).
            pub proj_linear_units: Option<u16>,
            /// GeogSemiMajorAxisGeoKey (2057).
            pub semi_major_axis: Option<f64>,
            /// GeogSemiMinorAxisGeoKey (2058).
            pub semi_minor_axis: Option<f64>,
            /// GeogInvFlatteningGeoKey (2059).
            pub inv_flattening: Option<f64>,
            /// ProjStdParallel1GeoKey (3078).
            pub std_parallel_1: Option<f64>,
            /// ProjStdParallel2GeoKey (3079).
            pub std_parallel_2: Option<f64>,
            /// ProjNatOriginLongGeoKey (3080).
            pub nat_origin_long: Option<f64>,
            /// ProjNatOriginLatGeoKey (3081).
            pub nat_origin_lat: Option<f64>,
            /// ProjFalseEastingGeoKey (3082).
            pub false_easting: Option<f64>,
            /// ProjFalseNorthingGeoKey (3083).
            pub false_northing: Option<f64>,
            /// ProjCenterLongGeoKey (3088).
            pub center_long: Option<f64>,
            /// ProjCenterLatGeoKey (3089).
            pub center_lat: Option<f64>,
            /// ProjScaleAtNatOriginGeoKey (3092).
            pub scale_at_nat_origin: Option<f64>,
            /// GeogGeodeticDatumGeoKey (2050).
            pub geodetic_datum: Option<u16>,
            /// GeogPrimeMeridianGeoKey (2051); 8901 is Greenwich.
            pub prime_meridian: Option<u16>,
            /// GeogPrimeMeridianLongGeoKey (2061); 0.0 is Greenwich.
            pub prime_meridian_long: Option<f64>,
            /// GeogAngularUnitsGeoKey (2054); 9102 is degrees.
            pub geog_angular_units: Option<u16>,
            /// GeogEllipsoidGeoKey (2056); 7019 is GRS80, 7030 is WGS84.
            pub ellipsoid: Option<u16>,
            /// ProjFalseOriginLongGeoKey (3084).
            pub false_origin_long: Option<f64>,
            /// ProjFalseOriginLatGeoKey (3085).
            pub false_origin_lat: Option<f64>,
            /// ProjFalseOriginEastingGeoKey (3086).
            pub false_origin_easting: Option<f64>,
            /// ProjFalseOriginNorthingGeoKey (3087).
            pub false_origin_northing: Option<f64>,
            /// ProjCenterEastingGeoKey (3090).
            pub center_easting: Option<f64>,
            /// ProjCenterNorthingGeoKey (3091).
            pub center_northing: Option<f64>,
            /// ProjScaleAtCenterGeoKey (3093).
            pub scale_at_center: Option<f64>,
            /// ProjAzimuthAngleGeoKey (3094).
            pub azimuth_angle: Option<f64>,
            /// ProjStraightVertPoleLongGeoKey (3095): the central meridian of a polar stereographic.
            pub straight_vert_pole_long: Option<f64>,
            /// ProjRectifiedGridAngleGeoKey (3096).
            pub rectified_grid_angle: Option<f64>,
            /// GTCitationGeoKey (1026), decoded from GeoAsciiParamsTag (34737).
            pub gt_citation: Option<$string>,
            /// PCSCitationGeoKey (3073), decoded from GeoAsciiParamsTag (34737).
            /// GDAL writes `ESRI PE String = PROJCS[...]` here for projections without
            /// a GeoTIFF EPSG code or CT transform method (such as `ESRI:54009` World Mollweide).
            pub pcs_citation: Option<$string>,
        }
    };
}
