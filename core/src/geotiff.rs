//! GeoTIFF metadata and geographic code classification.
use alloc::string::String;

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
    pub gt_citation: Option<String>,
    /// PCSCitationGeoKey (3073), decoded from GeoAsciiParamsTag (34737).
    /// GDAL writes `ESRI PE String = PROJCS[...]` here for projections without
    /// a GeoTIFF EPSG code or CT transform method (such as `ESRI:54009` World Mollweide).
    pub pcs_citation: Option<String>,
}

/// Sorted list of geographic EPSG codes whose datum agrees with WGS84 to ~2 m (NAD83, ETRS89,
/// GDA94, etc., plus WGS84 `4326`).
pub static WGS84_LIKE_GCS: &[u16] = &[
    3824, 3889, 4023, 4046, 4075, 4081, 4126, 4130, 4133, 4140, 4148, 4151, 4152, 4163, 4166, 4167,
    4170, 4171, 4173, 4176, 4180, 4189, 4190, 4258, 4269, 4283, 4326, 4463, 4470, 4483, 4490, 4558,
    4612, 4617, 4619, 4624, 4627, 4640, 4659, 4661, 4667, 4669, 4670, 4674, 4686, 4687, 4693, 4694,
    4702, 4737, 4742, 4747, 4749, 4755, 4757, 4758, 4759, 4761, 4762, 4763, 4764, 4765, 5013, 5246,
    5252, 5264, 5324, 5340, 5354, 5360, 5365, 5371, 5373, 5381, 5393, 5489, 5546, 5593, 5886, 6135,
    6318, 6322, 6325, 6365, 6668, 6706, 6783, 7035, 7037, 7039, 7041, 7073, 7084, 7086, 7088, 7133,
    7139, 7373, 7686, 7798, 7844, 7881, 7886, 8086, 8232, 8237, 8240, 8246, 8249, 8252, 8255, 8427,
    8431, 8545, 8685, 8699, 8818, 8860, 8888, 8900, 8902, 8907, 8949, 8972, 8973, 8974, 8975, 8976,
    8977, 8978, 8979, 8980, 8981, 8982, 8983, 8984, 8985, 8986, 8987, 8988, 8989, 8990, 8991, 8992,
    8993, 8994, 8995, 8996, 8997, 8998, 8999, 9000, 9003, 9006, 9009, 9012, 9014, 9017, 9019, 9053,
    9054, 9055, 9056, 9057, 9059, 9060, 9061, 9062, 9063, 9064, 9065, 9066, 9067, 9068, 9069, 9072,
    9075, 9140, 9148, 9153, 9184, 9294, 9309, 9333, 9380, 9470, 9702, 9755, 9777, 9779, 9782, 9784,
    9990, 10178, 10284, 10299, 10305, 10307, 10310, 10312, 10328, 10414, 10475, 10571, 10606,
    10639, 10671, 10673, 10690, 10725, 10739, 10762, 10781, 10785, 10791, 10800, 10807, 10831,
    10875, 10892, 10910, 10941, 10952, 10956, 10959, 10968, 11043, 20041, 20046,
];

/// Sorted list of Helmert-shifted geographic EPSG codes emitted by the offline EPSG table
/// generator (`epsg_extended_table::EXTENDED_GCS_TABLE`). Kept separate from
/// [`WGS84_LIKE_GCS`] because these datums are NOT WGS84-equivalent and require a Helmert shift.
pub const SHIFTED_GCS: &[u16] = &[
    4121, 4123, 4124, 4134, 4141, 4143, 4153, 4158, 4162, 4181, 4188, 4191, 4193, 4194, 4195, 4196,
    4200, 4207, 4216, 4229, 4237, 4242, 4246, 4266, 4274, 4299, 4302, 4307, 4313, 4318, 4319, 4322,
    4324, 4475, 4606, 4607, 4611, 4614, 4622, 4625, 4629, 4633, 4638, 4641, 4644, 4662, 4666, 4673,
    4679, 4682, 4683, 4690, 4691, 4692, 4699, 4710, 4720, 4726, 4739, 4743, 4750, 4754, 5228, 5561,
    6207, 6311, 6892, 7683, 8351, 8428,
];

/// Returns `true` when `code` is a known geographic (degree-based) EPSG code supported by
/// pure-proj: WGS84-equivalent datums (`4326`, NAD83, ETRS89, etc.), hand-picked
/// datum-shifted geographic CRSs (CH1903 `4149`/`4150`, NAD27 `4267`, OSGB36 `4277`,
/// Amersfoort `4289`), and (when `extended` is true) the generated
/// shifted-geographic table.
#[inline]
pub fn is_geographic_epsg(code: u32, extended: bool) -> bool {
    let Ok(code) = u16::try_from(code) else {
        return false;
    };
    let is_shifted = extended && SHIFTED_GCS.binary_search(&code).is_ok();
    matches!(code, 4326 | 4979 | 4149 | 4150 | 4267 | 4277 | 4289)
        || WGS84_LIKE_GCS.binary_search(&code).is_ok()
        || is_shifted
}
