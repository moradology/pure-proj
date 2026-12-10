//! GeoTIFF georeferencing: raw [`GeoKeys`], their resolution to a [`CrsModel`]
//! ([`GeoKeys::to_crs_model`]), and [`GeoKeyError`].

use crate::CrsModel;
use crate::crs::{
    Projection, build_projected_model_in_crs_units, well_known_special_geographic_epsg,
    well_known_special_projected_epsg,
};
use crate::ellipsoid::Ellipsoid;

/// Sorted list of geographic EPSG codes whose datum agrees with WGS84 to ~2 m (NAD83, ETRS89,
/// GDA94, etc., plus WGS84 `4326`).
pub(crate) static WGS84_LIKE_GCS: &[u16] = &[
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
#[cfg(feature = "epsg-extended")]
pub(crate) const SHIFTED_GCS: &[u16] = &[
    4121, 4123, 4124, 4134, 4141, 4143, 4153, 4158, 4162, 4181, 4188, 4191, 4193, 4194, 4195, 4196,
    4200, 4207, 4216, 4229, 4237, 4242, 4246, 4266, 4274, 4299, 4302, 4307, 4313, 4318, 4319, 4322,
    4324, 4475, 4606, 4607, 4611, 4614, 4622, 4625, 4629, 4633, 4638, 4641, 4644, 4662, 4666, 4673,
    4679, 4682, 4683, 4690, 4691, 4692, 4699, 4710, 4720, 4726, 4739, 4743, 4750, 4754, 5228, 5561,
    6207, 6311, 6892, 7683, 8351, 8428,
];

/// Returns `true` when `code` is a known geographic (degree-based) EPSG code supported by
/// pure-proj: WGS84-equivalent datums (`4326`, NAD83, ETRS89, etc.), hand-picked
/// datum-shifted geographic CRSs (CH1903 `4149`/`4150`, NAD27 `4267`, OSGB36 `4277`,
/// Amersfoort `4289`), and (when the `epsg-extended` feature is enabled) the generated
/// shifted-geographic table.
#[inline]
pub fn is_geographic_epsg(code: u32) -> bool {
    let Ok(code) = u16::try_from(code) else {
        return false;
    };
    let is_shifted = {
        #[cfg(feature = "epsg-extended")]
        {
            SHIFTED_GCS.binary_search(&code).is_ok()
        }
        #[cfg(not(feature = "epsg-extended"))]
        {
            false
        }
    };
    matches!(code, 4326 | 4979 | 4149 | 4150 | 4267 | 4277 | 4289)
        || WGS84_LIKE_GCS.binary_search(&code).is_ok()
        || is_shifted
}

/// Raw GeoTIFF GeoKeys (as read from a GeoKey directory) for closed-form CRS construction.
///
/// Plain data: construct with `GeoKeys::default()` and set the keys present in the file.
#[derive(Debug, Clone, Default, PartialEq)]
#[non_exhaustive]
pub struct GeoKeys {
    /// GTModelTypeGeoKey (1024): 1 projected, 2 geographic, 3 geocentric.
    pub model_type: Option<u16>,
    /// GTRasterTypeGeoKey (1025): 1 PixelIsArea, 2 PixelIsPoint.
    pub raster_type: Option<u16>,
    /// GeographicTypeGeoKey (2048): EPSG geographic CRS code; `32767` is user-defined.
    pub geographic_type: Option<u16>,
    /// VerticalGeoKey (4096), including the 3D geographic CRS for ellipsoidal height.
    pub vertical_type: Option<u16>,
    /// VerticalUnitsGeoKey (4099): 9001 metre, 9002 foot, 9003 US survey foot.
    pub vertical_units: Option<u16>,
    /// ProjectedCSTypeGeoKey (3072): EPSG projected CRS code; `32767` is user-defined.
    pub projected_cs_type: Option<u16>,
    /// ProjectionGeoKey (3074); `32767` is user-defined.
    pub projection_code: Option<u16>,
    /// ProjCoordTransGeoKey (3075): GeoTIFF coordinate transformation (projection method) code.
    pub proj_coord_trans: Option<u16>,
    /// ProjLinearUnitsGeoKey (3076): EPSG linear unit code (9001 metre, 9002 foot, 9003 US survey foot).
    pub proj_linear_units: Option<u16>,
    /// GeogSemiMajorAxisGeoKey (2057), in the geographic linear units (normally metres).
    pub semi_major_axis: Option<f64>,
    /// GeogSemiMinorAxisGeoKey (2058).
    pub semi_minor_axis: Option<f64>,
    /// GeogInvFlatteningGeoKey (2059).
    pub inv_flattening: Option<f64>,
    /// ProjStdParallel1GeoKey (3078), in the geographic angular units (normally degrees).
    pub std_parallel_1: Option<f64>,
    /// ProjStdParallel2GeoKey (3079), in the geographic angular units (normally degrees).
    pub std_parallel_2: Option<f64>,
    /// ProjNatOriginLongGeoKey (3080), in the geographic angular units (normally degrees).
    pub nat_origin_long: Option<f64>,
    /// ProjNatOriginLatGeoKey (3081), in the geographic angular units (normally degrees).
    pub nat_origin_lat: Option<f64>,
    /// ProjFalseEastingGeoKey (3082), in the projected linear units.
    pub false_easting: Option<f64>,
    /// ProjFalseNorthingGeoKey (3083), in the projected linear units.
    pub false_northing: Option<f64>,
    /// ProjCenterLongGeoKey (3088), in the geographic angular units (normally degrees).
    pub center_long: Option<f64>,
    /// ProjCenterLatGeoKey (3089), in the geographic angular units (normally degrees).
    pub center_lat: Option<f64>,
    /// ProjScaleAtNatOriginGeoKey (3092): dimensionless scale factor.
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
    /// ProjFalseOriginLongGeoKey (3084) and ProjFalseOriginLatGeoKey (3085).
    pub false_origin_long: Option<f64>,
    /// ProjFalseOriginLatGeoKey (3085).
    pub false_origin_lat: Option<f64>,
    /// ProjFalseOriginEastingGeoKey (3086) and ProjFalseOriginNorthingGeoKey (3087).
    pub false_origin_easting: Option<f64>,
    /// ProjFalseOriginNorthingGeoKey (3087).
    pub false_origin_northing: Option<f64>,
    /// ProjCenterEastingGeoKey (3090) and ProjCenterNorthingGeoKey (3091).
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

/// Why a set of [`GeoKeys`] could not be resolved to a [`CrsModel`].
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
#[error(
    "unsupported GeoTIFF CRS: {reason} (GeoKeys: projected={projected:?}, geographic={geographic:?}, coord_trans={coord_trans:?})"
)]
#[non_exhaustive]
pub struct GeoKeyError {
    /// Why the CRS is unsupported.
    pub reason: String,
    /// ProjectedCSTypeGeoKey (3072), if present.
    pub projected: Option<u16>,
    /// GeographicTypeGeoKey (2048), if present.
    pub geographic: Option<u16>,
    /// ProjCoordTransGeoKey (3075), if present.
    pub coord_trans: Option<u16>,
}

impl CrsModel {
    /// Resolve GeoTIFF [`GeoKeys`] to a [`CrsModel`], preserving structured [`GeoKeyError`]
    /// details inside [`crate::CrsError::GeoKey`].
    ///
    /// # Errors
    ///
    /// [`crate::CrsError::GeoKey`] when the keys describe an unsupported or invalid CRS.
    #[inline]
    pub fn from_geokeys(keys: &GeoKeys) -> Result<Self, crate::CrsError> {
        keys.to_crs_model().map_err(crate::CrsError::from)
    }
}

impl GeoKeys {
    /// Anything this crate cannot place correctly is an error. Coordinates are
    /// treated as WGS84 with no datum shift, so a CRS is only accepted when its
    /// datum is WGS84 or one that agrees with it to about two metres (NAD83,
    /// ETRS89, GDA94 and similar). A file on NAD27 or OSGB36 would otherwise be
    /// drawn tens to hundreds of metres out of place with no warning.
    ///
    /// # Examples
    ///
    /// ```
    /// use pure_proj::geotiff::GeoKeys;
    ///
    /// let mut keys = GeoKeys::default();
    /// keys.model_type = Some(1);
    /// keys.projected_cs_type = Some(32610);
    /// let crs = keys.to_crs_model()?;
    /// assert_eq!(crs.epsg(), Some(32610));
    /// # Ok::<(), pure_proj::geotiff::GeoKeyError>(())
    /// ```
    pub fn to_crs_model(&self) -> Result<CrsModel, GeoKeyError> {
        let gk = self;
        let unsupported = |reason: &str| GeoKeyError {
            reason: reason.to_string(),
            projected: gk.projected_cs_type,
            geographic: gk.geographic_type,
            coord_trans: gk.proj_coord_trans,
        };

        if matches!(gk.geog_angular_units, Some(u) if u != 9102) {
            return Err(unsupported("angular units other than degrees"));
        }
        let pm_ok = match gk.projected_cs_type {
            Some(2065 | 5221) => {
                matches!(gk.prime_meridian, None | Some(8901 | 8909 | 32767))
                    && !matches!(
                        gk.prime_meridian_long,
                        Some(lon) if !lon.is_finite()
                            || (lon.abs() > 1e-9 && (lon + 17.666_666_666_666_668).abs() > 1e-4)
                    )
            }
            Some(29702) => {
                matches!(gk.prime_meridian, None | Some(8901 | 8903 | 32767))
                    && !matches!(
                        gk.prime_meridian_long,
                        Some(lon) if !lon.is_finite()
                            || (lon.abs() > 1e-9 && (lon - 2.337_229_17).abs() > 1e-4)
                    )
            }
            _ => {
                matches!(gk.prime_meridian, None | Some(8901 | 32767))
                    && !matches!(gk.prime_meridian_long, Some(lon) if !lon.is_finite() || lon.abs() > 1e-9)
            }
        };
        if !pm_ok {
            return Err(unsupported("prime meridian other than Greenwich"));
        }

        // 1. ProjectedCSTypeGeoKey EPSG codes. A code fixes the datum, projection
        //    and units by definition, unless ProjLinearUnitsGeoKey (3076) explicitly
        //    overrides the linear unit with a conflicting code.
        match gk.projected_cs_type {
            Some(3857 | 3785) => {
                if matches!(gk.proj_linear_units, Some(u) if u != 9001 && u != 32767) {
                    return Err(unsupported(
                        "EPSG:3857 with non-metre linear units override",
                    ));
                }
                return Ok(CrsModel::WEB_MERCATOR);
            }
            Some(3395) => {
                if matches!(gk.proj_linear_units, Some(u) if u != 9001 && u != 32767) {
                    return Err(unsupported(
                        "EPSG:3395 with non-metre linear units override",
                    ));
                }
                return Ok(CrsModel::WORLD_MERCATOR);
            }
            // User-defined: described by the parameter keys below.
            Some(32767) | None => {}
            Some(code) => {
                if let Some(model) = well_known_special_projected_epsg(code) {
                    if matches!(gk.proj_linear_units, Some(u) if u != 9001 && u != 32767) {
                        return Err(unsupported(
                            "projected CRS linear units override conflicts with EPSG definition",
                        ));
                    }
                    return Ok(model);
                }
                if let Some(def) = crate::epsg::lookup(code) {
                    let expected_unit = match def.unit {
                        0 => 9001,
                        1 => 9002,
                        2 => 9003,
                        _ => 0,
                    };
                    if matches!(gk.proj_linear_units, Some(u) if u != expected_unit && u != 32767) {
                        return Err(unsupported(
                            "projected CRS linear units override conflicts with EPSG definition",
                        ));
                    }
                    return Ok(def.to_model());
                }
                if let Some((model, unit_id)) = crate::epsg_extended::lookup_projected(code) {
                    let expected_unit = match unit_id {
                        0 => 9001,
                        1 => 9002,
                        2 => 9003,
                        _ => 0,
                    };
                    if matches!(gk.proj_linear_units, Some(u) if u != expected_unit && u != 32767) {
                        return Err(unsupported(
                            "projected CRS linear units override conflicts with EPSG definition",
                        ));
                    }
                    return Ok(model);
                }
                // Parameter keys beside an unknown code cannot vouch for its datum.
                return Err(unsupported(
                    "projected CRS code is not in the supported list",
                ));
            }
        }

        // Geographic CRS on a supported shifted datum (e.g. NAD27 4267, OSGB36 4277, Amersfoort 4289, CH1903 4149/4150).
        if gk.proj_coord_trans.is_none()
            && (gk.model_type == Some(2)
                || (gk.model_type.is_none() && gk.geographic_type.is_some()))
            && let Some(gcs) = gk.geographic_type
        {
            if let Some(model) = well_known_special_geographic_epsg(gcs) {
                return Ok(model);
            }
            if let Some(model) = crate::epsg_extended::lookup_geographic(gcs) {
                return Ok(model);
            }
        }

        let has_real_projection_code = matches!(gk.projection_code, Some(c) if c != 32767);
        if has_real_projection_code && gk.proj_coord_trans.is_none() {
            return Err(unsupported(
                "ProjectionGeoKey (3074) code is not directly supported without ProjCoordTransGeoKey",
            ));
        }

        let esri_pe_wkt = if gk.proj_coord_trans.is_none()
            && !has_real_projection_code
            && gk.model_type != Some(2)
        {
            gk.pcs_citation
                .as_deref()
                .and_then(extract_esri_pe_wkt)
                .or_else(|| gk.gt_citation.as_deref().and_then(extract_esri_pe_wkt))
        } else {
            None
        };
        let sphere_ok =
            matches!(gk.proj_coord_trans, Some(7 | 10 | 17 | 24 | 28)) || esri_pe_wkt.is_some();
        let ellip = wgs84_compatible_ellipsoid(gk, sphere_ok).map_err(unsupported)?;

        // 2. User-defined projection parameters via ProjCoordTransGeoKey.
        if let Some(ct) = gk.proj_coord_trans {
            let unit = match gk.proj_linear_units {
                None | Some(9001) => 1.0,
                Some(9002) => 0.3048,
                Some(9003) => 1200.0 / 3937.0,
                Some(_) => return Err(unsupported("linear units other than metres or feet")),
            };
            let missing = |what: &str| unsupported(&format!("{what} is missing"));
            let require_finite = |v: f64, what: &str| -> Result<f64, GeoKeyError> {
                if v.is_finite() {
                    Ok(v)
                } else {
                    Err(unsupported(&format!("{what} must be finite")))
                }
            };
            let require_lat = |v: f64, open_poles: bool, what: &str| -> Result<f64, GeoKeyError> {
                let valid = if open_poles {
                    v.is_finite() && v.abs() < 90.0 - 1e-9
                } else {
                    v.is_finite() && v.abs() <= 90.0
                };
                if valid {
                    Ok(v)
                } else {
                    Err(unsupported(&format!("{what} out of range")))
                }
            };
            let require_scale = |v: f64| -> Result<f64, GeoKeyError> {
                if v.is_finite() && v > 0.0 {
                    Ok(v)
                } else {
                    Err(unsupported("scale factor must be finite and positive"))
                }
            };
            let req_finite =
                |v: Option<f64>, what: &str| require_finite(v.ok_or_else(|| missing(what))?, what);
            let req_lat = |v: Option<f64>, open_poles: bool, what: &str| {
                require_lat(v.ok_or_else(|| missing(what))?, open_poles, what)
            };
            let req_parallels = |open_poles: bool, name: &str| -> Result<(f64, f64), GeoKeyError> {
                let p1 = require_lat(
                    gk.std_parallel_1
                        .ok_or_else(|| missing("standard parallel"))?,
                    open_poles,
                    "standard parallel 1",
                )?;
                let p2 = require_lat(
                    gk.std_parallel_2.unwrap_or(p1),
                    open_poles,
                    "standard parallel 2",
                )?;
                if (p1 + p2).abs() < 1e-9 {
                    return Err(unsupported(&format!(
                        "{name} standard parallels are symmetric across the equator"
                    )));
                }
                Ok((p1, p2))
            };
            let lon0 = gk
                .false_origin_long
                .or(gk.nat_origin_long)
                .or(gk.center_long);
            let lat0 = gk.false_origin_lat.or(gk.nat_origin_lat).or(gk.center_lat);
            let fe = require_finite(
                gk.false_origin_easting
                    .or(gk.false_easting)
                    .or(gk.center_easting)
                    .unwrap_or(0.0),
                "false easting",
            )?;
            let fn_m = require_finite(
                gk.false_origin_northing
                    .or(gk.false_northing)
                    .or(gk.center_northing)
                    .unwrap_or(0.0),
                "false northing",
            )?;
            let default_k0 = || require_scale(gk.scale_at_nat_origin.unwrap_or(1.0));
            let build = |method: crate::epsg_extended::ExtMethod, p: [f64; 7]| {
                Ok(CrsModel::new(build_projected_model_in_crs_units(
                    method, ellip, unit, &p,
                )))
            };
            use crate::epsg_extended::ExtMethod as M;
            return match ct {
                // CT_TransverseMercator
                1 => {
                    let lon0 = req_finite(lon0, "central meridian")?;
                    let lat0 = require_lat(lat0.unwrap_or(0.0), false, "latitude of origin")?;
                    build(M::Tm, [lat0, lon0, default_k0()?, fe, fn_m, 0.0, 0.0])
                }
                // CT_LambertConfConic_2SP
                8 => {
                    let (p1, p2) = req_parallels(true, "LCC")?;
                    let lat0 = req_lat(lat0, true, "latitude of origin")?;
                    let lon0 = req_finite(lon0, "central meridian")?;
                    build(M::Lcc2sp, [p1, p2, lat0, lon0, fe, fn_m, 0.0])
                }
                // CT_LambertConfConic_1SP (CT_LambertConfConic_Helmert)
                9 => {
                    let lat0 = req_lat(lat0, true, "latitude of origin")?;
                    if lat0.abs() < 1e-9 {
                        return Err(unsupported("LCC 1SP latitude of origin cannot be zero"));
                    }
                    let lon0 = req_finite(lon0, "central meridian")?;
                    build(M::Lcc1sp, [lat0, lon0, default_k0()?, fe, fn_m, 0.0, 0.0])
                }
                // CT_AlbersEqualArea
                11 => {
                    let (p1, p2) = req_parallels(false, "Albers")?;
                    let lat0 = req_lat(lat0, false, "latitude of origin")?;
                    let lon0 = req_finite(lon0, "central meridian")?;
                    build(M::Albers, [p1, p2, lat0, lon0, fe, fn_m, 0.0])
                }
                // CT_PolarStereographic. GDAL writes the latitude of true scale as
                // the natural origin latitude and the central meridian as the
                // "straight vertical pole longitude".
                15 => {
                    let lat_ts = req_lat(
                        gk.nat_origin_lat.or(gk.std_parallel_1),
                        false,
                        "latitude of true scale",
                    )?;
                    let lon0 = req_finite(
                        gk.straight_vert_pole_long
                            .or(gk.nat_origin_long)
                            .or(gk.center_long),
                        "central meridian",
                    )?;
                    let k0 = default_k0()?;
                    if lat_ts.abs() > 90.0 - 1e-9 {
                        build(M::PolarK, [lat_ts, k0, lon0, fe, fn_m, 0.0, 0.0])
                    } else if (k0 - 1.0).abs() > 1e-12 {
                        Err(unsupported(
                            "polar stereographic with both a latitude of true scale and a scale factor",
                        ))
                    } else {
                        build(M::PolarTs, [lat_ts, lon0, fe, fn_m, 0.0, 0.0, 0.0])
                    }
                }
                // CT_LambertAzimEqualArea
                10 => {
                    let lat0 = req_lat(
                        gk.center_lat.or(gk.nat_origin_lat),
                        false,
                        "latitude of origin",
                    )?;
                    let lon0 =
                        req_finite(gk.center_long.or(gk.nat_origin_long), "central meridian")?;
                    build(M::Laea, [lat0, lon0, fe, fn_m, 0.0, 0.0, 0.0])
                }
                // CT_Sinusoidal
                24 => {
                    let lon0 =
                        req_finite(gk.center_long.or(gk.nat_origin_long), "central meridian")?;
                    build(M::Sinusoidal, [lon0, fe, fn_m, 0.0, 0.0, 0.0, 0.0])
                }
                // CT_CylindricalEqualArea
                28 => {
                    let lat_ts = require_lat(
                        gk.std_parallel_1.or(gk.nat_origin_lat).unwrap_or(0.0),
                        true,
                        "standard parallel",
                    )?;
                    let lon0 = require_finite(
                        gk.nat_origin_long.or(gk.center_long).unwrap_or(0.0),
                        "central meridian",
                    )?;
                    build(M::Cea, [lat_ts, lon0, fe, fn_m, 0.0, 0.0, 0.0])
                }
                // CT_Mercator (1SP / 2SP)
                7 => {
                    let lon0 = require_finite(lon0.unwrap_or(0.0), "central meridian")?;
                    let lat_ts_opt = gk
                        .std_parallel_1
                        .or_else(|| gk.nat_origin_lat.filter(|v| v.abs() > 1e-9));
                    if let Some(lat_ts_raw) = lat_ts_opt {
                        let lat_ts = require_lat(lat_ts_raw, true, "standard parallel")?;
                        build(M::Merc2sp, [lat_ts, lon0, fe, fn_m, 0.0, 0.0, 0.0])
                    } else {
                        build(M::Merc1sp, [lon0, default_k0()?, fe, fn_m, 0.0, 0.0, 0.0])
                    }
                }
                // CT_ObliqueStereographic
                16 => {
                    let lat0 = req_lat(lat0, true, "latitude of origin")?;
                    let lon0 = req_finite(lon0, "central meridian")?;
                    build(
                        M::ObliqueStere,
                        [lat0, lon0, default_k0()?, fe, fn_m, 0.0, 0.0],
                    )
                }
                // CT_Equirectangular
                17 => {
                    let lat_ts =
                        require_lat(gk.std_parallel_1.unwrap_or(0.0), true, "standard parallel")?;
                    let lat0 = require_lat(lat0.unwrap_or(0.0), false, "latitude of origin")?;
                    let lon0 = require_finite(lon0.unwrap_or(0.0), "central meridian")?;
                    build(M::Eqc, [lat_ts, lat0, lon0, fe, fn_m, 0.0, 0.0])
                }
                // CT_ObliqueMercator (3 / 9812 Variant A, 9815 Variant B)
                3 | 9812 | 9815 => {
                    let lat0 = req_lat(
                        gk.center_lat.or(gk.nat_origin_lat),
                        true,
                        "latitude of center",
                    )?;
                    let lonc =
                        req_finite(gk.center_long.or(gk.nat_origin_long), "longitude of center")?;
                    let alpha = req_finite(gk.azimuth_angle, "azimuth angle")?;
                    let gamma = require_finite(
                        gk.rectified_grid_angle.unwrap_or(alpha),
                        "rectified grid angle",
                    )?;
                    let k0 = require_scale(
                        gk.scale_at_center.or(gk.scale_at_nat_origin).unwrap_or(1.0),
                    )?;
                    let no_uoff = match ct {
                        9812 => true,
                        9815 => false,
                        _ => gk.center_easting.is_none() && gk.center_northing.is_none(),
                    };
                    let method = if no_uoff { M::OmercA } else { M::OmercB };
                    build(method, [lat0, lonc, alpha, gamma, k0, fe, fn_m])
                }
                _ => Err(unsupported("projection method is not implemented")),
            };
        }

        // 2b. ESRI PE String fallback in PCSCitationGeoKey (3073) or GTCitationGeoKey (1026).
        // GDAL encodes projections without an EPSG code or GeoTIFF CT method (notably ESRI:54009
        // World Mollweide) with GTModelTypeGeoKey=32767, no ProjectedCSTypeGeoKey /
        // ProjCoordTransGeoKey, and `ESRI PE String = PROJCS[...]` in GeoAsciiParamsTag (34737).
        if let Some(pe_wkt) = esri_pe_wkt {
            let (model, _code) =
                CrsModel::from_wkt(pe_wkt).map_err(|e| unsupported(&e.to_string()))?;
            if let Some(u_code) = gk.proj_linear_units
                && u_code != 32767
            {
                let gk_unit = match u_code {
                    9001 => 1.0,
                    9002 => 0.3048,
                    9003 => 1200.0 / 3937.0,
                    9036 => 1000.0,
                    _ => {
                        return Err(unsupported(
                            "linear units other than metres, kilometres, or feet",
                        ));
                    }
                };
                let model_unit = model.linear_unit().metres();
                if (gk_unit - model_unit).abs() / gk_unit.max(model_unit) > 1e-6 {
                    return Err(unsupported(
                        "projected CRS linear units override conflicts with ESRI PE String",
                    ));
                }
            }
            if gk.semi_major_axis.is_some()
                || gk.semi_minor_axis.is_some()
                || gk.inv_flattening.is_some()
                || gk.ellipsoid.is_some()
            {
                let conflict = match model.projection() {
                    Projection::Mollweide(m) => (m.a - ellip.a).abs() > 1.0,
                    Projection::Geostationary(g) => {
                        let ellip_b = ellip.a * (1.0 - ellip.f);
                        (g.a - ellip.a).abs() > 1.0 || (g.b - ellip_b).abs() > 1.0
                    }
                    _ => false,
                };
                if conflict {
                    return Err(unsupported(
                        "GeoKeys ellipsoid conflicts with ESRI PE String ellipsoid",
                    ));
                }
            }
            return Ok(model);
        }

        // 3. Geographic CRS in degrees.
        if gk.model_type == Some(2) || (gk.model_type.is_none() && gk.geographic_type.is_some()) {
            return Ok(CrsModel::WGS84);
        }

        Err(unsupported("no recognizable CRS definition"))
    }
}

/// The ellipsoid for a user-defined or geographic CRS, or the reason its
/// datum cannot be treated as WGS84.
fn wgs84_compatible_ellipsoid(gk: &GeoKeys, sphere_ok: bool) -> Result<Ellipsoid, &'static str> {
    use crate::epsg_table::WGS84_LIKE_DATUM;
    const DATUM: &str = "datum is not WGS84 or one equivalent to it within about 2 m";
    const ELLIPSOID: &str = "ellipsoid is not WGS84 or GRS80, so the datum shift is unknown";
    match gk.geographic_type {
        Some(4326) => return Ok(Ellipsoid::WGS84),
        Some(32767) | None => {}
        Some(code) if WGS84_LIKE_GCS.binary_search(&code).is_ok() => {
            return Ok(Ellipsoid::GRS80);
        }
        Some(_) => return Err(DATUM),
    }
    if matches!(gk.geodetic_datum, Some(d) if d != 32767 && WGS84_LIKE_DATUM.binary_search(&d).is_err())
    {
        return Err(DATUM);
    }
    // A sphere is stored as equal axes or as zero inverse flattening.
    let inv_f = match (gk.semi_major_axis, gk.semi_minor_axis, gk.inv_flattening) {
        (_, _, Some(inv_f)) => Some(inv_f),
        (Some(a), Some(b), None) if a > 0.0 && b > 0.0 => Some(if (a - b).abs() < 1e-6 {
            0.0
        } else {
            a / (a - b)
        }),
        _ => None,
    };
    match (gk.semi_major_axis, inv_f, gk.ellipsoid) {
        (Some(a), Some(inv_f), _) => {
            // WGS84 and GRS80 differ only past the ninth digit of 1/f.
            if (a - 6_378_137.0).abs() < 0.5 && (inv_f - 298.257_22_f64).abs() < 1e-3 {
                Ok(Ellipsoid::new(a, inv_f))
            } else if sphere_ok && inv_f == 0.0 && (6.35e6..6.40e6).contains(&a) {
                // Equal-area world grids (MODIS sinusoidal, EASE-Grid) are defined
                // on a sphere whose latitude and longitude are taken as WGS84's.
                Ok(Ellipsoid::sphere(a))
            } else {
                Err(ELLIPSOID)
            }
        }
        (Some(_), None, _) | (None, Some(_), _) => Err("ellipsoid is incompletely specified"),
        (None, None, Some(7030) | None) => Ok(Ellipsoid::WGS84),
        (None, None, Some(7019)) => Ok(Ellipsoid::GRS80),
        (None, None, Some(_)) => Err(ELLIPSOID),
    }
}

/// Extract the WKT payload from a GDAL GeoTIFF citation containing `ESRI PE String = PROJCS[...]`.
///
/// GDAL separates multiple citation fields with `|`, so each pipe-delimited segment is inspected
/// case-insensitively for the `ESRI PE String` key.
fn extract_esri_pe_wkt(citation: &str) -> Option<&str> {
    for segment in citation.split('|') {
        let trimmed = segment.trim();
        let lower = trimmed.to_ascii_lowercase();
        if let Some(rest) = lower.strip_prefix("esri pe string") {
            let after_prefix = &trimmed[trimmed.len() - rest.len()..];
            if let Some(wkt) = after_prefix.trim_start().strip_prefix('=') {
                let wkt = wkt.trim();
                if !wkt.is_empty() {
                    return Some(wkt);
                }
            }
        }
    }
    None
}

#[cfg(test)]
mod tests;
