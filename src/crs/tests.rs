//! Unit tests for `pure_proj::crs` and `pure_proj::plan`.

use super::*;
use crate::SweepAxis;

fn keys(f: impl FnOnce(&mut GeoKeys)) -> GeoKeys {
    let mut gk = GeoKeys::default();
    f(&mut gk);
    gk
}

#[test]
fn refuses_what_it_cannot_place() {
    let refused: Vec<(&str, GeoKeys)> = vec![
        (
            "an EPSG code outside the list",
            keys(|k| k.projected_cs_type = Some(29999)),
        ),
        (
            "NAD27 CONUS Albers (not in table)",
            keys(|k| k.projected_cs_type = Some(5069)),
        ),
        (
            "an unknown code even with parameter keys beside it",
            keys(|k| {
                k.projected_cs_type = Some(29999);
                k.proj_coord_trans = Some(1);
                k.nat_origin_long = Some(-123.0);
            }),
        ),
        (
            "unsupported non-WGS84 geographic datum (NTF Paris)",
            keys(|k| {
                k.model_type = Some(2);
                k.geographic_type = Some(4275);
            }),
        ),
        (
            "a user-defined projection on a WGS84 geographic CRS that is not implemented",
            keys(|k| {
                k.model_type = Some(1);
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(22); // Polyconic
                k.geographic_type = Some(4326);
            }),
        ),
        (
            "a user-defined projection on the Clarke 1866 ellipsoid",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(1);
                k.nat_origin_long = Some(-123.0);
                k.semi_major_axis = Some(6_378_206.4);
                k.inv_flattening = Some(294.978_698_2);
            }),
        ),
        (
            "linear units other than metres or feet",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(1);
                k.nat_origin_long = Some(0.0);
                k.proj_linear_units = Some(9036); // kilometres
            }),
        ),
        (
            "Albers with no standard parallels",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(11);
                k.nat_origin_long = Some(-96.0);
                k.nat_origin_lat = Some(23.0);
            }),
        ),
        (
            "angular units in grads",
            keys(|k| {
                k.model_type = Some(2);
                k.geographic_type = Some(4326);
                k.geog_angular_units = Some(9105);
            }),
        ),
        (
            "a sphere under a projection that is not defined on one",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(1);
                k.nat_origin_long = Some(0.0);
                k.semi_major_axis = Some(6_371_007.181);
                k.semi_minor_axis = Some(6_371_007.181);
            }),
        ),
        (
            "non-Greenwich prime meridian code (Rome)",
            keys(|k| {
                k.model_type = Some(2);
                k.geographic_type = Some(4326);
                k.prime_meridian = Some(8906);
            }),
        ),
        (
            "non-Greenwich prime meridian longitude",
            keys(|k| {
                k.model_type = Some(2);
                k.geographic_type = Some(4326);
                k.prime_meridian = Some(32767);
                k.prime_meridian_long = Some(12.452333);
            }),
        ),
        (
            "EPSG:32610 with conflicting foot linear unit override",
            keys(|k| {
                k.projected_cs_type = Some(32610);
                k.proj_linear_units = Some(9002);
            }),
        ),
        ("no CRS keys at all", GeoKeys::default()),
    ];
    for (what, gk) in refused {
        assert!(
            CrsModel::from_geo_keys(&gk).is_err(),
            "{what} should be refused"
        );
    }
}

#[test]
fn accepts_geographic_crs_on_wgs84_like_datums() {
    for gcs in [4326, 4269, 4258, 4283, 7844] {
        let gk = keys(|k| {
            k.model_type = Some(2);
            k.geographic_type = Some(gcs);
        });
        assert!(
            matches!(CrsModel::from_geo_keys(&gk), Ok(CrsModel::Geographic)),
            "EPSG:{gcs}"
        );
    }
}

#[test]
fn wgs84_bounds_does_not_expand_narrow_mercator_or_geographic_strips() {
    // Narrow EPSG:3857 strip touching (0°, 85.0511°)
    let merc_aff = Affine2D {
        a: 1000.0,
        b: 0.0,
        c: -100_000.0,
        d: 0.0,
        e: -1000.0,
        f: 20_037_508.342_789_244,
    };
    let mb = CrsModel::Epsg3857.wgs84_bounds(&merc_aff, None, 200, 200);
    assert!(
        mb[0] > -2.0 && mb[2] < 2.0,
        "unexpected mercator bounds expansion: {mb:?}"
    );

    // Narrow Geographic strip touching (0°, 90°)
    let geo_aff = Affine2D {
        a: 0.1,
        b: 0.0,
        c: -5.0,
        d: 0.0,
        e: -0.1,
        f: 90.0,
    };
    let gb = CrsModel::Geographic.wgs84_bounds(&geo_aff, None, 100, 100);
    assert!(
        gb[0] >= -5.1 && gb[2] <= 5.1,
        "unexpected geographic bounds expansion: {gb:?}"
    );
}

#[test]
fn refuses_degenerate_and_non_finite_user_defined_geokeys() {
    let cases = [
        (
            "LCC 2SP symmetric parallels (n == 0)",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(8);
                k.std_parallel_1 = Some(30.0);
                k.std_parallel_2 = Some(-30.0);
                k.false_origin_lat = Some(0.0);
                k.false_origin_long = Some(0.0);
            }),
        ),
        (
            "LCC 1SP lat0 == 0",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(9);
                k.nat_origin_lat = Some(0.0);
                k.nat_origin_long = Some(0.0);
            }),
        ),
        (
            "TM zero scale factor",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(1);
                k.nat_origin_long = Some(0.0);
                k.scale_at_nat_origin = Some(0.0);
            }),
        ),
        (
            "PolarStereo NaN lat_ts",
            keys(|k| {
                k.projected_cs_type = Some(32767);
                k.proj_coord_trans = Some(15);
                k.nat_origin_lat = Some(f64::NAN);
                k.straight_vert_pole_long = Some(0.0);
            }),
        ),
    ];
    for (what, gk) in cases {
        assert!(
            CrsModel::from_geo_keys(&gk).is_err(),
            "{what} should be refused"
        );
    }
}

#[test]
fn ferro_and_paris_prime_meridians_are_scoped_to_corresponding_epsg() {
    // EPSG:5221 / 2065 (S-JTSK Ferro) accept Ferro PM (8909 / -17°40')
    let gk_ferro = keys(|k| {
        k.projected_cs_type = Some(5221);
        k.prime_meridian = Some(8909);
        k.prime_meridian_long = Some(-17.666_666_666_666_668);
    });
    let crs_5221 = CrsModel::from_geo_keys(&gk_ferro).expect("5221 with Ferro PM must be accepted");
    let (e, n) = crs_5221.from_lonlat_deg(14.42, 50.08);
    assert!((e + 743_017.93).abs() < 0.05 && (n + 1_043_830.86).abs() < 0.05);

    // EPSG:4326 with Ferro PM (8909) must still be refused
    let gk_4326_ferro = keys(|k| {
        k.model_type = Some(2);
        k.geographic_type = Some(4326);
        k.prime_meridian = Some(8909);
    });
    assert!(CrsModel::from_geo_keys(&gk_4326_ferro).is_err());

    // EPSG:29702 (Tananarive Paris) accepts Paris PM (8903)
    let gk_paris = keys(|k| {
        k.projected_cs_type = Some(29702);
        k.prime_meridian = Some(8903);
    });
    assert!(CrsModel::from_geo_keys(&gk_paris).is_ok());
}

#[test]
fn lon_domain_matches_between_pixel_to_crs_and_crs_to_pixel() {
    // (a) Global 0.25° pixel-centered GFS grid: outer bounds [-180.125, 179.875], width 1440
    let gfs_p2c = Affine2D {
        a: 0.25,
        b: 0.0,
        c: -180.125,
        d: 0.0,
        e: -0.25,
        f: 90.125,
    };
    let gfs_c2p = gfs_p2c.invert().unwrap();
    let gfs_from_p2c = CrsModel::Geographic.lon_domain(&gfs_p2c, 1440);
    let gfs_from_c2p = CrsModel::Geographic.lon_domain_from_crs_to_pixel(&gfs_c2p, 1440);
    assert_eq!(gfs_from_p2c, gfs_from_c2p);
    assert_eq!(gfs_from_p2c.wrap_lo, None);
    assert_eq!(gfs_from_p2c.wrap_hi, None);
    assert_eq!(gfs_from_p2c.global, Some((-180.125, 179.875, 0.25)));
    // #862 half-cell antimeridian clamp brings 179.96° inside [lo, hi] without wrapping to col 0
    let clamped = gfs_from_p2c.wrap_lon_into_domain(179.96);
    assert!((clamped - (179.875 - 1e-9)).abs() < 1e-12, "got {clamped}");

    // (b) Global 0.25° pixel-centered 0..360 ERA5 grid: outer bounds [-0.125, 359.875], width 1440
    let era5_p2c = Affine2D {
        a: 0.25,
        b: 0.0,
        c: -0.125,
        d: 0.0,
        e: -0.25,
        f: 90.125,
    };
    let era5_c2p = era5_p2c.invert().unwrap();
    let era5_from_p2c = CrsModel::Geographic.lon_domain(&era5_p2c, 1440);
    let era5_from_c2p = CrsModel::Geographic.lon_domain_from_crs_to_pixel(&era5_c2p, 1440);
    assert_eq!(era5_from_p2c, era5_from_c2p);
    assert_eq!(era5_from_p2c.wrap_lo, Some(-0.125));
    assert_eq!(era5_from_p2c.wrap_hi, None);
    assert_eq!(era5_from_p2c.global, Some((-0.125, 359.875, 0.25)));
    assert!((era5_from_p2c.wrap_lon_into_domain(-10.0) - 350.0).abs() < 1e-12);
    assert!((era5_from_p2c.wrap_lon_into_domain(-0.05) - (-0.05)).abs() < 1e-12);
    // -0.15° wraps to 359.85° (inside [-0.125, 359.875]), while -0.10° stays in column 0
    assert!((era5_from_p2c.wrap_lon_into_domain(-0.15) - 359.85).abs() < 1e-12);

    // (c) West-antimeridian [-190, -170] grid, width 100
    let west_p2c = Affine2D {
        a: 0.2,
        b: 0.0,
        c: -190.0,
        d: 0.0,
        e: -0.2,
        f: 0.0,
    };
    let west_c2p = west_p2c.invert().unwrap();
    let west_from_p2c = CrsModel::Geographic.lon_domain(&west_p2c, 100);
    let west_from_c2p = CrsModel::Geographic.lon_domain_from_crs_to_pixel(&west_c2p, 100);
    assert_eq!(west_from_p2c, west_from_c2p);
    assert_eq!(west_from_p2c.wrap_lo, None);
    assert_eq!(west_from_p2c.wrap_hi, Some(-170.0));
    assert_eq!(west_from_p2c.global, None);
    assert!((west_from_p2c.wrap_lon_into_domain(175.0) - (-185.0)).abs() < 1e-12);

    // (d) Ordinary [-180, 180] global grid, width 360
    let std_p2c = Affine2D {
        a: 1.0,
        b: 0.0,
        c: -180.0,
        d: 0.0,
        e: -1.0,
        f: 90.0,
    };
    let std_c2p = std_p2c.invert().unwrap();
    let std_from_p2c = CrsModel::Geographic.lon_domain(&std_p2c, 360);
    let std_from_c2p = CrsModel::Geographic.lon_domain_from_crs_to_pixel(&std_c2p, 360);
    assert_eq!(std_from_p2c, std_from_c2p);
    assert_eq!(std_from_p2c.wrap_lo, None);
    assert_eq!(std_from_p2c.wrap_hi, None);
    assert_eq!(std_from_p2c.global, Some((-180.0, 180.0, 1.0)));
    assert_eq!(std_from_p2c.wrap_lon_into_domain(0.0), 0.0);
    assert!(std_from_p2c.wrap_lon_into_domain(f64::NAN).is_nan());

    // Non-geographic CRS always returns LonDomain::NONE
    assert_eq!(
        CrsModel::Epsg3857.lon_domain(&std_p2c, 360),
        LonDomain::NONE
    );
    assert_eq!(
        CrsModel::Epsg3857.lon_domain_from_crs_to_pixel(&std_c2p, 360),
        LonDomain::NONE
    );
}

#[test]
fn transform_point_roundtrips_and_handles_invalid_inputs() {
    let wgs84 = CrsModel::from_epsg(4326).unwrap();
    let merc = CrsModel::from_epsg(3857).unwrap();
    let utm10 = CrsModel::from_epsg(32610).unwrap();

    // San Francisco (-122.4194, 37.7749)
    let (lon0, lat0) = (-122.4194, 37.7749);

    // 4326 -> 3857 -> 32610 -> 4326
    let (mx, my) = wgs84
        .transform_point(&merc, lon0, lat0)
        .expect("4326 -> 3857");
    let (ux, uy) = merc.transform_point(&utm10, mx, my).expect("3857 -> 32610");
    let (lon1, lat1) = utm10
        .transform_point(&wgs84, ux, uy)
        .expect("32610 -> 4326");
    assert!((lon1 - lon0).abs() < 1e-6, "lon mismatch: {lon1} vs {lon0}");
    assert!((lat1 - lat0).abs() < 1e-6, "lat mismatch: {lat1} vs {lat0}");

    // Direct 4326 -> 32610 matches 4326 -> 3857 -> 32610
    let (ux_direct, uy_direct) = wgs84
        .transform_point(&utm10, lon0, lat0)
        .expect("4326 -> 32610");
    assert!((ux_direct - ux).abs() < 1e-3);
    assert!((uy_direct - uy).abs() < 1e-3);

    // Identical CRS fast path
    assert_eq!(
        wgs84.transform_point(&wgs84, lon0, lat0),
        Some((lon0, lat0))
    );
    assert_eq!(merc.transform_point(&merc, mx, my), Some((mx, my)));
    assert_eq!(utm10.transform_point(&utm10, ux, uy), Some((ux, uy)));

    // Non-finite inputs -> None (even for identical CRS)
    assert_eq!(wgs84.transform_point(&wgs84, f64::NAN, lat0), None);
    assert_eq!(wgs84.transform_point(&merc, f64::NAN, lat0), None);
    assert_eq!(wgs84.transform_point(&utm10, lon0, f64::INFINITY), None);
    assert_eq!(utm10.transform_point(&wgs84, f64::NEG_INFINITY, uy), None);

    // Out-of-domain point (>75° from UTM zone 10N central meridian -123°) -> None
    assert_eq!(wgs84.transform_point(&utm10, 100.0, 0.0), None);
}

#[test]
fn geostationary_limb_and_clipped_disk() {
    for (sweep, x45, y45) in [
        (SweepAxis::Y, 3_857_345.611693, 3_822_369.550607),
        (SweepAxis::X, 3_835_277.720691, 3_844_512.107649),
    ] {
        let geos = CrsModel::Geostationary(Geostationary::new(
            Ellipsoid::WGS84,
            35_785_831.0,
            0.0,
            sweep,
            0.0,
            0.0,
        ));
        let disk = geos.wgs84_bounds_of_bbox([-6e6, -6e6, 6e6, 6e6]).unwrap();
        let raster = Affine2D {
            a: 1e6,
            b: 0.0,
            c: -6e6,
            d: 0.0,
            e: -1e6,
            f: 6e6,
        };
        assert_eq!(geos.wgs84_bounds(&raster, None, 12, 12), disk);
        for (actual, expected) in disk
            .into_iter()
            .zip([-81.29948, -81.32820, 81.29948, 81.32820])
        {
            assert!((actual - expected).abs() < 1e-5, "{disk:?}");
        }
        // Vertical and horizontal edges through the same off-axis tangent point.
        let east = geos.wgs84_bounds_of_bbox([x45, 0.0, 6e6, 6e6]).unwrap();
        let north = geos.wgs84_bounds_of_bbox([0.0, y45, 6e6, 6e6]).unwrap();
        assert!((east[3] - 44.440596).abs() < 1e-5, "{east:?}");
        assert!((north[2] - 77.788470).abs() < 1e-5, "{north:?}");
    }
}

#[test]
fn geostationary_forward_rejects_far_side_of_limb() {
    let geos = CrsModel::Geostationary(Geostationary::new(
        Ellipsoid::WGS84,
        35_785_831.0,
        0.0,
        SweepAxis::Y,
        0.0,
        0.0,
    ));
    assert!(
        CrsModel::Geographic
            .transform_point(&geos, 81.4, 0.0)
            .is_none()
    );
    assert!(
        CrsModel::Geographic
            .transform_point(&geos, 81.2, 0.0)
            .is_some()
    );
}

#[test]
fn polar_bbox_preserves_projected_edge_northings() {
    for code in [3413, 3031] {
        let polar = CrsModel::from_epsg(code).unwrap();
        let bbox = polar
            .transform_bbox(&CrsModel::Epsg3857, [-1000.0, -1000.0, 1000.0, 1000.0])
            .unwrap();
        let (_, y) = polar
            .transform_point(&CrsModel::Epsg3857, 1000.0, 0.0)
            .unwrap();
        assert!(
            bbox[1] <= y && y <= bbox[3],
            "EPSG:{code} {y} outside {bbox:?}"
        );
    }
}

#[test]
fn line_pole_polar_strip_does_not_expand_to_global_3857_width() {
    // Narrow 20°-wide polar strip straddling lon=0° in EPSG:6933 (CylindricalEqualArea).
    let cea = CrsModel::from_epsg(6933).unwrap();
    let (x0, y0) = cea.from_lonlat_deg(-10.0, 80.0);
    let (x1, y1) = cea.from_lonlat_deg(10.0, 90.0);
    let bbox_3857 = cea
        .transform_bbox(&CrsModel::Epsg3857, [x0, y0, x1, y1])
        .unwrap();
    let (m_west, _) = CrsModel::Epsg3857.from_lonlat_deg(-10.0, 80.0);
    let (m_east, _) = CrsModel::Epsg3857.from_lonlat_deg(10.0, 80.0);
    assert!(
        (bbox_3857[0] - m_west).abs() < 1.0 && (bbox_3857[2] - m_east).abs() < 1.0,
        "narrow CEA polar strip unexpectedly expanded to global 3857 width: {bbox_3857:?}"
    );
    assert!(
        bbox_3857[3] >= ORIGIN_SHIFT - 1.0,
        "north pole should reach ORIGIN_SHIFT: {bbox_3857:?}"
    );
}

#[test]
fn mollweide_bbox_crosses_offset_cut_at_widest_parallel() {
    let moll = CrsModel::Mollweide(Mollweide::new(Ellipsoid::WGS84, -30.0, 0.0, 0.0));
    let bbox = CrsModel::Geographic
        .transform_bbox(&moll, [100.0, -10.0, 180.0, 10.0])
        .unwrap();
    assert!((bbox[0] + 18_040_095.696).abs() < 0.001, "{bbox:?}");
    assert!((bbox[2] - 18_040_095.696).abs() < 0.001, "{bbox:?}");
}

#[test]
fn sinusoidal_bbox_intersects_both_lobe_edges() {
    let sinu = CrsModel::Sinusoidal(Sinusoidal::new(
        Ellipsoid::sphere(6_371_000.0),
        0.0,
        0.0,
        0.0,
    ));
    let bbox = sinu.wgs84_bounds_of_bbox([-21e6, 1e6, 21e6, 2e6]).unwrap();
    assert!(
        (bbox[0] + 180.0).abs() < 1e-12 && (bbox[2] - 180.0).abs() < 1e-12,
        "{bbox:?}"
    );
    let shifted = CrsModel::Sinusoidal(Sinusoidal::new(
        Ellipsoid::sphere(6_371_000.0),
        75.0,
        0.0,
        0.0,
    ));
    let bbox = shifted.wgs84_bounds_of_bbox([-1e9, 1e6, 1e9, 2e6]).unwrap();
    assert_eq!((bbox[0], bbox[2]), (-180.0, 180.0));
    // The tallest latitude in this strip lies on its western edge at cos(phi) = x/(pi R).
    let bbox = sinu.wgs84_bounds_of_bbox([19.5e6, 1e6, 21e6, 3e6]).unwrap();
    let expected = (19.5e6 / (std::f64::consts::PI * 6_371_000.0))
        .acos()
        .to_degrees();
    assert!((bbox[3] - expected).abs() < 1e-8, "{bbox:?}");
}

#[test]
fn bbox_encloses_rotated_target_poles() {
    let rotated = CrsModel::RotatedPole(RotatedPole::new(40.0, 15.0, 0.0));
    for (bounds, i, pole) in [
        ([5.0, 30.0, 25.0, 50.0], 3, 90.0),
        ([-175.0, -50.0, -155.0, -30.0], 1, -90.0),
    ] {
        let bbox = CrsModel::Geographic
            .transform_bbox(&rotated, bounds)
            .unwrap();
        assert_eq!((bbox[0], bbox[i], bbox[2]), (-180.0, pole, 180.0));
    }
}

#[test]
fn shifted_global_grid_wraps_to_native_column() {
    let geo = CrsModel::Geographic;
    let raster = Affine2D {
        a: 1.0,
        b: 0.0,
        c: -20.0,
        d: 0.0,
        e: -1.0,
        f: 90.0,
    };
    let grid = geo.lon_domain(&raster, 360);
    for lon in [-99.5, -819.5, 980.5] {
        let x = grid.wrap_lon_into_domain(lon);
        assert_eq!(x, 260.5);
        assert_eq!(raster.invert().unwrap().forward(x, 45.0).0.floor(), 280.0);
    }
    assert_eq!(
        geo.wgs84_bounds(&raster, None, 360, 180),
        [-180.0, -90.0, 180.0, 90.0]
    );
}

#[test]
fn checked_world_mercator_agrees_across_units() {
    let world = CrsModel::from_epsg(3395).unwrap();
    for (dst, unit) in [
        (world.clone(), 1.0),
        (world.with_linear_unit(1000.0), 1000.0),
    ] {
        let (_, y) = CrsModel::Geographic
            .transform_point(&dst, 0.0, 88.0)
            .unwrap();
        assert!((y * unit - 25_776_731.364).abs() < 0.001);
        assert!(
            CrsModel::Geographic
                .transform_point(&dst, 0.0, 90.0)
                .is_none()
        );
    }
}

#[test]
fn transform_bbox_and_wgs84_bounds_of_bbox() {
    let wgs84 = CrsModel::from_epsg(4326).unwrap();
    let merc = CrsModel::from_epsg(3857).unwrap();
    let utm10 = CrsModel::from_epsg(32610).unwrap();

    // A ~10 km × 10 km UTM zone 10N box near San Francisco
    let utm_bbox = [545_000.0, 4_175_000.0, 555_000.0, 4_185_000.0];
    let wgs_from_bbox = utm10
        .wgs84_bounds_of_bbox(utm_bbox)
        .expect("UTM bbox -> WGS84");
    let p2c = crate::Affine2D {
        a: 100.0,
        b: 0.0,
        c: utm_bbox[0],
        d: 0.0,
        e: -100.0,
        f: utm_bbox[3],
    };
    let wgs_from_affine = utm10.wgs84_bounds(&p2c, None, 100, 100);
    for i in 0..4 {
        assert!(
            (wgs_from_bbox[i] - wgs_from_affine[i]).abs() < 1e-5,
            "idx {i}: {} vs {}",
            wgs_from_bbox[i],
            wgs_from_affine[i]
        );
    }

    // UTM -> Web Mercator -> WGS84 stays consistent
    let merc_bbox = utm10.transform_bbox(&merc, utm_bbox).expect("UTM -> 3857");
    let wgs_via_merc = merc.wgs84_bounds_of_bbox(merc_bbox).expect("3857 -> WGS84");
    assert!(wgs_via_merc[0] <= wgs_from_bbox[0] + 1e-4);
    assert!(wgs_via_merc[1] <= wgs_from_bbox[1] + 1e-4);
    assert!(wgs_via_merc[2] >= wgs_from_bbox[2] - 1e-4);
    assert!(wgs_via_merc[3] >= wgs_from_bbox[3] - 1e-4);

    // Identical CRS fast path (normalizes inverted corners)
    assert_eq!(
        utm10.transform_bbox(&utm10, [555_000.0, 4_185_000.0, 545_000.0, 4_175_000.0]),
        Some(utm_bbox)
    );

    // Pole enclosure: EPSG:3031 Antarctic Polar Stereographic bbox containing the South Pole
    let ps3031 = CrsModel::from_epsg(3031).unwrap();
    let ant_wgs = ps3031
        .wgs84_bounds_of_bbox([-500_000.0, -500_000.0, 500_000.0, 500_000.0])
        .expect("Antarctic polar bbox");
    assert_eq!(ant_wgs[0], -180.0);
    assert_eq!(ant_wgs[1], -90.0);
    assert_eq!(ant_wgs[2], 180.0);
    assert!(ant_wgs[3] < -80.0 && ant_wgs[3] > -89.0);

    // Pole enclosure: EPSG:3413 Arctic Polar Stereographic bbox containing the North Pole
    let ps3413 = CrsModel::from_epsg(3413).unwrap();
    let arc_wgs = ps3413
        .wgs84_bounds_of_bbox([-500_000.0, -500_000.0, 500_000.0, 500_000.0])
        .expect("Arctic polar bbox");
    assert_eq!(arc_wgs[0], -180.0);
    assert!(arc_wgs[1] > 80.0 && arc_wgs[1] < 89.0);
    assert_eq!(arc_wgs[2], 180.0);
    assert_eq!(arc_wgs[3], 90.0);

    // Non-finite or completely out-of-domain bboxes -> None
    assert_eq!(utm10.wgs84_bounds_of_bbox([f64::NAN, 0.0, 1.0, 1.0]), None);
    assert_eq!(
        wgs84.transform_bbox(&utm10, [135.0, 30.0, 145.0, 40.0]),
        None
    );

    // Root re-export of GcpPoly is usable directly with wgs84_bounds
    let gcp: Option<&crate::GcpPoly> = None;
    let _ = utm10.wgs84_bounds(&p2c, gcp, 100, 100);
}

#[test]
fn crs_model_epsg_recovers_canonical_codes() {
    // Core & special codes
    assert_eq!(CrsModel::Geographic.epsg(), Some(4326));
    assert_eq!(CrsModel::Epsg3857.epsg(), Some(3857));
    assert_eq!(CrsModel::WorldMercator.epsg(), Some(3395));

    // WGS84 UTM North & South (including 32638 which shares params with earlier table code 2089)
    for code in [32601u16, 32610, 32638, 32660, 32701, 32710, 32760] {
        let crs = CrsModel::from_epsg(code).unwrap();
        assert_eq!(crs.epsg(), Some(code), "UTM EPSG:{code}");
    }

    // Well-known projected & datum-shifted EPSG codes
    for code in [
        3035u16, 3413, 3031, 2154, 6933, 27700, 28992, 2056, 21781, 26710, 4267, 4277,
    ] {
        let crs = CrsModel::from_epsg(code).unwrap();
        assert_eq!(crs.epsg(), Some(code), "EPSG:{code}");
    }

    // Preserved across from_user_str
    for (input, expected) in [
        ("EPSG:4326", 4326u16),
        ("CRS84", 4326),
        ("EPSG:3857", 3857),
        ("EPSG:32610", 32610),
        ("+proj=utm +zone=10 +south", 32710),
        ("EPSG:3035", 3035),
        ("EPSG:3413", 3413),
        ("EPSG:3031", 3031),
    ] {
        let (crs, parsed_code) = CrsModel::from_user_str(input).unwrap();
        assert_eq!(parsed_code, expected);
        assert_eq!(crs.epsg(), Some(expected), "from_user_str({input})");
    }

    // Custom projection not matching any EPSG entry -> None
    let custom = CrsModel::TransverseMercator(TransverseMercator::new(
        Ellipsoid::WGS84,
        12.345,
        1.234,
        0.9997,
        123_456.0,
        654_321.0,
    ));
    assert_eq!(custom.epsg(), None);
}

#[test]
fn crs_model_from_crs_and_to_crs_roundtrip() {
    use crate::{Bounds, Crs, Size, ValueRange};

    // Re-exports from pure_proj root are usable
    let _sz = Size::square(256);
    let _vr = ValueRange::new(0.0, 1.0);
    let _b = Bounds::new(0.0, 0.0, 1.0, 1.0);

    // EPSG variants
    let wgs84 = CrsModel::from_crs(&Crs::WGS84).unwrap();
    assert_eq!(wgs84, CrsModel::Geographic);
    assert_eq!(wgs84.to_crs(), Some(Crs::WGS84));

    let merc = CrsModel::from_crs(&Crs::WEB_MERCATOR).unwrap();
    assert_eq!(merc, CrsModel::Epsg3857);
    assert_eq!(merc.to_crs(), Some(Crs::WEB_MERCATOR));

    let utm10 = CrsModel::from_crs(&Crs::Epsg(32610)).unwrap();
    assert_eq!(utm10.to_crs(), Some(Crs::Epsg(32610)));

    // Legacy 900913 & 3D WGS84 4979
    assert_eq!(
        CrsModel::from_crs(&Crs::Epsg(900913)).unwrap(),
        CrsModel::Epsg3857
    );
    assert_eq!(CrsModel::from_epsg(4979).unwrap(), CrsModel::Geographic);
    assert_eq!(
        CrsModel::from_crs(&Crs::Epsg(4979)).unwrap(),
        CrsModel::Geographic
    );
    assert_eq!(CrsModel::from_epsg(4979).unwrap(), CrsModel::Geographic);
    assert_eq!(
        CrsModel::from_user_str("+init=epsg:4979").unwrap(),
        (CrsModel::Geographic, 4979)
    );
    assert_eq!(
        CrsModel::from_wkt(
            r#"GEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal,3],ID["EPSG",4979]]"#
        )
        .unwrap(),
        (CrsModel::Geographic, 4979)
    );

    // Out-of-u16-range and unknown EPSG codes fail cleanly
    assert!(CrsModel::from_crs(&Crs::Epsg(100_000)).is_err());
    assert!(CrsModel::from_crs(&Crs::Epsg(9999)).is_err());

    // WKT1 & WKT2
    let wkt1 =
        Crs::Wkt(r#"PROJCS["WGS 84 / Pseudo-Mercator",AUTHORITY["EPSG","3857"]]"#.to_string());
    assert_eq!(CrsModel::from_crs(&wkt1).unwrap(), CrsModel::Epsg3857);

    let wkt2 = Crs::Wkt(
        r#"PROJCRS["WGS 84 / UTM zone 10N",BASEGEOGCRS["WGS 84",ID["EPSG",4326]],ID["EPSG",32610]]"#
            .to_string(),
    );
    assert_eq!(
        CrsModel::from_crs(&wkt2).unwrap().to_crs(),
        Some(Crs::Epsg(32610))
    );

    let wkt_no_epsg = Crs::Wkt(r#"PROJCS["Custom",UNIT["metre",1]]"#.to_string());
    assert!(CrsModel::from_crs(&wkt_no_epsg).is_err());

    // PROJ4
    let proj_utm = Crs::Proj4("+proj=utm +zone=10 +south".to_string());
    assert_eq!(
        CrsModel::from_crs(&proj_utm).unwrap().to_crs(),
        Some(Crs::Epsg(32710))
    );
    let proj_ll = Crs::Proj4("+proj=longlat +datum=WGS84".to_string());
    assert_eq!(CrsModel::from_crs(&proj_ll).unwrap(), CrsModel::Geographic);
    assert!(CrsModel::from_crs(&Crs::Proj4("+proj=bogus".to_string())).is_err());

    // Custom projection has no EPSG -> to_crs() returns None
    let custom = CrsModel::TransverseMercator(TransverseMercator::new(
        Ellipsoid::WGS84,
        12.345,
        1.234,
        0.9997,
        123_456.0,
        654_321.0,
    ));
    assert_eq!(custom.to_crs(), None);
}

#[test]
fn crs_model_transform_bounds_and_wgs84_bounds_of() {
    use crate::Bounds;

    let wgs84 = CrsModel::Geographic;
    let merc = CrsModel::Epsg3857;
    let utm10 = CrsModel::from_epsg(32610).unwrap();

    // Same-CRS fast path
    let sf_wgs = Bounds::new(-122.5, 37.7, -122.3, 37.85);
    assert_eq!(wgs84.transform_bounds(&wgs84, sf_wgs), Some(sf_wgs));
    assert_eq!(wgs84.wgs84_bounds_of(sf_wgs), Some(sf_wgs));

    // WGS84 -> Web Mercator -> WGS84 round-trip
    let sf_merc = wgs84.transform_bounds(&merc, sf_wgs).unwrap();
    assert!(sf_merc.is_finite());
    assert!(sf_merc.min_x < -13_600_000.0 && sf_merc.max_x > -13_650_000.0);
    let sf_back = merc.wgs84_bounds_of(sf_merc).unwrap();
    assert!((sf_back.min_x - sf_wgs.min_x).abs() < 1e-6);
    assert!((sf_back.min_y - sf_wgs.min_y).abs() < 1e-6);
    assert!((sf_back.max_x - sf_wgs.max_x).abs() < 1e-6);
    assert!((sf_back.max_y - sf_wgs.max_y).abs() < 1e-6);

    // UTM Zone 10N -> WGS84 via wgs84_bounds_of
    let sf_utm = wgs84.transform_bounds(&utm10, sf_wgs).unwrap();
    let utm_wgs = utm10.wgs84_bounds_of(sf_utm).unwrap();
    assert!(utm_wgs.contains(-122.4, 37.77));
    assert!((utm_wgs.min_x - sf_wgs.min_x).abs() < 0.05);
    assert!((utm_wgs.max_y - sf_wgs.max_y).abs() < 0.05);

    // Non-finite input returns None
    let bad = Bounds::new(f64::NAN, 0.0, 1.0, 1.0);
    assert_eq!(wgs84.transform_bounds(&merc, bad), None);
    assert_eq!(merc.wgs84_bounds_of(bad), None);
}

#[test]
fn proj_error_kind_classifies_every_variant() {
    let cases: &[(ProjError, ErrorKind)] = &[
        (
            ProjError::UnsupportedCrs {
                reason: "unknown projection method".into(),
                projected: Some(9999),
                geographic: None,
                coord_trans: Some(99),
            },
            ErrorKind::Unsupported,
        ),
        (
            ProjError::InvalidCrsString {
                input: "EPSG:notanumber".into(),
                reason: "invalid EPSG code".into(),
            },
            ErrorKind::InvalidInput,
        ),
        (
            ProjError::WktLimitExceeded {
                limit: crate::WktLimit::Bytes,
            },
            ErrorKind::InvalidInput,
        ),
        (
            ProjError::TransformFailed {
                reason: TransformFailure::NonFiniteInput,
            },
            ErrorKind::OutOfDomain,
        ),
    ];

    for (err, expected) in cases {
        assert_eq!(err.kind(), *expected, "unexpected kind for {err:?}");
    }
    // Crate-root re-export matches crs::ErrorKind.
    let root_kind: crate::ErrorKind = ErrorKind::InvalidInput;
    assert_eq!(root_kind, ErrorKind::InvalidInput);
}

#[test]
fn mollweide_from_geo_keys_esri_pe_string_and_bounds() {
    // Exact GeoKeys written by GDAL for `CRS.from_string("ESRI:54009")`:
    // GTModelTypeGeoKey=32767, no ProjectedCSTypeGeoKey, no ProjCoordTransGeoKey,
    // and `ESRI PE String = PROJCS[...]` in PCSCitationGeoKey (3073).
    let pe_string = r#"ESRI PE String = PROJCS["World_Mollweide",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Mollweide"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",0.0],UNIT["Meter",1.0]]"#;
    let gk = GeoKeys {
        model_type: Some(32767),
        raster_type: Some(1),
        gt_citation: Some("World_Mollweide".to_string()),
        geographic_type: Some(32767),
        geodetic_datum: Some(6326),
        geog_angular_units: Some(9102),
        semi_major_axis: Some(6_378_137.0),
        inv_flattening: Some(298.257_223_563),
        prime_meridian_long: Some(0.0),
        pcs_citation: Some(pe_string.to_string()),
        proj_linear_units: Some(9001),
        ..Default::default()
    };

    let crs = CrsModel::from_geo_keys(&gk).expect("GDAL ESRI:54009 GeoKeys should parse");
    assert_eq!(crs, CrsModel::world_mollweide());
    assert_eq!(crs.epsg(), None);
    assert_eq!(crs.linear_unit_metres(), 1.0);

    // Regional bounds from issue #1824 reproducer: (-1e6, -1e6, 1e6, 1e6)
    let wgs_regional = crs
        .wgs84_bounds_of(Bounds::new(-1e6, -1e6, 1e6, 1e6))
        .expect("regional Mollweide bounds must resolve");
    assert!(wgs_regional.min_x < -9.5 && wgs_regional.max_x > 9.5);
    assert!(wgs_regional.min_y < -8.0 && wgs_regional.max_y > 8.0);

    // Global Mollweide raster bounds (corners lie outside ellipse, poles at top/bottom)
    let x_max = 2.0 * std::f64::consts::SQRT_2 * Ellipsoid::WGS84.a;
    let y_max = std::f64::consts::SQRT_2 * Ellipsoid::WGS84.a;
    let wgs_global = crs
        .wgs84_bounds_of(Bounds::new(-x_max, -y_max, x_max, y_max))
        .expect("global Mollweide bounds must resolve");
    assert!((wgs_global.min_x + 180.0).abs() < 1e-3);
    assert!((wgs_global.max_x - 180.0).abs() < 1e-3);
    assert!((wgs_global.min_y + 90.0).abs() < 1e-3);
    assert!((wgs_global.max_y - 90.0).abs() < 1e-3);

    // Conflicting linear units override (feet vs Meter in PE string) must be rejected
    let mut bad_unit = gk.clone();
    bad_unit.proj_linear_units = Some(9002);
    assert!(CrsModel::from_geo_keys(&bad_unit).is_err());

    // Non-WGS84 datum in ESRI PE String must be rejected
    let mut bad_datum = gk.clone();
    bad_datum.pcs_citation = Some(
        r#"ESRI PE String = PROJCS["NAD27_Mollweide",GEOGCS["GCS_North_American_1927",DATUM["D_North_American_1927",SPHEROID["Clarke_1866",6378206.4,294.9786982]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Mollweide"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",0.0],UNIT["Meter",1.0]]"#.to_string(),
    );
    assert!(CrsModel::from_geo_keys(&bad_datum).is_err());

    // ProjectionGeoKey (3074) with a real code must take precedence over stale ESRI PE String
    let mut with_3074 = gk.clone();
    with_3074.projection_code = Some(16031);
    assert!(CrsModel::from_geo_keys(&with_3074).is_err());

    // Unrecognized ProjLinearUnitsGeoKey (e.g. 9036 km) must be rejected
    let mut km_unit = gk.clone();
    km_unit.proj_linear_units = Some(9036);
    assert!(CrsModel::from_geo_keys(&km_unit).is_err());

    // Contradictory ESRI:54009 authority in ESRI PE String (central_meridian=30) must be rejected
    let mut bad_auth = gk.clone();
    bad_auth.pcs_citation = Some(
        r#"ESRI PE String = PROJCS["World_Mollweide",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["Degree",0.0174532925199433]],PROJECTION["Mollweide"],PARAMETER["central_meridian",30],UNIT["metre",1],AUTHORITY["ESRI","54009"]]"#.to_string(),
    );
    assert!(CrsModel::from_geo_keys(&bad_auth).is_err());

    // Conflicting explicit GeoKeys sphere radius vs PE string WGS84 must be rejected
    let mut bad_ellip = gk;
    bad_ellip.semi_major_axis = Some(6_371_000.0);
    bad_ellip.inv_flattening = Some(0.0);
    assert!(CrsModel::from_geo_keys(&bad_ellip).is_err());

    // Bbox wider than the Mollweide ellipse at the equator ([-19e6, -1e6, 19e6, 1e6])
    // must resolve the full [-180°, +180°] longitude span via ellipse-boundary intersections.
    let wgs_wide = crs
        .wgs84_bounds_of_bbox([-19_000_000.0, -1_000_000.0, 19_000_000.0, 1_000_000.0])
        .expect("wide equatorial Mollweide bbox must resolve");
    assert!((wgs_wide[0] + 180.0).abs() < 1e-3, "got {wgs_wide:?}");
    assert!((wgs_wide[2] - 180.0).abs() < 1e-3, "got {wgs_wide:?}");

    // Forward Geographic -> shifted Mollweide (lon0 = -30°, cut at +150°) crossing the cut
    let shifted_moll =
        CrsModel::Mollweide(crate::Mollweide::new(Ellipsoid::WGS84, -30.0, 0.0, 0.0));
    let fwd = CrsModel::Geographic
        .transform_bbox(&shifted_moll, [100.0, -10.0, 180.0, 10.0])
        .expect("forward shifted Mollweide bbox must resolve");
    assert!(
        fwd[0] < -17_000_000.0 && fwd[2] > 17_000_000.0,
        "got {fwd:?}"
    );
}

#[test]
fn geostationary_from_geo_keys_gdal_esri_pe_string_goes_and_meteosat() {
    // GOES-16 (sweep=x) as encoded by GDAL in PCSCitationGeoKey (GeoAsciiParamsTag 34737)
    let goes_pe = r#"ESRI PE String = PROJCS["unnamed",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Geostationary_Satellite"],PARAMETER["central_meridian",-75],PARAMETER["satellite_height",35786023],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1],EXTENSION["PROJ4","+proj=geos +h=35786023 +lon_0=-75 +sweep=x +datum=WGS84 +units=m +no_defs"]]"#;
    let gk_goes = GeoKeys {
        model_type: Some(32767),
        raster_type: Some(1),
        geographic_type: Some(4326),
        geog_angular_units: Some(9102),
        pcs_citation: Some(goes_pe.to_string()),
        proj_linear_units: Some(9001),
        ..Default::default()
    };

    let goes = CrsModel::from_geo_keys(&gk_goes).expect("GDAL GOES-16 GeoKeys should parse");
    assert_eq!(goes.epsg(), None);
    assert!(matches!(
        goes,
        CrsModel::Geostationary(g)
            if g.sweep == SweepAxis::X
                && (g.h - 35_786_023.0).abs() < 1e-6
                && (g.lon0.to_degrees() + 75.0).abs() < 1e-9
    ));
    let (gx, gy) = goes.from_lonlat_deg(-100.0, 40.0);
    assert!((gx - (-1_947_935.149)).abs() < 1.0 && (gy - 3_852_931.246).abs() < 1.0);
    let (rlon, rlat) = goes.to_lonlat_deg(gx, gy);
    assert!((rlon + 100.0).abs() < 1e-6 && (rlat - 40.0).abs() < 1e-6);

    // Meteosat (sweep=y) via GTCitationGeoKey (1026)
    let met_pe = r#"ESRI PE String = PROJCS["unnamed",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Geostationary_Satellite"],PARAMETER["central_meridian",0],PARAMETER["satellite_height",35785831],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1],EXTENSION["PROJ4","+proj=geos +h=35785831 +lon_0=0 +sweep=y +datum=WGS84 +units=m +no_defs"]]"#;
    let gk_met = GeoKeys {
        model_type: Some(32767),
        raster_type: Some(1),
        gt_citation: Some(met_pe.to_string()),
        proj_linear_units: Some(9001),
        ..Default::default()
    };
    let met = CrsModel::from_geo_keys(&gk_met).expect("GDAL Meteosat GeoKeys should parse");
    assert!(matches!(
        met,
        CrsModel::Geostationary(g)
            if g.sweep == SweepAxis::Y && (g.h - 35_785_831.0).abs() < 1e-6
    ));
    let (mx, my) = met.from_lonlat_deg(15.0, 30.0);
    let (mlon, mlat) = met.to_lonlat_deg(mx, my);
    assert!((mlon - 15.0).abs() < 1e-6 && (mlat - 30.0).abs() < 1e-6);

    // ProjectionGeoKey (3074) precedence, linear unit & ellipsoid reconciliation
    let mut with_3074 = gk_goes.clone();
    with_3074.projection_code = Some(16031);
    assert!(CrsModel::from_geo_keys(&with_3074).is_err());

    let mut bad_unit = gk_goes.clone();
    bad_unit.proj_linear_units = Some(9002);
    assert!(CrsModel::from_geo_keys(&bad_unit).is_err());

    let mut km_unit = gk_goes.clone();
    km_unit.proj_linear_units = Some(9036);
    assert!(CrsModel::from_geo_keys(&km_unit).is_err());

    let mut bad_ellip = gk_goes;
    bad_ellip.geographic_type = Some(32767);
    bad_ellip.semi_major_axis = Some(6_371_000.0);
    bad_ellip.inv_flattening = Some(0.0);
    assert!(CrsModel::from_geo_keys(&bad_ellip).is_err());

    // Real GDAL 3.12 / rasterio 1.5 GeoTIFF outputs:
    // 1. Meteosat ESRI PE String with PARAMETER["Height", ...] & Option=0 (no EXTENSION["PROJ4"])
    let gdal_met_pe = r#"ESRI PE String = PROJCS["unnamed",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Geostationary_Satellite"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Longitude_Of_Center",0.0],PARAMETER["Height",35785831.0],PARAMETER["Option",0.0],UNIT["Meter",1.0]]"#;
    let gk_gdal_met = GeoKeys {
        model_type: Some(32767),
        raster_type: Some(1),
        geographic_type: Some(4326),
        geog_angular_units: Some(9102),
        pcs_citation: Some(gdal_met_pe.to_string()),
        proj_linear_units: Some(9001),
        ..Default::default()
    };
    let gdal_met = CrsModel::from_geo_keys(&gk_gdal_met)
        .expect("GDAL 3.12 Meteosat ESRI PE String should parse");
    assert!(matches!(
        gdal_met,
        CrsModel::Geostationary(g)
            if g.sweep == SweepAxis::Y && (g.h - 35_785_831.0).abs() < 1e-6
    ));

    // 2. GOES-16 in kilometres (ProjLinearUnitsGeoKey = 9036 + UNIT["kilometre", 1000] + Unknown based on GRS 1980)
    let gdal_km_pe = r#"ESRI PE String = PROJCS["unnamed",GEOGCS["unknown",DATUM["Unknown based on GRS 1980 ellipsoid",SPHEROID["GRS 1980",6378137,298.257222101]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Geostationary_Satellite"],PARAMETER["central_meridian",-75],PARAMETER["satellite_height",35786.023],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["kilometre",1000],EXTENSION["PROJ4","+proj=geos +h=35786023 +lon_0=-75 +sweep=x +a=6378137 +b=6356752.31414 +units=km +no_defs"]]"#;
    let gk_gdal_km = GeoKeys {
        model_type: Some(32767),
        raster_type: Some(1),
        geographic_type: Some(32767),
        semi_major_axis: Some(6_378_137.0),
        inv_flattening: Some(298.257_222_101),
        geog_angular_units: Some(9102),
        pcs_citation: Some(gdal_km_pe.to_string()),
        proj_linear_units: Some(9036),
        ..Default::default()
    };
    let gdal_km =
        CrsModel::from_geo_keys(&gk_gdal_km).expect("GDAL 3.12 km GOES-16 GeoKeys should parse");
    assert!(matches!(
        gdal_km,
        CrsModel::Geostationary(g)
            if g.sweep == SweepAxis::X
                && (g.h - 35_786_023.0).abs() < 1e-3
                && (g.unit - 1000.0).abs() < 1e-9
    ));
}

// Regression (#1 item 4): fallible transforms report a reason and agree with Option variants.
#[test]
fn try_transform_point_reports_failure_reasons() {
    let geo = CrsModel::Geographic;
    let merc = CrsModel::Epsg3857;
    let utm = CrsModel::from_epsg(32632).unwrap();
    let reason = |r: Result<(f64, f64), ProjError>| match r {
        Err(ProjError::TransformFailed { reason }) => Some(reason),
        _ => None,
    };
    assert_eq!(
        reason(geo.try_transform_point(&merc, f64::NAN, 0.0)),
        Some(TransformFailure::NonFiniteInput)
    );
    assert_eq!(
        reason(geo.try_transform_point(&merc, 0.0, 95.0)),
        Some(TransformFailure::LatitudeOutOfRange)
    );
    assert_eq!(
        reason(geo.try_transform_point(&merc, 0.0, 90.0)),
        Some(TransformFailure::OutsideDestinationDomain)
    );
    let err = geo.try_transform_point(&merc, 0.0, 90.0).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::OutOfDomain);
    assert!(err.to_string().contains("destination"));

    for (src, dst, x, y) in [
        (&geo, &merc, 10.0, 45.0),
        (&geo, &utm, 9.0, 45.0),
        (&utm, &geo, 500_000.0, 5_000_000.0),
        (&geo, &merc, 0.0, 90.0),
        (&geo, &geo, 0.0, 95.0),
        (&merc, &geo, f64::INFINITY, 0.0),
    ] {
        assert_eq!(
            src.transform_point(dst, x, y),
            src.try_transform_point(dst, x, y).ok()
        );
    }
}

#[test]
fn try_transform_bbox_reports_failure_reasons() {
    let geo = CrsModel::Geographic;
    let merc = CrsModel::Epsg3857;
    let bbox = [-10.0, -10.0, 10.0, 10.0];
    assert_eq!(
        geo.try_transform_bbox(&merc, bbox).ok(),
        geo.transform_bbox(&merc, bbox)
    );
    assert!(matches!(
        geo.try_transform_bbox(&merc, [f64::NAN, 0.0, 1.0, 1.0]),
        Err(ProjError::TransformFailed {
            reason: TransformFailure::NonFiniteInput
        })
    ));
}

#[test]
fn with_linear_unit_rejects_invalid_units() {
    let utm = CrsModel::from_epsg(32610).unwrap();
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(utm.clone().with_linear_unit(bad), utm);
        assert!(utm.clone().try_with_linear_unit(bad).is_none());
    }
    let km = utm.clone().try_with_linear_unit(1000.0).unwrap();
    assert_eq!(km, utm.with_linear_unit(1000.0));
}

#[test]
fn datum_shifted_0_360_bounds_are_never_inverted() {
    let nad27 = CrsModel::from_epsg(4267).unwrap();
    // 0..360-style raster straddling 180° (170..190), 1° pixels.
    let p2c = crate::Affine2D {
        a: 1.0,
        b: 0.0,
        c: 170.0,
        d: 0.0,
        e: -1.0,
        f: 50.0,
    };
    let b = nad27.wgs84_bounds_affine(&p2c, 20, 20);
    assert!(b[0] <= b[2], "inverted bbox {b:?}");
    assert!(b[0] > 169.0 && b[2] > 189.0, "{b:?}");
    // Wholly east of 180°: canonicalised into [-180, 180].
    let p2c = crate::Affine2D {
        a: 1.0,
        b: 0.0,
        c: 200.0,
        d: 0.0,
        e: -1.0,
        f: 50.0,
    };
    let b = nad27.wgs84_bounds_affine(&p2c, 20, 20);
    assert!(b[0] <= b[2] && b[0] < -150.0 && b[2] < -140.0, "{b:?}");
}

#[test]
fn iterative_inverses_converge_or_return_nan() {
    // Valid inputs must still round-trip (convergence checks must not reject good iterates).
    for code in [3395u16, 6933, 4277, 4267] {
        let crs = CrsModel::from_epsg(code).unwrap();
        for (lon, lat) in [(0.0, 0.0), (-122.4, 37.8), (151.2, -33.9), (10.0, 85.0)] {
            if let Some((x, y)) = CrsModel::Geographic.transform_point(&crs, lon, lat) {
                let (blon, blat) = crs.to_lonlat_deg(x, y);
                assert!(
                    (blon - lon).abs() < 1e-6 && (blat - lat).abs() < 1e-6,
                    "{code}"
                );
            }
        }
    }
    // Non-finite input never yields a finite "converged" answer.
    for code in [3395u16, 6933, 4267] {
        let crs = CrsModel::from_epsg(code).unwrap();
        let (lon, lat) = crs.to_lonlat_deg(f64::NAN, f64::NAN);
        assert!(lon.is_nan() && lat.is_nan(), "{code}");
    }
}
