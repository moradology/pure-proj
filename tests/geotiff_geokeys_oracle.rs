//! Differential oracle for `CrsModel::from_geokeys` against GDAL / PROJ 9.8.1 (`pyproj 3.8.0`).
//!
//! Reference versions:
//! - PROJ 9.8.1 (`pyproj 3.8.0`)
//! - GDAL GeoTIFF 1.0 / 1.1 (`rasterio 1.5.0`)
//! - Deterministic seed for negative tampering sweep: `202612131512`
//!
//! Covers:
//! 1. Authentic GDAL GeoTIFF 1.0 / 1.1 GeoKeys for `EPSG:29702` (`Tananarive (Paris) / Laborde
//!    Grid approximation`), whose base geographic CRS (`EPSG:4810`) uses grads (`9105`) and Paris
//!    prime meridian (`8903`, `2.5969213` grads = `2.33722917°`).
//! 2. Strict rejection of grad (`9105`) or other non-degree angular units on non-`29702` CRSes
//!    and mismatched/tampered prime meridian longitudes on `EPSG:29702`.
//! 3. All 12 user-defined `ProjCoordTransGeoKey` methods (TM, LCC 2SP, LCC 1SP, Albers, Polar
//!    Stereographic N/S `lat_ts`/`k_0`, LAEA WGS84/sphere, Sinusoidal sphere, CEA, Mercator
//!    1SP/2SP, Oblique Stereographic, Equirectangular, Hotine Oblique Mercator A/B) in metres,
//!    international feet (`9002`), and US survey feet (`9003`), verified against PROJ 9.8.1.
//! 4. Seeded deterministic negative tampering sweep (200 cases).

use pure_proj::geotiff::GeoKeys;
use pure_proj::{CrsModel, Transformer};

const FT_TO_M: f64 = 0.3048;
const USFT_TO_M: f64 = 1200.0 / 3937.0;

fn gk(f: impl FnOnce(&mut GeoKeys)) -> GeoKeys {
    let mut keys = GeoKeys::default();
    f(&mut keys);
    keys
}

fn wgs84_user(f: impl FnOnce(&mut GeoKeys)) -> GeoKeys {
    gk(|k| {
        k.model_type = Some(1);
        k.projected_cs_type = Some(32767);
        k.geographic_type = Some(4326);
        k.geog_angular_units = Some(9102);
        k.proj_linear_units = Some(9001);
        f(k);
    })
}

#[test]
fn epsg_29702_gdal_geotiff_grad_and_paris_prime_meridian() {
    let wgs84 = CrsModel::from_epsg(4326).unwrap();
    // PROJ 9.8.1 reference for Antananarivo (47.5079, -18.8792) -> EPSG:29702.
    let (lon, lat) = (47.5079, -18.8792);
    let (ref_x, ref_y) = (512_783.951_365_462, 802_108.972_280_868);

    // 1. Authentic GDAL GeoTIFF 1.0 STANDARD GeoKeys for EPSG:29702:
    //    GDAL writes `GeogAngularUnitsGeoKey = 9105` (grad) and `ProjLinearUnitsGeoKey = 9001`.
    let gdal_1_0 = gk(|k| {
        k.model_type = Some(1);
        k.raster_type = Some(1);
        k.projected_cs_type = Some(29702);
        k.proj_linear_units = Some(9001);
        k.geog_angular_units = Some(9105);
        k.gt_citation = Some("Tananarive (Paris) / Laborde Grid approximation".into());
    });
    let model = CrsModel::from_geokeys(&gdal_1_0)
        .expect("GDAL GeoTIFF 1.0 EPSG:29702 with grad angular units (9105) must resolve");
    assert_eq!(model.epsg(), Some(29702));
    let tr = Transformer::new(wgs84, model);
    let (x, y) = tr.point(lon, lat).unwrap();
    let err = (x - ref_x).hypot(y - ref_y);
    assert!(
        err < 1e-3,
        "EPSG:29702 forward mismatch vs PROJ 9.8.1: err={err:.3e} m (got=({x},{y}), ref=({ref_x},{ref_y}))"
    );

    // 2. Explicit Paris PM (8903) with GeogPrimeMeridianLongGeoKey in grads (2.5969213 grads).
    let gdal_grad_pm = gk(|k| {
        k.model_type = Some(1);
        k.projected_cs_type = Some(29702);
        k.proj_linear_units = Some(9001);
        k.geog_angular_units = Some(9105);
        k.prime_meridian = Some(8903);
        k.prime_meridian_long = Some(2.596_921_3);
    });
    assert_eq!(
        CrsModel::from_geokeys(&gdal_grad_pm)
            .expect("EPSG:29702 with grad angular units and Paris PM in grads must resolve")
            .epsg(),
        Some(29702)
    );

    // 3. Explicit Paris PM (8903) with degree angular units (9102) and longitude in degrees (2.33722917°).
    let deg_pm = gk(|k| {
        k.model_type = Some(1);
        k.projected_cs_type = Some(29702);
        k.proj_linear_units = Some(9001);
        k.geog_angular_units = Some(9102);
        k.prime_meridian = Some(8903);
        k.prime_meridian_long = Some(2.337_229_17);
    });
    assert_eq!(
        CrsModel::from_geokeys(&deg_pm)
            .expect("EPSG:29702 with degree angular units and Paris PM in degrees must resolve")
            .epsg(),
        Some(29702)
    );

    // 4. GDAL GeoTIFF 1.1 STANDARD GeoKeys (omits geog_angular_units and proj_linear_units).
    let gdal_1_1 = gk(|k| {
        k.model_type = Some(1);
        k.raster_type = Some(1);
        k.projected_cs_type = Some(29702);
    });
    assert_eq!(
        CrsModel::from_geokeys(&gdal_1_1).unwrap().epsg(),
        Some(29702)
    );
}

#[test]
fn non_degree_angular_units_and_mismatched_pm_are_rejected() {
    // Grad angular units (9105) must still be rejected on degree-based CRSes.
    for code in [3857u16, 32610, 2065, 5221, 27700] {
        let keys = gk(|k| {
            k.model_type = Some(1);
            k.projected_cs_type = Some(code);
            k.geog_angular_units = Some(9105);
        });
        assert!(
            CrsModel::from_geokeys(&keys).is_err(),
            "EPSG:{code} must reject grad angular units (9105)"
        );
    }

    // Geographic EPSG:4326 with grad angular units must be rejected.
    let geog_grad = gk(|k| {
        k.model_type = Some(2);
        k.geographic_type = Some(4326);
        k.geog_angular_units = Some(9105);
    });
    assert!(CrsModel::from_geokeys(&geog_grad).is_err());

    // User-defined projection with grad angular units must be rejected.
    let user_tm_grad = gk(|k| {
        k.model_type = Some(1);
        k.projected_cs_type = Some(32767);
        k.geographic_type = Some(4326);
        k.proj_coord_trans = Some(1);
        k.nat_origin_lat = Some(30.0);
        k.nat_origin_long = Some(-90.0);
        k.geog_angular_units = Some(9105);
    });
    assert!(CrsModel::from_geokeys(&user_tm_grad).is_err());

    // EPSG:29702 must reject non-grad/non-degree angular units (e.g. radians 9101, arc-min 9103).
    for bad_ang in [9101u16, 9103, 9104, 9106, 9107, 9108] {
        let keys = gk(|k| {
            k.model_type = Some(1);
            k.projected_cs_type = Some(29702);
            k.geog_angular_units = Some(bad_ang);
        });
        assert!(
            CrsModel::from_geokeys(&keys).is_err(),
            "EPSG:29702 must reject angular unit {bad_ang}"
        );
    }

    // EPSG:29702 with grad angular units (9105) must reject a degree-valued PM (2.33722917)
    // and non-finite / wrong PM values.
    for bad_pm in [2.337_229_17, -2.596_921_3, 10.0, f64::NAN, f64::INFINITY] {
        let keys = gk(|k| {
            k.model_type = Some(1);
            k.projected_cs_type = Some(29702);
            k.geog_angular_units = Some(9105);
            k.prime_meridian = Some(8903);
            k.prime_meridian_long = Some(bad_pm);
        });
        assert!(
            CrsModel::from_geokeys(&keys).is_err(),
            "EPSG:29702 (grad) must reject prime_meridian_long={bad_pm:?}"
        );
    }

    // EPSG:29702 with degree angular units (9102) must reject a grad-valued PM (2.5969213).
    let deg_with_grad_pm = gk(|k| {
        k.model_type = Some(1);
        k.projected_cs_type = Some(29702);
        k.geog_angular_units = Some(9102);
        k.prime_meridian = Some(8903);
        k.prime_meridian_long = Some(2.596_921_3);
    });
    assert!(CrsModel::from_geokeys(&deg_with_grad_pm).is_err());
}

#[test]
fn user_defined_geokeys_all_12_methods_match_proj_9_8_1() {
    let wgs84 = CrsModel::from_epsg(4326).unwrap();

    let cases: Vec<(&str, GeoKeys, f64, f64, f64, f64)> = vec![
        (
            "tm_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(1);
                k.nat_origin_lat = Some(30.0);
                k.nat_origin_long = Some(-90.0);
                k.scale_at_nat_origin = Some(0.9996);
                k.false_easting = Some(500_000.0);
                k.false_northing = Some(100_000.0);
            }),
            -89.5,
            30.5,
            547_980.561_370_084,
            155_512.420_907_071,
        ),
        (
            "tm_ft",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(1);
                k.proj_linear_units = Some(9002);
                k.nat_origin_lat = Some(30.0);
                k.nat_origin_long = Some(-90.0);
                k.scale_at_nat_origin = Some(0.9996);
                k.false_easting = Some(500_000.0 / FT_TO_M);
                k.false_northing = Some(100_000.0 / FT_TO_M);
            }),
            -89.5,
            30.5,
            1_797_836.487_434_658,
            510_211.354_681_992,
        ),
        (
            "tm_usft",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(1);
                k.proj_linear_units = Some(9003);
                k.nat_origin_lat = Some(30.0);
                k.nat_origin_long = Some(-90.0);
                k.scale_at_nat_origin = Some(0.9996);
                k.false_easting = Some(500_000.0 / USFT_TO_M);
                k.false_northing = Some(100_000.0 / USFT_TO_M);
            }),
            -89.5,
            30.5,
            1_797_832.891_761_684,
            510_210.334_259_283,
        ),
        (
            "lcc2sp_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(8);
                k.std_parallel_1 = Some(33.0);
                k.std_parallel_2 = Some(45.0);
                k.false_origin_lat = Some(39.0);
                k.false_origin_long = Some(-96.0);
                k.false_origin_easting = Some(100_000.0);
                k.false_origin_northing = Some(200_000.0);
            }),
            -95.0,
            40.0,
            184_936.655_620_165,
            310_890.416_664_892,
        ),
        (
            "lcc2sp_usft",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(8);
                k.proj_linear_units = Some(9003);
                k.std_parallel_1 = Some(33.0);
                k.std_parallel_2 = Some(45.0);
                k.false_origin_lat = Some(39.0);
                k.false_origin_long = Some(-96.0);
                k.false_origin_easting = Some(100_000.0 / USFT_TO_M);
                k.false_origin_northing = Some(200_000.0 / USFT_TO_M);
            }),
            -95.0,
            40.0,
            606_746.344_313_826,
            1_019_979.642_008_066,
        ),
        (
            "lcc1sp_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(9);
                k.nat_origin_lat = Some(45.0);
                k.nat_origin_long = Some(10.0);
                k.scale_at_nat_origin = Some(0.9998);
                k.false_easting = Some(300_000.0);
                k.false_northing = Some(400_000.0);
            }),
            11.0,
            46.0,
            377_457.668_260_856,
            511_602.940_337_796,
        ),
        (
            "aea_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(11);
                k.std_parallel_1 = Some(29.5);
                k.std_parallel_2 = Some(45.5);
                k.nat_origin_lat = Some(23.0);
                k.nat_origin_long = Some(-96.0);
                k.false_easting = Some(0.0);
                k.false_northing = Some(0.0);
            }),
            -90.0,
            38.0,
            521_541.210_152_001,
            1_679_294.200_947_755,
        ),
        (
            "aea_ft",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(11);
                k.proj_linear_units = Some(9002);
                k.std_parallel_1 = Some(29.5);
                k.std_parallel_2 = Some(45.5);
                k.nat_origin_lat = Some(23.0);
                k.nat_origin_long = Some(-96.0);
                k.false_easting = Some(50_000.0 / FT_TO_M);
                k.false_northing = Some(10_000.0 / FT_TO_M);
            }),
            -90.0,
            38.0,
            1_875_135.203_910_764,
            5_542_303.808_883_71,
        ),
        (
            "polar_n_ts",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(15);
                k.nat_origin_lat = Some(70.0);
                k.straight_vert_pole_long = Some(-45.0);
                k.scale_at_nat_origin = Some(1.0);
                k.false_easting = Some(1000.0);
                k.false_northing = Some(2000.0);
            }),
            -40.0,
            75.0,
            143_401.981_162_237,
            -1_625_662.092_701_202,
        ),
        (
            "polar_s_ts",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(15);
                k.nat_origin_lat = Some(-71.0);
                k.straight_vert_pole_long = Some(0.0);
                k.scale_at_nat_origin = Some(1.0);
                k.false_easting = Some(1000.0);
                k.false_northing = Some(2000.0);
            }),
            10.0,
            -75.0,
            285_571.722_940_527,
            1_615_886.438_689_9,
        ),
        (
            "polar_n_k",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(15);
                k.nat_origin_lat = Some(90.0);
                k.straight_vert_pole_long = Some(0.0);
                k.scale_at_nat_origin = Some(0.994);
                k.false_easting = Some(2_000_000.0);
                k.false_northing = Some(2_000_000.0);
            }),
            10.0,
            80.0,
            2_193_261.936_764_557,
            903_957.091_603_057,
        ),
        (
            "polar_s_k",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(15);
                k.nat_origin_lat = Some(-90.0);
                k.straight_vert_pole_long = Some(0.0);
                k.scale_at_nat_origin = Some(0.994);
                k.false_easting = Some(2_000_000.0);
                k.false_northing = Some(2_000_000.0);
            }),
            10.0,
            -80.0,
            2_193_261.936_764_557,
            3_096_042.908_396_943,
        ),
        (
            "laea_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(10);
                k.center_lat = Some(52.0);
                k.center_long = Some(10.0);
                k.false_easting = Some(4_321_000.0);
                k.false_northing = Some(3_210_000.0);
            }),
            12.0,
            50.0,
            4_464_387.478_877_466,
            2_989_464.314_837_627,
        ),
        (
            "laea_sphere",
            wgs84_user(|k| {
                k.geographic_type = Some(32767);
                k.semi_major_axis = Some(6_370_997.0);
                k.semi_minor_axis = Some(6_370_997.0);
                k.proj_coord_trans = Some(10);
                k.center_lat = Some(45.0);
                k.center_long = Some(-100.0);
                k.false_easting = Some(0.0);
                k.false_northing = Some(0.0);
            }),
            -95.0,
            40.0,
            425_985.937_852_411,
            -542_933.706_375_210,
        ),
        (
            "sinu_sphere",
            wgs84_user(|k| {
                k.geographic_type = Some(32767);
                k.semi_major_axis = Some(6_371_007.181);
                k.semi_minor_axis = Some(6_371_007.181);
                k.proj_coord_trans = Some(24);
                k.center_long = Some(0.0);
                k.false_easting = Some(0.0);
                k.false_northing = Some(0.0);
            }),
            15.0,
            30.0,
            1_444_466.096_803_68,
            3_335_851.559_299_569,
        ),
        (
            "cea_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(28);
                k.std_parallel_1 = Some(30.0);
                k.nat_origin_long = Some(0.0);
                k.false_easting = Some(0.0);
                k.false_northing = Some(0.0);
            }),
            15.0,
            30.0,
            1_447_294.203_763_447,
            3_658_789.324_855_007,
        ),
        (
            "merc1sp_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(7);
                k.nat_origin_long = Some(10.0);
                k.scale_at_nat_origin = Some(0.995);
                k.false_easting = Some(100_000.0);
                k.false_northing = Some(200_000.0);
            }),
            12.0,
            20.0,
            321_525.786_678_615,
            2_447_131.530_850_898,
        ),
        (
            "merc2sp_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(7);
                k.std_parallel_1 = Some(30.0);
                k.nat_origin_long = Some(10.0);
                k.false_easting = Some(100_000.0);
                k.false_northing = Some(200_000.0);
            }),
            12.0,
            20.0,
            292_972.560_501_793,
            2_157_490.962_087_051,
        ),
        (
            "sterea_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(16);
                k.nat_origin_lat = Some(52.15);
                k.nat_origin_long = Some(5.38);
                k.scale_at_nat_origin = Some(0.9999);
                k.false_easting = Some(155_000.0);
                k.false_northing = Some(463_000.0);
            }),
            6.0,
            52.5,
            197_100.165_171_041,
            502_122.249_140_916,
        ),
        (
            "eqc_m",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(17);
                k.std_parallel_1 = Some(30.0);
                k.nat_origin_lat = Some(10.0);
                k.nat_origin_long = Some(20.0);
                k.false_easting = Some(10_000.0);
                k.false_northing = Some(20_000.0);
            }),
            25.0,
            35.0,
            492_431.401_254_483,
            2_788_738.068_460_567,
        ),
        (
            "omerc_a",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(9812);
                k.center_lat = Some(4.0);
                k.center_long = Some(115.0);
                k.azimuth_angle = Some(53.315_820_472_222_2);
                k.rectified_grid_angle = Some(53.130_102_361_111_1);
                k.scale_at_center = Some(0.99984);
                k.false_easting = Some(0.0);
                k.false_northing = Some(0.0);
            }),
            116.0,
            5.0,
            701_050.439_251_475,
            553_885.021_134_388,
        ),
        (
            "omerc_b",
            wgs84_user(|k| {
                k.proj_coord_trans = Some(9815);
                k.center_lat = Some(4.0);
                k.center_long = Some(115.0);
                k.azimuth_angle = Some(53.315_820_472_222_2);
                k.rectified_grid_angle = Some(53.130_102_361_111_1);
                k.scale_at_center = Some(0.99984);
                k.center_easting = Some(590_476.87);
                k.center_northing = Some(442_857.65);
            }),
            116.0,
            5.0,
            701_006.017_486_474,
            553_851.702_422_642,
        ),
    ];

    for (name, keys, lon, lat, rx, ry) in cases {
        let model = CrsModel::from_geokeys(&keys)
            .unwrap_or_else(|e| panic!("{name}: CrsModel::from_geokeys failed: {e}"));
        let fwd = Transformer::new(wgs84.clone(), model.clone());
        let inv = Transformer::new(model, wgs84.clone());
        let (gx, gy) = fwd.point(lon, lat).unwrap();
        let err = (gx - rx).hypot(gy - ry);
        assert!(
            err < 1e-4,
            "{name}: forward mismatch vs PROJ 9.8.1: err={err:.3e} (got=({gx},{gy}), ref=({rx},{ry}))"
        );
        let (rlon, rlat) = inv.point(gx, gy).unwrap();
        let rt_err = (rlon - lon).hypot(rlat - lat);
        assert!(
            rt_err < 1e-8,
            "{name}: roundtrip mismatch: err={rt_err:.3e} deg"
        );
    }
}

#[test]
fn seeded_negative_geokeys_tampering_sweep() {
    let mut state: u64 = 202612131512;
    let mut next_u64 = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };

    let valid_pcs = [3857u16, 32610, 32718, 2065, 5221, 29702, 27700];
    let bad_ang_units = [9101u16, 9103, 9104, 9106, 9107, 9108, 9110];
    let bad_pm_codes = [8902u16, 8904, 8905, 8906, 8907, 8908, 8910, 8911];

    for i in 0..200 {
        let pcs = valid_pcs[(next_u64() as usize) % valid_pcs.len()];
        let keys = gk(|k| {
            k.model_type = Some(1);
            k.projected_cs_type = Some(pcs);
            k.proj_linear_units = Some(9001);
            match i % 4 {
                0 => {
                    k.geog_angular_units =
                        Some(bad_ang_units[(next_u64() as usize) % bad_ang_units.len()]);
                }
                1 => {
                    k.prime_meridian =
                        Some(bad_pm_codes[(next_u64() as usize) % bad_pm_codes.len()]);
                }
                2 => {
                    let delta = 0.5 + ((next_u64() % 1000) as f64) * 0.1;
                    k.prime_meridian_long =
                        Some(if (next_u64() & 1) == 0 { delta } else { -delta });
                    if pcs == 29702 {
                        k.geog_angular_units = Some(9105);
                        k.prime_meridian_long = Some(2.596_921_3 + delta);
                    } else if pcs == 2065 || pcs == 5221 {
                        k.prime_meridian_long = Some(-17.666_666_666_666_668 - delta);
                    }
                }
                _ => {
                    k.proj_linear_units = Some(if (next_u64() & 1) == 0 { 9002 } else { 9003 });
                }
            }
        });
        assert!(
            CrsModel::from_geokeys(&keys).is_err(),
            "case {i} (pcs={pcs}) unexpectedly accepted tampered GeoKeys: {keys:?}"
        );
    }
}
