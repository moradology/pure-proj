//! Regression tests for moradology/pure-proj#131 and moradology/pure-proj#132.

use pure_proj::projections::{Equirectangular, Krovak, KrovakParams};
use pure_proj::sensor::fit_gcps;
use pure_proj::{
    Affine2D, Bounds, CrsModel, Ellipsoid, HelmertTransform, LinearUnit, Projection, Transformer,
};

// ---------------------------------------------------------------------------
// #131: wgs84_bounds_affine edge densification on strongly curved projections
// ---------------------------------------------------------------------------

#[test]
fn issue_131_wgs84_bounds_affine_captures_curved_edges_on_large_projected_extents() {
    // Low-zoom tiles in strongly curved projections (CanadianNAD83_LCC EPSG:3978,
    // NZTM2000Quad EPSG:2193, LINZAntarticaMapTilegrid EPSG:5482) previously under-reported
    // WGS84 bounds by 0.23°–10.6° when walking only 8 segments per edge.
    let cases: &[(&str, u32, [f64; 4])] = &[
        (
            "EPSG:3978 Canadian LCC wide tile",
            3978,
            [-5_000_000.0, 0.0, 5_000_000.0, 4_000_000.0],
        ),
        (
            "EPSG:2193 NZTM far-south tile",
            2193,
            [-2_000_000.0, 2_000_000.0, 5_000_000.0, 6_000_000.0],
        ),
        (
            "EPSG:5482 Antarctica Polar Stereo off-pole tile",
            5482,
            [3_000_000.0, 2_000_000.0, 5_500_000.0, 4_500_000.0],
        ),
    ];

    for &(label, epsg, [x0, y0, x1, y1]) in cases {
        let crs = CrsModel::from_epsg(epsg).unwrap_or_else(|e| panic!("EPSG:{epsg}: {e}"));
        let w = 256u32;
        let h = 256u32;
        let affine = Affine2D::from_gdal([
            x0,
            (x1 - x0) / f64::from(w),
            0.0,
            y1,
            0.0,
            -(y1 - y0) / f64::from(h),
        ]);
        let gb = crs.wgs84_bounds_affine(&affine, w, h);

        // Dense reference (200 segments per edge, matching pyproj densify_pts=201).
        let mut ref_south = f64::INFINITY;
        let mut ref_north = f64::NEG_INFINITY;
        for edge in 0..4 {
            for i in 0..=200 {
                let t = f64::from(i) / 200.0;
                let (x, y) = match edge {
                    0 => (x0 + t * (x1 - x0), y0),
                    1 => (x0 + t * (x1 - x0), y1),
                    2 => (x0, y0 + t * (y1 - y0)),
                    _ => (x1, y0 + t * (y1 - y0)),
                };
                let (lon, lat) = crs.to_lonlat_deg_raw(x, y);
                if lon.is_finite() && lat.is_finite() {
                    ref_south = ref_south.min(lat);
                    ref_north = ref_north.max(lat);
                }
            }
        }
        assert!(
            (gb.south - ref_south).abs() < 0.05,
            "{label}: south={} vs dense ref={ref_south}",
            gb.south
        );
        assert!(
            (gb.north - ref_north).abs() < 0.05,
            "{label}: north={} vs dense ref={ref_north}",
            gb.north
        );
    }
}

// ---------------------------------------------------------------------------
// #132.1: fit_gcps must not overfit noise into a cubic at >= 10 GCPs
// ---------------------------------------------------------------------------

#[test]
fn issue_132_fit_gcps_does_not_overfit_noisy_affine_at_10_gcps() {
    // Exact minimal reproducer from issue #132 (ground truth x = col, y = -row with σ = 0.3 px).
    let gcps: [f64; 60] = [
        452.0, 560.0, 0.0, 452.3, -560.2, 0.0, //
        508.0, 587.0, 0.0, 508.1, -586.7, 0.0, //
        630.0, 793.0, 0.0, 630.2, -792.9, 0.0, //
        91.0, 810.0, 0.0, 91.0, -810.1, 0.0, //
        982.0, 965.0, 0.0, 981.8, -965.3, 0.0, //
        157.0, 15.0, 0.0, 156.9, -15.0, 0.0, //
        190.0, 242.0, 0.0, 190.3, -241.9, 0.0, //
        441.0, 842.0, 0.0, 440.6, -842.1, 0.0, //
        500.0, 662.0, 0.0, 499.8, -661.9, 0.0, //
        998.0, 996.0, 0.0, 998.3, -996.4, 0.0, //
    ];

    let fit = fit_gcps(&gcps, false).expect("10 noisy GCPs should fit");
    assert!(
        fit.poly().is_none(),
        "noisy affine at 10 GCPs must not promote to polynomial, got order={:?}",
        fit.poly().map(|p| p.order())
    );

    // Check pixel (950, 50) (was (8134.60, -10791.16) with cubic overfitting!) and a 10x10 grid.
    let (px, py) = fit.affine().forward(950.0, 50.0);
    assert!(
        (px - 950.0).hypot(py - (-50.0)) < 1.0,
        "pixel (950, 50) -> ({px}, {py}), expected ~(950, -50)"
    );
    let mut max_err = 0.0f64;
    for r in 0..10 {
        for c in 0..10 {
            let col = f64::from(c) * 100.0 + 50.0;
            let row = f64::from(r) * 100.0 + 50.0;
            let (x, y) = fit.affine().forward(col, row);
            max_err = max_err.max((x - col).hypot(y + row));
        }
    }
    assert!(
        max_err < 1.0,
        "max in-image error on 10x10 grid should be < 1 px, got {max_err}"
    );
}

#[test]
fn issue_132_fit_gcps_selects_order_2_not_3_for_noisy_quadratic_with_16_gcps() {
    // 4x4 grid of a true quadratic warp with small deterministic noise (~0.2 px):
    // should select order 2 and NOT overfit to order 3.
    let noise: [(f64, f64); 16] = [
        (0.15, -0.10),
        (-0.20, 0.12),
        (0.08, 0.18),
        (-0.14, -0.09),
        (-0.11, 0.16),
        (0.19, -0.13),
        (-0.07, -0.17),
        (0.12, 0.05),
        (0.06, -0.19),
        (-0.18, 0.07),
        (0.13, 0.11),
        (-0.09, -0.15),
        (-0.16, 0.09),
        (0.10, -0.12),
        (-0.05, 0.14),
        (0.17, -0.08),
    ];
    let mut gcps = Vec::with_capacity(16 * 6);
    let mut idx = 0;
    for iy in 0..4 {
        for ix in 0..4 {
            let col = f64::from(ix) * 300.0;
            let row = f64::from(iy) * 300.0;
            let (nx, ny) = noise[idx];
            idx += 1;
            let x = col + 5e-5 * col * col + nx;
            let y = -row - 4e-5 * row * row + ny;
            gcps.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
        }
    }
    let fit = fit_gcps(&gcps, false).expect("16 noisy quadratic GCPs should fit");
    let poly = fit
        .poly()
        .expect("true quadratic warp should promote to order 2");
    assert_eq!(
        poly.order(),
        2,
        "noisy quadratic with 16 GCPs must stay at order 2 rather than overfitting to order 3"
    );
}

// ---------------------------------------------------------------------------
// #132.2: Line-pole projections detect poles away from central meridian (x=0)
// ---------------------------------------------------------------------------

#[test]
fn issue_132_line_pole_bounds_detect_poles_away_from_central_meridian() {
    // 1. EPSG:8857 (Equal Earth) -> EPSG:4326, off-meridian north polar box.
    let tr_8857 = Transformer::from_epsg(8857, 4326).unwrap();
    let b = tr_8857
        .bounds(Bounds::new(1.0e6, 8.0e6, 2.0e6, 8.4e6))
        .unwrap();
    assert!(
        (b.max_y - 90.0).abs() < 1e-6,
        "EPSG:8857 north must reach 90.0, got {b:?}"
    );
    assert!(
        (b.min_x - 16.2328).abs() < 1e-2 && (b.max_x - 35.2372).abs() < 1e-2,
        "EPSG:8857 lon span must match pyproj (16.2328..35.2372), got {b:?}"
    );

    // 2. EPSG:6933 (Cylindrical Equal Area) -> EPSG:4326, off-meridian north polar box.
    let tr_6933 = Transformer::from_epsg(6933, 4326).unwrap();
    let b = tr_6933
        .bounds(Bounds::new(1.0e6, 7.0e6, 2.0e6, 7.4e6))
        .unwrap();
    assert!(
        (b.max_y - 90.0).abs() < 1e-6,
        "EPSG:6933 north must reach 90.0, got {b:?}"
    );
    assert!(
        (b.min_x - 10.3642).abs() < 1e-2 && (b.max_x - 20.7283).abs() < 1e-2,
        "EPSG:6933 lon span must remain narrow (10.3642..20.7283), got {b:?}"
    );

    // 3. EPSG:3410 (Cylindrical Equal Area) -> EPSG:4326, off-meridian south polar box.
    let tr_3410 = Transformer::from_epsg(3410, 4326).unwrap();
    let b = tr_3410
        .bounds(Bounds::new(-3.0e6, -7.4e6, -2.0e6, -7.0e6))
        .unwrap();
    assert!(
        (b.min_y - (-90.0)).abs() < 1e-6,
        "EPSG:3410 south must reach -90.0, got {b:?}"
    );
    assert!(
        b.max_x - b.min_x < 40.0,
        "EPSG:3410 line-pole box must not widen to [-180, 180], got {b:?}"
    );

    // 4. CrsModel::poles_inside_raster and wgs84_bounds_affine also detect off-meridian line poles.
    let crs_8857 = CrsModel::from_epsg(8857).unwrap();
    let affine = Affine2D::from_gdal([1.0e6, 1.0e6 / 100.0, 0.0, 8.4e6, 0.0, -0.4e6 / 100.0]);
    assert_eq!(
        crs_8857.poles_inside_raster(&affine, 100.0, 100.0, true),
        pure_proj::Poles {
            north: true,
            south: false
        }
    );
    let gb = crs_8857.wgs84_bounds_affine(&affine, 100, 100);
    assert!((gb.north - 90.0).abs() < 1e-6, "got {gb:?}");
    assert!(gb.lon.width() < 30.0, "got {gb:?}");

    // 5. Box past the Equal Earth pole segment's x-extent must NOT falsely claim a pole.
    let far_east_affine =
        Affine2D::from_gdal([1.5e7, 1.0e6 / 100.0, 0.0, 8.4e6, 0.0, -0.4e6 / 100.0]);
    assert_eq!(
        crs_8857.poles_inside_raster(&far_east_affine, 100.0, 100.0, true),
        pure_proj::Poles {
            north: false,
            south: false
        }
    );
}

// ---------------------------------------------------------------------------
// #132.3: Same-datum transforms skip 2D WGS84 Helmert pivot
// ---------------------------------------------------------------------------

#[test]
fn issue_132_same_datum_transforms_skip_wgs84_pivot_drift() {
    // 1. Exact EPSG:4121 -> EPSG:2100 (GGRS87) oracle point from issue #132 (requires `epsg-extended`).
    #[cfg(feature = "epsg-extended")]
    {
        let tr = Transformer::from_epsg(4121, 2100).unwrap();
        let (lon, lat) = (27.116_583_371_675_944, 43.193_897_226_212_31);
        let (x, y) = tr.point(lon, lat).unwrap();
        // pyproj: (753235.3906, 4787063.6970); previously off by 3.2 mm.
        assert!(
            (x - 753_235.390_6).abs() < 1e-4 && (y - 4_787_063.697_0).abs() < 1e-4,
            "EPSG:4121 -> 2100 got ({x:.6}, {y:.6})"
        );
        let (rlon, rlat) = tr.inverse().point(x, y).unwrap();
        assert!(
            (rlon - lon).abs() < 1e-11 && (rlat - lat).abs() < 1e-11,
            "EPSG:4121 <-> 2100 roundtrip drift: ({rlon}, {rlat}) vs ({lon}, {lat})"
        );

        // Batch AoS and SoA must match scalar point() with zero datum-pivot drift.
        let mut aos = [[lon, lat]];
        assert_eq!(tr.points(&mut aos), 1);
        assert!(
            (aos[0][0] - x).abs() < 1e-6 && (aos[0][1] - y).abs() < 1e-6,
            "AoS ({}, {}) vs scalar ({x}, {y})",
            aos[0][0],
            aos[0][1]
        );
        let (mut xs, mut ys) = ([lon], [lat]);
        assert_eq!(tr.points_soa(&mut xs, &mut ys), 1);
        assert!(
            (xs[0] - x).abs() < 1e-6 && (ys[0] - y).abs() < 1e-6,
            "SoA ({}, {}) vs scalar ({x}, {y})",
            xs[0],
            ys[0]
        );
    }

    // 2. All other non-WGS84 EPSG geographic <-> projected pairs from issue #132.
    let pairs: &[(u32, u32, f64, f64)] = &[
        (4267, 26717, -81.5, 42.3), // NAD27
        (4150, 2056, 7.45, 46.95),  // CH1903+
        (4149, 21781, 7.45, 46.95), // CH1903
        (4277, 27700, -1.5, 52.5),  // OSGB36
    ];
    for &(geog, proj, lo, la) in pairs {
        let tr = Transformer::from_epsg(geog, proj).unwrap();
        let (px, py) = tr.point(lo, la).unwrap();
        let (rlo, rla) = tr.inverse().point(px, py).unwrap();
        assert!(
            (rlo - lo).abs() < 1e-10 && (rla - la).abs() < 1e-10,
            "EPSG:{geog} <-> {proj} roundtrip drift: ({rlo}, {rla}) vs ({lo}, {la})"
        );
        // Also verify batch matches scalar.
        let mut pts = [[lo, la]];
        assert_eq!(tr.points(&mut pts), 1);
        assert!(
            (pts[0][0] - px).abs() < 1e-6 && (pts[0][1] - py).abs() < 1e-6,
            "EPSG:{geog} -> {proj} batch ({}, {}) vs scalar ({px}, {py})",
            pts[0][0],
            pts[0][1]
        );
    }

    // 3. Shifted sphere (+proj=eqc +R=6371000 +towgs84=...) from issue #132 (was 25.4 m drift!).
    let sphere = Ellipsoid::sphere(6_371_000.0);
    let helmert = HelmertTransform::position_vector(
        sphere,
        [-60.6, 38.06, -489.13],
        [0.673, -0.657, -0.028],
        5.861,
    );
    let src_geog = CrsModel::WGS84.with_helmert(helmert);
    let dst_eqc = CrsModel::new(Projection::Equirectangular(Equirectangular::new(
        sphere, 0.0, 0.0, 0.0, 0.0, 0.0,
    )))
    .with_helmert(helmert);
    let tr_sphere = src_geog.transformer_to(&dst_eqc);
    let (lo, la) = (28.114, -56.420);
    let (sx, sy) = tr_sphere.point(lo, la).unwrap();
    let expected_x = 6_371_000.0 * lo.to_radians();
    let expected_y = 6_371_000.0 * la.to_radians();
    assert!(
        (sx - expected_x).abs() < 1e-6 && (sy - expected_y).abs() < 1e-6,
        "shifted sphere EQC drift: got ({sx}, {sy}), expected ({expected_x}, {expected_y})"
    );
}

// ---------------------------------------------------------------------------
// #132.4: Krovak east_north false origin sign matches PROJ
// ---------------------------------------------------------------------------

#[test]
fn issue_132_krovak_east_north_false_origin_matches_proj() {
    let krovak = Krovak::new(KrovakParams {
        ellip: Ellipsoid::BESSEL_1841,
        lat0_deg: 49.5,
        lon0_deg: 42.5 - 17.666_666_666_666_668,
        azimuth_deg: 30.288_139_752_777_78,
        pseudo_std_parallel_deg: 78.5,
        k0: 0.9999,
        false_easting: 1000.0,
        false_northing: 2000.0,
        east_north: true,
    });

    let lon = 15.0_f64.to_radians();
    let lat = 50.0_f64.to_radians();
    let (x, y) = krovak.forward(lon, lat);
    // pyproj oracle from issue #132: (-704105.6899, -1060219.6008)
    assert!(
        (x - (-704_105.689_9)).abs() < 1e-3 && (y - (-1_060_219.600_8)).abs() < 1e-3,
        "Krovak east_north with FE=1000, FN=2000: got ({x:.4}, {y:.4}), expected (-704105.6899, -1060219.6008)"
    );

    let (rlon, rlat) = krovak.inverse(x, y);
    assert!(
        (rlon.to_degrees() - 15.0).abs() < 1e-10 && (rlat.to_degrees() - 50.0).abs() < 1e-10,
        "Krovak east_north inverse roundtrip failed: ({}, {})",
        rlon.to_degrees(),
        rlat.to_degrees()
    );

    // Also verify non-metre linear unit roundtrips cleanly for both east_north orientations.
    for east_north in [true, false] {
        let model = CrsModel::new(Projection::Krovak(Krovak::new(KrovakParams {
            ellip: Ellipsoid::BESSEL_1841,
            lat0_deg: 49.5,
            lon0_deg: 24.833_333_333_333_332,
            azimuth_deg: 30.288_139_752_777_78,
            pseudo_std_parallel_deg: 78.5,
            k0: 0.9999,
            false_easting: 1000.0,
            false_northing: 2000.0,
            east_north,
        })))
        .with_linear_unit(LinearUnit::FOOT);
        let wgs84 = CrsModel::WGS84;
        let tr = wgs84.transformer_to(&model);
        let (fx, fy) = tr.point(15.0, 50.0).unwrap();
        let (ilo, ila) = tr.inverse().point(fx, fy).unwrap();
        assert!(
            (ilo - 15.0).abs() < 1e-10 && (ila - 50.0).abs() < 1e-10,
            "Krovak (east_north={east_north}, ft) roundtrip failed: ({ilo}, {ila})"
        );
    }
}
