use super::*;
use crate::Affine2D;

#[test]
fn fits_exact_affine_and_nonlinear_quadratic_gcps() {
    // 9 exact affine GCPs matching odd/gcp_affine.tif layout
    let mut tp = Vec::new();
    for &row in &[0.0, 256.0, 511.999] {
        for &col in &[0.0, 256.0, 511.999] {
            let x = -122.5 + col * 0.0005;
            let y = 37.9 - row * 0.0005;
            tp.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
        }
    }
    let fit = fit_gcps(&tp, false).unwrap();
    assert!(
        fit.poly().is_none(),
        "exact affine GCPs should use zero-overhead Affine2D"
    );
    assert!(fit.residual_px() < 1e-9, "residual={}", fit.residual_px());
    let (x, y) = fit.affine().forward(200.0, 200.0);
    assert!((x - (-122.4)).abs() < 1e-10);
    assert!((y - 37.8).abs() < 1e-10);

    // 9 nonlinear (quadratic bow) GCPs -> should select order-2 polynomial with near-zero residual
    let mut tp2 = Vec::new();
    for &row in &[0.0, 256.0, 512.0] {
        for &col in &[0.0, 256.0, 512.0] {
            let u = col / 512.0;
            let v = row / 512.0;
            let x = 10.0 + 0.5 * u + 0.02 * u * v + 0.01 * v * v;
            let y = 45.0 - 0.5 * v - 0.015 * u * u;
            tp2.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
        }
    }
    let fit2 = fit_gcps(&tp2, false).unwrap();
    let poly = fit2
        .poly()
        .expect("nonlinear GCPs should fit order-2 GcpPoly");
    assert_eq!(poly.order(), 2);
    assert!(
        fit2.residual_px() < 0.2,
        "poly residual={}",
        fit2.residual_px()
    );
    let (x, y) = poly.pixel_to_crs(128.0, 384.0);
    let (rc, rr) = poly.crs_to_pixel(x, y);
    assert!((rc - 128.0).abs() < 0.2 && (rr - 384.0).abs() < 0.2);

    // Overview scaling preserves exact CRS mapping
    let ov = poly.scaled_for_overview(2.0, 2.0);
    let (ox, oy) = ov.pixel_to_crs(64.0, 192.0);
    assert!((ox - x).abs() < 1e-12 && (oy - y).abs() < 1e-12);
    let (oc, or) = ov.crs_to_pixel(x, y);
    assert!((oc * 2.0 - rc).abs() < 1e-10 && (or * 2.0 - rr).abs() < 1e-10);
}

#[test]
fn fit_gcps_exact_affine_and_pixel_is_point_shift() {
    // Exact affine: x = 10*col + 2*row + 500_000, y = -1*col - 10*row + 4_500_000
    let true_aff = Affine2D {
        a: 10.0,
        b: 2.0,
        c: 500_000.0,
        d: -1.0,
        e: -10.0,
        f: 4_500_000.0,
    };
    let pts = [(0.0, 0.0), (100.0, 0.0), (0.0, 80.0), (100.0, 80.0)];
    let mut tiepoints = Vec::new();
    for &(col, row) in &pts {
        let (x, y) = true_aff.forward(col, row);
        tiepoints.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
    }

    let fit = fit_gcps(&tiepoints, false).unwrap();
    assert!(fit.poly().is_none());
    assert!(fit.residual_px() < 1e-9, "residual={}", fit.residual_px());
    assert!((fit.affine().a - true_aff.a).abs() < 1e-9);
    assert!((fit.affine().b - true_aff.b).abs() < 1e-9);
    assert!((fit.affine().c - true_aff.c).abs() < 1e-6);
    assert!((fit.affine().d - true_aff.d).abs() < 1e-9);
    assert!((fit.affine().e - true_aff.e).abs() < 1e-9);
    assert!((fit.affine().f - true_aff.f).abs() < 1e-6);

    // pixel_is_point shifts tiepoint (col, row) by +0.5
    let fit_pt = fit_gcps(&tiepoints, true).unwrap();
    assert!(fit_pt.poly().is_none());
    let (x0, y0) = fit_pt.affine().forward(0.5, 0.5);
    assert!((x0 - 500_000.0).abs() < 1e-6);
    assert!((y0 - 4_500_000.0).abs() < 1e-6);
}

#[test]
fn fit_gcps_rejects_too_few_collinear_and_non_finite() {
    // Fewer than 3 GCPs (0, 1, 2, and 17 floats = 2 full + partial)
    assert!(matches!(
        fit_gcps(&[], false),
        Err(CrsError::InvalidGcp { .. })
    ));
    assert!(matches!(
        fit_gcps(&[0.0; 12], false),
        Err(CrsError::InvalidGcp { .. })
    ));
    assert!(matches!(
        fit_gcps(&[0.0; 17], false),
        Err(CrsError::InvalidGcp { .. })
    ));

    let mut tiepoints = vec![
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 100.0,
        0.0,
    ];
    let ok = fit_gcps(&tiepoints, false).unwrap();
    assert_eq!(ok, fit_gcps(&tiepoints, false).unwrap());
    tiepoints.push(42.0);
    assert!(matches!(
        fit_gcps(&tiepoints, false),
        Err(CrsError::InvalidGcp { .. })
    ));

    // Non-finite value in tiepoints
    let bad_nan = [
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        10.0,
        0.0,
        0.0,
        100.0,
        0.0,
        0.0,
        0.0,
        10.0,
        0.0,
        f64::NAN,
        100.0,
        0.0,
    ];
    assert!(matches!(
        fit_gcps(&bad_nan, false),
        Err(CrsError::InvalidGcp { .. })
    ));

    // Collinear GCPs (singular)
    let collinear = [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 0.0, 100.0, 100.0, 0.0, 20.0, 20.0, 0.0, 200.0,
        200.0, 0.0,
    ];
    assert!(matches!(
        fit_gcps(&collinear, false),
        Err(CrsError::InvalidGcp { .. })
    ));
}

#[test]
fn fitted_quadratic_inverts_between_controls() {
    let mut tiepoints = Vec::new();
    for row in [0.0, 50.0, 100.0] {
        for col in [0.0, 50.0, 100.0] {
            tiepoints.extend([col, row, 0.0, col + 0.01 * col * col, row, 0.0]);
        }
    }
    let poly = fit_gcps(&tiepoints, false).unwrap().into_parts().1.unwrap();
    let (x, y) = poly.pixel_to_crs(25.0, 25.0);
    assert!((x - 31.25).hypot(y - 25.0) < 1e-9);
    let (col, row) = poly.crs_to_pixel(31.25, 25.0);
    assert!((col - 25.0).hypot(row - 25.0) < 1e-9, "({col}, {row})");
}

#[test]
fn fit_gcps_order2_and_order3_polynomial_and_overview_scaling() {
    // Order-2 warp with 9 GCPs (3x3 grid) -> should pick order 2
    let mut tiepoints2 = Vec::new();
    for r in [0.0, 50.0, 100.0] {
        for c in [0.0, 50.0, 100.0] {
            let x = 1000.0 + 10.0 * c + 0.005 * c * c + 0.002 * c * r;
            let y = 2000.0 - 10.0 * r - 0.004 * r * r;
            tiepoints2.extend_from_slice(&[c, r, 0.0, x, y, 0.0]);
        }
    }
    let fit2 = fit_gcps(&tiepoints2, false).unwrap();
    let poly2 = fit2.poly().expect("expected order-2 GcpPoly");
    assert_eq!(poly2.order(), 2);
    assert!(fit2.residual_px() < 0.05, "residual={}", fit2.residual_px());
    let (x_mid, y_mid) = poly2.pixel_to_crs(25.0, 75.0);
    let (c_back, r_back) = poly2.crs_to_pixel(x_mid, y_mid);
    assert!((c_back - 25.0).abs() < 0.05);
    assert!((r_back - 75.0).abs() < 0.05);

    // Overview scaling (2x in col, 4x in row) preserves CRS mapping
    let poly2_ov = poly2.scaled_for_overview(2.0, 4.0);
    let (x_ov, y_ov) = poly2_ov.pixel_to_crs(12.5, 18.75);
    assert!((x_ov - x_mid).abs() < 1e-9);
    assert!((y_ov - y_mid).abs() < 1e-9);
    let (c_ov, r_ov) = poly2_ov.crs_to_pixel(x_mid, y_mid);
    assert!((c_ov - c_back / 2.0).abs() < 1e-9);
    assert!((r_ov - r_back / 4.0).abs() < 1e-9);

    // Order-3 warp with 16 GCPs (4x4 grid) -> should pick order 3
    let mut tiepoints3 = Vec::new();
    for r in [0.0, 30.0, 60.0, 90.0] {
        for c in [0.0, 30.0, 60.0, 90.0] {
            let x = 500.0 + 10.0 * c + 1e-5 * c * c * c + 2e-5 * c * r * r;
            let y = 800.0 - 10.0 * r - 1.5e-5 * r * r * r;
            tiepoints3.extend_from_slice(&[c, r, 0.0, x, y, 0.0]);
        }
    }
    let fit3 = fit_gcps(&tiepoints3, false).unwrap();
    let poly3 = fit3.poly().expect("expected order-3 GcpPoly");
    assert_eq!(poly3.order(), 3);
    assert!(fit3.residual_px() < 0.05, "residual={}", fit3.residual_px());
    let (x3, y3) = poly3.pixel_to_crs(45.0, 45.0);
    let (c3, r3) = poly3.crs_to_pixel(x3, y3);
    assert!((c3 - 45.0).abs() < 0.05);
    assert!((r3 - 45.0).abs() < 0.05);

    // Only 4 non-linear GCPs (< 6) cannot fit order-2, falls back to affine
    let fit_small = fit_gcps(&tiepoints2[..24], false).unwrap();
    assert!(fit_small.poly().is_none());
    assert!(fit_small.residual_px() > 0.05);
}

#[test]
fn fitted_cubic_inverts_off_center_uv2_term() {
    let mut tiepoints = Vec::new();
    for c in [0.0, 25.0, 50.0, 75.0, 100.0] {
        for r in [0.0, 25.0, 50.0, 75.0, 100.0] {
            let x = c + 1e-4 * c * r * r;
            let y = r + 5e-5 * c * r * r;
            tiepoints.extend_from_slice(&[c, r, 0.0, x, y, 0.0]);
        }
    }
    let fit = fit_gcps(&tiepoints, false).unwrap();
    let poly = fit.poly().expect("order-3 polynomial fit");
    assert_eq!(poly.order(), 3);
    let (x, y) = poly.pixel_to_crs(80.0, 85.0);
    let (col, row) = poly.crs_to_pixel(x, y);
    assert!((col - 80.0).abs() < 1e-9, "got col={col}");
    assert!((row - 85.0).abs() < 1e-9, "got row={row}");
}

#[test]
fn fitted_cubic_damped_newton_converges_when_unit_step_overshoots() {
    let mut tiepoints = Vec::new();
    for iy in 0..5 {
        for ix in 0..5 {
            let col = ix as f64 * 250.0;
            let row = iy as f64 * 250.0;
            let u = (col - 500.0) / 500.0;
            let v = (row - 500.0) / 500.0;
            let x = 1000.0 * (u + 0.5 * u * v * v);
            let y = 1000.0 * (v + 2.0 * u * v * v + 1.5 * v * v * v);
            tiepoints.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
        }
    }
    let fit = fit_gcps(&tiepoints, false).unwrap();
    let poly = fit.poly().expect("order-3 polynomial fit");
    assert_eq!(poly.order(), 3);
    assert!(
        fit.residual_px() < 1e-9,
        "residual_px={}",
        fit.residual_px()
    );
    let (x, y) = poly.pixel_to_crs(0.0, 722.2);
    let (col, row) = poly.crs_to_pixel(x, y);
    assert!((col - 0.0).hypot(row - 722.2) < 1e-9, "({col}, {row})");
}
