//! Mathematical & round-trip inversion oracle for order-3 (cubic) `GcpPoly::crs_to_pixel`.
//!
//! Verifies that `GcpPoly`'s Newton-Raphson inverse refinement recovers exact pixel coordinates
//! (`< 1e-9` px) for invertible cubic warps — especially those with a nonzero `u * v^2` monomial
//! term (`c[8]`), such as Brown–Conrady radial lens distortion `x = u + k * u * (u^2 + v^2)`
//! and pure `u * v^2` shear warps — across both full-resolution and overview-scaled polynomials.

use pure_proj::sensor::fit_gcps;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    fn next_signed(&mut self) -> f64 {
        2.0 * self.next_f64() - 1.0
    }
}

/// Generate a 5x5 grid of 25 GCP 6-tuples over `[0, 1000] x [0, 1000]` mapped by `f(u, v)`
/// where `u = (col - 500) / 500` and `v = (row - 500) / 500` in `[-1, 1]`.
fn build_grid_tiepoints(f: impl Fn(f64, f64) -> (f64, f64)) -> Vec<f64> {
    let mut tps = Vec::with_capacity(25 * 6);
    for iy in 0..5 {
        for ix in 0..5 {
            let col = ix as f64 * 250.0;
            let row = iy as f64 * 250.0;
            let u = (col - 500.0) / 500.0;
            let v = (row - 500.0) / 500.0;
            let (x, y) = f(u, v);
            tps.extend_from_slice(&[col, row, 0.0, x, y, 0.0]);
        }
    }
    tps
}

#[test]
fn brown_conrady_radial_distortion_inverts_to_machine_precision() {
    // Classic photogrammetric radial barrel/pincushion distortion:
    //   x = 500_000 + 10_000 * (u + k * u * (u^2 + v^2))
    //   y = 4_000_000 - 10_000 * (v + k * v * (u^2 + v^2))
    // Both `u * v^2` (c[8] in x) and `u^2 * v` (c[7] in y) are active with coefficient `k`.
    let mut failures = Vec::new();
    let mut total = 0usize;

    for &k in &[0.08_f64, 0.25, 0.6, 1.0, 1.5, -0.08, -0.12] {
        let warp = |u: f64, v: f64| -> (f64, f64) {
            let r2 = u * u + v * v;
            let x = 500_000.0 + 10_000.0 * (u + k * u * r2);
            let y = 4_000_000.0 - 10_000.0 * (v + k * v * r2);
            (x, y)
        };
        let tps = build_grid_tiepoints(warp);
        let fit = fit_gcps(&tps, false).expect("cubic radial fit should succeed");
        let poly = fit.poly().expect("radial distortion must select GcpPoly");
        assert_eq!(poly.order(), 3, "k={k} should select order-3 polynomial");

        // Test 9x9 interior and corner pixels (81 points per distortion strength).
        for iy in 0..9 {
            for ix in 0..9 {
                total += 1;
                let col = ix as f64 * 125.0;
                let row = iy as f64 * 125.0;
                let (x, y) = poly.pixel_to_crs(col, row);
                let (pc, pr) = poly.crs_to_pixel(x, y);
                let err_px = (pc - col).hypot(pr - row);
                if !(err_px.is_finite() && err_px < 1e-9) {
                    failures.push(format!(
                        "k={k} ({col},{row}): got=({pc:.6},{pr:.6}), err_px={err_px:.3e}"
                    ));
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "radial distortion cubic inversion failures ({}/{total}):\n{}",
        failures.len(),
        failures
            .iter()
            .take(15)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn pure_uv2_cubic_warp_exact_analytical_inverse_and_overview_scaling() {
    // Pure `u * v^2` + `v^3` cubic warp, strictly invertible everywhere on [-1, 1]^2:
    //   x(u, v) = 1000 * (u + 0.5 * u * v^2)
    //   y(u, v) = 1000 * (v + 2.0 * u * v^2 + 1.5 * v^3)
    // Exact ∂y/∂v = 1 + 4*u*v + 4.5*v^2 >= 1 - 4|v| + 4.5*v^2 = 1/9 + 4.5(|v| - 4/9)^2 >= 1/9 > 0
    // everywhere on [-1, 1]^2. Because the reverse cubic fit starts outside the unit-step
    // Newton basin near (u = -1, v = 4/9), undamped Newton overshoots on iteration 0 and exits
    // early with ~122 px error; damped Newton backtracking converges to machine precision.
    let warp = |u: f64, v: f64| -> (f64, f64) {
        (
            1000.0 * (u + 0.5 * u * v * v),
            1000.0 * (v + 2.0 * u * v * v + 1.5 * v * v * v),
        )
    };
    let tps = build_grid_tiepoints(warp);
    let fit = fit_gcps(&tps, false).expect("pure u*v^2 cubic fit");
    let poly = fit.poly().expect("expected cubic GcpPoly");
    assert_eq!(poly.order(), 3);
    assert!(
        fit.residual_px() < 1e-9,
        "exact cubic GCP fit residual should be < 1e-9 px, got {:.3e}",
        fit.residual_px()
    );

    let ov = poly.scaled_for_overview(4.0, 2.0);
    let mut failures = Vec::new();
    let mut total = 0usize;
    for &(col, row) in &[
        (0.0, 0.0),
        (1000.0, 1000.0),
        (125.0, 875.0),
        (875.0, 125.0),
        (333.3, 777.7),
        (950.0, 920.0),
        (0.0, 722.2),
        (50.0, 750.0),
    ] {
        total += 2;
        let (x, y) = poly.pixel_to_crs(col, row);
        let (pc, pr) = poly.crs_to_pixel(x, y);
        let err = (pc - col).hypot(pr - row);
        if !(err.is_finite() && err < 1e-9) {
            failures.push(format!("full ({col},{row}): err={err:.3e}"));
        }

        let (ox, oy) = ov.pixel_to_crs(col / 4.0, row / 2.0);
        let (opc, opr) = ov.crs_to_pixel(ox, oy);
        let oerr = (opc - col / 4.0).hypot(opr - row / 2.0);
        if !(oerr.is_finite() && oerr < 1e-9) {
            failures.push(format!("overview ({col},{row}): err={oerr:.3e}"));
        }
    }
    assert!(
        failures.is_empty(),
        "pure u*v^2 inversion failures ({}/{total}):\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn seeded_200_cubic_gcp_inversion_sweep() {
    const SEED: u64 = 2026_1213_1425;
    const CASES: usize = 200;
    let mut rng = SplitMix64(SEED);
    let mut failures = Vec::new();

    for i in 0..CASES {
        // Generate a strictly invertible cubic warp with strong `u * v^2` term (`c[8]`) in y
        // stabilized by `c[9] * v^3` so exact ∂y/∂v = 1 + 2*c8*u*v + 3*c9*v^2 >= 0.15 everywhere
        // on [-1, 1]^2 (requiring c8^2 < 3 * c9 * 0.85).
        let a2 = [
            0.02 * rng.next_signed(),
            0.02 * rng.next_signed(),
            0.02 * rng.next_signed(),
        ];
        let c8_x = 0.2 + 0.6 * rng.next_f64();
        let c8_y = (1.5 + 1.0 * rng.next_f64()) * if i % 2 == 0 { 1.0 } else { -1.0 };
        let c9_y = (c8_y * c8_y) / 2.4; // guarantees 1 - 2|c8_y|v + 3*c9_y*v^2 >= 0.20
        let a3 = [
            0.3 + 0.3 * rng.next_f64(),
            0.03 * rng.next_signed(),
            c8_x,
            0.03 * rng.next_signed(),
        ];
        let b2 = [
            0.02 * rng.next_signed(),
            0.02 * rng.next_signed(),
            0.02 * rng.next_signed(),
        ];
        let b3 = [
            0.03 * rng.next_signed(),
            0.03 * rng.next_signed(),
            c8_y, // c[8] on u * v^2 in y (hits diagonal ∂y/∂v directly)
            c9_y,
        ];
        let warp = |u: f64, v: f64| -> (f64, f64) {
            let x = 2000.0
                * (u + a2[0] * u * u
                    + a2[1] * u * v
                    + a2[2] * v * v
                    + a3[0] * u * u * u
                    + a3[1] * u * u * v
                    + a3[2] * u * v * v
                    + a3[3] * v * v * v);
            let y = 2000.0
                * (v + b2[0] * u * u
                    + b2[1] * u * v
                    + b2[2] * v * v
                    + b3[0] * u * u * u
                    + b3[1] * u * u * v
                    + b3[2] * u * v * v
                    + b3[3] * v * v * v);
            (x, y)
        };
        let tps = build_grid_tiepoints(warp);
        let fit = fit_gcps(&tps, false).expect("invertible cubic fit");
        let poly = fit.poly().expect("cubic perturbation must select GcpPoly");
        assert_eq!(poly.order(), 3);

        let col = 50.0 + rng.next_f64() * 900.0;
        let row = 50.0 + rng.next_f64() * 900.0;
        let (x, y) = poly.pixel_to_crs(col, row);
        let (pc, pr) = poly.crs_to_pixel(x, y);
        let err_px = (pc - col).hypot(pr - row);
        let residual_px = fit.residual_px();
        if !(err_px.is_finite() && err_px < 1e-9 && residual_px.is_finite() && residual_px < 1e-9) {
            failures.push(format!(
                "case {i}: col={col:.2}, row={row:.2}, c8_y={c8_y:.3}, err_px={err_px:.3e}, fit_residual_px={:.3e}",
                fit.residual_px()
            ));
        }
    }

    assert!(
        failures.is_empty(),
        "seeded cubic GCP inversion failures ({}/{CASES}):\n{}",
        failures.len(),
        failures
            .iter()
            .take(15)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

/// Regression oracle for #91: strictly invertible cubic warp (`det(J) >= 0.00049975 > 0`
/// everywhere on `[-1, 1]^2`) where 8 backtracking trials (`1 .. 1/128`) fail with a 160 px
/// error while trial 9 (`1/256`) converges to machine precision.
#[test]
#[ignore = "tracks #91: 8 Newton backtracking trials fail on strictly invertible cubic"]
fn strictly_monotone_cubic_requires_deeper_backtracking_91() {
    let warp = |u: f64, v: f64| {
        (
            1000.0 * u,
            1000.0 * (v + 2.0 * u * v * v + 1.334 * v * v * v),
        )
    };
    let tps = build_grid_tiepoints(warp);
    let fit = fit_gcps(&tps, false).expect("invertible cubic fit");
    let poly = fit.poly().expect("cubic warp must select GcpPoly");
    assert_eq!(poly.order(), 3);
    assert!(fit.residual_px() < 1e-7);

    let (x, y) = warp(-1.0, 0.175);
    let (col, row) = poly.crs_to_pixel(x, y);
    let err = col.hypot(row - 587.5);
    assert!(
        err < 1e-7,
        "expected (0, 587.5), got ({col}, {row}), err={err}"
    );
}
