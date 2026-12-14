use super::*;

#[test]
fn affine2d_invert_roundtrips() {
    let aff = Affine2D {
        a: 10.0,
        b: 0.0,
        c: 500_000.0,
        d: 0.0,
        e: -10.0,
        f: 4_500_000.0,
    };
    assert!(aff.is_axis_aligned());
    let inv = aff.invert().unwrap();
    let (x, y) = aff.forward(12.5, 34.25);
    let (col, row) = inv.forward(x, y);
    assert!((col - 12.5).abs() < 1e-9);
    assert!((row - 34.25).abs() < 1e-9);
}

#[test]
fn affine2d_handles_rotated_singular_and_non_finite() {
    let rotated = Affine2D {
        a: 3.0,
        b: 4.0,
        c: 100.0,
        d: -4.0,
        e: 3.0,
        f: -200.0,
    };
    assert!(!rotated.is_axis_aligned());
    let inv = rotated.invert().unwrap();
    let (x, y) = rotated.forward(7.25, -11.5);
    let (col, row) = inv.forward(x, y);
    assert!((col - 7.25).abs() < 1e-12);
    assert!((row - (-11.5)).abs() < 1e-12);

    // Singular (zero determinant) and non-finite matrices return None.
    let singular = Affine2D {
        a: 2.0,
        b: 4.0,
        c: 0.0,
        d: 1.0,
        e: 2.0,
        f: 0.0,
    };
    assert_eq!(singular.invert(), None);
    let nan_aff = Affine2D {
        a: f64::NAN,
        b: 0.0,
        c: 0.0,
        d: 0.0,
        e: 1.0,
        f: 0.0,
    };
    assert_eq!(nan_aff.invert(), None);
    let inf_aff = Affine2D {
        a: 1.0,
        b: 0.0,
        c: f64::INFINITY,
        d: 0.0,
        e: 1.0,
        f: 0.0,
    };
    assert_eq!(inf_aff.invert(), None);
}

#[test]
fn affine2d_gdal_roundtrip_and_pixel_corner_convention() {
    let gt = [500_000.0, 10.0, 0.0, 4_500_000.0, 0.0, -10.0];
    let aff = Affine2D::from_gdal(gt);
    assert_eq!(aff.to_gdal(), gt);
    assert!(aff.is_axis_aligned());
    assert_eq!(aff.forward(0.0, 0.0), (500_000.0, 4_500_000.0));
    assert_eq!(aff.forward(0.5, 0.5), (500_005.0, 4_499_995.0));

    // Rotated geotransform preserves row/col rotation slots.
    let rot_gt = [100.0, 3.0, 4.0, -200.0, -4.0, 3.0];
    let rot = Affine2D::from_gdal(rot_gt);
    assert_eq!(rot.to_gdal(), rot_gt);
    assert!(!rot.is_axis_aligned());
    assert_eq!(rot.forward(1.0, 2.0), (111.0, -198.0));
}

#[test]
fn affine2d_same_basis_pixel_offset_and_matches_grid() {
    let base = Affine2D::from_gdal([500_000.0, 10.0, 0.0, 4_500_000.0, 0.0, -10.0]);
    let shifted = Affine2D::from_gdal([500_025.0, 10.0, 0.0, 4_499_960.0, 0.0, -10.0]);
    assert!(base.same_basis(&shifted, 0.0));
    let (dcol, drow) = base.pixel_offset_of(&shifted).unwrap();
    assert!((dcol - 2.5).abs() < 1e-12);
    assert!((drow - 4.0).abs() < 1e-12);
    assert!(!base.matches_grid(&shifted, Affine2D::DEFAULT_SUBPIXEL_TOLERANCE));

    // Subpixel jitter within tolerance matches
    let jittered =
        Affine2D::from_gdal([500_000.0 + 5e-6, 10.0, 0.0, 4_500_000.0 - 5e-6, 0.0, -10.0]);
    assert!(base.matches_grid(&jittered, Affine2D::DEFAULT_SUBPIXEL_TOLERANCE));
    assert!(!base.matches_grid(&jittered, 1e-7));

    // Rotated / sheared grid preserves precision at large CRS coordinates
    let rot = Affine2D {
        a: 3.0,
        b: 4.0,
        c: 10_000_000.0,
        d: -4.0,
        e: 3.0,
        f: 20_000_000.0,
    };
    let (ox, oy) = rot.forward(0.25, -0.5);
    let rot2 = Affine2D {
        c: ox,
        f: oy,
        ..rot
    };
    assert!(rot.same_basis(&rot2, 1e-12));
    let (rc, rr) = rot.pixel_offset_of(&rot2).unwrap();
    assert!((rc - 0.25).abs() < 1e-9);
    assert!((rr - (-0.5)).abs() < 1e-9);

    // Invalid tol, non-finite basis/origin, or singular self
    assert!(!base.same_basis(&base, -1e-6));
    assert!(!base.same_basis(&base, f64::NAN));
    assert!(!base.same_basis(
        &Affine2D {
            a: f64::NAN,
            ..base
        },
        1e-3
    ));
    assert!(
        base.pixel_offset_of(&Affine2D {
            c: f64::INFINITY,
            ..base
        })
        .is_none()
    );
    let singular = Affine2D {
        a: 1.0,
        b: 2.0,
        c: 0.0,
        d: 2.0,
        e: 4.0,
        f: 0.0,
    };
    assert!(!singular.same_basis(&base, 1.0));
    assert!(singular.pixel_offset_of(&base).is_none());
    assert!(!singular.matches_grid(&singular, 1.0));
}

#[test]
fn affine2d_grid_comparison_is_origin_independent_on_large_origins() {
    // Full invert() overflows c/f here, yet linear basis and local offset remain well-defined.
    let large = Affine2D::from_gdal([1e308, 0.5, 0.0, -1e308, 0.0, -0.25]);
    assert!(large.invert().is_none());
    assert!(large.same_basis(&large, 0.0));
    assert_eq!(large.pixel_offset_of(&large), Some((0.0, 0.0)));
    assert!(large.matches_grid(&large, 0.0));

    // Rotated basis on large origin also remains translation-invariant.
    let rot_large = Affine2D {
        a: 0.3,
        b: 0.4,
        c: 1e308,
        d: -0.4,
        e: 0.3,
        f: -1e308,
    };
    assert!(rot_large.invert().is_none());
    assert!(rot_large.same_basis(&rot_large, 1e-12));
    assert_eq!(rot_large.pixel_offset_of(&rot_large), Some((0.0, 0.0)));
    assert!(rot_large.matches_grid(&rot_large, 1e-12));

    // Non-finite self origin still returns None/false for offset & grid matching.
    let inf_origin = Affine2D {
        c: f64::INFINITY,
        ..large
    };
    assert!(inf_origin.same_basis(&large, 0.0));
    assert!(inf_origin.pixel_offset_of(&large).is_none());
    assert!(!inf_origin.matches_grid(&large, 0.0));
    assert!(!inf_origin.matches_grid(&inf_origin, 0.0));
}
