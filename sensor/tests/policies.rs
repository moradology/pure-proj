use pure_proj_sensor::{Affine2D, InversionPolicy, fit_gcps, fit_gcps_with};

const N: InversionPolicy = InversionPolicy::Normalized;

#[test]
fn inversion_policy_survives_the_gcp_path() {
    for scale in [1e-20, 1e170] {
        let gt = [0., scale, 0., 0., 0., -scale];
        assert!(Affine2D::from_gdal(gt).invert_normalized().is_some());
        assert!(Affine2D::from_gdal(gt).invert_absolute().is_none());
        let pts = [
            0., 0., 0., 0., 0., 0., 1., 0., 0., scale, 0., 0., 0., 1., 0., 0., -scale, 0.,
        ];
        assert!(fit_gcps_with(&pts, false, N).is_ok());
        assert_eq!(
            fit_gcps(&pts, false).unwrap_err(),
            "fitted affine transform is singular"
        );
    }
    let gt = [0., 1., 1., 0., 1., 1.0 + 1e-14];
    assert!(Affine2D::from_gdal(gt).invert_normalized().is_none());
    assert!(Affine2D::from_gdal(gt).invert_absolute().is_some());
}

#[test]
fn rotated_grid_uses_half_pixel_offsets_only_for_point_samples() {
    // X = 10 + 2c + r, Y = 30 - c - 3r.
    let pts = [
        0., 0., 0., 10., 30., 0., 2., 0., 0., 14., 28., 0., 0., 2., 0., 12., 24., 0., 2., 2., 0.,
        16., 22., 0.,
    ];
    for (point, offset) in [(false, 0.), (true, 0.5)] {
        let a = fit_gcps_with(&pts, point, N).unwrap();
        let b = fit_gcps(&pts, point).unwrap();
        assert_eq!(a.affine().to_gdal(), b.affine().to_gdal());
        assert_eq!(a.affine().forward(1. + offset, 1. + offset), (13., 26.));
    }
    assert!(fit_gcps_with(&[0.; 18], false, N).is_err());
    assert!(fit_gcps(&[0.; 18], false).is_err());
}
