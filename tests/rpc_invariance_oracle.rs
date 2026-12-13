//! Differential invariance oracle for RPC rational-function coefficient scaling (#92).

use pure_proj::sensor::{RpcCoeffs, RpcModel};

/// Regression oracle for #92: multiplying numerator and denominator coefficients by any
/// nonzero constant leaves the rational function and its nominal tangent unchanged.
#[test]
#[ignore = "tracks #92: nominal_tangent_affine breaks rational coefficient scaling invariance"]
fn rpc_nominal_tangent_invariant_under_coefficient_scaling_92() {
    let mut line_num = [0.0; 20];
    line_num[2] = 1.0;
    let mut line_den = [0.0; 20];
    line_den[0] = 1.0;
    let mut samp_num = [0.0; 20];
    samp_num[1] = 1.0;
    let mut samp_den = [0.0; 20];
    samp_den[0] = 1.0;

    let base = RpcCoeffs {
        line_off: 0.0,
        samp_off: 0.0,
        lat_off: 0.0,
        long_off: 0.0,
        height_off: 0.0,
        line_scale: 1.0,
        samp_scale: 1.0,
        lat_scale: 1.0,
        long_scale: 1.0,
        height_scale: 1.0,
        line_num_coeff: line_num,
        line_den_coeff: line_den,
        samp_num_coeff: samp_num,
        samp_den_coeff: samp_den,
        pixel_is_area: true,
        err_bias: -1.0,
        err_rand: -1.0,
    };
    let base_aff = base.nominal_tangent_affine().expect("base tangent");
    let base_model = RpcModel::new(base.clone()).expect("base model");
    let base_px = base_model.forward_lonlat_h(0.25, -0.5, 0.0);

    for factor in [1e-13_f64, 1e-8, 1.0, 1e8, 1e13] {
        let mut scaled = base.clone();
        for c in &mut scaled.line_num_coeff {
            *c *= factor;
        }
        for c in &mut scaled.line_den_coeff {
            *c *= factor;
        }
        for c in &mut scaled.samp_num_coeff {
            *c *= factor;
        }
        for c in &mut scaled.samp_den_coeff {
            *c *= factor;
        }

        let aff = scaled
            .nominal_tangent_affine()
            .unwrap_or_else(|| panic!("factor={factor:e}: nominal_tangent_affine returned None"));
        assert!((aff.a - base_aff.a).abs() < 1e-12);
        assert!((aff.e - base_aff.e).abs() < 1e-12);
        let model = RpcModel::new(scaled)
            .unwrap_or_else(|e| panic!("factor={factor:e}: RpcModel::new failed: {e:?}"));
        let px = model.forward_lonlat_h(0.25, -0.5, 0.0);
        assert!((px.0 - base_px.0).abs() < 1e-12 && (px.1 - base_px.1).abs() < 1e-12);
    }
}
