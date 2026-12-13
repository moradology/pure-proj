use super::*;

fn realistic_cubic_rpc() -> RpcModel {
    // Off-nadir sensor model with full degree-1/2/3 numerator & denominator terms and terrain parallax
    let mut line_num = [0.0; 20];
    line_num[0] = 0.0012;
    line_num[1] = 0.035;
    line_num[2] = -0.995;
    line_num[3] = 0.042;
    line_num[4] = 0.008;
    line_num[5] = -0.003;
    line_num[6] = 0.005;
    line_num[7] = -0.004;
    line_num[8] = 0.006;
    line_num[10] = 0.0015;
    line_num[11] = -0.0008;
    line_num[14] = 0.0011;
    line_num[15] = 0.0019;

    let mut line_den = [0.0; 20];
    line_den[0] = 1.0;
    line_den[1] = 0.004;
    line_den[2] = -0.007;
    line_den[3] = 0.002;
    line_den[7] = 0.001;

    let mut samp_num = [0.0; 20];
    samp_num[0] = -0.0009;
    samp_num[1] = 0.992;
    samp_num[2] = 0.048;
    samp_num[3] = 0.115; // ~57 m height shift across 500 m height scale
    samp_num[4] = -0.006;
    samp_num[5] = 0.004;
    samp_num[6] = -0.002;
    samp_num[7] = 0.005;
    samp_num[8] = -0.003;
    samp_num[10] = -0.0012;
    samp_num[11] = 0.0014;
    samp_num[12] = -0.0009;
    samp_num[15] = -0.0007;

    let mut samp_den = [0.0; 20];
    samp_den[0] = 1.0;
    samp_den[1] = -0.005;
    samp_den[2] = 0.003;
    samp_den[3] = -0.0015;
    samp_den[8] = 0.0012;

    let coeffs = RpcCoeffs {
        err_bias: 0.8,
        err_rand: 0.3,
        line_off: 2048.0,
        samp_off: 2048.0,
        lat_off: 37.75,
        long_off: -122.25,
        height_off: 250.0,
        line_scale: 2048.0,
        samp_scale: 2048.0,
        lat_scale: 0.08,
        long_scale: 0.10,
        height_scale: 500.0,
        line_num_coeff: line_num,
        line_den_coeff: line_den,
        samp_num_coeff: samp_num,
        samp_den_coeff: samp_den,
        pixel_is_area: false,
    };
    RpcModel::new(coeffs).unwrap()
}

#[test]
fn rpc00b_forward_inverse_roundtrip_subpixel() {
    let model = realistic_cubic_rpc();
    for &h in &[-50.0, 250.0, 900.0] {
        let bounds = model.wgs84_bounds(4096, 4096, h).to_unwrapped_bounds();
        for &row in &[0.0, 512.0, 2048.0, 3584.0, 4095.0] {
            for &col in &[0.0, 512.0, 2048.0, 3584.0, 4095.0] {
                let (lon, lat) = model.inverse_pixel_h(col, row, h);
                assert!(
                    lon.is_finite() && lat.is_finite(),
                    "col={col} row={row} h={h}"
                );
                assert!(bounds.contains(lon, lat), "col={col} row={row} h={h}");
                let (rc, rr) = model.forward_lonlat_h(lon, lat, h);
                assert!(
                    (rc - col).abs() < 1e-6 && (rr - row).abs() < 1e-6,
                    "roundtrip mismatch col={col}->{rc}, row={row}->{rr}"
                );
            }
        }
    }
}

#[test]
fn rpc00b_overview_half_pixel_alignment_and_bounds() {
    let model = realistic_cubic_rpc();
    let (lon, lat) = model.inverse_pixel_h(0.0, 0.0, 250.0);
    let (u0, v0) = model.forward_to_ifd_uv(lon, lat, 250.0, 1.0, 1.0);
    assert!((u0 - 0.0).abs() < 1e-6 && (v0 - 0.0).abs() < 1e-6);

    // On 4x overview, IFD-0 pixel center 0.0 sits at corner 0.5 -> overview corner 0.125 -> overview center -0.375
    let (u4, v4) = model.forward_to_ifd_uv(lon, lat, 250.0, 4.0, 4.0);
    assert!((u4 - (-0.375)).abs() < 1e-6 && (v4 - (-0.375)).abs() < 1e-6);

    // Bounds
    let b = model.wgs84_bounds(4096, 4096, 250.0);
    assert!(b.west() < -122.25 && b.east() > -122.25);
    assert!(b.south < 37.75 && b.north > 37.75);
}

#[test]
fn rpc00b_zero_denominator_returns_nan() {
    let mut coeffs = realistic_cubic_rpc().coeffs().clone();
    // Force denominator to zero at L = 1, P = 0, H = 0: line_den[0] = 1, line_den[1] = -1
    coeffs.long_scale = 1.0;
    coeffs.line_den_coeff = [0.0; 20];
    coeffs.line_den_coeff[0] = 1.0;
    coeffs.line_den_coeff[1] = -1.0;
    let model = RpcModel::new(coeffs).unwrap();
    let (s, l) = model.forward_lonlat_h(-121.25, 37.75, 250.0);
    assert!(s.is_nan() && l.is_nan());
}

fn sample_linear_rpc(pixel_is_area: bool) -> RpcCoeffs {
    // Linear camera:
    // samp = 500 + 500 * ((lon - (-120.0)) / 0.5) => dlon/dsamp = 0.001
    // line = 400 + 400 * (-(lat - 37.0) / 0.4)   => dlat/dline = -0.001
    let mut line_num = [0.0; 20];
    let mut line_den = [0.0; 20];
    let mut samp_num = [0.0; 20];
    let mut samp_den = [0.0; 20];
    line_den[0] = 1.0;
    samp_den[0] = 1.0;
    samp_num[1] = 1.0; // linear in lon
    line_num[2] = -1.0; // linear in -lat
    RpcCoeffs {
        err_bias: 1.0,
        err_rand: 0.5,
        line_off: 400.0,
        samp_off: 500.0,
        lat_off: 37.0,
        long_off: -120.0,
        height_off: 100.0,
        line_scale: 400.0,
        samp_scale: 500.0,
        lat_scale: 0.4,
        long_scale: 0.5,
        height_scale: 500.0,
        line_num_coeff: line_num,
        line_den_coeff: line_den,
        samp_num_coeff: samp_num,
        samp_den_coeff: samp_den,
        pixel_is_area,
    }
}

#[test]
fn rpc_coeffs_validity_tangent_affine_and_gsd() {
    let rpc_area = sample_linear_rpc(true);
    assert!(rpc_area.is_valid());
    let aff_area = rpc_area.nominal_tangent_affine().unwrap();
    assert!((aff_area.a - 0.001).abs() < 1e-12);
    assert!((aff_area.e - (-0.001)).abs() < 1e-12);
    let (lon, lat) = aff_area.forward(500.0, 400.0);
    assert!((lon - (-120.0)).abs() < 1e-12);
    assert!((lat - 37.0).abs() < 1e-12);

    let (rx, ry) = rpc_area.nominal_deg_per_px().unwrap();
    assert!((rx - 0.001).abs() < 1e-12);
    assert!((ry - 0.001).abs() < 1e-12);

    // pixel_is_area = false shifts col0/row0 by +0.5
    let rpc_center = sample_linear_rpc(false);
    assert!(rpc_center.is_valid());
    let aff_center = rpc_center.nominal_tangent_affine().unwrap();
    let (lon_c, lat_c) = aff_center.forward(500.5, 400.5);
    assert!((lon_c - (-120.0)).abs() < 1e-12);
    assert!((lat_c - 37.0).abs() < 1e-12);
}

#[test]
fn rpc_coeffs_rejects_invalid_scales_non_finite_and_singular() {
    let mut r = sample_linear_rpc(true);
    r.line_scale = 0.0;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.samp_scale = 0.0;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.lat_scale = 0.0;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.long_scale = 0.0;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.height_scale = 0.0;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.err_bias = f64::NAN;
    assert!(!r.is_valid());

    let mut r = sample_linear_rpc(true);
    r.samp_num_coeff[19] = f64::INFINITY;
    assert!(!r.is_valid());

    // Zero denominator
    let mut r = sample_linear_rpc(true);
    r.line_den_coeff = [0.0; 20];
    assert!(!r.is_valid());
    assert!(r.nominal_tangent_affine().is_none());
    assert!(r.nominal_deg_per_px().is_none());

    // Non-zero denominator array, but den[0] == 0 -> nominal_tangent_affine returns None
    let mut r = sample_linear_rpc(true);
    r.samp_den_coeff[0] = 0.0;
    r.samp_den_coeff[1] = 1.0;
    assert!(!r.is_valid());
    assert!(r.nominal_tangent_affine().is_none());

    // Singular Jacobian (line depends on lon same as samp, zero lat derivative)
    let mut r = sample_linear_rpc(true);
    r.line_num_coeff[2] = 0.0;
    r.line_num_coeff[1] = 1.0;
    assert!(!r.is_valid());
    assert!(r.nominal_tangent_affine().is_none());
}

#[test]
fn wgs84_bounds_preserves_narrow_antimeridian_crossing_footprint() {
    for long_off in [180.0, 179.9, -179.9] {
        let mut coeffs = sample_linear_rpc(true);
        coeffs.long_off = long_off;
        // 1000 x 800 image: samp_off=500, samp_scale=500, long_scale=0.2 => spans long_off +/- 0.2 deg (~0.4 deg wide)
        coeffs.long_scale = 0.2;
        coeffs.lat_scale = 0.2;
        let rpc = RpcModel::new(coeffs).unwrap();

        let bounds = rpc.wgs84_bounds(1000, 800, 100.0);
        assert!(
            bounds.crosses_antimeridian(),
            "long_off={long_off} should cross the antimeridian: {bounds:?}"
        );
        assert!(
            bounds.lon.width() > 0.39 && bounds.lon.width() < 0.45,
            "long_off={long_off} width should stay narrow (~0.4 deg), got {}",
            bounds.lon.width()
        );
        assert!(
            bounds.west() > 179.0 && bounds.east() < -179.0,
            "expected west > 179 and east < -179, got west={} east={}",
            bounds.west(),
            bounds.east()
        );
        let dateline = crate::LonSpan::from_west_east(180.0, 180.0).unwrap();
        let greenwich = crate::LonSpan::from_west_east(0.0, 0.0).unwrap();
        assert!(bounds.lon.intersects(dateline));
        assert!(!bounds.lon.intersects(greenwich));
        let mid_diff = crate::wrap_degrees(bounds.lon.midpoint() - long_off).abs();
        assert!(
            mid_diff < 1e-3,
            "expected midpoint near {long_off}, got {}",
            bounds.lon.midpoint()
        );
    }
}
