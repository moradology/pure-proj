use pure_proj::geodesic::{geodesic_direct, geodesic_inverse};
use pure_proj::sensor::{RpcCoeffs, RpcModel};

fn unit_rpc() -> RpcCoeffs {
    let mut sample = [0.0; 20];
    let mut line = [0.0; 20];
    let mut den = [0.0; 20];
    sample[1] = 1.0;
    line[2] = 1.0;
    den[0] = 1.0;
    RpcCoeffs {
        err_bias: 0.0,
        err_rand: 0.0,
        long_off: 0.0,
        lat_off: 0.0,
        height_off: 0.0,
        samp_off: 0.0,
        line_off: 0.0,
        long_scale: 1.0,
        lat_scale: 1.0,
        height_scale: 1.0,
        samp_scale: 1.0,
        line_scale: 1.0,
        samp_num_coeff: sample,
        line_num_coeff: line,
        samp_den_coeff: den,
        line_den_coeff: den,
        pixel_is_area: false,
    }
}

#[test]
fn near_equatorial_inverse_converges_after_a_tiny_azimuth_step() {
    let d = geodesic_inverse(0.0, 1e-12, 176.0, 0.0).distance_m;
    assert!((d - 19_592_230.379_616).abs() < 1e-4, "{d}");
}

#[test]
fn direct_normalizes_longitude_before_travel_and_stationary_azimuth() {
    for lon in [720.0, 360.0 * 2.0_f64.powi(48)] {
        let d = geodesic_direct(lon, 0.0, 90.0, 111_319.490_793_273_57);
        assert!((d.lon_deg - 1.0).abs() < 1e-12);
    }
    assert_eq!(geodesic_direct(0.0, 0.0, 450.0, 0.0).azi2_deg, 90.0);
}

#[test]
fn rpc_longitude_is_periodic() {
    let m = RpcModel::new(unit_rpc()).unwrap();
    for lon in [-720.0, 720.0] {
        assert_eq!(m.forward_lonlat_h(lon, 0.0, 0.0), (0.0, 0.0));
    }
}

#[test]
fn rpc_small_resolved_denominator_roundtrips() {
    let mut c = unit_rpc();
    let a = 1.0 - 2.0_f64.powi(-42);
    c.samp_num_coeff[7] = -a;
    c.samp_den_coeff[1] = -a;
    let m = RpcModel::new(c).unwrap();
    assert_eq!(m.forward_lonlat_h(1.0, 0.5, 0.0), (1.0, 0.5));
    assert_eq!(m.inverse_pixel_h(1.0, 0.5, 0.0), (1.0, 0.5));
}

#[test]
fn rpc_inverse_recovers_from_singular_initial_jacobian() {
    let mut c = unit_rpc();
    c.samp_num_coeff[5] = -1.0;
    c.samp_num_coeff[11] = 1.0;
    let m = RpcModel::new(c).unwrap();
    let (lon, lat) = m.inverse_pixel_h(0.125, 0.0, 1.0);
    assert!((lon - 0.5).abs() < 1e-8 && lat.abs() < 1e-10);
    assert!((m.forward_lonlat_h(lon, lat, 1.0).0 - 0.125).abs() < 1e-9);
}

#[test]
fn rpc_bounds_exclude_far_field_denominator_pole() {
    let mut c = unit_rpc();
    c.samp_den_coeff[1] = 0.1;
    // On the image branch, L = samp / (1 - 0.1 samp).
    assert_tight_rpc_bounds(c, -1.0 / 1.1, 1.0 / 0.9);
}

#[test]
fn rpc_bounds_exclude_disconnected_cubic_roots() {
    let mut c = unit_rpc();
    c.samp_num_coeff[11] = -0.01;
    // The inner positive root of L - 0.01 L^3 = 1.
    let east = 1.010_312_578_810_108;
    assert_tight_rpc_bounds(c, -east, east);
}

fn assert_tight_rpc_bounds(mut c: RpcCoeffs, west: f64, east: f64) {
    // Both normalized image axes cover [-1, 1] at the outer pixel corners.
    c.pixel_is_area = true;
    c.samp_off = 512.0;
    c.line_off = 512.0;
    c.samp_scale = 512.0;
    c.line_scale = 512.0;
    let model = RpcModel::new(c).unwrap();
    let bounds = model.wgs84_bounds(1024, 1024, 0.0);
    for excess in [
        west - bounds.west(),
        -1.0 - bounds.south,
        bounds.east() - east,
        bounds.north - 1.0,
    ] {
        assert!((0.0..1e-4).contains(&excess), "{bounds:?}");
    }
}

#[test]
fn rpc_bounds_enclose_eastern_edge_extremum_and_last_pixel_center() {
    let mut c = unit_rpc();
    c.pixel_is_area = true;
    c.samp_off = 512.0;
    c.line_off = 512.0;
    c.samp_scale = 512.0;
    c.line_scale = 512.0;
    c.long_scale = 4.0;
    // samp = 4L + (P - vertex)^2. Also move the vertex off the dyadic sample grid.
    for vertex in [1.0 / 16.0, 0.079] {
        c.samp_num_coeff[0] = vertex * vertex;
        c.samp_num_coeff[1] = 4.0;
        c.samp_num_coeff[2] = -2.0 * vertex;
        c.samp_num_coeff[8] = 1.0;
        let m = RpcModel::new(c.clone()).unwrap();
        let east = m.wgs84_bounds(1024, 1024, 0.0).east();
        assert!((1.0..1.001).contains(&east), "{east}");
        assert!(m.inverse_pixel_h(1023.5, 544.5, 0.0).0 <= east);
    }
}
