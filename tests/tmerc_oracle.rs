use pure_proj::{TransformError, Transformer};

#[test]
fn inverse_domain_scalar_and_batch() {
    // EPSG:3395 exercises the general staged batch inverse.
    for dst in [4326, 3857, 3395] {
        let t = Transformer::from_epsg(32631, dst).unwrap();
        let mut points = [
            [5e7, 0.],
            [-5e7, 0.],
            [13_700_000., 10.],
            [-12_700_000., 10.],
            [500_000., 0.],
        ];
        for &[x, y] in &points[..4] {
            assert!(matches!(
                t.point(x, y),
                Err(TransformError::InverseNotFinite)
            ));
        }
        assert_eq!(t.points(&mut points), 1, "destination {dst}");
        assert!(points[..4].iter().flatten().all(|v| v.is_nan()));
        assert!(points[4].iter().all(|v| v.is_finite()));
    }
}

#[test]
fn utm31_proj_oracle() {
    // pyproj 3.8.0 / PROJ 9.8.1: Transformer.from_crs(4326,32631,always_xy=True),
    // transform(lon,lat), then transform(x,y,direction="INVERSE").
    let t = Transformer::from_epsg(4326, 32631).unwrap();
    let inv = t.inverse();
    let mut worst: f64 = 0.;
    for line in include_str!("data/tmerc_32631.csv").lines().skip(1) {
        let mut fields = line.split(',').map(|s| s.parse::<f64>().unwrap());
        let [lon, lat, x, y, ilon, ilat] = std::array::from_fn(|_| fields.next().unwrap());
        let (a, b) = t.point(lon, lat).unwrap();
        worst = worst.max((a - x).hypot(b - y));
        let (u, v) = inv.point(x, y).unwrap();
        // PROJ's independently truncated inverse loses ~7.5 cm at (78,0).
        // Allow only its measured closure error plus floating-point noise.
        assert!(
            (u - ilon).hypot(v - ilat) <= (lon - ilon).hypot(lat - ilat) + 1e-12,
            "{line}: {u},{v}"
        );
        assert!((u - lon).hypot(v - lat) < 1e-12, "{line}");
        let mut p = [[lon, lat]];
        assert_eq!(t.points(&mut p), 1);
        assert!((p[0][0] - x).hypot(p[0][1] - y) < 3e-8, "{line}: {p:?}");
        assert_eq!(inv.points(&mut p), 1);
        assert!(
            (p[0][0] - lon).hypot(p[0][1] - lat) < 1e-12,
            "{line}: {p:?}"
        );
    }
    eprintln!("max forward error {worst:e} m");
    assert!(worst < 3e-8);
}

#[test]
fn round_trip_to_domain_edges() {
    let t = Transformer::from_epsg(4326, 32631).unwrap();
    let inv = t.inverse();
    let mut worst: f64 = 0.;
    for i in -151i32..=151 {
        for j in -89i32..=89 {
            let (lon, lat) = (3. + i as f64 * 0.5, j as f64);
            // At 75.5° PROJ gives |η| = 2.0784 at 2° latitude,
            // dropping to 2.0651 at 3°. Only the former exceeds our limit.
            if i.abs() == 151 && j.abs() <= 2 {
                assert!(matches!(
                    t.point(lon, lat),
                    Err(TransformError::OutsideDestinationDomain)
                ));
                continue;
            }
            let (x, y) = t.point(lon, lat).unwrap();
            let (u, v) = inv.point(x, y).unwrap();
            worst = worst.max(((lon - u) * lat.to_radians().cos()).hypot(lat - v) * 112_000.);
        }
    }
    eprintln!("max closure {worst:e} m");
    assert!(worst < 1e-6);
}

#[test]
fn forward_eta_limit_counts_only_invertible_points() {
    for src in [4326, 3857] {
        let mut points = [[78., 0.], [78.5, 0.], [-72.5, 0.], [-72., 0.]];
        if src == 3857 {
            assert_eq!(
                Transformer::from_epsg(4326, 3857)
                    .unwrap()
                    .points(&mut points),
                4
            );
        }
        let t = Transformer::from_epsg(src, 32631).unwrap();
        assert_eq!(t.points(&mut points), 2);
        assert!(points[1..3].iter().flatten().all(|v| v.is_nan()));
        assert!((points[0][0] - 13_568_071.826_331_379).abs() < 3e-8);
        assert!(points[3][0].is_finite());
    }
}
