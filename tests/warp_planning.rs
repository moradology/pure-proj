use pure_proj::{Affine2D, Bounds, CrsModel, Transformer, Warp, tiles::ORIGIN_SHIFT};

#[test]
fn overview_owns_only_the_interior() {
    let crs = CrsModel::from_epsg(32610).unwrap();
    let base = Affine2D::from_gdal([0., 1., 0., 517., 0., -1.]);
    let dst = Affine2D::from_gdal([515.5, 1., 0., 1.5, 0., -1.]);
    let warp = Warp::new(&crs, &base, &crs, &dst).unwrap();
    assert!(
        warp.clone()
            .with_source_overview([517; 2], [0, 259])
            .is_none()
    );
    assert!(
        warp.clone()
            .with_source_overview([517; 2], [259, 518])
            .is_none()
    );
    let w = warp.with_source_overview([517; 2], [259; 2]).unwrap();
    let p = 516. * 259. / 517.;
    assert_eq!(
        w.source_bounds_for_rect(0, 0, 2, 2),
        Some(Bounds::new(p, p, 259., 259.))
    );
    assert_eq!(
        w.source_bounds_in_grid(0, 0, 2, 2, [259; 2]),
        Some(Bounds::new(p, p, p, p))
    );
    assert!(w.source_bounds_in_grid(1, 0, 1, 2, [259; 2]).is_none());
    assert!(w.source_bounds_for_rect(usize::MAX, 0, 2, 1).is_none());
    assert!(w.source_bounds_for_rect(0, 0, 0, 1).is_none());
}

#[test]
fn periodic_worlds_and_half_period_ties() {
    for (crs, half) in [
        (CrsModel::WGS84, 180.),
        (CrsModel::WEB_MERCATOR, ORIGIN_SHIFT),
    ] {
        let unit = half / 180.;
        let base = Affine2D::from_gdal([170. * unit, unit, 0., 10., 0., -1.]);
        let dst = Affine2D::from_gdal([-179.5 * unit, unit, 0., 10., 0., -1.]);
        let w = Warp::new(&crs, &base, &crs, &dst)
            .unwrap()
            .with_periodic_source([20; 2])
            .unwrap()
            .with_source_overview([20; 2], [9, 7])
            .unwrap();
        let b = w.source_bounds_for_rect(0, 0, 1, 1).unwrap();
        assert!((b.min_x - 11. * 9. / 20.).abs() < 1e-12);
        assert_eq!(b.min_y, 0.5 * 7. / 20.);
        let base = Affine2D::from_gdal([-half, half, 0., 1., 0., -1.]);
        for (tie, u) in [(-half, 0.), (half, 2.)] {
            // Avoid rounding a three-half-world product before testing the tie.
            let dst = Affine2D::from_gdal([tie, 0., 0., 1., 0., -1.]);
            let w = Warp::new(&crs, &base, &crs, &dst)
                .unwrap()
                .with_periodic_source([2; 2])
                .unwrap();
            assert_eq!(
                w.source_bounds_for_rect(0, 0, 1, 1),
                Some(Bounds::new(u, 0.5, u, 0.5))
            );
        }
    }
}

#[test]
fn partitioned_bounds_equal_full_rows() {
    for epsg in [4326, 3857, 32660] {
        let src = CrsModel::from_epsg(epsg).unwrap();
        let base = Affine2D::from_gdal([170., 0.1, 0.01, 89., 0.02, -0.1]);
        let dst = Affine2D::from_gdal([156., 0.2, 0.01, 92., 0.002, -1.]);
        let mut w = Warp::new(&src, &base, &CrsModel::WGS84, &dst)
            .unwrap()
            .with_source_overview([517, 401], [259, 101])
            .unwrap();
        if epsg != 32660 {
            w = w.with_periodic_source([517, 401]).unwrap();
        }
        assert!(w.source_bounds_for_rect(0, 0, 143, 1).is_none());
        for (start, len) in [(0, 143), (3, 62), (61, 75), (121, 1)] {
            let mut b = Bounds::new(
                f64::INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            );
            for row in 1..9 {
                let (mut u, mut v) = ([0.; 143], [0.; 143]);
                let _ = w.row_from(row, 0, &mut u, &mut v);
                let (mut a, mut c) = (vec![0.; len], vec![0.; len]);
                let _ = w.row_from(row, start, &mut a, &mut c);
                for i in 0..len {
                    assert_eq!(u[start + i].to_bits(), a[i].to_bits());
                    assert_eq!(v[start + i].to_bits(), c[i].to_bits());
                    b.min_x = b.min_x.min(a[i]);
                    b.min_y = b.min_y.min(c[i]);
                    b.max_x = b.max_x.max(a[i]);
                    b.max_y = b.max_y.max(c[i]);
                }
            }
            assert_eq!(w.source_bounds_for_rect(start, 1, len, 8), Some(b));
        }
    }
}

fn oracle(tr: &Transformer, b: Bounds) -> usize {
    let envelope = tr
        .conservative_bounds(b)
        .unwrap_or_else(|| panic!("no envelope for {b:?}"));
    let mut count = 0;
    let mut check = |x, y| {
        if let Ok((u, v)) = tr.point(x, y) {
            assert!(
                u >= envelope.min_x
                    && u <= envelope.max_x
                    && v >= envelope.min_y
                    && v <= envelope.max_y,
                "{x},{y} -> {u},{v} outside {envelope:?}"
            );
            count += 1;
        }
    };
    for i in 0..=2048 {
        let t = i as f64 / 2048.;
        let x = b.min_x + (b.max_x - b.min_x) * t;
        let y = b.min_y + (b.max_y - b.min_y) * t;
        check(x, b.min_y);
        check(x, b.max_y);
        check(b.min_x, y);
        check(b.max_x, y);
        if i % 64 == 0 {
            for j in 0..=32 {
                check(x, b.min_y + (b.max_y - b.min_y) * j as f64 / 32.);
            }
        }
    }
    assert!(count > 0);
    count
}

#[test]
fn dense_tm_envelopes() {
    let mut count = 0;
    for zone in [1, 10, 31, 60] {
        let lon = zone as f64 * 6. - 183.;
        for code in [32600 + zone, 32700 + zone] {
            let tr = Transformer::from_epsg(4326, code).unwrap();
            for b in [
                Bounds::new(lon - 3.01, 70., lon + 3.01, 84.),
                Bounds::new(lon - 65., -79., lon + 67., -5.),
                Bounds::new(lon - 76., -10., lon + 76., 30.),
                Bounds::new(-180., 89.4, 180., 90.),
                Bounds::new(-180., -90., 180., 90.),
            ] {
                count += oracle(&tr, b);
            }
            let offset = if code >= 32700 { 10_000_000. } else { 0. };
            for dst in [4326, 3857] {
                let inverse = Transformer::from_epsg(code, dst).unwrap();
                for b in [
                    Bounds::new(120000., offset + 7e6, 880000., offset + 9.3e6),
                    Bounds::new(-5e6, offset - 2e6, 6e6, offset + 3e6),
                ] {
                    count += oracle(&inverse, b);
                }
            }
        }
    }
    count += oracle(
        &Transformer::from_epsg(3857, 32632).unwrap(),
        Bounds::new(-6e6, -1e7, 8e6, 1e7),
    );
    count += oracle(
        &Transformer::from_epsg(32632, 4326).unwrap(),
        Bounds::new(4e5, 9.9e6, 6e5, 10.1e6),
    );
    // Non-UTM chart with a nonzero latitude of origin and false northing.
    let tm = pure_proj::projections::TransverseMercator::new(
        pure_proj::Ellipsoid::AIRY_1830,
        49.,
        -2.,
        0.999_601_271_7,
        400_000.,
        -100_000.,
    );
    let local = Transformer::new(
        CrsModel::WGS84,
        CrsModel::new(pure_proj::Projection::TransverseMercator(tm)),
    );
    count += oracle(&local, Bounds::new(-8., 49., 2., 61.));
    count += oracle(&local.inverse(), Bounds::new(0., 0., 700000., 1300000.));
    eprintln!("{count} successful projections checked");
    assert!(count > 600000);
}

#[test]
fn unsupported_or_singular_is_not_a_sampled_certificate() {
    let b = Bounds::new(-10., -90., 10., 90.);
    for code in [3857, 3035] {
        assert!(
            Transformer::from_epsg(4326, code)
                .unwrap()
                .conservative_bounds(b)
                .is_none()
        );
    }
    assert_eq!(
        Transformer::from_epsg(4326, 4326)
            .unwrap()
            .conservative_bounds(b),
        Some(b)
    );
}

#[test]
fn last_representable_interior_coordinate_stays_inside() {
    let crs = CrsModel::from_epsg(32610).unwrap();
    let base = Affine2D::from_gdal([0., 1., 0., 0., 0., 1.]);
    let width = 4_240_245_957u32;
    let level = 3_907_330_411u32;
    let x = f64::from(width).next_down();
    let end = f64::from(level);
    assert_eq!(x * end / f64::from(width), end);
    let dst = Affine2D::from_gdal([x - 0.5, 1., 0., 0., 0., 1.]);
    let warp = Warp::new(&crs, &base, &crs, &dst)
        .unwrap()
        .with_source_overview([width, 1], [level, 1])
        .unwrap();
    assert_eq!(
        warp.source_bounds_in_grid(0, 0, 1, 1, [level, 1])
            .unwrap()
            .max_x,
        end.next_down()
    );
}

#[test]
fn utm31_degenerate_boxes_enclose_proj_reference() {
    // Independent pyproj 3.8.0 / PROJ 9.8.1 fixtures from tmerc_oracle.
    let t = Transformer::from_epsg(4326, 32631).unwrap();
    for line in include_str!("data/tmerc_32631.csv").lines().skip(1) {
        let mut fields = line.split(',').map(|s| s.parse::<f64>().unwrap());
        let [lon, lat, x, y] = std::array::from_fn(|_| fields.next().unwrap());
        let b = t
            .conservative_bounds(Bounds::new(lon, lat, lon, lat))
            .unwrap();
        assert!(b.contains(x, y), "{line}: {b:?}");
        assert!(
            b.max_x - b.min_x < 0.001 && b.max_y - b.min_y < 0.001,
            "{line}: {b:?}"
        );
    }
}

#[test]
fn axis_aligned_overview_excludes_exact_right_edge() {
    let crs = CrsModel::WEB_MERCATOR;
    let base = Affine2D::from_gdal([0., 3., 0., 0., 0., 0.1]);
    let dst = Affine2D::from_gdal([2999.5, 1., 0., 0., 0., 0.1]);
    let warp = Warp::new(&crs, &base, &crs, &dst)
        .unwrap()
        .with_source_overview([1000, 100], [500, 50])
        .unwrap();
    assert_eq!(warp.source_bounds_for_rect(0, 0, 1, 1).unwrap().min_x, 500.);
    assert!(warp.source_bounds_in_grid(0, 0, 1, 1, [500, 50]).is_none());
}

#[test]
fn periodic_source_preserves_large_longitude_remainder() {
    let crs = CrsModel::WGS84;
    let base = Affine2D::from_gdal([-180., 1., 0., 90., 0., -1.]);
    for (longitude, column) in [(1e20, 100.), (-1e20, 260.), (540., 0.), (-540., 360.)] {
        let dst = Affine2D::from_gdal([longitude, 0., 0., 0., 0., -1.]);
        let warp = Warp::new(&crs, &base, &crs, &dst)
            .unwrap()
            .with_periodic_source([360, 180])
            .unwrap();
        assert_eq!(
            warp.source_bounds_for_rect(0, 0, 1, 1).unwrap().min_x,
            column
        );
    }
}

#[test]
fn row_from_marks_only_overflowing_columns_invalid() {
    let geo = CrsModel::WGS84;
    let web = CrsModel::WEB_MERCATOR;
    let base = Affine2D::from_gdal([0., 1., 0., 0., 0., 1.]);
    let dst = Affine2D::from_gdal([0., 1. / usize::MAX as f64, 0., 0., 0., 1.]);
    for (src, out) in [(&web, &web), (&geo, &geo), (&web, &geo)] {
        let warp = Warp::new(src, &base, out, &dst).unwrap();
        let (mut cols, mut rows) = ([0.; 2], [0.; 2]);
        assert_eq!(warp.row_from(0, usize::MAX, &mut cols, &mut rows), 1);
        assert!(cols[0] > 0. && rows[0].is_finite());
        assert!(cols[1].is_nan() && rows[1].is_nan());
    }
}
