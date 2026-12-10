use super::*;

#[test]
fn identity_is_decided_once_and_still_validates_input() {
    let wgs = CrsModel::WGS84;
    let t = wgs.transformer_to(&wgs);
    assert_eq!(t.point(12.5, 45.0), Ok((12.5, 45.0)));
    assert_eq!(t.point(0.0, 95.0), Err(TransformError::LatitudeOutOfRange));
    assert_eq!(t.point(f64::NAN, 0.0), Err(TransformError::NonFiniteInput));
}

#[test]
fn point_round_trips_through_inverse() {
    let utm = CrsModel::from_epsg(32632).unwrap();
    let wgs = CrsModel::WGS84;
    let fwd = wgs.transformer_to(&utm);
    assert!(std::ptr::eq(fwd.source(), &wgs));
    assert!(std::ptr::eq(fwd.destination(), &utm));
    let (x, y) = fwd.point(9.0, 45.0).unwrap();
    assert!((x - 500_000.0).abs() < 1e-6, "{x}");
    let (lon, lat) = fwd.inverse().point(x, y).unwrap();
    assert!((lon - 9.0).abs() < 1e-9 && (lat - 45.0).abs() < 1e-9);
}

#[test]
fn web_mercator_poles_are_outside_the_destination_domain() {
    let (wgs, merc) = (CrsModel::WGS84, CrsModel::WEB_MERCATOR);
    let t = wgs.transformer_to(&merc);
    assert_eq!(
        t.point(0.0, 90.0),
        Err(TransformError::OutsideDestinationDomain)
    );
    assert!(t.point(0.0, 89.0).is_ok());
}

#[test]
fn points_marks_failures_with_nan_and_counts_successes() {
    let (wgs, merc) = (CrsModel::WGS84, CrsModel::WEB_MERCATOR);
    let t = wgs.transformer_to(&merc);
    let mut xy = [[0.0, 0.0], [0.0, 90.0], [f64::INFINITY, 0.0], [10.0, 10.0]];
    assert_eq!(t.points(&mut xy), 2);
    assert_eq!(xy[0], [0.0, 0.0]);
    assert!(xy[1].iter().all(|v| v.is_nan()));
    assert!(xy[2].iter().all(|v| v.is_nan()));
    assert!(xy[3][0] > 0.0 && xy[3][1] > 0.0);
}

#[test]
fn bounds_normalises_corner_order_and_rejects_bad_boxes() {
    let wgs = CrsModel::WGS84;
    let t = wgs.transformer_to(&wgs);
    assert_eq!(
        t.bounds(Bounds::new(10.0, 5.0, -10.0, -5.0)),
        Ok(Bounds::new(-10.0, -5.0, 10.0, 5.0))
    );
    assert_eq!(
        t.bounds(Bounds::new(0.0, f64::NAN, 1.0, 1.0)),
        Err(TransformError::NonFiniteInput)
    );
    assert_eq!(
        t.bounds(Bounds::new(0.0, 91.0, 1.0, 95.0)),
        Err(TransformError::LatitudeOutOfRange)
    );

    let web = CrsModel::WEB_MERCATOR;
    let merc = wgs
        .transformer_to(&web)
        .bounds(Bounds::new(-10.0, -10.0, 10.0, 10.0))
        .unwrap();
    assert!(merc.min_x < 0.0 && merc.max_x > 0.0 && merc.min_y < 0.0 && merc.max_y > 0.0);
}

#[cfg(feature = "geo-types")]
#[test]
fn geo_types_adapters_match_point_and_bounds() {
    let (wgs, utm) = (CrsModel::WGS84, CrsModel::from_epsg(32632).unwrap());
    let t = wgs.transformer_to(&utm);
    let c = t.coord(geo_types::coord! { x: 9.0, y: 45.0 }).unwrap();
    assert_eq!((c.x, c.y), t.point(9.0, 45.0).unwrap());
    let p = t.geo_point(geo_types::Point::new(9.0, 45.0)).unwrap();
    assert_eq!((p.x(), p.y()), (c.x, c.y));
    let r = t
        .rect(geo_types::Rect::new(
            geo_types::coord! { x: 8.0, y: 44.0 },
            geo_types::coord! { x: 10.0, y: 46.0 },
        ))
        .unwrap();
    let b = t.bounds(Bounds::new(8.0, 44.0, 10.0, 46.0)).unwrap();
    assert_eq!(
        (r.min().x, r.min().y, r.max().x, r.max().y),
        (b.min_x, b.min_y, b.max_x, b.max_y)
    );
}
