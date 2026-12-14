use super::*;

#[test]
fn bounds_constructors_conversions_and_geometry() {
    let b = Bounds::new(-122.5, 37.5, -122.0, 38.0);
    assert!(b.is_finite());
    assert_eq!(b.to_array(), [-122.5, 37.5, -122.0, 38.0]);
    assert_eq!(Bounds::from_array([-122.5, 37.5, -122.0, 38.0]), b);
    let arr: [f64; 4] = b.into();
    assert_eq!(Bounds::from(arr), b);

    assert!((b.width() - 0.5).abs() < 1e-12);
    assert!((b.height() - 0.5).abs() < 1e-12);
    assert_eq!(b.center(), (-122.25, 37.75));

    assert!(b.contains(-122.25, 37.75));
    assert!(b.contains(-122.5, 37.5));
    assert!(b.contains(-122.0, 38.0));
    assert!(!b.contains(-122.6, 37.75));
    assert!(!b.contains(-122.25, 38.1));

    // try_new validates finiteness and ordering
    assert_eq!(
        Bounds::try_new(0.0, 0.0, 10.0, 20.0),
        Some(Bounds::new(0.0, 0.0, 10.0, 20.0))
    );
    assert_eq!(
        Bounds::try_new(5.0, 5.0, 5.0, 5.0),
        Some(Bounds::new(5.0, 5.0, 5.0, 5.0))
    );
    assert_eq!(Bounds::try_new(10.0, 0.0, 0.0, 20.0), None);
    assert_eq!(Bounds::try_new(0.0, 20.0, 10.0, 0.0), None);
    assert_eq!(Bounds::try_new(f64::NAN, 0.0, 10.0, 20.0), None);
    assert_eq!(Bounds::try_new(0.0, 0.0, f64::INFINITY, 20.0), None);
    assert!(!Bounds::new(0.0, f64::NEG_INFINITY, 1.0, 1.0).is_finite());

    // union & expand
    let other = Bounds::new(-123.0, 37.0, -122.2, 37.8);
    assert_eq!(b.union(other), Bounds::new(-123.0, 37.0, -122.0, 38.0));
    assert_eq!(b.expand(0.5, 1.0), Bounds::new(-123.0, 36.5, -121.5, 39.0));

    // planar intersects
    assert!(b.intersects(other));
    assert!(b.intersects(Bounds::new(-122.0, 38.0, -121.0, 39.0))); // touching corner
    assert!(!b.intersects(Bounds::new(-121.9, 37.5, -121.0, 38.0)));
}

#[test]
fn directed_lon_spans_and_largest_gap() {
    let arc = |w, e| LonSpan::from_west_east(w, e).unwrap();
    let globe = arc(-180.0, 180.0);
    assert_eq!(globe.width(), 360.0);
    assert_eq!(arc(180.0, -180.0).width(), 0.0);
    assert_eq!(arc(530.0, -170.0), arc(170.0, 190.0));
    for west in [-76.001, -76.013] {
        let edge = arc(west, 180.0);
        assert!(edge.parts().eq([(west, 180.0)]));
        assert!(edge.intersects(arc(-180.0, -180.0)));
    }
    assert!(LonSpan::from_west_east(f64::INFINITY, 0.0).is_none());
    assert_eq!(LonSpan::enclosing([]), None);
    assert_eq!(
        LonSpan::enclosing([arc(-180.0, 0.0), arc(0.0, 180.0)]),
        Some(globe)
    );
    // Equal gaps around antipodal points select the lower west.
    assert_eq!(
        LonSpan::enclosing([arc(90.0, 90.0), arc(-90.0, -90.0)]),
        Some(arc(-90.0, 90.0))
    );
}

#[test]
fn bounds_intersects_wgs84_antimeridian() {
    // Standard non-crossing boxes
    let sf = Bounds::new(-123.0, 37.0, -122.0, 38.0);
    let bay = Bounds::new(-122.5, 37.5, -121.5, 38.5);
    let nyc = Bounds::new(-74.5, 40.5, -73.5, 41.0);
    assert!(sf.intersects_wgs84(bay));
    assert!(!sf.intersects_wgs84(nyc));

    // RFC 7946 antimeridian crossing: [170, -10, -170, 10]
    let fiji_rfc = Bounds::new(170.0, -10.0, -170.0, 10.0);
    // Overlaps eastern side (170..180)
    assert!(fiji_rfc.intersects_wgs84(Bounds::new(165.0, -5.0, 172.0, 5.0)));
    // Overlaps western side (-180..-170)
    assert!(fiji_rfc.intersects_wgs84(Bounds::new(-175.0, -5.0, -165.0, 5.0)));
    // Does not overlap Pacific interior (-160..160)
    assert!(!fiji_rfc.intersects_wgs84(Bounds::new(-160.0, -5.0, 160.0, 5.0)));
    // Disjoint latitude
    assert!(!fiji_rfc.intersects_wgs84(Bounds::new(175.0, 20.0, 180.0, 30.0)));

    // Unwrapped 0..360° representation [170, -10, 190, 10] matches west-antimeridian [-190, -10, -170, 10]
    let fiji_unwrapped = Bounds::new(170.0, -10.0, 190.0, 10.0);
    let fiji_neg = Bounds::new(-190.0, -10.0, -170.0, 10.0);
    assert!(fiji_unwrapped.intersects_wgs84(fiji_neg));
    assert!(fiji_unwrapped.intersects_wgs84(Bounds::new(-175.0, 0.0, -165.0, 5.0)));
    assert!(!fiji_unwrapped.intersects_wgs84(Bounds::new(-160.0, -5.0, 160.0, 5.0)));

    // 0..360° box [200, 10, 220, 20] == [-160, 10, -140, 20]
    let box_360 = Bounds::new(200.0, 10.0, 220.0, 20.0);
    assert!(box_360.intersects_wgs84(Bounds::new(-155.0, 15.0, -145.0, 25.0)));
    assert!(!box_360.intersects_wgs84(Bounds::new(-130.0, 15.0, -120.0, 25.0)));

    // Seam touching at ±180°
    let east_edge = Bounds::new(170.0, -10.0, 180.0, 10.0);
    let west_edge = Bounds::new(-180.0, -10.0, -170.0, 10.0);
    assert!(east_edge.intersects_wgs84(west_edge));

    // Global bounds intersect anything with overlapping latitude
    let global_180 = Bounds::new(-180.0, -90.0, 180.0, 90.0);
    let global_360 = Bounds::new(0.0, -90.0, 360.0, 90.0);
    assert!(global_180.intersects_wgs84(fiji_rfc));
    assert!(global_360.intersects_wgs84(sf));

    // Non-finite returns false
    assert!(!Bounds::new(f64::NAN, 0.0, 10.0, 10.0).intersects_wgs84(global_180));
}

#[test]
fn bounds_wgs84_inverted_lat_multi_turn_and_negative_expand() {
    // Inverted latitude in either box still checks overlapping vertical span
    let inv_lat = Bounds::new(10.0, 20.0, 30.0, 10.0);
    assert!(inv_lat.intersects_wgs84(Bounds::new(15.0, 12.0, 25.0, 18.0)));
    assert!(!inv_lat.intersects_wgs84(Bounds::new(15.0, 25.0, 25.0, 30.0)));

    // Non-finite `other` returns false
    assert!(
        !Bounds::new(-10.0, -10.0, 10.0, 10.0).intersects_wgs84(Bounds::new(
            0.0,
            0.0,
            f64::INFINITY,
            10.0
        ))
    );

    // Multi-turn antimeridian crossing (530° -> -170° wraps to [170°, 190°])
    let multi = Bounds::new(530.0, -5.0, -170.0, 5.0);
    assert!(multi.intersects_wgs84(Bounds::new(175.0, 0.0, 180.0, 2.0)));
    assert!(!multi.intersects_wgs84(Bounds::new(0.0, 0.0, 10.0, 2.0)));

    // Negative expand shrinks the box
    let b = Bounds::new(0.0, 0.0, 10.0, 20.0);
    assert_eq!(b.expand(-1.0, -2.0), Bounds::new(1.0, 2.0, 9.0, 18.0));
}

#[test]
fn lon_span_west_east_accessors() {
    let span = LonSpan::from_west_east(170.0, -170.0).unwrap();
    assert_eq!(span.west(), 170.0);
    assert_eq!(span.east(), -170.0);
    assert_eq!(span.width(), 20.0);
    assert_eq!(LonSpan::from_west_east(-200.0, 200.0), Some(LonSpan::GLOBE));
    assert_eq!(LonSpan::GLOBE.east(), 180.0);
}

#[test]
fn bounds_center_overflow_safe_on_extreme_finite_coords() {
    let pos = Bounds::new(1e308, -1.6e308, 1.6e308, -1e308);
    let (cx, cy) = pos.center();
    assert!(cx.is_finite() && (cx - 1.3e308).abs() < 1e306);
    assert!(cy.is_finite() && (cy + 1.3e308).abs() < 1e306);

    let symmetric = Bounds::new(-f64::MAX, -1e308, f64::MAX, 1e308);
    assert_eq!(symmetric.center(), (0.0, 0.0));

    let max_point = Bounds::new(f64::MAX, -f64::MAX, f64::MAX, -f64::MAX);
    assert_eq!(max_point.center(), (f64::MAX, -f64::MAX));
}

#[test]
fn lon_span_intersects_shared_endpoints_symmetrically() {
    for (w, e) in [
        (0.1, 256.2),
        (-215.17123435941895, -102.98454112022687),
        (-198.09573264517198, 152.0548022246738),
        (-76.001, 180.0),
        (170.0, -170.0),
    ] {
        let span = LonSpan::from_west_east(w, e).unwrap();
        let east_pt = LonSpan::from_west_east(e, e).unwrap();
        let east_accessor_pt = LonSpan::from_west_east(span.east(), span.east()).unwrap();
        assert!(span.intersects(east_pt), "w={w}, e={e}");
        assert!(east_pt.intersects(span), "w={w}, e={e}");
        assert!(span.intersects(east_accessor_pt), "w={w}, e={e}");
        assert!(east_accessor_pt.intersects(span), "w={w}, e={e}");
    }
}
