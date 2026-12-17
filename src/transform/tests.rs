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
fn points_fast_paths_match_point_bit_for_bit() {
    let wgs = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let utm = CrsModel::from_epsg(32632).unwrap();
    let lcc = CrsModel::from_epsg(2154).unwrap();
    let pairs = [
        (&wgs, &wgs),
        (&merc, &merc),
        (&wgs, &merc),
        (&merc, &wgs),
        (&wgs, &utm),
        (&utm, &wgs),
        (&merc, &utm),
        (&utm, &merc),
        (&wgs, &lcc),
    ];
    let samples = [
        [0.0, 0.0],
        [9.0, 45.0],
        [185.0, 10.0],
        [0.0, 90.0],
        [0.0, 95.0],
        [500_000.0, 4_982_950.4],
        [1_000_000.0, 5_600_000.0],
        [f64::NAN, 0.0],
        [f64::INFINITY, 0.0],
    ];
    for (src, dst) in pairs {
        let t = src.transformer_to(dst);
        let tm_pair = [src, dst]
            .iter()
            .any(|c| matches!(c.projection(), Projection::TransverseMercator(_)));
        let mut batch = samples;
        let ok = t.points(&mut batch);
        let mut expected_ok = 0;
        for (input, got) in samples.iter().zip(batch.iter()) {
            match t.point(input[0], input[1]) {
                Ok((ex, ey)) => {
                    expected_ok += 1;
                    if tm_pair {
                        // TM kernels keep valid elements on the fast kernel even when a
                        // neighbour is out of domain; it agrees with `point` to a few ulps.
                        for (g, e) in [(got[0], ex), (got[1], ey)] {
                            assert!(
                                (g - e).abs() <= 1e-9 * e.abs().max(1.0),
                                "{src:?} -> {dst:?} {input:?}: {g} vs {e}"
                            );
                        }
                    } else {
                        assert_eq!(
                            got[0].to_bits(),
                            ex.to_bits(),
                            "{src:?} -> {dst:?} {input:?}"
                        );
                        assert_eq!(
                            got[1].to_bits(),
                            ey.to_bits(),
                            "{src:?} -> {dst:?} {input:?}"
                        );
                    }
                }
                Err(_) => {
                    assert!(
                        got[0].is_nan() && got[1].is_nan(),
                        "{src:?} -> {dst:?} {input:?}"
                    );
                }
            }
        }
        assert_eq!(ok, expected_ok);
    }
}

#[test]
fn bounds_normalises_corner_order_and_rejects_bad_boxes() {
    let wgs = CrsModel::WGS84;
    let t = wgs.transformer_to(&wgs);
    assert_eq!(
        t.bounds([10.0, 5.0, -10.0, -5.0]),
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
    assert_eq!(Bounds::from(r), b);
    let r2: geo_types::Rect<f64> = b.into();
    assert_eq!(r2, r);

    let mut coords = [
        geo_types::coord! { x: 9.0, y: 45.0 },
        geo_types::coord! { x: 0.0, y: 95.0 },
    ];
    assert_eq!(t.coords(&mut coords), 1);
    assert_eq!((coords[0].x, coords[0].y), (c.x, c.y));
    assert!(coords[1].x.is_nan() && coords[1].y.is_nan());
}

#[test]
fn owned_transformer_from_epsg_and_borrowed_transformer() {
    let owned = Transformer::from_epsg(4326, 32632).unwrap();
    let wgs = CrsModel::WGS84;
    let utm = CrsModel::from_epsg(32632).unwrap();
    let borrowed = wgs.transformer_to(&utm);
    assert_eq!(owned, borrowed);
    assert_eq!(
        owned.point(9.0, 45.0),
        wgs.transformer_to(&utm).point(9.0, 45.0)
    );
    let inv = owned.inverse();
    let (x, y) = owned.point(9.0, 45.0).unwrap();
    let (lon, lat) = inv.point(x, y).unwrap();
    assert!((lon - 9.0).abs() < 1e-9 && (lat - 45.0).abs() < 1e-9);
}

#[test]
fn crs_model_from_str_display_geokeys_and_traits() {
    let utm: CrsModel = "EPSG:32632".parse().unwrap();
    assert_eq!(utm.to_string(), "EPSG:32632");
    assert_eq!(utm.to_string().parse::<CrsModel>().unwrap(), utm);

    let wkt = r#"GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]]"#;
    assert_eq!(wkt.parse::<CrsModel>().unwrap(), CrsModel::WGS84);
    assert_eq!("[EPSG:4326]".parse::<CrsModel>().unwrap(), CrsModel::WGS84);
    assert_eq!(CrsModel::world_mollweide().to_string(), "ESRI:54009");
    assert_eq!(
        "ESRI:54009".parse::<CrsModel>().unwrap(),
        CrsModel::world_mollweide()
    );

    let gk = {
        let mut keys = crate::geotiff::GeoKeys::default();
        keys.model_type = Some(1);
        keys.projected_cs_type = Some(32632);
        keys
    };
    assert_eq!(CrsModel::from_geokeys(&gk).unwrap(), utm);

    let bad = crate::geotiff::GeoKeys::default();
    assert!(matches!(
        CrsModel::from_geokeys(&bad),
        Err(crate::CrsError::GeoKey(_))
    ));

    let err = CrsModel::from_epsg(999_999).unwrap_err();
    let msg = err.to_string();
    assert_eq!(
        msg.contains("epsg-extended"),
        !cfg!(feature = "epsg-extended")
    );

    assert_eq!(crate::Affine2D::default(), crate::Affine2D::IDENTITY);
    assert_eq!(
        crate::tiles::TileCoord::new(5, 10, 12).unwrap().to_string(),
        "5/10/12"
    );

    // ground_resolution_m returns Some(res) on valid points and None on failure
    let gsd = CrsModel::WGS84
        .ground_resolution_m((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
        .unwrap();
    assert!((gsd - 110_574.388).abs() < 1.0, "{gsd}");
    assert_eq!(
        CrsModel::WGS84.ground_resolution_m((f64::NAN, 0.0), (1.0, 0.0), (0.0, 1.0)),
        None
    );
    assert_eq!(
        CrsModel::WGS84.ground_resolution_m((0.0, 95.0), (1.0, 95.0), (0.0, 96.0)),
        None
    );
}

fn assert_batch_parity(
    label: &str,
    tr: &Transformer<&CrsModel, &CrsModel>,
    pts: &[[f64; 2]],
    tol: f64,
) {
    let mut aos = pts.to_vec();
    let mut xs: Vec<f64> = pts.iter().map(|p| p[0]).collect();
    let mut ys: Vec<f64> = pts.iter().map(|p| p[1]).collect();

    let ok_aos = tr.points(&mut aos);
    let ok_soa = tr.points_soa(&mut xs, &mut ys);

    let mut ok_ref = 0usize;
    for (i, &[x, y]) in pts.iter().enumerate() {
        // AoS and SoA must agree bit-for-bit (both NaN on failure, identical bits on success).
        assert_eq!(
            aos[i][0].to_bits(),
            xs[i].to_bits(),
            "{label}[{i}] x AoS vs SoA mismatch: aos={} soa={}",
            aos[i][0],
            xs[i]
        );
        assert_eq!(
            aos[i][1].to_bits(),
            ys[i].to_bits(),
            "{label}[{i}] y AoS vs SoA mismatch: aos={} soa={}",
            aos[i][1],
            ys[i]
        );
        match tr.point(x, y) {
            Ok((rx, ry)) => {
                ok_ref += 1;
                assert!(
                    aos[i][0].is_finite() && aos[i][1].is_finite(),
                    "{label}[{i}] ({x}, {y}): point() succeeded with ({rx}, {ry}) but batch gave {:?}",
                    aos[i]
                );
                let dx = (aos[i][0] - rx).abs();
                let dy = (aos[i][1] - ry).abs();
                assert!(
                    dx <= tol && dy <= tol,
                    "{label}[{i}] ({x}, {y}): batch=({}, {}), point=({rx}, {ry}), diff=({dx:e}, {dy:e}) > tol {tol:e}",
                    aos[i][0],
                    aos[i][1]
                );
            }
            Err(_) => {
                assert!(
                    aos[i][0].is_nan() && aos[i][1].is_nan(),
                    "{label}[{i}] ({x}, {y}): point() failed but batch gave {:?}",
                    aos[i]
                );
            }
        }
    }
    assert_eq!(ok_aos, ok_ref, "{label}: AoS ok count mismatch");
    assert_eq!(ok_soa, ok_ref, "{label}: SoA ok count mismatch");
}

fn grid_points(nx: usize, ny: usize, x0: f64, x1: f64, y0: f64, y1: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::with_capacity(nx * ny);
    for iy in 0..ny {
        let fy = (iy as f64 + 0.5) / (ny as f64);
        let y = y0 + fy * (y1 - y0);
        for ix in 0..nx {
            let fx = (ix as f64 + 0.5) / (nx as f64);
            let x = x0 + fx * (x1 - x0);
            out.push([x, y]);
        }
    }
    out
}

#[test]
fn batch_parity_hot_pairs_valid_and_mixed_edge_cases() {
    use crate::LinearUnit;

    let wgs84 = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let utm32n = CrsModel::from_epsg(32632).unwrap();
    let utm32s = CrsModel::from_epsg(32732).unwrap();
    let utm33n = CrsModel::from_epsg(32633).unwrap();
    let utm32_ft = utm32n.clone().with_linear_unit(LinearUnit::US_SURVEY_FOOT);
    let albers = CrsModel::from_epsg(5070).unwrap();
    let lcc = CrsModel::from_epsg(2154).unwrap();
    let merc_ellip = CrsModel::new(Projection::Mercator(crate::projections::Mercator::new_1sp(
        crate::Ellipsoid::WGS84,
        150.0,
        1.0,
        0.0,
        0.0,
    )));
    let merc_ft = merc_ellip.clone().with_linear_unit(LinearUnit::FOOT);
    let polar_n = CrsModel::from_epsg(3413).unwrap();
    let polar_s = CrsModel::from_epsg(3031).unwrap();
    let eqc = CrsModel::new(Projection::Equirectangular(
        crate::projections::Equirectangular::new(crate::Ellipsoid::WGS84, 0.0, 0.0, 0.0, 0.0, 0.0),
    ));
    let eqc_ft = eqc.clone().with_linear_unit(LinearUnit::FOOT);
    let laea = CrsModel::from_epsg(3035).unwrap();
    let moll = CrsModel::world_mollweide();

    // 1. 4326 <-> 3857 (all-valid multi-chunk + mixed edge cases)
    let mut global_ll = grid_points(15, 10, -179.5, 179.5, -84.0, 84.0);
    assert_batch_parity(
        "4326->3857 valid",
        &wgs84.transformer_to(&merc),
        &global_ll,
        1e-7,
    );
    let mut global_3857 = global_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut global_3857);
    assert_batch_parity(
        "3857->4326 valid",
        &merc.transformer_to(&wgs84),
        &global_3857,
        1e-11,
    );

    // Append edge cases: poles, above tile cap, antimeridian, unwrapped lon, NaN, Inf, >90°
    global_ll.extend_from_slice(&[
        [0.0, 0.0],
        [0.0, 86.0],
        [0.0, -89.5],
        [0.0, 90.0],
        [0.0, -90.0],
        [0.0, 95.0],
        [0.0, -95.0],
        [180.0, 45.0],
        [-180.0, -45.0],
        [190.0, 10.0],
        [-200.0, -10.0],
        [f64::NAN, 10.0],
        [10.0, f64::NAN],
        [f64::INFINITY, 0.0],
        [0.0, f64::NEG_INFINITY],
    ]);
    assert_batch_parity(
        "4326->3857 mixed",
        &wgs84.transformer_to(&merc),
        &global_ll,
        1e-7,
    );
    assert_batch_parity(
        "4326->4326 identity mixed",
        &wgs84.transformer_to(&wgs84),
        &global_ll,
        0.0,
    );

    global_3857.extend_from_slice(&[
        [ORIGIN_SHIFT, 0.0],
        [-ORIGIN_SHIFT, 0.0],
        [ORIGIN_SHIFT * 1.5, 1_000_000.0],
        [f64::NAN, 0.0],
        [0.0, f64::INFINITY],
    ]);
    assert_batch_parity(
        "3857->4326 mixed",
        &merc.transformer_to(&wgs84),
        &global_3857,
        1e-11,
    );
    assert_batch_parity(
        "3857->3857 identity mixed",
        &merc.transformer_to(&merc),
        &global_3857,
        0.0,
    );

    // 2. UTM32N / UTM32S <-> 4326 / 3857 / UTM33N / UTM32_ft
    let mut utm_ll = grid_points(15, 10, 6.0, 12.0, 42.0, 52.0);
    let mut utm_xy = utm_ll.clone();
    let _ = wgs84.transformer_to(&utm32n).points(&mut utm_xy);
    let mut utm_3857 = utm_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut utm_3857);

    assert_batch_parity(
        "4326->UTM32N valid",
        &wgs84.transformer_to(&utm32n),
        &utm_ll,
        1e-8,
    );
    assert_batch_parity(
        "UTM32N->4326 valid",
        &utm32n.transformer_to(&wgs84),
        &utm_xy,
        1e-12,
    );
    assert_batch_parity(
        "3857->UTM32N valid",
        &merc.transformer_to(&utm32n),
        &utm_3857,
        1e-7,
    );
    assert_batch_parity(
        "UTM32N->3857 valid",
        &utm32n.transformer_to(&merc),
        &utm_xy,
        1e-7,
    );
    assert_batch_parity(
        "UTM32N->UTM33N valid",
        &utm32n.transformer_to(&utm33n),
        &utm_xy,
        1e-7,
    );
    assert_batch_parity(
        "UTM32 m->ft valid",
        &utm32n.transformer_to(&utm32_ft),
        &utm_xy,
        1e-4,
    );

    // Mixed UTM with out-of-domain longitude (|dlon| > 75.6°), pole, NaN
    utm_ll.extend_from_slice(&[[120.0, 45.0], [9.0, 90.0], [9.0, 95.0], [f64::NAN, 45.0]]);
    assert_batch_parity(
        "4326->UTM32N mixed",
        &wgs84.transformer_to(&utm32n),
        &utm_ll,
        1e-8,
    );

    // Out-of-domain projected coordinates for unit conversion must also match point()!
    utm_xy.extend_from_slice(&[
        [1.0e10, 1.0e10],
        [f64::NAN, 5_000_000.0],
        [500_000.0, f64::INFINITY],
    ]);
    assert_batch_parity(
        "UTM32N->4326 mixed",
        &utm32n.transformer_to(&wgs84),
        &utm_xy,
        1e-12,
    );
    assert_batch_parity(
        "UTM32N->3857 mixed",
        &utm32n.transformer_to(&merc),
        &utm_xy,
        1e-7,
    );
    assert_batch_parity(
        "UTM32 m->ft mixed",
        &utm32n.transformer_to(&utm32_ft),
        &utm_xy,
        1e-4,
    );

    // Southern hemisphere UTM
    let utm_s_ll = grid_points(10, 10, 6.0, 12.0, -45.0, -10.0);
    assert_batch_parity(
        "4326->UTM32S",
        &wgs84.transformer_to(&utm32s),
        &utm_s_ll,
        1e-8,
    );
    let mut utm_s_xy = utm_s_ll.clone();
    let _ = wgs84.transformer_to(&utm32s).points(&mut utm_s_xy);
    assert_batch_parity(
        "UTM32S->4326",
        &utm32s.transformer_to(&wgs84),
        &utm_s_xy,
        1e-12,
    );

    // 3. Albers <-> 4326 / 3857 / LCC
    let mut albers_ll = grid_points(15, 10, -120.0, -75.0, 26.0, 48.0);
    let mut albers_xy = albers_ll.clone();
    let _ = wgs84.transformer_to(&albers).points(&mut albers_xy);
    let mut albers_3857 = albers_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut albers_3857);
    assert_batch_parity(
        "4326->Albers valid",
        &wgs84.transformer_to(&albers),
        &albers_ll,
        1e-7,
    );
    assert_batch_parity(
        "Albers->4326 valid",
        &albers.transformer_to(&wgs84),
        &albers_xy,
        1e-11,
    );
    assert_batch_parity(
        "3857->Albers valid",
        &merc.transformer_to(&albers),
        &albers_3857,
        1e-7,
    );
    assert_batch_parity(
        "Albers->3857 valid",
        &albers.transformer_to(&merc),
        &albers_xy,
        1e-7,
    );
    albers_ll.extend_from_slice(&[[0.0, 95.0], [f64::NAN, 40.0]]);
    assert_batch_parity(
        "4326->Albers mixed",
        &wgs84.transformer_to(&albers),
        &albers_ll,
        1e-7,
    );
    albers_xy.extend_from_slice(&[[0.0, 5e7], [f64::NAN, 0.0]]);
    assert_batch_parity(
        "Albers->4326 mixed",
        &albers.transformer_to(&wgs84),
        &albers_xy,
        1e-11,
    );
    assert_batch_parity(
        "Albers->3857 mixed",
        &albers.transformer_to(&merc),
        &albers_xy,
        1e-7,
    );

    // 4. LCC <-> 4326 / 3857
    let mut lcc_ll = grid_points(15, 10, -4.0, 8.0, 42.0, 51.0);
    let mut lcc_xy = lcc_ll.clone();
    let _ = wgs84.transformer_to(&lcc).points(&mut lcc_xy);
    let mut lcc_3857 = lcc_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut lcc_3857);
    assert_batch_parity(
        "4326->LCC valid",
        &wgs84.transformer_to(&lcc),
        &lcc_ll,
        1e-7,
    );
    assert_batch_parity(
        "LCC->4326 valid",
        &lcc.transformer_to(&wgs84),
        &lcc_xy,
        1e-11,
    );
    assert_batch_parity(
        "3857->LCC valid",
        &merc.transformer_to(&lcc),
        &lcc_3857,
        1e-7,
    );
    assert_batch_parity("LCC->3857 valid", &lcc.transformer_to(&merc), &lcc_xy, 1e-7);
    lcc_ll.extend_from_slice(&[[0.0, -90.0], [0.0, 90.0], [f64::NAN, 45.0]]);
    assert_batch_parity(
        "4326->LCC mixed",
        &wgs84.transformer_to(&lcc),
        &lcc_ll,
        1e-7,
    );
    lcc_xy.extend_from_slice(&[[700_000.0, 6_600_000.0 + 1e10], [f64::NAN, 0.0]]);
    assert_batch_parity(
        "LCC->4326 mixed",
        &lcc.transformer_to(&wgs84),
        &lcc_xy,
        1e-11,
    );
    assert_batch_parity("LCC->3857 mixed", &lcc.transformer_to(&merc), &lcc_xy, 1e-7);

    // 5. Mercator, PolarStereographic (N & S), Equirectangular, LAEA, Mollweide
    let merc_ll = grid_points(10, 10, 140.0, 175.0, -30.0, 30.0);
    assert_batch_parity(
        "4326->Mercator",
        &wgs84.transformer_to(&merc_ellip),
        &merc_ll,
        1e-7,
    );
    let mut merc_xy = merc_ll.clone();
    let _ = wgs84.transformer_to(&merc_ellip).points(&mut merc_xy);
    assert_batch_parity(
        "Mercator->4326",
        &merc_ellip.transformer_to(&wgs84),
        &merc_xy,
        1e-11,
    );
    assert_batch_parity(
        "Mercator m->ft",
        &merc_ellip.transformer_to(&merc_ft),
        &merc_xy,
        1e-4,
    );

    let polar_n_ll = grid_points(10, 10, -170.0, 170.0, 65.0, 88.0);
    assert_batch_parity(
        "4326->PolarN",
        &wgs84.transformer_to(&polar_n),
        &polar_n_ll,
        1e-7,
    );
    let mut polar_n_xy = polar_n_ll.clone();
    let _ = wgs84.transformer_to(&polar_n).points(&mut polar_n_xy);
    assert_batch_parity(
        "PolarN->4326",
        &polar_n.transformer_to(&wgs84),
        &polar_n_xy,
        1e-11,
    );

    let polar_s_ll = grid_points(10, 10, -170.0, 170.0, -88.0, -65.0);
    assert_batch_parity(
        "4326->PolarS",
        &wgs84.transformer_to(&polar_s),
        &polar_s_ll,
        1e-7,
    );
    let mut polar_s_xy = polar_s_ll.clone();
    let _ = wgs84.transformer_to(&polar_s).points(&mut polar_s_xy);
    assert_batch_parity(
        "PolarS->4326",
        &polar_s.transformer_to(&wgs84),
        &polar_s_xy,
        1e-11,
    );

    let mut eqc_xy = utm_ll[..100].to_vec();
    let _ = wgs84.transformer_to(&eqc).points(&mut eqc_xy);
    assert_batch_parity(
        "Equirectangular m->ft",
        &eqc.transformer_to(&eqc_ft),
        &eqc_xy,
        1e-4,
    );
    assert_batch_parity("4326->LAEA", &wgs84.transformer_to(&laea), &utm_ll, 1e-7);
    assert_batch_parity(
        "4326->Mollweide",
        &wgs84.transformer_to(&moll),
        &global_ll[..100],
        1e-7,
    );
}

#[test]
fn batch_parity_helmert_and_shift_grid_datums() {
    use std::sync::Arc;

    use crate::GridFallback;
    use crate::grids::{DatumCode, GridLattice, ShiftGrid};

    let wgs84 = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let osgb = CrsModel::from_epsg(27700).unwrap();
    let nad27 = CrsModel::from_epsg(4267).unwrap();
    let rd_new = CrsModel::from_epsg(28992).unwrap();

    // Helmert: OSGB36 (British National Grid) <-> 4326 & 3857
    let mut uk_ll = grid_points(10, 10, -4.0, 1.0, 50.5, 55.5);
    uk_ll.extend_from_slice(&[[f64::NAN, 52.0], [0.0, 95.0]]);
    assert_batch_parity("4326->OSGB36", &wgs84.transformer_to(&osgb), &uk_ll, 1e-6);
    let mut uk_xy = uk_ll[..100].to_vec();
    let _ = wgs84.transformer_to(&osgb).points(&mut uk_xy);
    uk_xy.push([f64::NAN, 200_000.0]);
    assert_batch_parity("OSGB36->4326", &osgb.transformer_to(&wgs84), &uk_xy, 1e-11);
    assert_batch_parity("OSGB36->3857", &osgb.transformer_to(&merc), &uk_xy, 1e-6);

    // Helmert geographic: NAD27 <-> 4326 & RD New <-> 4326
    let us_ll = grid_points(10, 10, -105.0, -80.0, 30.0, 45.0);
    assert_batch_parity("NAD27->4326", &nad27.transformer_to(&wgs84), &us_ll, 1e-11);
    assert_batch_parity("4326->NAD27", &wgs84.transformer_to(&nad27), &us_ll, 1e-11);
    let nl_ll = grid_points(8, 8, 3.5, 7.0, 50.8, 53.3);
    assert_batch_parity("4326->RDNew", &wgs84.transformer_to(&rd_new), &nl_ll, 1e-6);

    // Synthetic ShiftGrid on NAD27 covering [-100..-90] x [35..45], testing interior + exterior.
    let lattice = GridLattice::new(-100.0, 45.0, 5.0, 5.0, 3, 3, true).unwrap();
    let grid = Arc::new(
        ShiftGrid::new(lattice, DatumCode::NAD27, vec![0.001; 9], vec![-0.002; 9]).unwrap(),
    );
    let mut mixed_us = grid_points(10, 10, -105.0, -85.0, 30.0, 50.0);
    mixed_us.push([f64::NAN, 40.0]);

    for fallback in [
        GridFallback::Fail,
        GridFallback::Identity,
        GridFallback::Helmert(*nad27.helmert().unwrap()),
    ] {
        let grid_crs = nad27
            .clone()
            .with_shift_grid(Arc::clone(&grid), fallback)
            .unwrap();
        assert_batch_parity(
            "Grid->4326",
            &grid_crs.transformer_to(&wgs84),
            &mixed_us,
            1e-11,
        );
        assert_batch_parity(
            "4326->Grid",
            &wgs84.transformer_to(&grid_crs),
            &mixed_us,
            1e-11,
        );
    }
}

#[test]
fn points_soa_handles_empty_mismatched_and_chunk_boundary_lengths() {
    let wgs84 = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let tr = wgs84.transformer_to(&merc);

    // Empty slices
    assert_eq!(tr.points(&mut []), 0);
    assert_eq!(tr.points_soa(&mut [], &mut []), 0);
    let mut non_empty = [10.0, 20.0];
    assert_eq!(tr.points_soa(&mut [], &mut non_empty), 0);
    assert_eq!(non_empty, [10.0, 20.0]);
    assert_eq!(tr.points_soa(&mut non_empty, &mut []), 0);
    assert_eq!(non_empty, [10.0, 20.0]);

    // Mismatched lengths: xs shorter than ys (trailing ys untouched)
    let mut xs = [0.0, 10.0];
    let mut ys = [0.0, 20.0, 42.0, 99.0];
    assert_eq!(tr.points_soa(&mut xs, &mut ys), 2);
    assert_eq!(ys[2], 42.0);
    assert_eq!(ys[3], 99.0);

    // Mismatched lengths: ys shorter than xs (trailing xs untouched)
    let mut xs2 = [0.0, 10.0, -77.0, 88.0];
    let mut ys2 = [0.0, 20.0];
    assert_eq!(tr.points_soa(&mut xs2, &mut ys2), 2);
    assert_eq!(xs2[2], -77.0);
    assert_eq!(xs2[3], 88.0);

    // Chunk-boundary lengths (0, 1, 63, 64, 65, 127, 128, 129)
    for len in [0, 1, 63, 64, 65, 127, 128, 129] {
        let pts: Vec<[f64; 2]> = (0..len)
            .map(|i| [-120.0 + (i as f64) * 1.5, -60.0 + (i as f64) * 0.8])
            .collect();
        assert_batch_parity(&format!("len={len}"), &tr, &pts, 1e-7);
    }
}

#[test]
fn unit_scale_tm_boundary_and_extreme_overflow_parity() {
    use crate::LinearUnit;

    let wgs84 = CrsModel::WGS84;
    let utm32 = CrsModel::from_epsg(32632).unwrap();
    let utm32_ft = utm32.clone().with_linear_unit(LinearUnit::US_SURVEY_FOOT);
    let polar_n = CrsModel::from_epsg(3413).unwrap();
    let lcc = CrsModel::from_epsg(2154).unwrap();
    let albers = CrsModel::from_epsg(5070).unwrap();

    // (3_682_451, 9_229_108) has (eta=0.5, xi=1.45), where dlon ≈ 1.3435 rad > 1.32 rad:
    // Transformer::point() rejects it, so points() and points_soa() MUST also reject it!
    let tr_unit = utm32.transformer_to(&utm32_ft);
    assert!(tr_unit.point(3_682_451.0, 9_229_108.0).is_err());

    let mut boundary_pts = vec![
        [500_000.0, 5_000_000.0],
        [3_682_451.0, 9_229_108.0],
        [-3_682_451.0, 9_229_108.0],
        [1e100, 1e100],
        [-1e100, 1e100],
        [1e200, 0.0],
        [1e-120, 1e-120],
        [0.0, 0.0],
        [f64::NAN, 0.0],
        [0.0, f64::INFINITY],
    ];
    // Pad to > 1 full chunk so both fast and fallback chunks are exercised.
    for i in 0..70 {
        boundary_pts.push([
            400_000.0 + (i as f64) * 3_000.0,
            4_500_000.0 + (i as f64) * 10_000.0,
        ]);
    }
    assert_batch_parity(
        "UTM32 m->ft boundary+overflow",
        &tr_unit,
        &boundary_pts,
        1e-4,
    );
    assert_batch_parity(
        "UTM32->4326 extreme",
        &utm32.transformer_to(&wgs84),
        &boundary_pts,
        1e-11,
    );
    assert_batch_parity(
        "Polar->4326 extreme",
        &polar_n.transformer_to(&wgs84),
        &boundary_pts,
        1e-11,
    );
    assert_batch_parity(
        "LCC->4326 extreme",
        &lcc.transformer_to(&wgs84),
        &boundary_pts,
        1e-11,
    );
    assert_batch_parity(
        "Albers->4326 extreme",
        &albers.transformer_to(&wgs84),
        &boundary_pts,
        1e-11,
    );
}

#[test]
fn batch_parity_all_20_projection_variants() {
    use crate::Ellipsoid;
    use crate::projections::{
        AlbersEqualArea, CylindricalEqualArea, EqualEarth, Equirectangular, Geostationary,
        HotineObliqueMercator, HotineObliqueMercatorParams, Krovak, LambertAzimuthalEqualArea,
        LambertConformalConic, Mercator, Mollweide, ObliqueStereographic, PolarStereographic,
        RotatedPole, Sinusoidal, SweepAxis, SwissObliqueMercator, TransverseMercator,
    };

    let wgs84 = CrsModel::WGS84;
    let variants: Vec<(&str, CrsModel, Vec<[f64; 2]>)> = vec![
        (
            "Geographic",
            CrsModel::WGS84,
            grid_points(4, 4, -10.0, 10.0, -40.0, 40.0),
        ),
        (
            "WebMercator",
            CrsModel::WEB_MERCATOR,
            grid_points(4, 4, -10.0, 10.0, -40.0, 40.0),
        ),
        (
            "WorldMercator",
            CrsModel::WORLD_MERCATOR,
            grid_points(4, 4, -10.0, 10.0, -40.0, 40.0),
        ),
        (
            "TransverseMercator",
            CrsModel::new(Projection::TransverseMercator(TransverseMercator::utm(
                Ellipsoid::WGS84,
                32,
                false,
            ))),
            grid_points(4, 4, 6.5, 11.5, 43.0, 50.0),
        ),
        (
            "Albers",
            CrsModel::new(Projection::Albers(AlbersEqualArea::new(
                Ellipsoid::WGS84,
                29.5,
                45.5,
                23.0,
                -96.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -110.0, -80.0, 28.0, 46.0),
        ),
        (
            "LambertConformalConic",
            CrsModel::new(Projection::LambertConformalConic(
                LambertConformalConic::new_2sp(
                    Ellipsoid::WGS84,
                    44.0,
                    49.0,
                    46.5,
                    3.0,
                    700_000.0,
                    6_600_000.0,
                ),
            )),
            grid_points(4, 4, -3.0, 7.0, 43.0, 50.0),
        ),
        (
            "PolarStereographic",
            CrsModel::new(Projection::PolarStereographic(PolarStereographic::new(
                Ellipsoid::WGS84,
                70.0,
                -45.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -160.0, 160.0, 68.0, 86.0),
        ),
        (
            "Laea",
            CrsModel::new(Projection::Laea(LambertAzimuthalEqualArea::new(
                Ellipsoid::WGS84,
                52.0,
                10.0,
                4_321_000.0,
                3_210_000.0,
            ))),
            grid_points(4, 4, 2.0, 18.0, 45.0, 58.0),
        ),
        (
            "Sinusoidal",
            CrsModel::new(Projection::Sinusoidal(Sinusoidal::new(
                Ellipsoid::WGS84,
                0.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "CylindricalEqualArea",
            CrsModel::new(Projection::CylindricalEqualArea(CylindricalEqualArea::new(
                Ellipsoid::WGS84,
                30.0,
                0.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "EqualEarth",
            CrsModel::new(Projection::EqualEarth(EqualEarth::new(
                Ellipsoid::WGS84,
                0.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "Mollweide",
            CrsModel::new(Projection::Mollweide(Mollweide::new(
                Ellipsoid::WGS84,
                0.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "Equirectangular",
            CrsModel::new(Projection::Equirectangular(Equirectangular::new(
                Ellipsoid::WGS84,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "Mercator",
            CrsModel::new(Projection::Mercator(Mercator::new_1sp(
                Ellipsoid::WGS84,
                0.0,
                1.0,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -60.0, 60.0, -50.0, 50.0),
        ),
        (
            "ObliqueStereographic",
            CrsModel::new(Projection::ObliqueStereographic(ObliqueStereographic::new(
                Ellipsoid::WGS84,
                52.156,
                5.387,
                0.999_907_9,
                155_000.0,
                463_000.0,
            ))),
            grid_points(4, 4, 3.5, 7.0, 51.0, 53.3),
        ),
        (
            "SwissObliqueMercator",
            CrsModel::new(Projection::SwissObliqueMercator(SwissObliqueMercator::new(
                Ellipsoid::WGS84,
                46.9524,
                7.4396,
                2_600_000.0,
                1_200_000.0,
            ))),
            grid_points(4, 4, 6.0, 10.0, 46.0, 47.7),
        ),
        (
            "Geostationary",
            CrsModel::new(Projection::Geostationary(Geostationary::new(
                Ellipsoid::WGS84,
                35_786_023.0,
                -75.0,
                SweepAxis::X,
                0.0,
                0.0,
            ))),
            grid_points(4, 4, -100.0, -50.0, -30.0, 30.0),
        ),
        (
            "HotineObliqueMercator",
            CrsModel::new(Projection::HotineObliqueMercator(
                HotineObliqueMercator::new(HotineObliqueMercatorParams {
                    ellip: Ellipsoid::WGS84,
                    lat0_deg: 4.0,
                    lonc_deg: 102.25,
                    alpha_deg: 323.025_796_466_666_6,
                    gamma_deg: 323.130_102_361_111_1,
                    k0: 0.99984,
                    false_easting: 804_671.0,
                    false_northing: 0.0,
                    no_uoff: false,
                }),
            )),
            grid_points(4, 4, 100.5, 104.0, 1.5, 6.0),
        ),
        (
            "RotatedPole",
            CrsModel::new(Projection::RotatedPole(RotatedPole::new(
                39.25, -162.0, 0.0,
            ))),
            grid_points(4, 4, -10.0, 20.0, 40.0, 60.0),
        ),
        (
            "Krovak",
            CrsModel::new(Projection::Krovak(Krovak::sjtsk(true))),
            grid_points(4, 4, 12.5, 18.5, 48.6, 50.9),
        ),
    ];

    assert_eq!(variants.len(), 20);
    for (name, crs, mut ll) in variants {
        ll.push([f64::NAN, 0.0]);
        ll.push([0.0, 95.0]);
        assert_batch_parity(
            &format!("4326->{name}"),
            &wgs84.transformer_to(&crs),
            &ll,
            1e-6,
        );

        let mut proj_pts = ll.clone();
        let _ = wgs84.transformer_to(&crs).points(&mut proj_pts);
        assert_batch_parity(
            &format!("{name}->4326"),
            &crs.transformer_to(&wgs84),
            &proj_pts,
            1e-10,
        );
        assert_batch_parity(
            &format!("{name} identity"),
            &crs.transformer_to(&crs),
            &proj_pts,
            0.0,
        );
    }
}

#[cfg(feature = "geo-types")]
#[test]
fn geo_types_coords_batch_matches_points_and_handles_failures() {
    let (wgs, utm) = (CrsModel::WGS84, CrsModel::from_epsg(32632).unwrap());
    let tr = wgs.transformer_to(&utm);

    assert_eq!(tr.coords(&mut []), 0);

    let mut pts = grid_points(10, 8, 6.0, 12.0, 42.0, 52.0);
    pts.extend_from_slice(&[[120.0, 45.0], [9.0, 95.0], [f64::NAN, 45.0]]);
    let mut coords: Vec<geo_types::Coord<f64>> = pts
        .iter()
        .map(|&[x, y]| geo_types::coord! { x: x, y: y })
        .collect();

    let ok_pts = tr.points(&mut pts);
    let ok_coords = tr.coords(&mut coords);
    assert_eq!(ok_coords, ok_pts);
    for (p, c) in pts.iter().zip(coords.iter()) {
        assert_eq!(c.x.to_bits(), p[0].to_bits());
        assert_eq!(c.y.to_bits(), p[1].to_bits());
    }

    // Identity coords with latitude validation
    let id = wgs.transformer_to(&wgs);
    let mut id_coords = [
        geo_types::coord! { x: 10.0, y: 45.0 },
        geo_types::coord! { x: 10.0, y: 95.0 },
    ];
    assert_eq!(id.coords(&mut id_coords), 1);
    assert_eq!((id_coords[0].x, id_coords[0].y), (10.0, 45.0));
    assert!(id_coords[1].x.is_nan() && id_coords[1].y.is_nan());
}

#[test]
fn web_mercator_antimeridian_boundary_scalar_and_batch_parity() {
    use crate::tiles::ORIGIN_SHIFT;

    let web_merc = CrsModel::WEB_MERCATOR;
    let world_merc = CrsModel::WORLD_MERCATOR;
    let wgs84 = CrsModel::WGS84;
    let tr_3395 = web_merc.transformer_to(&world_merc);
    let tr_4326 = web_merc.transformer_to(&wgs84);

    // Exact +-ORIGIN_SHIFT and adjacent ULPs (plus a multi-turn offset) across scalar, AoS, SoA.
    let xs = [
        (-ORIGIN_SHIFT).next_down(),
        -ORIGIN_SHIFT,
        (-ORIGIN_SHIFT).next_up(),
        ORIGIN_SHIFT.next_down(),
        ORIGIN_SHIFT,
        ORIGIN_SHIFT.next_up(),
        -2.0 * ORIGIN_SHIFT,
        2.0 * ORIGIN_SHIFT,
    ];
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for &x in &xs {
        for y in [-5_000_000.0, 0.0, 5_000_000.0] {
            pts.push([x, y]);
        }
    }
    // Pad past CHUNK (64) so both full vectorized chunks and tail chunks are exercised.
    for i in 0..64 {
        pts.push([
            -ORIGIN_SHIFT + (i as f64) * (ORIGIN_SHIFT / 32.0),
            (i as f64 - 32.0) * 100_000.0,
        ]);
    }

    assert_batch_parity("3857->3395 antimeridian", &tr_3395, &pts, 1e-7);
    assert_batch_parity("3857->4326 antimeridian", &tr_4326, &pts, 1e-12);
    // Interior-only batch exercises `chunk_3857_to_4326`'s fast path directly near +-ORIGIN_SHIFT.
    let interior_pts = [
        [(-ORIGIN_SHIFT).next_up(), 0.0],
        [ORIGIN_SHIFT.next_down(), 0.0],
        [(-ORIGIN_SHIFT).next_up(), 5_000_000.0],
        [ORIGIN_SHIFT.next_down(), -5_000_000.0],
    ];
    assert_batch_parity("3857->4326 fast-path edges", &tr_4326, &interior_pts, 1e-12);

    // Exact endpoint check: +ORIGIN_SHIFT stays at +180 deg (+ORIGIN_SHIFT in 3395),
    // and -ORIGIN_SHIFT stays at -180 deg (-ORIGIN_SHIFT in 3395).
    assert_eq!(tr_4326.point(ORIGIN_SHIFT, 0.0).unwrap().0, 180.0);
    assert_eq!(tr_4326.point(-ORIGIN_SHIFT, 0.0).unwrap().0, -180.0);
    assert!(tr_3395.point(ORIGIN_SHIFT, 0.0).unwrap().0 > 20_000_000.0);
    assert!(tr_3395.point(-ORIGIN_SHIFT, 0.0).unwrap().0 < -20_000_000.0);
}

#[test]
fn bounds_rotated_pole_seam_and_web_mercator_past_poles() {
    let rp = CrsModel::new(Projection::RotatedPole(crate::ellipsoid::RotatedPole::new(
        90.0, 0.0, 0.0,
    )));
    let tr_rp = Transformer::new(CrsModel::WGS84, rp);
    let rp_out = tr_rp.bounds(Bounds::new(-1.0, -1.0, 2.0, 1.0)).unwrap();
    assert_eq!(rp_out.min_x, -180.0);
    assert_eq!(rp_out.max_x, 180.0);

    let tr_merc = Transformer::from_epsg(4326, 3857).unwrap();
    let north = tr_merc
        .bounds(Bounds::new(-10.0, 0.0, 10.0, 1000.0))
        .unwrap();
    assert!((north.max_y - ORIGIN_SHIFT).abs() < 1.0, "{north:?}");
    let south = tr_merc
        .bounds(Bounds::new(-10.0, -1000.0, 10.0, 0.0))
        .unwrap();
    assert!((south.min_y + ORIGIN_SHIFT).abs() < 1.0, "{south:?}");
    let both = tr_merc
        .bounds(Bounds::new(-10.0, -10000.0, 10.0, 10500.0))
        .unwrap();
    assert!((both.min_y + ORIGIN_SHIFT).abs() < 1.0, "{both:?}");
    assert!((both.max_y - ORIGIN_SHIFT).abs() < 1.0, "{both:?}");
}

#[test]
fn bounds_globe_wrapping_box_covers_interior_extremes() {
    let src = CrsModel::from_epsg(4326).unwrap();
    let dst = CrsModel::from_epsg(3035).unwrap();
    let t = src.transformer_to(&dst);
    let b = t.bounds(Bounds::new(-180.0, -90.0, 180.0, 90.0)).unwrap();
    // Compare against a dense reference sample of the globe: bounds must cover it
    // to within 5% of the span (edge-only walking misses x by thousands of km).
    let (mut rx0, mut ry0, mut rx1, mut ry1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for iy in 0..=36 {
        for ix in 0..=72 {
            let (x, y) = (-180.0 + 5.0 * ix as f64, -90.0 + 5.0 * iy as f64);
            if let Ok((px, py)) = t.point(x, y) {
                rx0 = rx0.min(px);
                rx1 = rx1.max(px);
                ry0 = ry0.min(py);
                ry1 = ry1.max(py);
            }
        }
    }
    let tol = 0.05 * ((rx1 - rx0).max(ry1 - ry0));
    assert!(
        b.min_x <= rx0 + tol && b.max_x >= rx1 - tol,
        "x {b:?} vs {rx0}..{rx1}"
    );
    assert!(
        b.min_y <= ry0 + tol && b.max_y >= ry1 - tol,
        "y {b:?} vs {ry0}..{ry1}"
    );
}

#[test]
fn bounds_world_box_utm31_captures_equator_domain_edge() {
    let t = Transformer::from_epsg(4326, 32631).unwrap();
    let b = t.bounds(Bounds::new(-180.0, -90.0, 180.0, 90.0)).unwrap();
    let mut ref_max_x = f64::MIN;
    for i in 0..=36_000 {
        let lon = -180.0 + 0.01 * i as f64;
        if let Ok((x, _)) = t.point(lon, 0.0) {
            ref_max_x = ref_max_x.max(x);
        }
    }
    assert!(
        b.max_x >= ref_max_x - 1_000.0,
        "max_x {} short of equator reference {ref_max_x}",
        b.max_x
    );
}

#[test]
fn bounds_world_box_laea3035_covers_dense_reference() {
    let t = Transformer::from_epsg(4326, 3035).unwrap();
    let b = t.bounds(Bounds::new(-180.0, -90.0, 180.0, 90.0)).unwrap();
    let (mut rx0, mut ry0, mut rx1, mut ry1) = (f64::MAX, f64::MAX, f64::MIN, f64::MIN);
    for iy in 0..=180 {
        for ix in 0..=360 {
            if let Ok((x, y)) = t.point(-180.0 + ix as f64, -90.0 + iy as f64) {
                rx0 = rx0.min(x);
                rx1 = rx1.max(x);
                ry0 = ry0.min(y);
                ry1 = ry1.max(y);
            }
        }
    }
    let tol = 0.01 * (rx1 - rx0).max(ry1 - ry0);
    assert!(
        b.min_x <= rx0 + tol && b.max_x >= rx1 - tol,
        "x {b:?} vs {rx0}..{rx1}"
    );
    assert!(
        b.min_y <= ry0 + tol && b.max_y >= ry1 - tol,
        "y {b:?} vs {ry0}..{ry1}"
    );
}

#[test]
fn warp_row_from_tm_is_bit_exact_with_out_of_domain_pixel_in_chunk() {
    // UTM 31N source raster, global 0.1 deg geographic output grid: the TM forward domain
    // edge (|dlon| ~ 75.6 deg) falls inside the 64-pixel chunk containing column 1074.
    let src = crate::Affine2D::from_gdal([166_000.0, 1_000.0, 0.0, 9_000_000.0, 0.0, -1_000.0]);
    let dst = crate::Affine2D::from_gdal([-180.0, 0.1, 0.0, 90.0, 0.0, -0.1]);
    let utm = CrsModel::from_epsg(32631).unwrap();
    let warp = Warp::new(&utm, &src, &CrsModel::WGS84, &dst).unwrap();
    let n = 3600;
    let (mut c0, mut r0) = (vec![0.0; n], vec![0.0; n]);
    let _ = warp.row_from(53, 0, &mut c0, &mut r0);
    assert!(
        c0.iter().any(|v| v.is_nan()),
        "grid must cross the TM domain edge"
    );
    for i in 0..n {
        let (mut c, mut r) = ([0.0; 1], [0.0; 1]);
        let _ = warp.row_from(53, i, &mut c, &mut r);
        assert_eq!(c[0].to_bits(), c0[i].to_bits(), "col {i}");
        assert_eq!(r[0].to_bits(), r0[i].to_bits(), "row {i}");
    }
}

#[test]
fn mollweide_polar_corners() {
    let moll = CrsModel::world_mollweide();
    let wgs = CrsModel::WGS84;
    let forward = wgs.transformer_to(&moll);
    let inverse = moll.transformer_to(&wgs);
    for sx in [-1.0, 1.0] {
        for sy in [-1.0, 1.0] {
            let lon = sx * 179.999999;
            let lat = sy * 89.99999;
            let (x, y) = forward.point(lon, lat).unwrap();
            assert!((x - sx * 595.046346594504).abs() < 1e-6);
            assert!((y - sy * 9_020_047.843_166_796).abs() < 1e-8);
            let (lo, la) = inverse.point(x, y).unwrap();
            assert!((lo - lon).abs() < 3e-5 && (la - lat).abs() < 1e-10);
            for (bx, by) in [(x * 1.001, y), (sx * 19e6, 0.0), (0.0, sy * 9_020_048.0)] {
                assert_eq!(inverse.point(bx, by), Err(TransformError::InverseNotFinite));
            }
        }
    }
}

#[test]
fn mollweide_polar_sweep() {
    let moll = CrsModel::world_mollweide();
    let wgs = CrsModel::WGS84;
    let forward = wgs.transformer_to(&moll);
    let inverse = moll.transformer_to(&wgs);
    for sign in [-1.0, 1.0] {
        for (latitude, lon_tol) in [
            (89.9, 1e-9),
            (89.99, 1e-8),
            (89.999, 1e-7),
            (89.9999, 3e-6),
            (89.99999, 3e-5),
            (89.999999, 1e-3),
            (90.0, 1e-12),
        ] {
            let lat = sign * latitude;
            for i in -180..=180 {
                let lon = f64::from(i);
                let (x, y) = forward.point(lon, lat).unwrap();
                let (lo, la) = inverse.point(x, y).unwrap();
                let expected = if latitude == 90.0 { 0.0 } else { lon };
                let error = (lo - expected).abs();
                assert!(
                    error.min(360.0 - error) < lon_tol && (la - lat).abs() < 1e-10,
                    "({lon}, {lat}) -> ({lo}, {la})"
                );
            }
        }
    }
}

#[test]
fn bounds_laea_top_edge_peak_between_samples() {
    let t = Transformer::from_epsg(3035, 3857).unwrap();
    let b = t
        .bounds(Bounds::from_array([
            3_300_000., 3_000_000., 5_500_000., 4_500_000.,
        ]))
        .unwrap();
    assert!(b.max_y >= 9_249_874.95, "{b:?}");
    for y in [4_499_999., 4_500_000.] {
        let p = t.point(4_321_000., y).unwrap();
        assert!(b.contains(p.0, p.1), "{p:?} outside {b:?}");
    }
}

#[test]
fn bounds_curved_projected_edges_and_interiors() {
    for (src, dst, rect) in [
        (3857, 3035, [-900_000., 4_000_000., 3_400_000., 8_000_000.]),
        (
            3857,
            3413,
            [-9_000_000., 7_000_000., 8_000_000., 13_000_000.],
        ),
        // The central meridian lies inside the first half-step.
        (32632, 3857, [497_000., 4_000_000., 820_000., 6_000_000.]),
        (32632, 3857, [230_000., 4_000_000., 820_000., 6_000_000.]),
        (3857, 32632, [650_000., 4_000_000., 1_300_000., 7_000_000.]),
    ] {
        let t = Transformer::from_epsg(src, dst).unwrap();
        let b = t.bounds(Bounds::from_array(rect)).unwrap();
        let [x0, y0, x1, y1] = rect;
        for i in 0..=257 {
            for j in 0..=257 {
                let x = x0 + (x1 - x0) * f64::from(i) / 257.;
                let y = y0 + (y1 - y0) * f64::from(j) / 257.;
                let p = t.point(x, y).unwrap();
                assert!(b.contains(p.0, p.1), "{src}->{dst}: {p:?} outside {b:?}");
            }
        }
    }
}

#[test]
fn bounds_partial_domain_and_longitude_cut() {
    let utm = Transformer::from_epsg(4326, 32632).unwrap();
    let b = utm.bounds(Bounds::new(70., 0., 90., 1.)).unwrap();
    assert!(b.is_finite());
    assert!(utm.point(90., 0.).is_err());
    for i in 0..=2000 {
        if let Ok((x, y)) = utm.point(70. + f64::from(i) / 100., 0.) {
            assert!(b.contains(x, y), "{x}, {y} outside {b:?}");
        }
    }

    let web = Transformer::from_epsg(4326, 3857).unwrap();
    let b = web.bounds(Bounds::new(172., -10., 191., 20.)).unwrap();
    assert_eq!((b.min_x, b.max_x), (-ORIGIN_SHIFT, ORIGIN_SHIFT));
    for lon in [179.999999, 180.000001] {
        let (x, y) = web.point(lon, 5.).unwrap();
        assert!(b.contains(x, y));
    }
}
