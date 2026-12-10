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

fn assert_batch_parity(label: &str, tr: &Transformer<'_>, pts: &[[f64; 2]], tol: f64) {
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
    wgs84.transformer_to(&merc).points(&mut global_3857);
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
    wgs84.transformer_to(&utm32n).points(&mut utm_xy);
    let mut utm_3857 = utm_ll.clone();
    wgs84.transformer_to(&merc).points(&mut utm_3857);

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
    wgs84.transformer_to(&utm32s).points(&mut utm_s_xy);
    assert_batch_parity(
        "UTM32S->4326",
        &utm32s.transformer_to(&wgs84),
        &utm_s_xy,
        1e-12,
    );

    // 3. Albers <-> 4326 / 3857 / LCC
    let mut albers_ll = grid_points(15, 10, -120.0, -75.0, 26.0, 48.0);
    let mut albers_xy = albers_ll.clone();
    wgs84.transformer_to(&albers).points(&mut albers_xy);
    let mut albers_3857 = albers_ll.clone();
    wgs84.transformer_to(&merc).points(&mut albers_3857);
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
    wgs84.transformer_to(&lcc).points(&mut lcc_xy);
    let mut lcc_3857 = lcc_ll.clone();
    wgs84.transformer_to(&merc).points(&mut lcc_3857);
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
    wgs84.transformer_to(&merc_ellip).points(&mut merc_xy);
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
    wgs84.transformer_to(&polar_n).points(&mut polar_n_xy);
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
    wgs84.transformer_to(&polar_s).points(&mut polar_s_xy);
    assert_batch_parity(
        "PolarS->4326",
        &polar_s.transformer_to(&wgs84),
        &polar_s_xy,
        1e-11,
    );

    let mut eqc_xy = utm_ll[..100].to_vec();
    wgs84.transformer_to(&eqc).points(&mut eqc_xy);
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
    wgs84.transformer_to(&osgb).points(&mut uk_xy);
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
