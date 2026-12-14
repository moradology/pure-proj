//! `Warp::new` / `Warp::row` against the manual pixel-center → `point` → inverse-affine path.
use pure_proj::{Affine2D, Transformer, Warp};

/// `tr` maps output CRS -> source CRS; build the natural-order `Warp` from it.
fn warp(tr: &Transformer, out: &Affine2D, src: &Affine2D) -> Option<Warp> {
    Warp::new(tr.destination(), src, tr.source(), out)
}

fn manual(
    tr: &Transformer,
    out: &Affine2D,
    src: &Affine2D,
    row: u32,
    w: usize,
) -> Vec<Option<(f64, f64)>> {
    let inv = src.invert().unwrap();
    (0..w)
        .map(|c| {
            let (x, y) = out.forward(c as f64 + 0.5, f64::from(row) + 0.5);
            tr.point(x, y).ok().map(|(sx, sy)| inv.forward(sx, sy))
        })
        .collect()
}

/// Returns (max abs diff in source pixels, valid count). Panics on validity mismatch.
fn check(tr: &Transformer, out: &Affine2D, src: &Affine2D, rows: &[u32], w: usize) -> (f64, usize) {
    let warp = warp(tr, out, src).unwrap();
    let (mut worst, mut total) = (0.0f64, 0);
    for &r in rows {
        let want = manual(tr, out, src, r, w);
        let (mut c, mut rw) = (vec![0.0; w], vec![0.0; w]);
        let n = warp.row(r, &mut c, &mut rw);
        assert_eq!(n, want.iter().flatten().count(), "valid count row {r}");
        for (i, wv) in want.iter().enumerate() {
            match wv {
                Some((wc, wr)) => {
                    worst = worst.max((c[i] - wc).abs()).max((rw[i] - wr).abs());
                }
                None => assert!(
                    c[i].is_nan() && rw[i].is_nan(),
                    "row {r} px {i} should be NaN"
                ),
            }
        }
        total += n;
    }
    println!("max |Δ| = {worst:e} src px, valid {total}");
    (worst, total)
}

fn tr(a: u32, b: u32) -> Transformer {
    Transformer::from_epsg(a, b).unwrap()
}

#[test]
fn webmerc_to_utm10n_and_back() {
    // output in UTM 10N (src of transformer), source raster in Web Mercator
    let out = Affine2D::from_gdal([500_000.0 - 128.0 * 30.0, 30.0, 0.0, 4_100_000.0, 0.0, -30.0]);
    let src = Affine2D::from_gdal([-13_650_000.0, 20.0, 0.0, 4_700_000.0, 0.0, -20.0]);
    let (w, _) = check(&tr(32610, 3857), &out, &src, &[0, 100, 255], 256);
    assert!(w < 1e-6);
    // reverse direction: output Web Mercator, source UTM
    let out = Affine2D::from_gdal([-13_650_000.0, 20.0, 0.0, 4_700_000.0, 0.0, -20.0]);
    let src = Affine2D::from_gdal([400_000.0, 30.0, 0.0, 4_300_000.0, 0.0, -30.0]);
    assert!(check(&tr(3857, 32610), &out, &src, &[0, 128, 255], 256).0 < 1e-6);
}

#[test]
fn wgs84_webmerc() {
    let out = Affine2D::from_gdal([-123.0, 0.001, 0.0, 38.0, 0.0, -0.001]);
    let src = Affine2D::from_gdal([-13_700_000.0, 10.0, 0.0, 4_700_000.0, 0.0, -10.0]);
    assert!(check(&tr(4326, 3857), &out, &src, &[0, 77, 255], 256).0 < 1e-6);
    let out = Affine2D::from_gdal([-13_700_000.0, 10.0, 0.0, 4_700_000.0, 0.0, -10.0]);
    let src = Affine2D::from_gdal([-123.0, 0.001, 0.0, 38.0, 0.0, -0.001]);
    assert!(check(&tr(3857, 4326), &out, &src, &[0, 77, 255], 256).0 < 1e-6);
}

#[test]
fn same_crs_fast_path_rotated_sheared() {
    let out = Affine2D {
        a: 10.0,
        b: 2.0,
        c: 1000.0,
        d: -3.0,
        e: -9.0,
        f: 5000.0,
    };
    let src = Affine2D {
        a: 7.0,
        b: 1.5,
        c: 900.0,
        d: 0.5,
        e: -8.0,
        f: 5200.0,
    };
    let t = tr(32610, 32610);
    let w = warp(&t, &out, &src).unwrap();
    assert!(w.row(0, &mut [0.0; 4], &mut [0.0; 4]) == 4);
    assert!(check(&t, &out, &src, &[0, 10, 200], 256).0 < 1e-9);
    // geographic same-CRS (lat-axis → slow path, lat-checked)
    let out = Affine2D::from_gdal([0.0, 1.0, 0.1, 0.0, 0.1, 1.0]);
    let src = Affine2D::from_gdal([-10.0, 0.5, 0.0, 10.0, 0.0, -0.5]);
    assert!(check(&tr(4326, 4326), &out, &src, &[0, 50, 89, 90, 200], 256).0 < 1e-9);
}

#[test]
fn rotated_sheared_cross_crs() {
    let out = Affine2D {
        a: 25.0,
        b: 5.0,
        c: 500_000.0,
        d: 4.0,
        e: -25.0,
        f: 4_200_000.0,
    };
    let src = Affine2D {
        a: 20.0,
        b: -3.0,
        c: -13_600_000.0,
        d: 2.0,
        e: -20.0,
        f: 4_600_000.0,
    };
    assert!(check(&tr(32610, 3857), &out, &src, &[0, 99, 255], 256).0 < 1e-6);
}

#[test]
fn singular_is_none() {
    let t = tr(4326, 3857);
    let ok = Affine2D::IDENTITY;
    assert!(
        warp(
            &t,
            &ok,
            &Affine2D {
                a: 1.0,
                b: 2.0,
                c: 0.0,
                d: 2.0,
                e: 4.0,
                f: 0.0
            }
        )
        .is_none()
    );
    assert!(warp(&t, &ok, &Affine2D { a: f64::NAN, ..ok }).is_none());
    assert!(
        warp(
            &t,
            &Affine2D {
                a: 0.0,
                b: 0.0,
                ..ok
            },
            &ok
        )
        .is_some()
    ); // singular *out* is allowed
}

#[test]
fn polar_rows_nan_and_exact_count() {
    // output WGS84 spanning lat 80 → 100? use rows crossing 90° and Web Mercator poles
    let out = Affine2D::from_gdal([-180.0, 1.0, 0.0, 95.0, 0.0, -1.0]); // rows 0..4 lat>90
    let src = Affine2D::from_gdal([-20_037_508.0, 100_000.0, 0.0, 20_037_508.0, 0.0, -100_000.0]);
    let t = tr(4326, 3857);
    let w = warp(&t, &out, &src).unwrap();
    for r in 0..6u32 {
        let (mut c, mut rr) = (vec![0.0; 360], vec![0.0; 360]);
        let n = w.row(r, &mut c, &mut rr);
        // lat centers: 94.5,93.5,92.5,91.5,90.5 invalid; 89.5 valid
        assert_eq!(n, if r < 5 { 0 } else { 360 }, "row {r}");
        assert_eq!(c.iter().filter(|v| v.is_nan()).count(), 360 - n);
    }
    // exactly 90° row center → Web Mercator pole rejected
    let out = Affine2D::from_gdal([0.0, 1.0, 0.0, 90.5, 0.0, -1.0]); // row 0 center lat 90.0
    let w = warp(&t, &out, &src).unwrap();
    let (mut c, mut r) = ([0.0; 8], [0.0; 8]);
    assert_eq!(w.row(0, &mut c, &mut r), 0);
    assert_eq!(w.row(1, &mut c, &mut r), 8);
}

#[test]
fn mismatched_lengths_and_empty() {
    let t = tr(4326, 4326);
    let a = Affine2D::IDENTITY;
    let w = warp(&t, &a, &a).unwrap();
    let (mut c, mut r) = ([-1.0; 6], [-1.0; 3]);
    assert_eq!(w.row(0, &mut c, &mut r), 3);
    assert_eq!(&c[3..], &[-1.0; 3]);
    assert_eq!(w.row(0, &mut [], &mut r), 0);

    let (mut c, mut r) = ([-1.0; 6], [-1.0; 3]);
    assert_eq!(w.row_from(0, 17, &mut c, &mut r), 3);
    assert_eq!(&c[3..], &[-1.0; 3]);
    assert_eq!(w.row_from(0, 17, &mut [], &mut r), 0);
}

fn assert_row_from_bit_identical(
    label: &str,
    tr: &Transformer,
    out: &Affine2D,
    src: &Affine2D,
    rows: &[u32],
    full_w: usize,
) {
    let w = warp(tr, out, src).unwrap();
    for &r in rows {
        let (mut full_c, mut full_r) = (vec![0.0; full_w], vec![0.0; full_w]);
        let full_ok = w.row(r, &mut full_c, &mut full_r);
        for patch_w in [16usize, 32, 64] {
            let mut sum_ok = 0;
            let mut x0 = 0;
            while x0 < full_w {
                let len = patch_w.min(full_w - x0);
                let (mut pc, mut pr) = (vec![0.0; len], vec![0.0; len]);
                sum_ok += w.row_from(r as usize, x0, &mut pc, &mut pr);
                for i in 0..len {
                    let g = x0 + i;
                    let (fc, fr) = (full_c[g], full_r[g]);
                    if fc.is_nan() {
                        assert!(
                            pc[i].is_nan() && pr[i].is_nan(),
                            "{label} row {r} patch_w={patch_w} col {g}: expected NaN"
                        );
                    } else {
                        assert_eq!(
                            pc[i].to_bits(),
                            fc.to_bits(),
                            "{label} row {r} patch_w={patch_w} col {g} col bits differ: {} vs {}",
                            pc[i],
                            fc
                        );
                        assert_eq!(
                            pr[i].to_bits(),
                            fr.to_bits(),
                            "{label} row {r} patch_w={patch_w} col {g} row bits differ: {} vs {}",
                            pr[i],
                            fr
                        );
                    }
                }
                x0 += len;
            }
            assert_eq!(
                sum_ok, full_ok,
                "{label} row {r} patch_w={patch_w} valid count mismatch"
            );
        }
    }
}

#[test]
fn row_from_partition_invariant_bit_identical() {
    // 1. Same-CRS projected (composed-affine fast path).
    let out_utm = Affine2D::from_gdal([500_000.0, 30.0, 0.0, 4_100_000.0, 0.0, -30.0]);
    let src_utm = Affine2D::from_gdal([499_990.0, 10.0, 0.0, 4_100_020.0, 0.0, -10.0]);
    assert_row_from_bit_identical(
        "same_crs_projected",
        &tr(32610, 32610),
        &out_utm,
        &src_utm,
        &[0, 17, 128],
        192,
    );

    // 2. Cross-CRS projected (UTM 10N <-> Web Mercator).
    let out_merc = Affine2D::from_gdal([-13_650_000.0, 20.0, 0.0, 4_700_000.0, 0.0, -20.0]);
    assert_row_from_bit_identical(
        "cross_crs_utm_to_merc",
        &tr(32610, 3857),
        &out_utm,
        &out_merc,
        &[0, 33, 127],
        192,
    );
    assert_row_from_bit_identical(
        "cross_crs_merc_to_utm",
        &tr(3857, 32610),
        &out_merc,
        &out_utm,
        &[0, 33, 127],
        192,
    );

    // 3. Geographic with a = 0.1, c = -180.0 (exact IEEE-754 reassociation case at col 35).
    let out_geo = Affine2D::from_gdal([-180.0, 0.1, 0.0, 90.0, 0.0, -0.1]);
    let src_geo = Affine2D::from_gdal([-180.0, 0.25, 0.0, 90.0, 0.0, -0.25]);
    assert_row_from_bit_identical(
        "geographic_same_crs",
        &tr(4326, 4326),
        &out_geo,
        &src_geo,
        &[0, 5, 100],
        192,
    );
    assert_row_from_bit_identical(
        "geographic_to_webmerc",
        &tr(4326, 3857),
        &out_geo,
        &out_merc,
        &[0, 50, 100],
        192,
    );

    // 4. Rotated and sheared affines (both same-CRS fast path and cross-CRS slow path).
    let out_rot = Affine2D {
        a: 25.0,
        b: 5.0,
        c: 500_000.0,
        d: 4.0,
        e: -25.0,
        f: 4_200_000.0,
    };
    let src_rot = Affine2D {
        a: 20.0,
        b: -3.0,
        c: 498_500.0,
        d: 2.0,
        e: -20.0,
        f: 4_205_000.0,
    };
    assert_row_from_bit_identical(
        "rotated_sheared_same_crs",
        &tr(32610, 32610),
        &out_rot,
        &src_rot,
        &[0, 13, 99],
        192,
    );
    let src_rot_merc = Affine2D {
        a: 20.0,
        b: -3.0,
        c: -13_600_000.0,
        d: 2.0,
        e: -20.0,
        f: 4_600_000.0,
    };
    assert_row_from_bit_identical(
        "rotated_sheared_cross_crs",
        &tr(32610, 3857),
        &out_rot,
        &src_rot_merc,
        &[0, 13, 99],
        192,
    );
}

#[test]
fn zero_360_source_wraps_western_hemisphere() {
    use pure_proj::CrsModel;
    // 0..360 global 0.25° source, 1440 px wide.
    let src = Affine2D::from_gdal([0.0, 0.25, 0.0, 90.0, 0.0, -0.25]);
    // World Web Mercator row near the equator, 1440 px wide.
    let half = 20_037_508.342789244;
    let px = 2.0 * half / 1440.0;
    let dst = Affine2D::from_gdal([-half, px, 0.0, 0.0, 0.0, -px]);
    let plain = Warp::new(&CrsModel::WGS84, &src, &CrsModel::WEB_MERCATOR, &dst).unwrap();
    let warp = plain.clone().with_source_width(1440);
    let (mut c0, mut r0) = (vec![0.0; 1440], vec![0.0; 1440]);
    let (mut c, mut r) = (vec![0.0; 1440], vec![0.0; 1440]);
    let _ = plain.row(0, &mut c0, &mut r0);
    assert_eq!(warp.row(0, &mut c, &mut r), 1440);
    assert!(c0[10] < 0.0, "unwrapped default keeps negative columns");
    for i in 0..720 {
        assert!(c[i] >= 720.0 && c[i] < 1440.0, "col {i} -> {}", c[i]);
    }
    for i in 720..1440 {
        assert!(c[i] >= 0.0 && c[i] < 720.0, "col {i} -> {}", c[i]);
    }
}

#[test]
fn utm_inverse_out_of_domain_is_error() {
    let t = Transformer::from_epsg(32631, 4326).unwrap();
    match t.point(5.0e7, 0.0) {
        Err(_) => {}
        Ok((x, y)) => assert!(!x.is_finite() || !y.is_finite(), "bogus {x},{y}"),
    }
    let (lon, lat) = t.point(500_000.0, 4_649_776.224819178).unwrap();
    assert!((lon - 3.0).abs() < 1e-9 && (lat - 42.0).abs() < 1e-9);
}

#[test]
fn wrapped_web_mercator_world_and_seams() {
    let t = tr(3857, 4326);
    let radius = 6_378_137.0;
    let step = 0.25_f64.to_radians() * radius;
    // Extend across both antimeridians to mix fast and fallback lanes.
    let dst = Affine2D::from_gdal([-722.1 * step, step, 0., 9_876_543., 0., -step]);
    for west in [0., -0.125, -180.] {
        let src = Affine2D::from_gdal([west, 0.25, 0., 90., 0., -0.25]);
        let w = warp(&t, &dst, &src).unwrap().with_source_width(1440);
        for row in [0, 37, 123, 400, 700] {
            let (mut cols, mut rows) = ([0.; 1444], [0.; 1444]);
            assert_eq!(w.row(row, &mut cols, &mut rows), 1444);
            for i in 0..1444 {
                let (x, y) = dst.forward(i as f64 + 0.5, row as f64 + 0.5);
                let col = ((x / radius).to_degrees() - west).rem_euclid(360.) * 4.;
                let r = (90. - (y / radius).sinh().atan().to_degrees()) * 4.;
                assert!(
                    (cols[i] - col).abs() < 1e-10 && (rows[i] - r).abs() < 1e-10,
                    "{west} {row} {i}: {} vs {col}",
                    cols[i]
                );
                let (_, lat) = t.point(x, y).unwrap();
                assert_eq!(rows[i].to_bits(), ((90. - lat) * 4.).to_bits(), "{row} {i}");
                let (mut c, mut rr) = ([0.], [0.]);
                assert_eq!(w.row_from(row as usize, i, &mut c, &mut rr), 1);
                assert_eq!(
                    (c[0].to_bits(), rr[0].to_bits()),
                    (cols[i].to_bits(), rows[i].to_bits()),
                    "{row} {i}"
                );
            }
        }
    }
}

#[test]
fn regional_wrapping_preserves_out_of_bounds_and_projected_coordinates() {
    // Both 20° grids cover 170°E to 170°W. Sample one pixel beyond each end.
    let t = tr(4326, 4326);
    for west in [170., -190.] {
        let src = Affine2D::from_gdal([west, 1., 0., 10., 0., -1.]);
        for (start, expected) in [(169., [-1., 0., 1.]), (-171., [19., 20., 21.])] {
            let dst = Affine2D::from_gdal([start - 0.5, 1., 0., 10., 0., -1.]);
            let w = warp(&t, &dst, &src).unwrap().with_source_width(20);
            let (mut cols, mut rows) = ([0.; 3], [0.; 3]);
            assert_eq!(w.row(0, &mut cols, &mut rows), 3);
            // Regional domains may shift a point in the gap by a full turn.
            for (c, want) in cols.into_iter().zip(expected) {
                if (0.0..20.).contains(&want) {
                    assert_eq!(c, want);
                } else {
                    assert!(!(0.0..20.).contains(&c));
                }
            }
            assert_eq!(rows, [0.5; 3]);
        }
    }
    // A projected 360-metre raster must never be interpreted as a globe.
    let src = Affine2D::IDENTITY;
    let dst = Affine2D::from_gdal([-2., 1., 0., 0., 0., 1.]);
    let w = warp(&tr(3857, 3857), &dst, &src)
        .unwrap()
        .with_source_width(360);
    let mut cols = [0.; 3];
    assert_eq!(w.row(0, &mut cols, &mut [0.; 3]), 3);
    assert_eq!(cols, [-1.5, -0.5, 0.5]);
}
