//! Run with cargo run --release --example warp_planning.
//! Median of seven batches, excluding construction and allocation.
use pure_proj::{Affine2D, Bounds, CrsModel, Transformer, Warp};
use std::{hint::black_box, time::Instant};

const N: usize = 256;
fn median<T>(n: u32, mut f: impl FnMut() -> T) -> u128 {
    let mut samples = [0; 7];
    for v in &mut samples {
        let start = Instant::now();
        for _ in 0..n {
            black_box(f());
        }
        *v = start.elapsed().as_nanos() / u128::from(n);
    }
    samples.sort();
    samples[3]
}

fn compare(name: &str, w: Warp) {
    let mut uv = vec![[0f32; 2]; N * N];
    let mut full = || {
        let (mut u, mut v) = ([0.; N], [0.; N]);
        let mut b = Bounds::new(
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for row in 0..N {
            let _ = w.row_from(row, 0, &mut u, &mut v);
            for i in 0..N {
                uv[row * N + i] = [u[i] as f32, v[i] as f32];
                if u[i].is_finite() {
                    b.min_x = b.min_x.min(u[i]);
                    b.max_x = b.max_x.max(u[i]);
                    b.min_y = b.min_y.min(v[i]);
                    b.max_y = b.max_y.max(v[i]);
                }
            }
        }
        black_box(&uv);
        b
    };
    let bounds = || black_box(&w).source_bounds_for_rect(0, 0, N, N).unwrap();
    assert_eq!(full(), bounds());
    println!(
        "{name}: UV + extrema {} ns/tile, extrema only {} ns/tile, {} output bytes saved/tile",
        median(20, full),
        median(20, bounds),
        N * N * 8
    );
}

fn main() {
    let geo = CrsModel::WGS84;
    let base = Affine2D::from_gdal([170., 0.01, 0., 80., 0., -0.01]);
    let dst = Affine2D::from_gdal([-185., 0.04, 0., 79., 0., -0.04]);
    compare(
        "periodic overview",
        Warp::new(&geo, &base, &geo, &dst)
            .unwrap()
            .with_periodic_source([2049; 2])
            .unwrap()
            .with_source_overview([2049; 2], [1025; 2])
            .unwrap(),
    );
    let tm = CrsModel::from_epsg(32632).unwrap();
    let dst = Affine2D::from_gdal([6., 0.02, 0., 78., 0., -0.02]);
    let base = Affine2D::from_gdal([0., 1000., 0., 9e6, 0., -1000.]);
    compare("UTM", Warp::new(&tm, &base, &geo, &dst).unwrap());
    for (src, dst, b) in [
        (4326, 32632, Bounds::new(-51., 60., 69., 84.)),
        (32632, 3857, Bounds::new(-500000., 7e6, 1500000., 9e6)),
    ] {
        let t = Transformer::from_epsg(src, dst).unwrap();
        let envelope = || t.conservative_bounds(black_box(b)).unwrap();
        let e = envelope();
        // Synthetic 256-pixel tiles at 1 km/pixel, anchored at CRS origin.
        let span = |lo: f64, hi: f64| ((hi / 256000.).floor() - (lo / 256000.).floor() + 1.) as u64;
        println!(
            "{src} -> {dst}: {} ns/envelope, {} candidate tiles (256 km)",
            median(10000, envelope),
            span(e.min_x, e.max_x) * span(e.min_y, e.max_y)
        );
    }
}
