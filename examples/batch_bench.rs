//! Reproducible release-mode throughput benchmark for `Transformer` batch transforms.
//!
//! Run with: `cargo run --release --example batch_bench`

use std::hint::black_box;
use std::time::Instant;

use pure_proj::{CrsModel, LinearUnit};

const N: usize = 100_000;
const ITERS: usize = 15;

fn make_lonlat(n: usize, lon_min: f64, lon_max: f64, lat_min: f64, lat_max: f64) -> Vec<[f64; 2]> {
    let mut out = Vec::with_capacity(n);
    let mut s: u64 = 0x9E37_79B9_7F4A_7C15;
    for _ in 0..n {
        s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        let u = ((s >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
        s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        let v = ((s >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
        out.push([
            lon_min + u * (lon_max - lon_min),
            lat_min + v * (lat_max - lat_min),
        ]);
    }
    out
}

fn bench_case(name: &str, src: &CrsModel, dst: &CrsModel, pts: &[[f64; 2]]) {
    let tr = src.transformer_to(dst);
    let mut buf = pts.to_vec();
    let xs_init: Vec<f64> = pts.iter().map(|p| p[0]).collect();
    let ys_init: Vec<f64> = pts.iter().map(|p| p[1]).collect();
    let mut xs = xs_init.clone();
    let mut ys = ys_init.clone();

    // Warmup
    black_box(tr.points(&mut buf));
    black_box(tr.points_soa(&mut xs, &mut ys));

    // Measure scalar point() loop (median of ITERS)
    let mut scalar_ns = Vec::with_capacity(ITERS);
    for _ in 0..ITERS {
        buf.copy_from_slice(pts);
        let t0 = Instant::now();
        let mut ok = 0usize;
        for p in &mut buf {
            if let Ok((x, y)) = tr.point(p[0], p[1]) {
                *p = [x, y];
                ok += 1;
            } else {
                *p = [f64::NAN, f64::NAN];
            }
        }
        let dt = t0.elapsed().as_nanos() as u64;
        black_box((ok, buf[0]));
        scalar_ns.push(dt);
    }
    scalar_ns.sort_unstable();
    let s_med = scalar_ns[ITERS / 2] as f64;
    let s_mpts = (pts.len() as f64) / (s_med * 1e-3);

    // Measure points() (AoS)
    let mut aos_ns = Vec::with_capacity(ITERS);
    for _ in 0..ITERS {
        buf.copy_from_slice(pts);
        let t0 = Instant::now();
        let ok = tr.points(&mut buf);
        let dt = t0.elapsed().as_nanos() as u64;
        black_box((ok, buf[0]));
        aos_ns.push(dt);
    }
    aos_ns.sort_unstable();
    let a_med = aos_ns[ITERS / 2] as f64;
    let a_mpts = (pts.len() as f64) / (a_med * 1e-3);

    // Measure points_soa() (SoA)
    let mut soa_ns = Vec::with_capacity(ITERS);
    for _ in 0..ITERS {
        xs.copy_from_slice(&xs_init);
        ys.copy_from_slice(&ys_init);
        let t0 = Instant::now();
        let ok = tr.points_soa(&mut xs, &mut ys);
        let dt = t0.elapsed().as_nanos() as u64;
        black_box((ok, xs[0], ys[0]));
        soa_ns.push(dt);
    }
    soa_ns.sort_unstable();
    let o_med = soa_ns[ITERS / 2] as f64;
    let o_mpts = (pts.len() as f64) / (o_med * 1e-3);

    println!(
        "{name:<26} | scalar: {s_mpts:7.2} | AoS: {a_mpts:7.2} ({:5.2}x) | SoA: {o_mpts:7.2} ({:5.2}x)",
        a_mpts / s_mpts,
        o_mpts / s_mpts
    );
}

fn main() {
    let wgs84 = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let utm32 = CrsModel::from_epsg(32632).expect("EPSG:32632");
    let utm32_ft = utm32.clone().with_linear_unit(LinearUnit::US_SURVEY_FOOT);
    let albers = CrsModel::from_epsg(5070).expect("EPSG:5070");
    let lcc = CrsModel::from_epsg(2154).expect("EPSG:2154");
    let polar = CrsModel::from_epsg(3413).expect("EPSG:3413");
    let osgb = CrsModel::from_epsg(27700).expect("EPSG:27700");

    let global_ll = make_lonlat(N, -179.0, 179.0, -84.0, 84.0);
    let mut global_3857 = global_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut global_3857);

    let utm_ll = make_lonlat(N, 6.0, 12.0, 42.0, 52.0);
    let mut utm_xy = utm_ll.clone();
    let _ = wgs84.transformer_to(&utm32).points(&mut utm_xy);
    let mut utm_3857 = utm_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut utm_3857);

    let albers_ll = make_lonlat(N, -120.0, -75.0, 26.0, 48.0);
    let mut albers_xy = albers_ll.clone();
    let _ = wgs84.transformer_to(&albers).points(&mut albers_xy);

    let lcc_ll = make_lonlat(N, -4.0, 8.0, 42.0, 51.0);
    let mut lcc_xy = lcc_ll.clone();
    let _ = wgs84.transformer_to(&lcc).points(&mut lcc_xy);

    let polar_ll = make_lonlat(N, -170.0, 170.0, 65.0, 88.0);
    let mut polar_xy = polar_ll.clone();
    let _ = wgs84.transformer_to(&polar).points(&mut polar_xy);

    let uk_ll = make_lonlat(N, -5.0, 1.5, 50.0, 57.0);
    let mut uk_xy = uk_ll.clone();
    let _ = wgs84.transformer_to(&osgb).points(&mut uk_xy);

    println!("Benchmarking N={N} points (median of {ITERS} runs, release, Mpts/s):");
    bench_case("4326 -> 3857", &wgs84, &merc, &global_ll);
    bench_case("3857 -> 4326", &merc, &wgs84, &global_3857);
    bench_case("4326 -> UTM32 (32632)", &wgs84, &utm32, &utm_ll);
    bench_case("UTM32 (32632) -> 4326", &utm32, &wgs84, &utm_xy);
    bench_case("3857 -> UTM32 (32632)", &merc, &utm32, &utm_3857);
    bench_case("UTM32 (32632) -> 3857", &utm32, &merc, &utm_xy);
    bench_case("4326 -> Albers (5070)", &wgs84, &albers, &albers_ll);
    bench_case("Albers (5070) -> 4326", &albers, &wgs84, &albers_xy);
    bench_case("4326 -> LCC (2154)", &wgs84, &lcc, &lcc_ll);
    bench_case("LCC (2154) -> 4326", &lcc, &wgs84, &lcc_xy);
    bench_case("4326 -> Polar (3413)", &wgs84, &polar, &polar_ll);
    bench_case("Polar (3413) -> 4326", &polar, &wgs84, &polar_xy);
    bench_case("4326 -> OSGB36 (27700)", &wgs84, &osgb, &uk_ll);
    bench_case("OSGB36 (27700) -> 4326", &osgb, &wgs84, &uk_xy);
    bench_case("UTM32 m -> ft (unit)", &utm32, &utm32_ft, &utm_xy);
    bench_case("4326 -> 4326 (identity)", &wgs84, &wgs84, &global_ll);
    bench_case("3857 -> 3857 (identity)", &merc, &merc, &global_3857);
}
