//! Runtime proof that `Transformer::points`, `Transformer::points_soa`, and
//! `Transformer::coords` perform zero heap allocations across all hot, unit-scale,
//! identity, and datum-shifted batch paths.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

use pure_proj::{CrsModel, LinearUnit};

struct CountingAlloc;

thread_local! {
    static COUNTING: Cell<bool> = const { Cell::new(false) };
    static ALLOC_COUNT: Cell<usize> = const { Cell::new(0) };
    static ALLOC_BYTES: Cell<usize> = const { Cell::new(0) };
}

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let _ = COUNTING.try_with(|c| {
            if c.get() {
                c.set(false);
                let _ = ALLOC_COUNT.try_with(|n| n.set(n.get() + 1));
                let _ = ALLOC_BYTES.try_with(|b| b.set(b.get() + layout.size()));
                c.set(true);
            }
        });
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static GLOBAL: CountingAlloc = CountingAlloc;

fn measure_allocs<T>(f: impl FnOnce() -> T) -> (T, usize, usize) {
    ALLOC_COUNT.with(|n| n.set(0));
    ALLOC_BYTES.with(|b| b.set(0));
    COUNTING.with(|c| c.set(true));
    let out = f();
    COUNTING.with(|c| c.set(false));
    let count = ALLOC_COUNT.with(Cell::get);
    let bytes = ALLOC_BYTES.with(Cell::get);
    (out, count, bytes)
}

fn assert_zero_alloc(label: &str, src: &CrsModel, dst: &CrsModel, pts: &[[f64; 2]]) {
    let tr = src.transformer_to(dst);
    let mut aos = pts.to_vec();
    let mut xs: Vec<f64> = pts.iter().map(|p| p[0]).collect();
    let mut ys: Vec<f64> = pts.iter().map(|p| p[1]).collect();

    let (ok_aos, aos_allocs, aos_bytes) = measure_allocs(|| tr.points(&mut aos));
    assert_eq!(
        (aos_allocs, aos_bytes),
        (0, 0),
        "{label}: points() allocated {aos_allocs} times ({aos_bytes} bytes)"
    );

    let (ok_soa, soa_allocs, soa_bytes) = measure_allocs(|| tr.points_soa(&mut xs, &mut ys));
    assert_eq!(
        (soa_allocs, soa_bytes),
        (0, 0),
        "{label}: points_soa() allocated {soa_allocs} times ({soa_bytes} bytes)"
    );
    assert_eq!(ok_aos, ok_soa, "{label}: ok count mismatch");

    #[cfg(feature = "geo-types")]
    {
        let mut coords: Vec<geo_types::Coord<f64>> = pts
            .iter()
            .map(|&[x, y]| geo_types::coord! { x: x, y: y })
            .collect();
        let (ok_coords, c_allocs, c_bytes) = measure_allocs(|| tr.coords(&mut coords));
        assert_eq!(
            (c_allocs, c_bytes),
            (0, 0),
            "{label}: coords() allocated {c_allocs} times ({c_bytes} bytes)"
        );
        assert_eq!(ok_coords, ok_aos, "{label}: coords ok count mismatch");
    }
}

#[test]
fn batch_transforms_perform_zero_heap_allocations() {
    let wgs84 = CrsModel::WGS84;
    let merc = CrsModel::WEB_MERCATOR;
    let utm32 = CrsModel::from_epsg(32632).unwrap();
    let utm32_ft = utm32.clone().with_linear_unit(LinearUnit::US_SURVEY_FOOT);
    let albers = CrsModel::from_epsg(5070).unwrap();
    let lcc = CrsModel::from_epsg(2154).unwrap();
    let polar = CrsModel::from_epsg(3413).unwrap();
    let osgb = CrsModel::from_epsg(27700).unwrap();

    // 257 points (> 4 full chunks + 1 tail element), including mixed valid/invalid points.
    let mut utm_ll: Vec<[f64; 2]> = (0..256)
        .map(|i| [6.0 + (i % 16) as f64 * 0.35, 42.0 + (i / 16) as f64 * 0.6])
        .collect();
    utm_ll.push([f64::NAN, 45.0]);

    let mut utm_3857 = utm_ll.clone();
    let _ = wgs84.transformer_to(&merc).points(&mut utm_3857);
    let mut utm_xy = utm_ll.clone();
    let _ = wgs84.transformer_to(&utm32).points(&mut utm_xy);

    let albers_ll: Vec<[f64; 2]> = (0..257)
        .map(|i| [-118.0 + (i % 16) as f64 * 2.5, 28.0 + (i / 16) as f64 * 1.1])
        .collect();
    let mut albers_xy = albers_ll.clone();
    let _ = wgs84.transformer_to(&albers).points(&mut albers_xy);

    let lcc_ll: Vec<[f64; 2]> = (0..257)
        .map(|i| [-3.0 + (i % 16) as f64 * 0.65, 42.5 + (i / 16) as f64 * 0.5])
        .collect();
    let mut lcc_xy = lcc_ll.clone();
    let _ = wgs84.transformer_to(&lcc).points(&mut lcc_xy);

    let polar_ll: Vec<[f64; 2]> = (0..257)
        .map(|i| {
            [
                -170.0 + (i % 16) as f64 * 21.0,
                68.0 + (i / 16) as f64 * 1.2,
            ]
        })
        .collect();
    let mut polar_xy = polar_ll.clone();
    let _ = wgs84.transformer_to(&polar).points(&mut polar_xy);

    let uk_ll: Vec<[f64; 2]> = (0..257)
        .map(|i| [-4.0 + (i % 16) as f64 * 0.3, 50.5 + (i / 16) as f64 * 0.3])
        .collect();
    let mut uk_xy = uk_ll.clone();
    let _ = wgs84.transformer_to(&osgb).points(&mut uk_xy);

    assert_zero_alloc("4326 -> 3857", &wgs84, &merc, &utm_ll);
    assert_zero_alloc("3857 -> 4326", &merc, &wgs84, &utm_3857);
    assert_zero_alloc("4326 -> UTM32", &wgs84, &utm32, &utm_ll);
    assert_zero_alloc("UTM32 -> 4326", &utm32, &wgs84, &utm_xy);
    assert_zero_alloc("3857 -> UTM32", &merc, &utm32, &utm_3857);
    assert_zero_alloc("UTM32 -> 3857", &utm32, &merc, &utm_xy);
    assert_zero_alloc("4326 -> Albers", &wgs84, &albers, &albers_ll);
    assert_zero_alloc("Albers -> 4326", &albers, &wgs84, &albers_xy);
    assert_zero_alloc("4326 -> LCC", &wgs84, &lcc, &lcc_ll);
    assert_zero_alloc("LCC -> 4326", &lcc, &wgs84, &lcc_xy);
    assert_zero_alloc("4326 -> Polar", &wgs84, &polar, &polar_ll);
    assert_zero_alloc("Polar -> 4326", &polar, &wgs84, &polar_xy);
    assert_zero_alloc("4326 -> OSGB36 (Helmert)", &wgs84, &osgb, &uk_ll);
    assert_zero_alloc("OSGB36 -> 4326 (Helmert)", &osgb, &wgs84, &uk_xy);
    assert_zero_alloc("UTM32 m -> ft", &utm32, &utm32_ft, &utm_xy);
    assert_zero_alloc("4326 identity", &wgs84, &wgs84, &utm_ll);
    assert_zero_alloc("3857 identity", &merc, &merc, &utm_3857);
}
