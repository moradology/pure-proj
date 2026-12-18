//! Size probe: links the EPSG tables, transforms and WKT parsing, then prints every EPSG code
//! `CrsModel::from_epsg` resolves. Inputs come from argv so nothing is constant-folded away.
use pure_proj::{Bounds, CrsModel, Transformer};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.get(1).map(String::as_str) == Some("--codes") {
        for code in pure_proj::epsg_codes() {
            println!("{code}");
        }
        return;
    }
    let src: u32 = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(4326);
    let dst: u32 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(3857);
    let t = Transformer::from_epsg(src, dst).expect("known EPSG pair");
    let mut pts = [[10.0, 50.0]; 4];
    let _ = t.points(&mut pts);
    println!(
        "{:?} {:?}",
        pts[0],
        t.bounds(Bounds::new(0.0, 0.0, 1.0, 1.0)).ok()
    );
    if let Some(wkt) = args.get(3) {
        println!("{}", CrsModel::from_wkt(wkt).is_ok());
    }
}
