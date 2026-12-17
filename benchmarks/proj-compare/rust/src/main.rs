use pure_proj::Transformer;
use std::{fs, hint::black_box, time::Instant};

const KEEP: usize = 50_000; // outputs saved for accuracy scoring

fn best_ns(mut f: impl FnMut() -> f64, rounds: usize) -> f64 {
    let mut b = f64::MAX;
    for _ in 0..rounds { b = b.min(f()); }
    b
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let buf = fs::read(&a[1]).unwrap();
    let outdir = &a[2];
    let names: Vec<String> = fs::read_to_string(&a[3]).unwrap().lines().map(|l| l.split_whitespace().next().unwrap().to_string()).collect();
    let mut p = 0usize;
    let rdu = |p: &mut usize| { let v = u32::from_le_bytes(buf[*p..*p + 4].try_into().unwrap()); *p += 4; v };
    let nt = rdu(&mut p) as usize;
    println!("[");
    for ti in 0..nt {
        let (s, d, n) = (rdu(&mut p), rdu(&mut p), rdu(&mut p) as usize);
        let mut pts = vec![[0f64; 2]; n];
        for (i, q) in pts.iter_mut().enumerate() {
            let o = p + i * 16;
            q[0] = f64::from_le_bytes(buf[o..o + 8].try_into().unwrap());
            q[1] = f64::from_le_bytes(buf[o + 8..o + 16].try_into().unwrap());
        }
        p += n * 16;
        // creation cost (no database; resolves EPSG codes from built-in tables)
        let create_us = best_ns(|| { let t = Instant::now(); black_box(Transformer::from_epsg(s, d).unwrap()); t.elapsed().as_secs_f64() * 1e6 }, 20);
        let t = Transformer::from_epsg(s, d).unwrap();
        let inv = t.inverse();
        let mut work = pts.clone();
        let ok = t.points(&mut work);
        let fwd = work.clone();
        let mut bytes = Vec::with_capacity(KEEP * 16);
        for q in &fwd[..KEEP] { bytes.extend_from_slice(&q[0].to_le_bytes()); bytes.extend_from_slice(&q[1].to_le_bytes()); }
        fs::write(format!("{outdir}/pp_{}.f64", names[ti]), bytes).unwrap();
        // round trip
        let mut back = fwd.clone();
        inv.points(&mut back);
        let mut rt = 0f64;
        for (b, o) in back.iter().zip(&pts) { let e = ((b[0] - o[0]) * 111_320.0 * o[1].to_radians().cos().max(0.01)).hypot((b[1] - o[1]) * 110_574.0); if e.is_finite() { rt = rt.max(e); } }
        let fwd_ns = best_ns(|| {
            work.copy_from_slice(&pts);
            let t0 = Instant::now(); black_box(t.points(black_box(&mut work))); t0.elapsed().as_secs_f64() * 1e9 / n as f64
        }, 7);
        let inv_ns = best_ns(|| {
            back.copy_from_slice(&fwd);
            let t0 = Instant::now(); black_box(inv.points(black_box(&mut back))); t0.elapsed().as_secs_f64() * 1e9 / n as f64
        }, 7);
        println!("  {{\"task\": \"{}\", \"method\": \"pure-proj\", \"ok\": {ok}, \"create_us\": {create_us:.1}, \"fwd_ns_per_pt\": {fwd_ns:.1}, \"inv_ns_per_pt\": {inv_ns:.1}, \"roundtrip_max_m\": {rt:.3e}}}{}", names[ti], if ti + 1 < nt { "," } else { "" });
    }
    println!("]");
}
