//! Baseline: the same build settings without pure-proj, subtracted from the probe's size.
fn main() {
    let args: Vec<String> = std::env::args().collect();
    println!("{args:?}");
}
