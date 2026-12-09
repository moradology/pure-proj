use pure_proj::CrsModel;

fn main() -> Result<(), pure_proj::ProjError> {
    // WGS84 lon/lat -> UTM zone 10N (EPSG:32610)
    let utm = CrsModel::from_epsg(32610)?;
    let (x, y) = CrsModel::Geographic
        .transform_point(&utm, -122.4194, 37.7749)
        .expect("valid WGS84 coordinate");
    println!("UTM 10N: {x:.3}, {y:.3}");

    // ...and back again
    let (lon, lat) = utm.to_lonlat_deg(x, y);
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    // Geodesic distance, San Francisco -> New York
    let inv = pure_proj::geodesic_inverse(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", inv.distance_m / 1000.0);
    Ok(())
}
