use pure_proj::CrsModel;
use pure_proj::geodesic::geodesic_inverse;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // WGS84 lon/lat -> UTM zone 10N (EPSG:32610)
    let wgs84 = CrsModel::WGS84;
    let utm = CrsModel::from_epsg(32610)?;
    let to_utm = wgs84.transformer_to(&utm);
    let (x, y) = to_utm.point(-122.4194, 37.7749)?;
    println!("UTM 10N: {x:.3}, {y:.3}");

    // ...and back again
    let (lon, lat) = to_utm.inverse().point(x, y)?;
    assert!((lon + 122.4194).abs() < 1e-9 && (lat - 37.7749).abs() < 1e-9);

    // Geodesic distance, San Francisco -> New York
    let inv = geodesic_inverse(-122.4194, 37.7749, -74.0060, 40.7128);
    println!("{:.1} km", inv.distance_m / 1000.0);
    Ok(())
}
