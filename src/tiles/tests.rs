use super::*;

#[test]
fn zero_tile_size_matches_one_pixel() {
    let crs = CrsModel::from_epsg(3857).unwrap();
    let tile = TileCoord::new(3, 3, 3).unwrap();
    let (rx, ry) = target_resolution_for_tile(&crs, tile, 0);
    assert!(rx.is_finite() && ry.is_finite());
    assert_eq!((rx, ry), target_resolution_for_tile(&crs, tile, 1));
}
