//! Web Mercator (`EPSG:3857`) XYZ tile addressing and projection helpers: [`TileCoord`],
//! tile bounds and ground resolution, and mapping tile-space metres into any [`CrsModel`].

use crate::CrsModel;
pub use pure_proj_core::tiles::*;

/// Map Web Mercator metres `(mx, my)` into `crs` (raw hot path: NaN on failure).
///
/// Equivalent to `crs.from_lonlat_deg_raw` of the inverse Web Mercator point, with fast paths for
/// Web Mercator, World Mercator, and WGS84 targets. Kept out of line on `wasm32` so per-pixel
/// plan builders do not bloat their callers.
#[cfg_attr(target_arch = "wasm32", inline(never))]
#[cfg_attr(not(target_arch = "wasm32"), inline(always))]
pub fn from_3857(crs: &CrsModel, mx: f64, my: f64) -> (f64, f64) {
    crs.project_from_3857(mx, my)
}

/// Target pixel resolution `(rx, ry)` in `crs` units at the centre of an XYZ tile of
/// `tile_size` pixels, for picking a source overview. Falls back to interior quadrant probes
/// when the tile centre is outside the projection domain (e.g. UTM at low zoom).
/// A zero tile size is treated as one pixel.
pub fn target_resolution_for_tile(crs: &CrsModel, tile: TileCoord, tile_size: u32) -> (f64, f64) {
    let b = tile_bounds_3857(tile);
    let tile_size = f64::from(tile_size.max(1));
    let dx = b.width() / tile_size;
    let dy = b.height() / tile_size;

    let probe = |fx: f64, fy: f64| -> (f64, f64) {
        let cx = b.min_x + fx * b.width();
        let cy = b.min_y + fy * b.height();
        let (x0, y0) = from_3857(crs, cx, cy);
        let (xx, yx) = from_3857(crs, cx + dx, cy);
        let (xy, yy) = from_3857(crs, cx, cy - dy);
        let rx = ((xx - x0).powi(2) + (yx - y0).powi(2)).sqrt();
        let ry = ((xy - x0).powi(2) + (yy - y0).powi(2)).sqrt();
        (rx, ry)
    };
    let usable = |(rx, ry): (f64, f64)| rx.is_finite() && ry.is_finite() && rx > 0.0 && ry > 0.0;

    let centre = probe(0.5, 0.5);
    if usable(centre) {
        return centre;
    }
    [(0.25, 0.25), (0.75, 0.25), (0.25, 0.75), (0.75, 0.75)]
        .into_iter()
        .map(|(fx, fy)| probe(fx, fy))
        .find(|&r| usable(r))
        .unwrap_or(centre)
}

#[cfg(test)]
mod tests;
