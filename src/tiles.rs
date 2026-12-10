//! Web Mercator (`EPSG:3857`) XYZ tile addressing and projection helpers: [`TileCoord`],
//! tile bounds and ground resolution, and mapping tile-space metres into any [`CrsModel`].

use std::f64::consts::FRAC_PI_2;

use crate::{Bounds, CrsModel};

/// Spherical Web Mercator (EPSG:3857) semi-major radius in meters.
pub const WEB_MERCATOR_R: f64 = 6_378_137.0;
/// Half world circumference in Web Mercator meters (`pi * R`).
pub const ORIGIN_SHIFT: f64 = std::f64::consts::PI * WEB_MERCATOR_R;
/// Maximum Web Mercator latitude in degrees (`atan(sinh(pi)) * 180 / pi`).
pub const WEB_MERCATOR_MAX_LAT: f64 = 85.051_128_779_806_59;

/// Maximum supported XYZ zoom level.
///
/// Tile columns/rows are `u32`, so zoom 32 is the deepest level whose full `2^z x 2^z` tile
/// grid is addressable. [`TileCoord::new`] rejects deeper zooms.
pub const MAX_TILE_ZOOM: u8 = 32;

/// A valid XYZ slippy-map tile address `(z, x, y)`: `z <= MAX_TILE_ZOOM` and `x`, `y` inside
/// the `2^z x 2^z` grid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TileCoord {
    z: u8,
    x: u32,
    y: u32,
}

impl TileCoord {
    /// A tile address, or `None` when `z > MAX_TILE_ZOOM` or `x` / `y` lie outside the
    /// `2^z x 2^z` tile grid.
    #[inline]
    pub const fn new(z: u8, x: u32, y: u32) -> Option<Self> {
        let t = Self { z, x, y };
        if t.is_valid() { Some(t) } else { None }
    }

    /// Zoom level.
    #[inline]
    pub const fn z(self) -> u8 {
        self.z
    }

    /// Tile column, increasing eastward.
    #[inline]
    pub const fn x(self) -> u32 {
        self.x
    }

    /// Tile row, increasing southward.
    #[inline]
    pub const fn y(self) -> u32 {
        self.y
    }

    #[inline]
    const fn is_valid(&self) -> bool {
        if self.z > MAX_TILE_ZOOM {
            return false;
        }
        // z <= 32, so the shift cannot overflow u64.
        let n = 1u64 << self.z;
        (self.x as u64) < n && (self.y as u64) < n
    }
}

impl std::fmt::Display for TileCoord {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}/{}/{}", self.z, self.x, self.y)
    }
}

/// Number of tiles per axis at zoom `z` as `f64` (`2^z`), exact and overflow-free for every
/// `u8` zoom.
#[inline(always)]
fn tiles_per_axis(z: u8) -> f64 {
    // 2^255 is representable in f64, so this never overflows or panics.
    f64::from(2u8).powi(i32::from(z))
}

/// Web Mercator (`EPSG:3857`) bounding box of an XYZ tile, in metres.
#[inline(always)]
pub fn tile_bounds_3857(tile: TileCoord) -> Bounds {
    let n = tiles_per_axis(tile.z);
    let span = (2.0 * ORIGIN_SHIFT) / n;
    let min_x = -ORIGIN_SHIFT + f64::from(tile.x) * span;
    let max_x = min_x + span;
    let max_y = ORIGIN_SHIFT - f64::from(tile.y) * span;
    let min_y = max_y - span;
    Bounds::new(min_x, min_y, max_x, max_y)
}

/// Inverse Web Mercator: `(mx, my)` in meters -> `(lon_rad, lat_rad)`.
#[inline(always)]
pub fn mercator_to_lonlat_rad(mx: f64, my: f64) -> (f64, f64) {
    let lon = mx / WEB_MERCATOR_R;
    let lat = 2.0 * (my / WEB_MERCATOR_R).exp().atan() - FRAC_PI_2;
    (lon, lat)
}

/// Inverse Web Mercator: `(mx, my)` in meters -> `(lon_deg, lat_deg)`.
#[inline(always)]
pub fn mercator_to_lonlat_deg(mx: f64, my: f64) -> (f64, f64) {
    let (lon, lat) = mercator_to_lonlat_rad(mx, my);
    (lon.to_degrees(), lat.to_degrees())
}

/// Forward Web Mercator (`EPSG:3857`) for tile-matrix (`WebMercatorQuad`) operations:
/// `(lon_deg, lat_deg)` -> `(mx, my)` in metres.
///
/// Explicitly clamps `lat_deg` to `[-WEB_MERCATOR_MAX_LAT, +WEB_MERCATOR_MAX_LAT]`
/// (~`±85.051129°`) so the resulting northing stays within `[-ORIGIN_SHIFT, +ORIGIN_SHIFT]`
/// (the square `WebMercatorQuad` world extent). Use [`lonlat_deg_to_mercator_checked`] for
/// an unclamped, domain-checked point projection over `(-90°, +90°)`.
#[inline(always)]
pub fn lonlat_deg_to_mercator(lon_deg: f64, lat_deg: f64) -> (f64, f64) {
    forward_mercator(
        lon_deg,
        lat_deg.clamp(-WEB_MERCATOR_MAX_LAT, WEB_MERCATOR_MAX_LAT),
    )
}

#[inline]
fn forward_mercator(lon_deg: f64, lat_deg: f64) -> (f64, f64) {
    (
        lon_deg.to_radians() * WEB_MERCATOR_R,
        lat_deg.to_radians().tan().asinh() * WEB_MERCATOR_R,
    )
}

/// Checked forward Web Mercator (`EPSG:3857`) projection without tile-matrix latitude clamping:
/// `(lon_deg, lat_deg)` -> `Option<(mx, my)>` in metres.
///
/// Evaluates the spherical Web Mercator formula `x = R * lon_rad`,
/// `y = R * asinh(tan(lat_rad))` on the open latitude domain `(-90°, +90°)` with finite
/// longitudes. Unlike [`lonlat_deg_to_mercator`], latitudes above `±WEB_MERCATOR_MAX_LAT`
/// (~`±85.051129°`) are projected directly rather than clamped to the `WebMercatorQuad` tile
/// edge; non-finite inputs, latitudes outside `(-90°, +90°)` (including the `±90°` pole
/// singularities), and non-finite outputs return `None`.
#[inline]
pub fn lonlat_deg_to_mercator_checked(lon_deg: f64, lat_deg: f64) -> Option<(f64, f64)> {
    if !lon_deg.is_finite() || !lat_deg.is_finite() || lat_deg.abs() >= 90.0 {
        return None;
    }
    let (mx, my) = forward_mercator(lon_deg, lat_deg);
    (mx.is_finite() && my.is_finite()).then_some((mx, my))
}

/// Web Mercator conformal scale inverse `cos(lat)` at northing `my` (metres), clamped away
/// from the poles so physical ground distances stay strictly positive.
#[inline(always)]
pub fn mercator_cos_lat(my: f64) -> f64 {
    let (_, lat_rad) = mercator_to_lonlat_rad(0.0, my);
    lat_rad.cos().max(1e-6)
}

/// Physical ground pixel spacing `(dx_m, dy_m)` in metres for an `n x n` `EPSG:3857` tile,
/// scaling Web Mercator metres by `cos(lat)` at the tile centre latitude.
#[inline]
pub fn tile_ground_dxy_3857(tile: TileCoord, n: u32) -> (f64, f64) {
    let b = tile_bounds_3857(tile);
    let d_3857 = b.width() / f64::from(n.max(1));
    let gm = d_3857 * mercator_cos_lat(0.5 * (b.min_y + b.max_y));
    (gm, gm)
}

/// Map Web Mercator metres `(mx, my)` into `crs` (raw hot path: NaN on failure).
///
/// Equivalent to `crs.from_lonlat_deg` of the inverse Web Mercator point, with fast paths for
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
pub fn target_resolution_for_tile(crs: &CrsModel, tile: TileCoord, tile_size: u32) -> (f64, f64) {
    let b = tile_bounds_3857(tile);
    let dx = b.width() / f64::from(tile_size);
    let dy = b.height() / f64::from(tile_size);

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
