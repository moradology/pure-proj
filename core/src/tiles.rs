//! Web Mercator (`EPSG:3857`) XYZ tile addressing and projection helpers: [`TileCoord`],
//! tile bounds and ground resolution.

use core::f64::consts::FRAC_PI_2;

use crate::Bounds;

/// Spherical Web Mercator (EPSG:3857) semi-major radius in meters.
pub const WEB_MERCATOR_R: f64 = 6_378_137.0;
/// Half world circumference in Web Mercator meters (`pi * R`).
pub const ORIGIN_SHIFT: f64 = core::f64::consts::PI * WEB_MERCATOR_R;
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

impl core::fmt::Display for TileCoord {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        write!(f, "{}/{}/{}", self.z, self.x, self.y)
    }
}

/// Number of tiles per axis at zoom `z` as `f64` (`2^z`), exact and overflow-free for every
/// `u8` zoom.
#[inline(always)]
fn tiles_per_axis(z: u8) -> f64 {
    // 2^255 is representable in f64, so this never overflows or panics.
    f64::from_bits((1023 + u64::from(z)) << 52)
}

/// Web Mercator (`EPSG:3857`) bounding box of an XYZ tile, in metres.
///
/// Each edge is computed directly from its canonical grid index (`col` / `col + 1`,
/// `row` / `row + 1`) so adjacent tiles share bit-identical boundaries.
#[inline(always)]
pub fn tile_bounds_3857(tile: TileCoord) -> Bounds {
    let n = tiles_per_axis(tile.z);
    let span = (2.0 * ORIGIN_SHIFT) / n;
    let x0 = u64::from(tile.x);
    let y0 = u64::from(tile.y);
    let min_x = -ORIGIN_SHIFT + (x0 as f64) * span;
    let max_x = -ORIGIN_SHIFT + ((x0 + 1) as f64) * span;
    let max_y = ORIGIN_SHIFT - (y0 as f64) * span;
    let min_y = ORIGIN_SHIFT - ((y0 + 1) as f64) * span;
    Bounds::new(min_x, min_y, max_x, max_y)
}

#[inline(always)]
fn mercator_y_to_lat_rad(my: f64) -> f64 {
    let y = my / WEB_MERCATOR_R;
    #[cfg(feature = "std")]
    let angle = y.exp().atan();
    #[cfg(not(feature = "std"))]
    let angle = libm::atan(libm::exp(y));
    2.0 * angle - FRAC_PI_2
}

/// Inverse Web Mercator: `(mx, my)` in meters -> `(lon_rad, lat_rad)`.
#[inline(always)]
pub fn mercator_to_lonlat_rad(mx: f64, my: f64) -> (f64, f64) {
    (mx / WEB_MERCATOR_R, mercator_y_to_lat_rad(my))
}

/// Inverse Web Mercator: `(mx, my)` in meters -> `(lon_deg, lat_deg)`.
///
/// Scales `mx` directly by `180.0 / ORIGIN_SHIFT` so `±ORIGIN_SHIFT` map to exact `±180.0°`
/// (avoiding the 1-ULP overshoot of `(±ORIGIN_SHIFT / WEB_MERCATOR_R).to_degrees()`) and match
/// the batch transform kernels.
#[inline(always)]
pub fn mercator_to_lonlat_deg(mx: f64, my: f64) -> (f64, f64) {
    const MERC_TO_DEG: f64 = 180.0 / ORIGIN_SHIFT;
    (mx * MERC_TO_DEG, mercator_y_to_lat_rad(my).to_degrees())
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
    let lat = lat_deg.to_radians();
    #[cfg(feature = "std")]
    let y = lat.tan().asinh();
    #[cfg(not(feature = "std"))]
    let y = libm::asinh(libm::tan(lat));
    (lon_deg.to_radians() * WEB_MERCATOR_R, y * WEB_MERCATOR_R)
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
    #[cfg(feature = "std")]
    let scale = lat_rad.cos();
    #[cfg(not(feature = "std"))]
    let scale = libm::cos(lat_rad);
    scale.max(1e-6)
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

#[cfg(test)]
mod tests;
