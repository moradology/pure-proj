//! Plain-data geometry vocabulary: [`Bounds`] and [`LonSpan`].

use alloc::vec::Vec;

/// Axis-aligned 2D bounding box `[min_x, min_y, max_x, max_y]` in a CRS's native units.
///
/// For WGS84 geographic bounds, [`Bounds::intersects_wgs84`] handles standard `[-180, 180]`
/// intervals, RFC 7946 antimeridian-crossing bounds (`min_x > max_x`), unwrapped `0..360`
/// bounds, and negative west-antimeridian bounds (`[-190, -170]`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds {
    /// Minimum X coordinate (west / left).
    pub min_x: f64,
    /// Minimum Y coordinate (south / bottom).
    pub min_y: f64,
    /// Maximum X coordinate (east / right).
    pub max_x: f64,
    /// Maximum Y coordinate (north / top).
    pub max_y: f64,
}

impl Bounds {
    /// Construct a [`Bounds`] directly from its four corners.
    #[inline]
    pub const fn new(min_x: f64, min_y: f64, max_x: f64, max_y: f64) -> Self {
        Self {
            min_x,
            min_y,
            max_x,
            max_y,
        }
    }

    /// Extract finite horizontal bounds from a 2D or 3D bbox in axis order.
    /// The third ordinate in each 3D corner is ignored.
    pub fn from_bbox_ordinates<T>(
        coords: &[T],
        number: impl Fn(&T) -> Option<f64>,
    ) -> Option<Self> {
        let (xmin, ymin, xmax, ymax) = match coords {
            [xmin, ymin, xmax, ymax] | [xmin, ymin, _, xmax, ymax, _] => (xmin, ymin, xmax, ymax),
            _ => return None,
        };
        let bounds = Self::new(number(xmin)?, number(ymin)?, number(xmax)?, number(ymax)?);
        bounds.is_finite().then_some(bounds)
    }

    /// Construct a validated [`Bounds`], returning `None` if any coordinate is non-finite
    /// or if `min_x > max_x` or `min_y > max_y`.
    #[inline]
    pub fn try_new(min_x: f64, min_y: f64, max_x: f64, max_y: f64) -> Option<Self> {
        let b = Self::new(min_x, min_y, max_x, max_y);
        (b.is_finite() && b.min_x <= b.max_x && b.min_y <= b.max_y).then_some(b)
    }

    /// Construct a [`Bounds`] from `[min_x, min_y, max_x, max_y]`.
    #[inline]
    pub const fn from_array(arr: [f64; 4]) -> Self {
        Self {
            min_x: arr[0],
            min_y: arr[1],
            max_x: arr[2],
            max_y: arr[3],
        }
    }

    /// Convert this [`Bounds`] to `[min_x, min_y, max_x, max_y]`.
    #[inline]
    pub const fn to_array(self) -> [f64; 4] {
        [self.min_x, self.min_y, self.max_x, self.max_y]
    }

    /// Horizontal span `max_x - min_x`.
    #[inline]
    pub fn width(self) -> f64 {
        self.max_x - self.min_x
    }

    /// Vertical span `max_y - min_y`.
    #[inline]
    pub fn height(self) -> f64 {
        self.max_y - self.min_y
    }

    /// Midpoint `(cx, cy)` of the bounding box.
    #[inline]
    pub fn center(self) -> (f64, f64) {
        (
            midpoint(self.min_x, self.max_x),
            midpoint(self.min_y, self.max_y),
        )
    }

    /// Returns `true` when all four coordinates are finite (neither `NaN` nor `±inf`).
    #[inline]
    pub fn is_finite(self) -> bool {
        self.min_x.is_finite()
            && self.min_y.is_finite()
            && self.max_x.is_finite()
            && self.max_y.is_finite()
    }

    /// Returns `true` when `(x, y)` lies inside or on the boundary of this box.
    #[inline]
    pub fn contains(self, x: f64, y: f64) -> bool {
        x >= self.min_x && x <= self.max_x && y >= self.min_y && y <= self.max_y
    }

    /// Returns `true` when two axis-aligned planar boxes intersect (inclusive of shared edges).
    #[inline]
    pub fn intersects(self, other: Self) -> bool {
        self.min_x <= other.max_x
            && self.max_x >= other.min_x
            && self.min_y <= other.max_y
            && self.max_y >= other.min_y
    }

    /// Antimeridian-aware WGS84 intersection test (inclusive of shared edges and the `±180°` seam).
    ///
    /// Supports standard `[-180, 180]` boxes, RFC 7946 antimeridian-crossing boxes
    /// (`min_x > max_x`, e.g. `[170, -10, -170, 10]`), unwrapped `0..360` boxes
    /// (e.g. `[170, -10, 190, 10]`), negative west-antimeridian boxes (`[-190, -10, -170, 10]`),
    /// and global `>= 360°` extents. Returns `false` if any coordinate is non-finite.
    pub fn intersects_wgs84(self, other: Self) -> bool {
        if !self.is_finite() || !other.is_finite() {
            return false;
        }
        // Accept latitude endpoints in either order.
        let (ay0, ay1) = (self.min_y.min(self.max_y), self.min_y.max(self.max_y));
        let (by0, by1) = (other.min_y.min(other.max_y), other.min_y.max(other.max_y));
        if ay0 > by1 || ay1 < by0 {
            return false;
        }

        self.normalize_wgs84_lon_span()
            .zip(other.normalize_wgs84_lon_span())
            .is_some_and(|(a, b)| a.intersects(b))
    }

    fn normalize_wgs84_lon_span(self) -> Option<LonSpan> {
        LonSpan::from_west_east(self.min_x, self.max_x)
    }

    /// Smallest axis-aligned bounding box enclosing both `self` and `other`.
    #[inline]
    #[must_use]
    pub fn union(self, other: Self) -> Self {
        Self {
            min_x: self.min_x.min(other.min_x),
            min_y: self.min_y.min(other.min_y),
            max_x: self.max_x.max(other.max_x),
            max_y: self.max_y.max(other.max_y),
        }
    }

    /// Expand (or shrink when negative) the bounding box by `dx` on left/right and `dy` on bottom/top.
    #[inline]
    #[must_use]
    pub fn expand(self, dx: f64, dy: f64) -> Self {
        Self {
            min_x: self.min_x - dx,
            min_y: self.min_y - dy,
            max_x: self.max_x + dx,
            max_y: self.max_y + dy,
        }
    }
}

/// A closed, eastward longitude interval. Zero width is a meridian and 360° is the globe.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LonSpan {
    west: f64,
    width: f64,
}

impl LonSpan {
    /// The whole globe: west `-180°`, width `360°`.
    pub const GLOBE: Self = Self {
        west: -180.0,
        width: 360.0,
    };

    /// Western edge in `[-180, 180)`.
    #[inline]
    pub fn west(self) -> f64 {
        self.west
    }

    /// Eastern edge, normalised into `[-180, 180]`; less than [`Self::west`] when the arc
    /// crosses the antimeridian.
    #[inline]
    pub fn east(self) -> f64 {
        let east = self.west + self.width;
        if east > 180.0 { east - 360.0 } else { east }
    }

    /// Construct from finite longitudes. A positive full turn covers the globe.
    /// A reversed east endpoint advances by as many whole turns as needed.
    pub fn from_west_east(west: f64, east: f64) -> Option<Self> {
        if !west.is_finite() || !east.is_finite() {
            return None;
        }
        let delta = east - west;
        if delta >= 360.0 {
            return Some(Self::GLOBE);
        }
        let west = Self::wrap(west);
        let width = Self::distance(west, Self::wrap(east));
        if (delta > 180.0 && width < 180.0) || width >= 360.0 {
            Some(Self::GLOBE)
        } else {
            Some(Self { west, width })
        }
    }

    fn wrap(lon: f64) -> f64 {
        let lon = lon % 360.0;
        if lon >= 180.0 {
            lon - 360.0
        } else if lon < -180.0 {
            lon + 360.0
        } else {
            lon
        }
    }

    // Eastward distance between canonical meridians, measured through the seam if needed.
    fn distance(west: f64, east: f64) -> f64 {
        if west <= east {
            east - west
        } else {
            (180.0 - west) + (east + 180.0)
        }
    }

    /// One or two closed pieces in ascending longitude order within `[-180, 180]`.
    pub fn parts(self) -> impl Iterator<Item = (f64, f64)> {
        let to_seam = 180.0 - self.west;
        let (first, second) = if self.width > to_seam {
            (
                (-180.0, (self.width - to_seam) - 180.0),
                Some((self.west, 180.0)),
            )
        } else {
            // Adding a rounded width back to west can overshoot an exact seam endpoint.
            let east = if self.width == to_seam {
                180.0
            } else {
                self.west + self.width
            };
            ((self.west, east), None)
        };
        core::iter::once(first).chain(second)
    }

    /// Eastward angular width in degrees.
    #[inline]
    pub fn width(self) -> f64 {
        self.width
    }

    /// Longitude halfway along the arc, in degrees. The full globe is centered on Greenwich.
    #[inline]
    pub fn midpoint(self) -> f64 {
        let mid = self.west + self.width / 2.0;
        if mid > 180.0 { mid - 360.0 } else { mid }
    }

    /// Whether the arcs overlap, including contact across the ±180° seam.
    #[inline]
    pub fn intersects(self, other: Self) -> bool {
        Self::distance(self.west, other.west) <= self.width
            || Self::distance(other.west, self.west) <= other.width
            || Self::wrap(self.east()) == other.west
            || Self::wrap(other.east()) == self.west
    }

    /// Smallest arc enclosing all inputs, or `None` for empty input. Equal largest gaps
    /// are resolved by choosing the enclosing arc with the lowest canonical west.
    pub fn enclosing(spans: impl IntoIterator<Item = Self>) -> Option<Self> {
        let mut parts: Vec<_> = spans.into_iter().flat_map(Self::parts).collect();
        parts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let &(first, mut end) = parts.first()?;
        let last = parts.iter().map(|p| p.1).fold(end, f64::max);
        let mut gap = (180.0 - last) + (first + 180.0);
        let (mut west, mut east) = (first, last);
        for &(left, right) in &parts[1..] {
            if left - end > gap {
                gap = left - end;
                (west, east) = (left, end);
            }
            end = end.max(right);
        }
        Self::from_west_east(west, east)
    }
}

impl From<[f64; 4]> for Bounds {
    #[inline]
    fn from(arr: [f64; 4]) -> Self {
        Self::from_array(arr)
    }
}

impl From<Bounds> for [f64; 4] {
    #[inline]
    fn from(bounds: Bounds) -> Self {
        bounds.to_array()
    }
}

#[cfg(feature = "geo-types")]
impl From<geo_types::Rect<f64>> for Bounds {
    #[inline]
    fn from(r: geo_types::Rect<f64>) -> Self {
        let (min, max) = (r.min(), r.max());
        Self::new(min.x, min.y, max.x, max.y)
    }
}

#[cfg(feature = "geo-types")]
impl From<Bounds> for geo_types::Rect<f64> {
    #[inline]
    fn from(b: Bounds) -> Self {
        Self::new(
            geo_types::coord! { x: b.min_x, y: b.min_y },
            geo_types::coord! { x: b.max_x, y: b.max_y },
        )
    }
}

#[inline]
fn midpoint(a: f64, b: f64) -> f64 {
    let sum = a + b;
    if sum.is_finite() {
        0.5 * sum
    } else {
        0.5 * a + 0.5 * b
    }
}

#[cfg(test)]
mod tests;
