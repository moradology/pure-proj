//! Plain-data geospatial vocabulary types: [`Bounds`], [`Size`], [`ValueRange`], [`Crs`].

use std::fmt;
use std::str::FromStr;

/// Error returned when parsing a [`Crs`] from a string fails.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseEnumError(pub String);

impl std::fmt::Display for ParseEnumError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ParseEnumError {}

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
            0.5 * (self.min_x + self.max_x),
            0.5 * (self.min_y + self.max_y),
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
    /// Construct from finite longitudes. A positive full turn covers the globe.
    /// A reversed east endpoint advances by as many whole turns as needed.
    pub fn from_west_east(west: f64, east: f64) -> Option<Self> {
        if !west.is_finite() || !east.is_finite() {
            return None;
        }
        let delta = east - west;
        let west = Self::wrap(west);
        let width = if delta < 0.0 {
            Self::distance(west, Self::wrap(east))
        } else {
            delta
        };
        if width >= 360.0 {
            Some(Self {
                west: -180.0,
                width: 360.0,
            })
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
        std::iter::once(first).chain(second)
    }

    /// Eastward angular width in degrees.
    pub fn width(self) -> f64 {
        self.width
    }

    /// Longitude halfway along the arc, in degrees. The full globe is centered on Greenwich.
    pub fn midpoint(self) -> f64 {
        let mid = self.west + self.width / 2.0;
        if mid > 180.0 { mid - 360.0 } else { mid }
    }

    /// Whether the arcs overlap, including contact across the ±180° seam.
    pub fn intersects(self, other: Self) -> bool {
        Self::distance(self.west, other.west) <= self.width
            || Self::distance(other.west, self.west) <= other.width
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

/// 2D raster / tile dimensions in pixels (`width × height`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Size {
    /// Width in pixels (columns).
    pub width: u32,
    /// Height in pixels (rows).
    pub height: u32,
}

impl Size {
    /// Construct a [`Size`] from `width` and `height`.
    #[inline]
    pub const fn new(width: u32, height: u32) -> Self {
        Self { width, height }
    }

    /// Construct a square [`Size`] with `width == height == side`.
    #[inline]
    pub const fn square(side: u32) -> Self {
        Self {
            width: side,
            height: side,
        }
    }

    /// Total number of pixels (`width * height`) without `u32` overflow.
    #[inline]
    pub const fn pixel_count(self) -> u64 {
        (self.width as u64) * (self.height as u64)
    }

    /// Returns `true` when either `width == 0` or `height == 0`.
    #[inline]
    pub const fn is_empty(self) -> bool {
        self.width == 0 || self.height == 0
    }
}

impl From<(u32, u32)> for Size {
    #[inline]
    fn from((width, height): (u32, u32)) -> Self {
        Self { width, height }
    }
}

impl From<Size> for (u32, u32) {
    #[inline]
    fn from(size: Size) -> Self {
        (size.width, size.height)
    }
}

/// Closed scalar value range `[min, max]` (used for rescaling, color ramps, and band limits).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ValueRange {
    /// Lower bound.
    pub min: f32,
    /// Upper bound.
    pub max: f32,
}

impl ValueRange {
    /// Construct a [`ValueRange`] from `min` and `max`.
    #[inline]
    pub const fn new(min: f32, max: f32) -> Self {
        Self { min, max }
    }

    /// Returns `true` when both endpoints are finite and `min <= max`.
    #[inline]
    pub fn is_valid(self) -> bool {
        self.min.is_finite() && self.max.is_finite() && self.min <= self.max
    }
}

impl From<(f32, f32)> for ValueRange {
    #[inline]
    fn from((min, max): (f32, f32)) -> Self {
        Self { min, max }
    }
}

impl From<ValueRange> for (f32, f32) {
    #[inline]
    fn from(range: ValueRange) -> Self {
        (range.min, range.max)
    }
}

/// Canonical Coordinate Reference System (CRS) identifier.
///
/// Unifies EPSG codes, WKT1/WKT2 strings, and PROJ4 strings into a single strongly typed
/// value that round-trips cleanly via [`fmt::Display`] and [`FromStr`].
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Crs {
    /// EPSG registry code (e.g. `4326`, `3857`, `32610`).
    Epsg(u32),
    /// OGC WKT1 or WKT2 CRS definition string.
    Wkt(String),
    /// PROJ4 parameter string (e.g. `"+proj=utm +zone=10 +datum=WGS84"`).
    Proj4(String),
}

impl Crs {
    /// WGS84 geographic CRS (`EPSG:4326`).
    pub const WGS84: Self = Self::Epsg(4326);
    /// Web Mercator projected CRS (`EPSG:3857`).
    pub const WEB_MERCATOR: Self = Self::Epsg(3857);

    /// Return the EPSG code when this CRS is [`Crs::Epsg`], or `None` otherwise.
    #[inline]
    pub const fn epsg(&self) -> Option<u32> {
        match self {
            Self::Epsg(code) => Some(*code),
            Self::Wkt(_) | Self::Proj4(_) => None,
        }
    }
}

impl fmt::Display for Crs {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Epsg(code) => write!(f, "EPSG:{code}"),
            Self::Wkt(wkt) => f.write_str(wkt),
            Self::Proj4(proj) => f.write_str(proj),
        }
    }
}

/// WKT1 and WKT2 top-level CRS keywords.
const WKT_KEYWORDS: &[&str] = &[
    "PROJCS",
    "GEOGCS",
    "GEOCCS",
    "VERT_CS",
    "COMPD_CS",
    "LOCAL_CS",
    "PROJCRS",
    "GEOGCRS",
    "GEODCRS",
    "VERTCRS",
    "COMPOUNDCRS",
    "BOUNDCRS",
    "ENGCRS",
    "PARAMETRICCRS",
    "TIMECRS",
];

fn is_wkt_crs(s: &str) -> bool {
    let trimmed = s.trim();
    if !(trimmed.ends_with(']') || trimmed.ends_with(')')) {
        return false;
    }
    let Some(open_pos) = trimmed.find(['[', '(']) else {
        return false;
    };
    let kw = trimmed[..open_pos].trim();
    WKT_KEYWORDS.iter().any(|k| kw.eq_ignore_ascii_case(k))
}

fn is_proj4_crs(s: &str) -> bool {
    let lower = s.to_ascii_lowercase();
    if lower.starts_with('+') {
        return lower.contains("proj=") || lower.contains("init=");
    }
    lower.starts_with("proj=") || lower.starts_with("init=")
}

impl FromStr for Crs {
    type Err = ParseEnumError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let trimmed = s.trim();
        if trimmed.is_empty() {
            return Err(ParseEnumError("empty CRS string".into()));
        }

        // 1. WKT1 / WKT2
        if is_wkt_crs(trimmed) {
            return Ok(Self::Wkt(trimmed.to_string()));
        }

        // 2. PROJ4 strings (check before EPSG URI/URN so `+init=epsg:4326` stays Proj4)
        if is_proj4_crs(trimmed) {
            return Ok(Self::Proj4(trimmed.to_string()));
        }

        let lower = trimmed.to_ascii_lowercase();

        // 3. OGC CRS84 aliases and URIs
        if lower == "crs84"
            || lower == "crs:84"
            || lower == "ogc:crs84"
            || lower.ends_with(":crs84")
            || lower.ends_with("/crs84")
        {
            return Ok(Self::WGS84);
        }

        // 4. Legacy Esri Web Mercator aliases
        if lower == "esri:102100" || lower == "esri:102113" {
            return Ok(Self::WEB_MERCATOR);
        }

        // 5. EPSG:<code>, OGC URNs (urn:ogc:def:crs:EPSG::4326), and OGC HTTP(S) URIs
        let digits_opt = if let Some(rest) = lower.strip_prefix("epsg:") {
            Some(rest.trim())
        } else if let Some(pos) = lower.find("epsg:") {
            lower[pos + 5..].rsplit(':').next().map(str::trim)
        } else if let Some(pos) = lower.find("/epsg/") {
            lower[pos + 6..].rsplit('/').next().map(str::trim)
        } else {
            None
        };

        if let Some(digits) = digits_opt
            && !digits.is_empty()
            && digits.bytes().all(|b| b.is_ascii_digit())
            && let Ok(code) = digits.parse::<u32>()
            && code > 0
        {
            return Ok(Self::Epsg(code));
        }

        Err(ParseEnumError(format!(
            "invalid CRS '{s}' (expected EPSG:<code>, OGC:CRS84, OGC URI, WKT, or PROJ4 string)"
        )))
    }
}

#[cfg(test)]
mod tests;
