//! Raster edge-walk bounding-box accumulation: [`EdgeBoundsAcc`] and [`walk_edge_bounds`].
//!
//! These walk the edges of a pixel grid through any `(col, row) -> Option<(x, y)>` closure,
//! such as a raster's affine geotransform followed by [`CrsModel::to_lonlat_deg_raw`], or an
//! [RPC model](crate::sensor::RpcModel). Besides the bounds they report whether every sample
//! projected (`all_ok`) and whether the walk jumped across a seam (`crosses_seam`), so the
//! caller can choose a fallback. For a box in one CRS transformed into another,
//! [`Transformer::bounds`] also samples the interior, footprint boundaries and poles.
//!
//! [`CrsModel::to_lonlat_deg_raw`]: crate::CrsModel::to_lonlat_deg_raw
//! [`Transformer::bounds`]: crate::Transformer::bounds

use crate::{GeoBounds, LonSpan, wrap_degrees};

/// Internal trait abstracting polyline walking over planar ([`EdgeBoundsAcc`]) and
/// spherical-longitude ([`GeoBoundsAcc`]) accumulators.
pub(crate) trait PolylineBoundsAcc {
    fn walk_polyline_with<I, F>(&mut self, pts: I, project: F)
    where
        I: IntoIterator<Item = (f64, f64)>,
        F: FnMut(f64, f64) -> Option<(f64, f64)>;
}

/// Bounding-box accumulator for sampling raster edges and polylines in a target CRS.
///
/// Tracks the accumulated `[min_x, min_y, max_x, max_y]` extent, whether every sampled
/// point projected to finite coordinates (`all_ok`), and whether consecutive finite samples
/// along any edge jumped by more than `jump_threshold` in `x` (`crosses_seam`, e.g. `180.0`
/// for geographic degrees or `ORIGIN_SHIFT` for Web Mercator metres).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeBoundsAcc {
    /// Minimum accumulated `x` (`+inf` until a finite point is pushed).
    pub min_x: f64,
    /// Minimum accumulated `y` (`+inf` until a finite point is pushed).
    pub min_y: f64,
    /// Maximum accumulated `x` (`-inf` until a finite point is pushed).
    pub max_x: f64,
    /// Maximum accumulated `y` (`-inf` until a finite point is pushed).
    pub max_y: f64,
    /// `true` while every pushed point was `Some` with finite coordinates.
    pub all_ok: bool,
    /// `true` once consecutive finite edge samples jumped in `x` by more than the jump threshold.
    pub crosses_seam: bool,
    jump_threshold: f64,
}

impl EdgeBoundsAcc {
    /// Create an empty accumulator. `jump_threshold` is the `x` distance (in target CRS units)
    /// between consecutive edge samples above which `crosses_seam` is set.
    #[inline]
    pub fn new(jump_threshold: f64) -> Self {
        Self {
            min_x: f64::INFINITY,
            min_y: f64::INFINITY,
            max_x: f64::NEG_INFINITY,
            max_y: f64::NEG_INFINITY,
            all_ok: true,
            crosses_seam: false,
            jump_threshold,
        }
    }

    /// Returns `true` when all four accumulated bounds are finite (at least one finite point was pushed).
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.min_x.is_finite()
            && self.min_y.is_finite()
            && self.max_x.is_finite()
            && self.max_y.is_finite()
    }

    /// Accumulated bounds as `[min_x, min_y, max_x, max_y]` in target CRS units.
    #[inline]
    pub fn bounds(&self) -> [f64; 4] {
        [self.min_x, self.min_y, self.max_x, self.max_y]
    }

    /// Accumulate a single projected point without seam-jump tracking.
    #[inline]
    pub fn push_point(&mut self, pt: Option<(f64, f64)>) {
        if let Some((x, y)) = pt
            && x.is_finite()
            && y.is_finite()
        {
            self.min_x = self.min_x.min(x);
            self.max_x = self.max_x.max(x);
            self.min_y = self.min_y.min(y);
            self.max_y = self.max_y.max(y);
        } else {
            self.all_ok = false;
        }
    }

    /// Walk a sequence of `(col, row)` points, resetting seam-jump tracking at the start of the
    /// sequence and flagging `crosses_seam` whenever consecutive finite `x` samples jump by more
    /// than `jump_threshold`.
    #[inline]
    pub fn walk_polyline<I, F>(&mut self, pts: I, mut project: F)
    where
        I: IntoIterator<Item = (f64, f64)>,
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        let mut prev_x: Option<f64> = None;
        for (col, row) in pts {
            if let Some((x, y)) = project(col, row)
                && x.is_finite()
                && y.is_finite()
            {
                if let Some(px) = prev_x
                    && (x - px).abs() > self.jump_threshold
                {
                    self.crosses_seam = true;
                }
                prev_x = Some(x);
                self.min_x = self.min_x.min(x);
                self.max_x = self.max_x.max(x);
                self.min_y = self.min_y.min(y);
                self.max_y = self.max_y.max(y);
            } else {
                self.all_ok = false;
            }
        }
    }

    /// Walk all four edges of `[0..width] × [0..height]` with `steps` segments per edge
    /// (clamped to at least 1 segment so all four corners are always sampled).
    pub fn walk_edges<F>(&mut self, width: f64, height: f64, steps: usize, mut project: F)
    where
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        let steps = steps.max(1);
        let denom = steps as f64;
        for edge in 0..4 {
            self.walk_polyline(
                (0..=steps).map(|i| {
                    let t = (i as f64) / denom;
                    match edge {
                        0 => (t * width, 0.0),
                        1 => (t * width, height),
                        2 => (0.0, t * height),
                        _ => (width, t * height),
                    }
                }),
                &mut project,
            );
        }
    }
}

/// Walk all four edges of a `[0..width] × [0..height]` raster with `steps` segments per edge,
/// projecting each sample via `project` and flagging `x` jumps exceeding `jump_threshold`.
///
/// # Examples
///
/// A raster whose west edge sits at 170°E and which spans 20° of longitude, with
/// longitudes wrapped into `[-180, 180]`:
///
/// ```
/// use pure_proj::edge_bounds::walk_edge_bounds;
///
/// let pixel_to_lonlat = |col: f64, row: f64| {
///     let lon = 170.0 + 0.25 * col;
///     let lat = 45.0 - 0.25 * row;
///     Some((if lon > 180.0 { lon - 360.0 } else { lon }, lat))
/// };
/// let acc = walk_edge_bounds(80.0, 40.0, 16, 180.0, pixel_to_lonlat);
/// assert!(acc.all_ok && acc.is_valid());
/// // The walk stepped from 180° to -178.75°, so the planar bounds are not the footprint.
/// assert!(acc.crosses_seam);
/// assert_eq!(acc.bounds(), [-178.75, 35.0, 180.0, 45.0]);
/// ```
pub fn walk_edge_bounds<F>(
    width: f64,
    height: f64,
    steps: usize,
    jump_threshold: f64,
    project: F,
) -> EdgeBoundsAcc
where
    F: FnMut(f64, f64) -> Option<(f64, f64)>,
{
    let mut acc = EdgeBoundsAcc::new(jump_threshold);
    acc.walk_edges(width, height, steps, project);
    acc
}

impl PolylineBoundsAcc for EdgeBoundsAcc {
    #[inline]
    fn walk_polyline_with<I, F>(&mut self, pts: I, project: F)
    where
        I: IntoIterator<Item = (f64, f64)>,
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        self.walk_polyline(pts, project);
    }
}

/// Spherical-longitude bounding accumulator for WGS84 `(lon, lat)` footprints.
///
/// Unwraps consecutive finite samples along each walked polyline by shortest signed
/// longitude step before converting each contiguous run into a [`LonSpan`], then combines
/// all runs and pushed points via [`LonSpan::enclosing`]. This preserves narrow
/// antimeridian-crossing spans (e.g. `170°E..170°W`) instead of collapsing them to the
/// 340° complement or expanding to the full globe.
pub(crate) struct GeoBoundsAcc {
    lon_spans: Vec<LonSpan>,
    south: f64,
    north: f64,
}

impl GeoBoundsAcc {
    #[inline]
    pub(crate) fn new() -> Self {
        Self {
            lon_spans: Vec::new(),
            south: f64::INFINITY,
            north: f64::NEG_INFINITY,
        }
    }

    #[inline]
    pub(crate) fn is_valid(&self) -> bool {
        !self.lon_spans.is_empty() && self.south.is_finite() && self.north.is_finite()
    }

    #[inline]
    pub(crate) fn push_point(&mut self, pt: Option<(f64, f64)>) {
        if let Some((lon, lat)) = pt
            && lon.is_finite()
            && lat.is_finite()
        {
            if let Some(span) = LonSpan::from_west_east(lon, lon) {
                self.lon_spans.push(span);
            }
            self.south = self.south.min(lat);
            self.north = self.north.max(lat);
        }
    }

    #[inline]
    pub(crate) fn force_globe_lon(&mut self) {
        self.lon_spans.push(LonSpan::GLOBE);
    }

    #[inline]
    pub(crate) fn include_lat(&mut self, lat: f64) {
        if lat.is_finite() {
            self.south = self.south.min(lat);
            self.north = self.north.max(lat);
        }
    }

    pub(crate) fn walk_polyline<I, F>(&mut self, pts: I, mut project: F)
    where
        I: IntoIterator<Item = (f64, f64)>,
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        let mut run: Option<(f64, f64, f64)> = None;
        for (col, row) in pts {
            if let Some((lon, lat)) = project(col, row)
                && lon.is_finite()
                && lat.is_finite()
            {
                self.south = self.south.min(lat);
                self.north = self.north.max(lat);
                run = Some(match run {
                    None => (lon, lon, lon),
                    Some((prev, lo, hi)) => {
                        let cur = prev + wrap_degrees(lon - prev);
                        (cur, lo.min(cur), hi.max(cur))
                    }
                });
            } else if let Some((_, lo, hi)) = run.take()
                && let Some(span) = LonSpan::from_west_east(lo, hi)
            {
                self.lon_spans.push(span);
            }
        }
        if let Some((_, lo, hi)) = run
            && let Some(span) = LonSpan::from_west_east(lo, hi)
        {
            self.lon_spans.push(span);
        }
    }

    pub(crate) fn walk_edges<F>(&mut self, width: f64, height: f64, steps: usize, mut project: F)
    where
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        let steps = steps.max(1);
        let denom = steps as f64;
        for edge in 0..4 {
            self.walk_polyline(
                (0..=steps).map(|i| {
                    let t = (i as f64) / denom;
                    match edge {
                        0 => (t * width, 0.0),
                        1 => (t * width, height),
                        2 => (0.0, t * height),
                        _ => (width, t * height),
                    }
                }),
                &mut project,
            );
        }
    }

    pub(crate) fn finish(self) -> Option<GeoBounds> {
        let lon = LonSpan::enclosing(self.lon_spans)?;
        (self.south.is_finite() && self.north.is_finite()).then_some(GeoBounds {
            lon,
            south: self.south.min(self.north),
            north: self.north.max(self.south),
        })
    }
}

impl PolylineBoundsAcc for GeoBoundsAcc {
    #[inline]
    fn walk_polyline_with<I, F>(&mut self, pts: I, project: F)
    where
        I: IntoIterator<Item = (f64, f64)>,
        F: FnMut(f64, f64) -> Option<(f64, f64)>,
    {
        self.walk_polyline(pts, project);
    }
}

#[cfg(test)]
mod tests;
