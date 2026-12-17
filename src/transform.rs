//! [`Transformer`]: checked point, bulk, and bounding-box transforms between two [`CrsModel`]s.

mod batch;
mod envelope;
mod warp;

pub use warp::Warp;

use std::borrow::Borrow;

use crate::crs::Projection;
use crate::edge_bounds::{EdgeBoundsAcc, walk_edge_bounds};
use crate::tiles::ORIGIN_SHIFT;
use crate::{Bounds, CrsError, CrsModel, TransformError};

// Search one finite edge bracket. Keep both coordinates of each actual
// projection, never an interpolated value or a point across an invalid gap.
fn refine_extremum(
    mut lo: f64,
    mut hi: f64,
    score: impl Fn((f64, f64)) -> f64,
    sample: impl Fn(f64) -> Option<(f64, f64)>,
    acc: &mut EdgeBoundsAcc,
) {
    const R: f64 = 0.6180339887498949;
    let mut evaluate = |t| {
        let p = sample(t)?;
        acc.push_point(Some(p));
        Some(score(p))
    };
    let mut a = hi - R * (hi - lo);
    let mut b = lo + R * (hi - lo);
    let (Some(mut fa), Some(mut fb)) = (evaluate(a), evaluate(b)) else {
        return;
    };
    // Golden section reuses one projection per step.
    for _ in 0..32 {
        if fa < fb {
            lo = a;
            (a, fa) = (b, fb);
            b = lo + R * (hi - lo);
            let Some(v) = evaluate(b) else { return };
            fb = v;
        } else {
            hi = b;
            (b, fb) = (a, fa);
            a = hi - R * (hi - lo);
            let Some(v) = evaluate(a) else { return };
            fa = v;
        }
    }
}

/// A transform from one [`CrsModel`] into another, created by [`CrsModel::transformer_to`],
/// [`Transformer::new`], or [`Transformer::from_epsg`].
///
/// Generic over any `S: Borrow<CrsModel>` and `D: Borrow<CrsModel>` (defaulting to owned
/// [`CrsModel`]), so a `Transformer` can either borrow models (`Transformer<&CrsModel, &CrsModel>`)
/// or own them (`Transformer`, e.g. from [`Transformer::from_epsg`]).
///
/// Coordinates are in each CRS's native units: degrees for geographic and rotated-pole CRSs,
/// the CRS linear unit for projected ones, always in `(x, y)` / `(lon, lat)` order. Whether the
/// two CRSs are identical is decided once, at construction.
///
/// # Examples
///
/// ```
/// use pure_proj::Transformer;
///
/// let to_utm = Transformer::from_epsg(4326, 32632)?;
/// let (x, y) = to_utm.point(9.0, 45.0)?;
/// assert!((x - 500_000.0).abs() < 1e-6);
/// let (lon, lat) = to_utm.inverse().point(x, y)?;
/// assert!((lon - 9.0).abs() < 1e-9 && (lat - 45.0).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct Transformer<S = CrsModel, D = CrsModel> {
    src: S,
    dst: D,
    identity: bool,
    same_datum: bool,
}

impl<S1, D1, S2, D2> PartialEq<Transformer<S2, D2>> for Transformer<S1, D1>
where
    S1: Borrow<CrsModel>,
    D1: Borrow<CrsModel>,
    S2: Borrow<CrsModel>,
    D2: Borrow<CrsModel>,
{
    fn eq(&self, other: &Transformer<S2, D2>) -> bool {
        self.src.borrow() == other.src.borrow() && self.dst.borrow() == other.dst.borrow()
    }
}

impl Transformer<CrsModel, CrsModel> {
    /// Construct an owned [`Transformer`] directly from source and destination EPSG codes.
    ///
    /// # Errors
    ///
    /// [`CrsError::UnsupportedEpsg`] when either EPSG code is not in the built-in tables.
    pub fn from_epsg(src: u32, dst: u32) -> Result<Self, CrsError> {
        let src = CrsModel::from_epsg(src)?;
        let dst = CrsModel::from_epsg(dst)?;
        Ok(Self::new(src, dst))
    }
}

impl<S: Borrow<CrsModel>, D: Borrow<CrsModel>> Transformer<S, D> {
    /// A transformer from `src` into `dst`.
    #[inline]
    pub fn new(src: S, dst: D) -> Self {
        let same_datum = src.borrow().same_datum_as(dst.borrow());
        let identity = src.borrow().same_transform_as(dst.borrow());
        Self {
            src,
            dst,
            identity,
            same_datum,
        }
    }

    /// Borrowed view used to dispatch into the monomorphic batch engine without duplicating code
    /// per ownership wrapper.
    #[inline(always)]
    fn as_borrowed(&self) -> Transformer<&CrsModel, &CrsModel> {
        Transformer {
            src: self.src.borrow(),
            dst: self.dst.borrow(),
            identity: self.identity,
            same_datum: self.same_datum,
        }
    }

    /// The source CRS.
    #[inline]
    pub fn source(&self) -> &CrsModel {
        self.src.borrow()
    }

    /// The destination CRS.
    #[inline]
    pub fn destination(&self) -> &CrsModel {
        self.dst.borrow()
    }

    /// The transformer in the opposite direction.
    #[inline]
    pub fn inverse(&self) -> Transformer<D, S>
    where
        S: Clone,
        D: Clone,
    {
        Transformer {
            src: self.dst.clone(),
            dst: self.src.clone(),
            identity: self.identity,
            same_datum: self.same_datum,
        }
    }

    /// Transform one point.
    ///
    /// - Non-finite input fails with [`TransformError::NonFiniteInput`].
    /// - A geographic or rotated-pole source requires latitude in `[-90°, +90°]`; this is checked before the
    ///   identity fast path, so `95°` fails even for `EPSG:4326 -> EPSG:4326`.
    /// - A Web Mercator destination uses the unclamped spherical formula on `(-90°, +90°)`
    ///   (no `±85.05°` tile cap); the poles fail with
    ///   [`TransformError::OutsideDestinationDomain`].
    ///
    /// # Errors
    ///
    /// The [`TransformError`] describing why the point has no position in the destination.
    #[inline]
    pub fn point(&self, x: f64, y: f64) -> Result<(f64, f64), TransformError> {
        let src = self.src.borrow();
        let dst = self.dst.borrow();
        if !x.is_finite() || !y.is_finite() {
            return Err(TransformError::NonFiniteInput);
        }
        if src.has_latitude_axis() && !(-90.0..=90.0).contains(&y) {
            return Err(TransformError::LatitudeOutOfRange);
        }
        if self.identity {
            return Ok((x, y));
        }
        if self.same_datum {
            let (lon, lat) = src.to_local_lonlat_deg_checked(x, y)?;
            if !(-90.0..=90.0).contains(&lat) {
                return Err(TransformError::LatitudeOutOfRange);
            }
            return dst.local_lonlat_deg_to_crs_checked(lon, lat);
        }
        let (lon, lat) = src.to_lonlat_deg_checked(x, y)?;
        if !(-90.0..=90.0).contains(&lat) {
            return Err(TransformError::LatitudeOutOfRange);
        }
        dst.lonlat_deg_to_crs_checked(lon, lat)
    }

    /// Transform `xy` in place. Points that fail become `[NaN, NaN]`; returns how many succeeded.
    ///
    /// Hoists projection, datum, unit, and identity dispatch outside the loop and performs no heap
    /// allocations. Every point matches [`Self::point`] on valid inputs, non-finite inputs, and
    /// domain/pole rejections.
    #[inline]
    #[must_use]
    pub fn points(&self, xy: &mut [[f64; 2]]) -> usize {
        batch::transform_points_aos(&self.as_borrowed(), xy)
    }

    /// Transform Structure-of-Arrays coordinate slices `xs` and `ys` in place.
    ///
    /// Processes `xs.len().min(ys.len())` coordinate pairs `(xs[i], ys[i])` without panicking on
    /// mismatched lengths (leaving any trailing elements in the longer slice untouched). Points
    /// that fail become `(NaN, NaN)`; returns how many succeeded.
    ///
    /// Hoists projection, datum, unit, and identity dispatch outside the loop and performs no heap
    /// allocations. Every point matches [`Self::point`] on valid inputs, non-finite inputs, and
    /// domain/pole rejections.
    ///
    /// # Example
    ///
    /// ```
    /// use pure_proj::CrsModel;
    ///
    /// let (wgs, merc) = (CrsModel::WGS84, CrsModel::WEB_MERCATOR);
    /// let tr = wgs.transformer_to(&merc);
    /// let mut xs = [0.0, 0.0, 10.0];
    /// let mut ys = [0.0, 90.0, 10.0];
    /// assert_eq!(tr.points_soa(&mut xs, &mut ys), 2);
    /// assert_eq!((xs[0], ys[0]), (0.0, 0.0));
    /// assert!(xs[1].is_nan() && ys[1].is_nan());
    /// assert!(xs[2] > 0.0 && ys[2] > 0.0);
    /// ```
    #[inline]
    #[must_use]
    pub fn points_soa(&self, xs: &mut [f64], ys: &mut [f64]) -> usize {
        batch::transform_points_soa(&self.as_borrowed(), xs, ys)
    }

    /// Transform an axis-aligned box (corners in either order) by sampling its four edges,
    /// projection footprint boundaries, and enclosed poles, plus an 8×8 interior grid.
    ///
    /// Pass a [Bounds] or an array in `[x0, y0, x1, y1]` order.
    ///
    /// For Web Mercator at an enclosed pole the true extent is unbounded; the finite estimate
    /// reaches at least the tile-matrix edge.
    ///
    /// # Errors
    ///
    /// [`TransformError::NonFiniteInput`], [`TransformError::LatitudeOutOfRange`] for a
    /// geographic box entirely beyond a pole, or [`TransformError::NoFiniteSamples`].
    pub fn bounds(&self, bbox: impl Into<Bounds>) -> Result<Bounds, TransformError> {
        let bbox = bbox.into();
        let (src, dst) = (self.src.borrow(), self.dst.borrow());
        let Bounds {
            min_x: raw_x0,
            min_y: raw_y0,
            max_x: raw_x1,
            max_y: raw_y1,
        } = bbox;
        if !bbox.is_finite() {
            return Err(TransformError::NonFiniteInput);
        }
        let (x0, x1) = if raw_x0 <= raw_x1 {
            (raw_x0, raw_x1)
        } else {
            (raw_x1, raw_x0)
        };
        let (y0, y1) = if raw_y0 <= raw_y1 {
            (raw_y0, raw_y1)
        } else {
            (raw_y1, raw_y0)
        };
        if src.has_latitude_axis() && (y1 < -90.0 || y0 > 90.0) {
            return Err(TransformError::LatitudeOutOfRange);
        }
        if self.identity {
            return Ok(Bounds::new(x0, y0, x1, y1));
        }

        let steps = if matches!(src.projection(), Projection::Geostationary(_)) {
            32
        } else {
            16
        };
        let jump_threshold = if dst.has_latitude_axis() {
            180.0
        } else if dst.is_web_mercator() {
            ORIGIN_SHIFT
        } else {
            f64::INFINITY
        };

        let w = x1 - x0;
        let h = y1 - y0;
        let mut acc = walk_edge_bounds(w, h, steps, jump_threshold, |dx, dy| {
            self.point(x0 + dx, y0 + dy).ok()
        });

        // Intersect the box edges and the two symmetry axes with the source footprint.
        // A full disk can have no valid edge samples; a narrow strip can miss every knot.
        let project = |x, y| self.point(x, y).ok();
        src.sample_lobe_bounds(&mut acc, [x0, y0, x1, y1], project);

        // The nearest point to the pole can lie between edge samples.
        if let Some((px, py, _)) = src.projection().polar_origin() {
            acc.push_point(project(px.clamp(x0, x1), py.clamp(y0, y1)));
        }

        // Polar parallels are circular arcs with extrema a quarter turn apart.
        if src.is_geographic()
            && let Some((_, _, lon0)) = dst.projection().polar_origin()
        {
            for quadrant in 0..4 {
                let lon = lon0.to_degrees() + f64::from(quadrant) * 90.0;
                if (lon - x0).rem_euclid(360.0) <= w {
                    acc.push_point(project(lon, y0));
                    acc.push_point(project(lon, y1));
                }
            }
        }

        let cut_origin = match dst.projection() {
            Projection::Mollweide(p) => Some((p.lon0, p.false_easting)),
            Projection::Sinusoidal(p) => Some((p.lon0, p.false_easting)),
            Projection::EqualEarth(p) => Some((p.lon0, p.false_easting)),
            Projection::CylindricalEqualArea(p) => Some((p.lon0, p.false_easting)),
            Projection::Equirectangular(p) => Some((p.lon0, p.false_easting)),
            Projection::Mercator(p) => Some((p.lon0, p.false_easting)),
            Projection::WorldMercator | Projection::WebMercator => Some((0.0, 0.0)),
            _ => None,
        };
        // Cylindrical projections have constant width. Pseudocylindrical
        // projections are widest on the parallel nearest the equator.
        if src.is_geographic()
            && self.same_datum
            && let Some((lon0, fe)) = cut_origin
        {
            let lat = 0.0_f64.clamp(y0, y1);
            acc.push_point(project(x0, lat));
            acc.push_point(project(x1, lat));
            // Use both exact one-sided limits at the first cut in the interval.
            // Sampling at cut ± epsilon would still miss points closer to it.
            let seam = lon0.to_degrees() + 180.0;
            let cut = x0 + (seam - x0).rem_euclid(360.0);
            if cut <= x1
                && let Some((x, y)) = dst.projection().forward_deg_checked(seam, lat)
            {
                let radius = (x - fe).abs();
                if cut < x1 {
                    acc.push_point(Some((fe - radius, y)));
                }
                if cut > x0 || cut + 360.0 <= x1 {
                    acc.push_point(Some((fe + radius, y)));
                }
            }
        }

        if matches!(dst.projection(), Projection::RotatedPole(_)) {
            let back = Transformer::new(dst, src);
            for lat in [-90.0, 90.0] {
                if let Ok((x, y)) = back.point(0.0, lat)
                    && (y0..=y1).contains(&y)
                    && ((x0..=x1).contains(&x)
                        || (src.is_geographic() && (x - x0).rem_euclid(360.0) <= w))
                {
                    acc.push_point(Some((-180.0, lat)));
                    acc.push_point(Some((180.0, lat)));
                }
            }
        }

        if acc.crosses_seam {
            if dst.has_latitude_axis() {
                acc.min_x = -180.0;
                acc.max_x = 180.0;
            } else if dst.is_web_mercator() {
                acc.min_x = -ORIGIN_SHIFT;
                acc.max_x = ORIGIN_SHIFT;
            }
        }

        // Check whether North or South Pole lies inside the source bbox.
        let skip_poles = matches!(
            src.projection(),
            Projection::WebMercator
                | Projection::Geographic
                | Projection::WorldMercator
                | Projection::Mercator(_)
        );
        if !skip_poles {
            let is_line_pole = src.has_line_poles();
            for pole_lat in [90.0_f64, -90.0_f64] {
                let hit = if let Some((seg_x0, seg_x1, py)) = src.line_pole_segment(pole_lat) {
                    if py >= y0 && py <= y1 && x1 >= seg_x0 && x0 <= seg_x1 {
                        let ix0 = x0.max(seg_x0);
                        let ix1 = x1.min(seg_x1);
                        acc.push_point(self.point(ix0, py).ok());
                        acc.push_point(self.point(ix1, py).ok());
                        if ix0 < ix1 {
                            acc.push_point(self.point(0.5 * (ix0 + ix1), py).ok());
                        }
                        true
                    } else {
                        false
                    }
                } else {
                    let (px, py) = src.from_lonlat_deg_raw(0.0, pole_lat);
                    px.is_finite() && py.is_finite() && px >= x0 && px <= x1 && py >= y0 && py <= y1
                };
                if hit {
                    if dst.is_geographic() {
                        if !is_line_pole {
                            acc.min_x = -180.0;
                            acc.max_x = 180.0;
                        }
                        if pole_lat > 0.0 {
                            acc.max_y = 90.0;
                        } else {
                            acc.min_y = -90.0;
                        }
                    } else if dst.is_web_mercator() {
                        if !is_line_pole {
                            acc.min_x = -ORIGIN_SHIFT;
                            acc.max_x = ORIGIN_SHIFT;
                        }
                        if pole_lat > 0.0 {
                            acc.max_y = acc.max_y.max(ORIGIN_SHIFT);
                        } else {
                            acc.min_y = acc.min_y.min(-ORIGIN_SHIFT);
                        }
                    } else if !is_line_pole {
                        let (dx, dy) = dst.from_lonlat_deg_raw(0.0, pole_lat);
                        acc.push_point((dx.is_finite() && dy.is_finite()).then_some((dx, dy)));
                    }
                }
            }
        }

        // A geographic bbox touching or extending past a pole (`±90°`) has pole-edge and
        // out-of-range samples rejected by `Transformer::point` when targeting Web Mercator;
        // ensure the vertical extent still reaches at least the WebMercatorQuad tile edge
        // (`±ORIGIN_SHIFT`).
        if src.is_geographic() && dst.is_web_mercator() {
            if !acc.is_valid() && y0 <= -90.0 && y1 >= 90.0 {
                acc.push_point(self.point(x0, 0.0).ok());
                acc.push_point(self.point(x1, 0.0).ok());
            }
            if acc.is_valid() {
                if y1 >= 90.0 {
                    acc.max_y = acc.max_y.max(ORIGIN_SHIFT);
                }
                if y0 <= -90.0 {
                    acc.min_y = acc.min_y.min(-ORIGIN_SHIFT);
                }
            }
        }

        // Always sample an interior grid: edges alone under-cover when the image of a
        // globe-wrapping box bulges beyond its boundary (e.g. EPSG:4326 -> EPSG:3035).
        const GRID: usize = 8;
        for iy in 1..=GRID {
            for ix in 1..=GRID {
                let sx = x0 + w * (ix as f64 / (GRID + 1) as f64);
                let sy = y0 + h * (iy as f64 / (GRID + 1) as f64);
                if let Some(pt) = self.point(sx, sy).ok()
                    && pt.0.is_finite()
                    && pt.1.is_finite()
                {
                    acc.push_point(Some(pt));
                }
            }
        }

        // The interior grid can straddle the projection's domain boundary (e.g. the equator
        // near `lon0 +/- 75.6 deg` for UTM). Scan full-width lines (including the equator) and
        // full-height lines, and bisect each valid/invalid transition to the boundary.
        const SCAN: usize = 32;
        const BISECT: usize = 40;
        let valid = |x: f64, y: f64| -> Option<(f64, f64)> {
            self.point(x, y)
                .ok()
                .filter(|p| p.0.is_finite() && p.1.is_finite())
        };
        // Web Mercator's pole boundary is singular (y -> inf); it is handled above.
        let bisect_ok = !dst.is_web_mercator();
        let mut scan_line = |at: &dyn Fn(f64) -> (f64, f64), edge: bool| {
            let mut before: Option<(f64, f64)> = None;
            let mut prev: Option<(f64, Option<(f64, f64)>)> = None;
            for i in 0..=SCAN {
                let t = i as f64 / SCAN as f64;
                let (x, y) = at(t);
                let cur = valid(x, y);
                acc.push_point(cur);
                if let Some((pt, pv)) = prev
                    && pv.is_some() != cur.is_some()
                    && bisect_ok
                {
                    let (mut good, mut bad) = if pv.is_some() { (pt, t) } else { (t, pt) };
                    for _ in 0..BISECT {
                        let mid = 0.5 * (good + bad);
                        let (mx, my) = at(mid);
                        if valid(mx, my).is_some() {
                            good = mid;
                        } else {
                            bad = mid;
                        }
                    }
                    let (gx, gy) = at(good);
                    acc.push_point(valid(gx, gy));
                }
                // With a datum shift the cut can move with latitude. Bracket
                // each east-to-west jump in the transformed scan instead.
                if !self.same_datum
                    && src.is_geographic()
                    && let Some((_, fe)) = cut_origin
                    && let (Some((mut lo, Some((left, _)))), Some((right, _))) = (prev, cur)
                    && left > fe
                    && right < fe
                {
                    let mut hi = t;
                    for _ in 0..BISECT {
                        let mid = 0.5 * (lo + hi);
                        let (mx, my) = at(mid);
                        let Some(p) = valid(mx, my) else { break };
                        acc.push_point(Some(p));
                        if p.0 > fe {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                }
                // Consider every local turn, including ties between two knots.
                // A longitude jump is not a smooth X bracket. Y can still turn there.
                if edge && let (Some(a), Some((_, Some(b))), Some(c)) = (before, prev, cur) {
                    for (axis, (l, m, r)) in
                        [(a.0, b.0, c.0), (a.1, b.1, c.1)].into_iter().enumerate()
                    {
                        if axis == 0
                            && ((l - m).abs() > jump_threshold || (r - m).abs() > jump_threshold)
                        {
                            continue;
                        }
                        // A turn within half a step of a corner can leave the
                        // corner as the best knot. Check the one-sided slope
                        // of the quadratic through the first/last three knots.
                        let dl = m - l;
                        let dr = r - m;
                        let near_corner = (i == 2 && dr.abs() > 3.0 * dl.abs())
                            || (i == SCAN && dl.abs() > 3.0 * dr.abs());
                        let sign = if near_corner {
                            (dl - dr).signum()
                        } else if l < m && m >= r {
                            1.0
                        } else if l > m && m <= r {
                            -1.0
                        } else {
                            continue;
                        };
                        refine_extremum(
                            (i - 2) as f64 / SCAN as f64,
                            t,
                            |p| sign * if axis == 0 { p.0 } else { p.1 },
                            |u| {
                                let (x, y) = at(u);
                                valid(x, y)
                            },
                            &mut acc,
                        );
                    }
                }
                before = prev.and_then(|(_, p)| p);
                prev = Some((t, cur));
            }
        };
        let equator = 0.0_f64.clamp(y0, y1);
        let mut row_ys = vec![y0, y1, equator];
        let mut col_xs = vec![x0, x1];
        for i in 1..=GRID {
            let f = i as f64 / (GRID + 1) as f64;
            row_ys.push(y0 + h * f);
            col_xs.push(x0 + w * f);
        }
        for (i, &ly) in row_ys.iter().enumerate() {
            scan_line(&|t| (x0 + w * t, ly), i < 2);
        }
        for (i, &lx) in col_xs.iter().enumerate() {
            scan_line(&|t| (lx, y0 + h * t), i < 2);
        }

        if acc.is_valid() {
            let [min_x, min_y, max_x, max_y] = acc.bounds();
            Ok(Bounds::new(min_x, min_y, max_x, max_y))
        } else {
            Err(TransformError::NoFiniteSamples)
        }
    }
}

#[cfg(feature = "geo-types")]
#[cfg_attr(docsrs, doc(cfg(feature = "geo-types")))]
impl<S: Borrow<CrsModel>, D: Borrow<CrsModel>> Transformer<S, D> {
    /// Transform a [`geo_types::Coord`] (see [`Self::point`]).
    ///
    /// # Errors
    ///
    /// As [`Self::point`].
    #[inline]
    pub fn coord(&self, c: geo_types::Coord<f64>) -> Result<geo_types::Coord<f64>, TransformError> {
        self.point(c.x, c.y)
            .map(|(x, y)| geo_types::coord! { x: x, y: y })
    }

    /// Transform a slice of [`geo_types::Coord`] in place. Points that fail become `(NaN, NaN)`;
    /// returns how many succeeded.
    ///
    /// Uses the same hoisted, zero-allocation batch engine as [`Self::points`].
    ///
    /// # Examples
    ///
    /// ```
    /// use pure_proj::Transformer;
    ///
    /// let t = Transformer::from_epsg(4326, 32632)?;
    /// let mut pts = [geo_types::coord! { x: 9.0, y: 45.0 }];
    /// assert_eq!(t.coords(&mut pts), 1);
    /// assert!((pts[0].x - 500_000.0).abs() < 1e-6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn coords(&self, coords: &mut [geo_types::Coord<f64>]) -> usize {
        batch::transform_coords(&self.as_borrowed(), coords)
    }

    /// Transform a [`geo_types::Point`] (see [`Self::point`]).
    ///
    /// # Errors
    ///
    /// As [`Self::point`].
    #[inline]
    pub fn geo_point(
        &self,
        p: geo_types::Point<f64>,
    ) -> Result<geo_types::Point<f64>, TransformError> {
        self.coord(p.0).map(geo_types::Point)
    }

    /// Transform a [`geo_types::Rect`] (see [`Self::bounds`]).
    ///
    /// # Errors
    ///
    /// As [`Self::bounds`].
    pub fn rect(&self, r: geo_types::Rect<f64>) -> Result<geo_types::Rect<f64>, TransformError> {
        self.bounds(Bounds::from(r)).map(geo_types::Rect::from)
    }
}

#[cfg(test)]
mod tests;
