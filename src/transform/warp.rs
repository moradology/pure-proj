//! [`Warp`]: per-row output-pixel → source-pixel coordinate generation for raster reprojection.

use crate::{Affine2D, Bounds, CrsModel, LonDomain, Transformer};

/// A prepared output-grid → source-grid mapping, created by [`Warp::new`].
///
/// Owns everything it needs (no borrowed lifetime), so it can be stored, returned, or sent to
/// worker threads freely.
///
/// Holds the inverted source affine (and, for same-CRS transformers without a latitude axis, the
/// fully composed output-pixel → source-pixel affine) so [`Warp::row`] does no per-row setup.
#[derive(Debug, Clone)]
pub struct Warp {
    /// Backward mapper: output CRS → source CRS.
    tr: Transformer<CrsModel, CrsModel>,
    out: Affine2D,
    src_inv: Affine2D,
    /// `src_inv ∘ out`; set only when the CRS transform is the identity and needs no domain check.
    composed: Option<Affine2D>,
    src_affine: Affine2D,
    /// Longitude wrapping applied to transformed coordinates; `Unwrapped` by default.
    lon_domain: LonDomain,
    overview: Option<([u32; 2], [u32; 2])>,
    periodic: Option<(f64, f64)>,
}

impl Warp {
    /// Prepare a warp from a source raster to an output (destination) grid.
    ///
    /// Arguments read in natural order: `src_crs` / `src_affine` describe the source raster
    /// (pixel → CRS coordinates), `dst_crs` / `dst_affine` describe the output grid. The
    /// backward `dst -> src` mapping is built internally.
    ///
    /// For geographic grids, call [`Self::with_source_width`] to enable longitude
    /// wrapping. The affine alone cannot distinguish a regional grid starting
    /// at Greenwich from a global 0..360° grid. Without a width, longitudes
    /// pass through to the inverse affine unchanged.
    ///
    /// Returns `None` when `src_affine` cannot be inverted ([`Affine2D::invert`]).
    ///
    /// # Example
    ///
    /// ```
    /// use pure_proj::{Affine2D, CrsModel, Warp};
    ///
    /// // Source: a 1° WGS84 grid. Output: 4 px wide Web Mercator row.
    /// let src_affine = Affine2D::from_gdal([-180.0, 1.0, 0.0, 90.0, 0.0, -1.0]);
    /// let dst_affine = Affine2D::from_gdal([0.0, 111_319.49, 0.0, 0.0, 0.0, -111_319.49]);
    /// let warp = Warp::new(&CrsModel::WGS84, &src_affine, &CrsModel::WEB_MERCATOR, &dst_affine)
    ///     .unwrap();
    /// let (mut c, mut r) = ([0.0; 4], [0.0; 4]);
    /// assert_eq!(warp.row(0, &mut c, &mut r), 4);
    /// assert!((c[0] - 180.5).abs() < 1e-3);
    /// ```
    #[must_use]
    pub fn new(
        src_crs: &CrsModel,
        src_affine: &Affine2D,
        dst_crs: &CrsModel,
        dst_affine: &Affine2D,
    ) -> Option<Self> {
        let src_inv = src_affine.invert()?;
        let out = dst_affine;
        let tr = Transformer::new(dst_crs.clone(), src_crs.clone());
        let composed = (tr.identity && !tr.src.has_latitude_axis()).then(|| {
            let (i, o) = (&src_inv, out);
            Affine2D {
                a: i.a * o.a + i.b * o.d,
                b: i.a * o.b + i.b * o.e,
                c: i.a * o.c + i.b * o.f + i.c,
                d: i.d * o.a + i.e * o.d,
                e: i.d * o.b + i.e * o.e,
                f: i.d * o.c + i.e * o.f + i.f,
            }
        });
        Some(Self {
            tr,
            out: *out,
            src_inv,
            composed,
            src_affine: *src_affine,
            lon_domain: LonDomain::Unwrapped,
            overview: None,
            periodic: None,
        })
    }

    /// Wrap transformed longitudes into the source raster's longitude domain (e.g. a `0..360`
    /// global grid) before mapping to source pixels, so western-hemisphere output pixels land
    /// in the source's eastern columns instead of negative ones.
    ///
    /// `src_width` is the source raster width in pixels. Has no effect unless the source CRS
    /// is geographic (or rotated-pole) and its extent needs wrapping ([`LonDomain`]).
    ///
    /// # Example
    ///
    /// ```
    /// use pure_proj::{Affine2D, CrsModel, Warp};
    ///
    /// let src = Affine2D::from_gdal([0.0, 0.25, 0.0, 90.0, 0.0, -0.25]); // 0..360
    /// let dst = Affine2D::from_gdal([-1_000_000.0, 1000.0, 0.0, 0.0, 0.0, -1000.0]);
    /// let warp = Warp::new(&CrsModel::WGS84, &src, &CrsModel::WEB_MERCATOR, &dst)
    ///     .unwrap()
    ///     .with_source_width(1440);
    /// let (mut c, mut r) = ([0.0; 1], [0.0; 1]);
    /// let _ = warp.row(0, &mut c, &mut r);
    /// assert!(c[0] > 1400.0);
    /// ```
    #[must_use]
    pub fn with_source_width(mut self, src_width: u32) -> Self {
        self.lon_domain = self
            .tr
            .destination()
            .lon_domain(&self.src_affine, src_width);
        self
    }

    /// Use a reduced source level. Pass the **base** pixel-edge affine to
    /// [`Self::new`], and sizes in [width, height] order. Both axes must
    /// be nonempty and no larger than the base. Equal sizes are allowed.
    /// Invert in base pixels before scaling to preserve the half-open far
    /// edges even when the decimation factor is not representable.
    /// Any longitude wrapping is also defined against the base grid.
    #[must_use]
    pub fn with_source_overview(mut self, base: [u32; 2], level: [u32; 2]) -> Option<Self> {
        if (0..2).any(|i| level[i] == 0 || level[i] > base[i]) {
            return None;
        }
        self.overview = Some((base, level));
        self.composed = None;
        Some(self)
    }

    /// Choose the world copy nearest the base raster center before inversion,
    /// retaining x on half-world ties. Supports geographic degrees and Web
    /// Mercator metres, including rotated affines and regional seam crossings.
    /// Returns None for other CRSs, empty sizes or a nonfinite center.
    /// Takes precedence over [`Self::with_source_width`].
    #[must_use]
    pub fn with_periodic_source(mut self, base: [u32; 2]) -> Option<Self> {
        let crs = self.tr.destination();
        let period = if crs.is_geographic() {
            360.
        } else if crs.is_web_mercator() {
            2. * crate::tiles::ORIGIN_SHIFT
        } else {
            return None;
        };
        let center = self
            .src_affine
            .forward(base[0] as f64 * 0.5, base[1] as f64 * 0.5)
            .0;
        if base.contains(&0) || !center.is_finite() {
            return None;
        }
        self.periodic = Some((center, period));
        self.composed = None;
        Some(self)
    }

    #[inline]
    fn source_pixel(&self, x: f64, y: f64) -> (f64, f64) {
        let x = if let Some((center, period)) = self.periodic {
            let half = period * 0.5;
            if (center - x).abs() <= half {
                x
            } else {
                // Reduce both operands before subtracting to retain the local offset.
                let delta = (x % period - center % period) % period;
                let offset = if delta.abs() == half {
                    // Beyond the first world, round the world count away from zero.
                    half.copysign(center - x)
                } else if delta > half {
                    delta - period
                } else if delta < -half {
                    delta + period
                } else {
                    delta
                };
                center + offset
            }
        } else {
            self.lon_domain.wrap(x)
        };
        if self.overview.is_none() && self.periodic.is_none() {
            return self.src_inv.forward(x, y);
        }
        let a = self.src_affine;
        let (dx, dy) = (x - a.c, y - a.f);
        let (u, v) = if a.b == 0.0 && a.d == 0.0 {
            (dx / a.a, dy / a.e)
        } else {
            let det = a.a * a.e - a.b * a.d;
            ((a.e * dx - a.b * dy) / det, (a.a * dy - a.d * dx) / det)
        };
        match self.overview {
            Some((base, level)) => (rescale(u, base[0], level[0]), rescale(v, base[1], level[1])),
            None => (u, v),
        }
    }

    /// Exact [`Self::row_from`] extrema over finite pairs in an output rectangle.
    /// No clipping or rounding. Returns None for an empty, overflowing or
    /// entirely invalid rectangle. Uses constant stack space and no UV output.
    #[must_use]
    pub fn source_bounds_for_rect(
        &self,
        col_start: usize,
        row_start: usize,
        cols: usize,
        rows: usize,
    ) -> Option<Bounds> {
        self.reduce_rect(col_start, row_start, cols, rows, |_| true)
    }

    /// Like [`Self::source_bounds_for_rect`], discarding pairs outside the
    /// half-open source level before reduction. Floor minima and add one to
    /// floored maxima for the half-open window of owning texels.
    #[must_use]
    pub fn source_bounds_in_grid(
        &self,
        col_start: usize,
        row_start: usize,
        cols: usize,
        rows: usize,
        size: [u32; 2],
    ) -> Option<Bounds> {
        self.reduce_rect(col_start, row_start, cols, rows, |(u, v)| {
            (0.0..size[0] as f64).contains(&u) && (0.0..size[1] as f64).contains(&v)
        })
    }

    fn reduce_rect(
        &self,
        x: usize,
        y: usize,
        w: usize,
        h: usize,
        keep: impl Fn((f64, f64)) -> bool,
    ) -> Option<Bounds> {
        x.checked_add(w)?;
        if w == 0 {
            return None;
        }
        let mut b = Bounds::new(
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        );
        for row in y..y.checked_add(h)? {
            self.visit_row(row, x, w, |_, u, v| {
                if u.is_finite() && keep((u, v)) {
                    b.min_x = b.min_x.min(u);
                    b.max_x = b.max_x.max(u);
                    b.min_y = b.min_y.min(v);
                    b.max_y = b.max_y.max(v);
                }
            });
        }
        b.is_finite().then_some(b)
    }

    /// Write the source-grid pixel coordinates `(col, row)` of every output pixel center in
    /// output row `row` into `cols` / `rows`.
    ///
    /// Equivalent to [`Self::row_from`]`(row as usize, 0, cols, rows)`. Output pixel `i` has
    /// center `(i + 0.5, row + 0.5)`; results use the same pixel-corner convention (`(0.0, 0.0)`
    /// is the upper-left corner of source pixel `(0, 0)`). Pixels whose center fails the CRS
    /// transform, or whose source coordinate is non-finite, become `(NaN, NaN)`. Returns the
    /// number of valid pixels. Processes `cols.len().min(rows.len())` pixels and leaves any
    /// trailing elements of the longer slice untouched. No allocation.
    ///
    /// Source coordinates are not clipped to the source raster; the caller bounds-checks.
    #[must_use]
    pub fn row(&self, row: u32, cols: &mut [f64], rows: &mut [f64]) -> usize {
        self.row_from(row as usize, 0, cols, rows)
    }

    /// Write the source-grid pixel coordinates `(col, row)` of output pixel centers in output row
    /// `row`, starting at output column `col_start`, into `cols` / `rows`.
    /// Global columns exceeding `usize::MAX` become `(NaN, NaN)`.
    ///
    /// Output pixel `i` has global center `(col_start + i + 0.5, row + 0.5)` evaluated directly
    /// against the unshifted output affine (and, on the same-CRS composed-affine fast path,
    /// against the composed affine), so patched calls are bit-identical to slicing a full-row
    /// [`Self::row`] call. Results use the same pixel-corner convention (`(0.0, 0.0)` is the
    /// upper-left corner of source pixel `(0, 0)`). Pixels whose center fails the CRS transform,
    /// or whose source coordinate is non-finite, become `(NaN, NaN)`. Returns the number of valid
    /// pixels. Processes `cols.len().min(rows.len())` pixels and leaves any trailing elements of
    /// the longer slice untouched. No allocation.
    ///
    /// Source coordinates are not clipped to the source raster; the caller bounds-checks.
    #[must_use]
    pub fn row_from(
        &self,
        row: usize,
        col_start: usize,
        cols: &mut [f64],
        rows: &mut [f64],
    ) -> usize {
        let n = cols.len().min(rows.len());
        // Include usize::MAX itself, then invalidate the unrepresentable suffix.
        let len = n.min((usize::MAX - col_start).saturating_add(1));
        cols[len..n].fill(f64::NAN);
        rows[len..n].fill(f64::NAN);
        self.visit_row(row, col_start, len, |i, u, v| {
            cols[i] = u;
            rows[i] = v;
        })
    }

    fn visit_row(
        &self,
        row: usize,
        col_start: usize,
        n: usize,
        mut emit: impl FnMut(usize, f64, f64),
    ) -> usize {
        let m = self.composed.as_ref().unwrap_or(&self.out);
        let y = row as f64 + 0.5;
        let (bx, by) = (m.b * y + m.c, m.e * y + m.f);
        let center = |col: usize| {
            let x = col as f64 + 0.5;
            (m.a * x + bx, m.d * x + by)
        };
        let mut ok = 0;
        let mut record = |i, (u, v): (f64, f64)| {
            if u.is_finite() && v.is_finite() {
                ok += 1;
                emit(i, u, v)
            } else {
                emit(i, f64::NAN, f64::NAN)
            }
        };
        if self.composed.is_some() {
            for i in 0..n {
                record(i, center(col_start + i));
            }
        } else if self.tr.identity {
            let check_lat = self.tr.source().has_latitude_axis();
            for i in 0..n {
                let (x, y) = center(col_start + i);
                if check_lat && y.abs() > 90. {
                    record(i, (f64::NAN, f64::NAN));
                } else {
                    record(i, self.source_pixel(x, y));
                }
            }
        } else {
            // Only CRS inputs need scratch. Consume source pixels directly.
            const N: usize = super::batch::CHUNK;
            let (mut xs, mut ys) = ([0.; N], [0.; N]);
            // Some kernels fall back to scalar math for a whole chunk.
            // Keep that decision independent of patch boundaries.
            let mut start = 0;
            while start < n {
                let col = col_start + start;
                let skip = col % N;
                let len = (n - start).min(N - skip);
                for i in 0..N {
                    (xs[i], ys[i]) = center(col - skip + i);
                }
                let _ = self.tr.points_soa(&mut xs, &mut ys);
                for i in 0..len {
                    record(start + i, self.source_pixel(xs[skip + i], ys[skip + i]));
                }
                start += len;
            }
        }
        ok
    }
}

fn rescale(value: f64, base: u32, level: u32) -> f64 {
    if base == level {
        return value;
    }
    let (base, level) = (base as f64, level as f64);
    if value == base {
        return level;
    }
    let scaled = value * level / base;
    if value < base && scaled == level {
        level.next_down()
    } else {
        scaled
    }
}
