//! [`Warp`]: per-row output-pixel → source-pixel coordinate generation for raster reprojection.

use crate::{Affine2D, CrsModel, LonDomain, Transformer};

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
        let (cols, rows) = (&mut cols[..n], &mut rows[..n]);
        let y_c = row as f64 + 0.5;
        if let Some(m) = &self.composed {
            let (bx, by) = (m.b * y_c + m.c, m.e * y_c + m.f);
            let mut ok = 0;
            for (i, (cx, ry)) in cols.iter_mut().zip(rows.iter_mut()).enumerate() {
                let x = (col_start + i) as f64 + 0.5;
                let (u, v) = (m.a * x + bx, m.d * x + by);
                if u.is_finite() && v.is_finite() {
                    (*cx, *ry) = (u, v);
                    ok += 1;
                } else {
                    (*cx, *ry) = (f64::NAN, f64::NAN);
                }
            }
            return ok;
        }
        let o = &self.out;
        let (bx, by) = (o.b * y_c + o.c, o.e * y_c + o.f);
        for (i, (cx, ry)) in cols.iter_mut().zip(rows.iter_mut()).enumerate() {
            let x = (col_start + i) as f64 + 0.5;
            (*cx, *ry) = (o.a * x + bx, o.d * x + by);
        }
        self.tr.points_soa(cols, rows);
        let s = &self.src_inv;
        let dom = self.lon_domain;
        let mut ok = 0;
        for (cx, ry) in cols.iter_mut().zip(rows.iter_mut()) {
            let (u, v) = s.forward(dom.wrap(*cx), *ry);
            if u.is_finite() && v.is_finite() {
                (*cx, *ry) = (u, v);
                ok += 1;
            } else {
                (*cx, *ry) = (f64::NAN, f64::NAN);
            }
        }
        ok
    }
}
