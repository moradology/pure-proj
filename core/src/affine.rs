//! 2D affine pixel→CRS transform.

/// Singularity test applied when inverting the 2×2 linear basis of an [`Affine2D`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum InversionPolicy {
    /// Reject inverses whose raw determinant satisfies `|det| < 1e-30`.
    #[default]
    Absolute,
    /// Divide the linear basis by its largest absolute entry, then reject `|det| < 1e-12`.
    /// Scale-invariant: tiny but well-conditioned matrices pass, ill-conditioned ones fail.
    Normalized,
}

/// 2D affine transform mapping `(col, row)` -> `(x, y)` in source CRS:
/// `x = a * col + b * row + c`
/// `y = d * col + e * row + f`
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Affine2D {
    /// Scale of `x` per column (CRS units per pixel; GDAL `pixel_w`).
    pub a: f64,
    /// Contribution of `x` per row (CRS units per pixel; GDAL `row_rot`).
    pub b: f64,
    /// `x` of the upper-left corner of pixel `(0, 0)` (CRS units; GDAL `origin_x`).
    pub c: f64,
    /// Contribution of `y` per column (CRS units per pixel; GDAL `col_rot`).
    pub d: f64,
    /// Scale of `y` per row (CRS units per pixel; GDAL `pixel_h`, negative for north-up).
    pub e: f64,
    /// `y` of the upper-left corner of pixel `(0, 0)` (CRS units; GDAL `origin_y`).
    pub f: f64,
}

impl Affine2D {
    /// Identity transform: `(col, row) -> (col, row)`.
    pub const IDENTITY: Self = Self {
        a: 1.0,
        b: 0.0,
        c: 0.0,
        d: 0.0,
        e: 1.0,
        f: 0.0,
    };

    /// Default subpixel tolerance (in pixels) used when comparing raster placement and linear pixel
    /// basis in pixel coordinates, independent of absolute CRS origin coordinates.
    pub const DEFAULT_SUBPIXEL_TOLERANCE: f64 = 1e-6;

    /// Construct an [`Affine2D`] from a GDAL 6-element geotransform
    /// `[origin_x, pixel_w, row_rot, origin_y, col_rot, pixel_h]`.
    ///
    /// Uses GDAL's pixel-corner convention where `(col, row) = (0.0, 0.0)` is the upper-left
    /// corner of pixel `(0, 0)` and `(col + 0.5, row + 0.5)` is its center:
    /// - `x = pixel_w * col + row_rot * row + origin_x`
    /// - `y = col_rot * col + pixel_h * row + origin_y`
    #[inline(always)]
    pub const fn from_gdal(gt: [f64; 6]) -> Self {
        Self {
            a: gt[1],
            b: gt[2],
            c: gt[0],
            d: gt[4],
            e: gt[5],
            f: gt[3],
        }
    }

    /// Convert this [`Affine2D`] to a GDAL 6-element geotransform
    /// `[origin_x, pixel_w, row_rot, origin_y, col_rot, pixel_h]` (`[c, a, b, f, d, e]`,
    /// pixel-corner convention).
    #[inline(always)]
    pub const fn to_gdal(&self) -> [f64; 6] {
        [self.c, self.a, self.b, self.f, self.d, self.e]
    }

    /// Map pixel coordinates `(col, row)` to source-CRS coordinates `(x, y)`.
    #[inline(always)]
    pub fn forward(&self, col: f64, row: f64) -> (f64, f64) {
        (
            self.a * col + self.b * row + self.c,
            self.d * col + self.e * row + self.f,
        )
    }

    /// Invert only the 2×2 linear basis `(a, b, d, e)`, independent of the origin `(c, f)`.
    #[inline]
    fn invert_linear(&self, policy: InversionPolicy) -> Option<(f64, f64, f64, f64)> {
        if !self.a.is_finite() || !self.b.is_finite() || !self.d.is_finite() || !self.e.is_finite()
        {
            return None;
        }
        let (a, b, d, e) = if policy == InversionPolicy::Normalized {
            let scale = self
                .a
                .abs()
                .max(self.b.abs())
                .max(self.d.abs())
                .max(self.e.abs());
            if scale == 0.0 || !scale.is_finite() {
                return None;
            }
            let a_n = self.a / scale;
            let b_n = self.b / scale;
            let d_n = self.d / scale;
            let e_n = self.e / scale;
            let det_n = a_n * e_n - b_n * d_n;
            if !det_n.is_finite() || det_n.abs() < 1e-12 {
                return None;
            }
            let inv = 1.0 / det_n;
            let a = (e_n * inv) / scale;
            let b = (-b_n * inv) / scale;
            let d = (-d_n * inv) / scale;
            let e = (a_n * inv) / scale;
            (a, b, d, e)
        } else {
            let det = self.a * self.e - self.b * self.d;
            if !det.is_finite() || det.abs() < 1e-30 {
                return None;
            }
            let inv = 1.0 / det;
            let a = self.e * inv;
            let b = -self.b * inv;
            let d = -self.d * inv;
            let e = self.a * inv;
            (a, b, d, e)
        };
        if !a.is_finite() || !b.is_finite() || !d.is_finite() || !e.is_finite() {
            return None;
        }
        Some((a, b, d, e))
    }

    /// Return the inverse transform mapping CRS `(x, y)` back to pixel `(col, row)` using
    /// [`InversionPolicy::Absolute`]; equivalent to [`Affine2D::invert_absolute`].
    #[inline]
    pub fn invert(&self) -> Option<Self> {
        self.invert_with(InversionPolicy::Absolute)
    }

    /// Invert with [`InversionPolicy::Absolute`] (`|det| < 1e-30` is singular).
    #[inline]
    pub fn invert_absolute(&self) -> Option<Self> {
        self.invert_with(InversionPolicy::Absolute)
    }

    /// Invert with [`InversionPolicy::Normalized`] (`|det| < 1e-12` after dividing the
    /// linear basis by its largest absolute entry is singular).
    #[inline]
    pub fn invert_normalized(&self) -> Option<Self> {
        self.invert_with(InversionPolicy::Normalized)
    }

    /// Return the inverse transform mapping CRS `(x, y)` back to pixel `(col, row)`.
    ///
    /// Returns `None` if any coefficient is non-finite, the transform is singular under
    /// `policy`, or the inverse has non-finite coefficients.
    #[inline]
    pub fn invert_with(&self, policy: InversionPolicy) -> Option<Self> {
        if !self.c.is_finite() || !self.f.is_finite() {
            return None;
        }
        let (a, b, d, e) = self.invert_linear(policy)?;
        let c = -(a * self.c + b * self.f);
        let f = -(d * self.c + e * self.f);
        if !c.is_finite() || !f.is_finite() {
            return None;
        }
        Some(Self { a, b, c, d, e, f })
    }

    /// Returns `true` when the transform has no rotation or shear terms (`b == 0.0 && d == 0.0`).
    #[inline(always)]
    pub fn is_axis_aligned(&self) -> bool {
        self.b == 0.0 && self.d == 0.0
    }

    #[inline]
    fn same_basis_with_inv((ia, ib, id, ie): (f64, f64, f64, f64), other: &Self, tol: f64) -> bool {
        let m00 = ia * other.a + ib * other.d;
        let m01 = ia * other.b + ib * other.e;
        let m10 = id * other.a + ie * other.d;
        let m11 = id * other.b + ie * other.e;
        m00.is_finite()
            && m01.is_finite()
            && m10.is_finite()
            && m11.is_finite()
            && (m00 - 1.0).abs() <= tol
            && m01.abs() <= tol
            && m10.abs() <= tol
            && (m11 - 1.0).abs() <= tol
    }

    #[inline]
    fn pixel_offset_with_inv(
        &self,
        (ia, ib, id, ie): (f64, f64, f64, f64),
        other: &Self,
    ) -> Option<(f64, f64)> {
        if !self.c.is_finite()
            || !self.f.is_finite()
            || !other.c.is_finite()
            || !other.f.is_finite()
        {
            return None;
        }
        let dx = other.c - self.c;
        let dy = other.f - self.f;
        let col = ia * dx + ib * dy;
        let row = id * dx + ie * dy;
        (col.is_finite() && row.is_finite()).then_some((col, row))
    }

    /// Returns `true` when `self` and `other` share the same linear pixel basis `(a, b, d, e)` in
    /// `self`'s pixel coordinates: `M_self⁻¹ * M_other ≈ I` with every matrix entry within `tol`
    /// (dimensionless pixels per pixel).
    ///
    /// Works identically for north-up, south-up, and rotated/sheared grids and is independent of
    /// absolute CRS origin coordinates `(c, f)`. Returns `false` if `self` is singular, if `tol`
    /// is negative or non-finite, or if any basis coefficient is non-finite. Singularity of `self`
    /// uses [`InversionPolicy::Absolute`].
    pub fn same_basis(&self, other: &Self, tol: f64) -> bool {
        if !tol.is_finite() || tol < 0.0 {
            return false;
        }
        if !other.a.is_finite()
            || !other.b.is_finite()
            || !other.d.is_finite()
            || !other.e.is_finite()
        {
            return false;
        }
        let Some(inv) = self.invert_linear(InversionPolicy::Absolute) else {
            return false;
        };
        Self::same_basis_with_inv(inv, other, tol)
    }

    /// Express `other`'s upper-left origin `(other.c, other.f)` in `self`'s pixel coordinates
    /// `(col, row)`.
    ///
    /// Subtracts `(other.c - self.c, other.f - self.f)` before applying `self`'s inverse linear
    /// basis so precision is independent of large CRS origin coordinates (such as UTM eastings or
    /// Web Mercator metres). Returns `None` if `self` is singular or if the result is non-finite.
    pub fn pixel_offset_of(&self, other: &Self) -> Option<(f64, f64)> {
        if !self.c.is_finite()
            || !self.f.is_finite()
            || !other.c.is_finite()
            || !other.f.is_finite()
        {
            return None;
        }
        let inv = self.invert_linear(InversionPolicy::Absolute)?;
        self.pixel_offset_with_inv(inv, other)
    }

    /// Returns `true` when `self` and `other` define the same pixel grid in pixel coordinates:
    /// identical linear pixel basis (`same_basis(other, subpixel_tol)`) and coincident origin
    /// (`|Δcol| <= subpixel_tol && |Δrow| <= subpixel_tol`), independent of absolute CRS
    /// coordinates.
    pub fn matches_grid(&self, other: &Self, subpixel_tol: f64) -> bool {
        if !subpixel_tol.is_finite() || subpixel_tol < 0.0 {
            return false;
        }
        if !other.a.is_finite()
            || !other.b.is_finite()
            || !other.d.is_finite()
            || !other.e.is_finite()
        {
            return false;
        }
        let Some(inv) = self.invert_linear(InversionPolicy::Absolute) else {
            return false;
        };
        if !Self::same_basis_with_inv(inv, other, subpixel_tol) {
            return false;
        }
        let Some((dcol, drow)) = self.pixel_offset_with_inv(inv, other) else {
            return false;
        };
        dcol.abs() <= subpixel_tol && drow.abs() <= subpixel_tol
    }
}

impl Default for Affine2D {
    #[inline]
    fn default() -> Self {
        Self::IDENTITY
    }
}
