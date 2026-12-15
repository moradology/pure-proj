//! Ground Control Point (GCP) polynomial fitting and evaluation: [`fit_gcps`], [`GcpPoly`],
//! and [`GcpFit`].

use crate::math::{hypot, ln};
use alloc::vec::Vec;
use pure_proj_core::{Affine2D, InversionPolicy};

/// Maximum pixel residual (in pixels) below which a GCP set is represented as an exact
/// `Affine2D` with zero runtime polynomial overhead.
const AFFINE_RESIDUAL_THRESHOLD_PX: f64 = 0.05;

/// Normalized 2D polynomial warp (order 1, 2, or 3) fitted to Ground Control Points (GCPs).
///
/// Monomial basis (up to 10 terms for order 3):
/// `1, u, v, u^2, u*v, v^2, u^3, u^2*v, u*v^2, v^3`
#[derive(Debug, Clone, PartialEq)]
pub struct GcpPoly {
    /// Polynomial order (1, 2, or 3).
    pub(crate) order: u8,
    // Forward: pixel (col, row) -> CRS (x, y)
    /// Mean pixel column used to normalize the forward input: `u = (col - u_mean) / u_scale`.
    pub(crate) u_mean: f64,
    /// Pixel column scale used to normalize the forward input.
    pub(crate) u_scale: f64,
    /// Mean pixel row used to normalize the forward input: `v = (row - v_mean) / v_scale`.
    pub(crate) v_mean: f64,
    /// Pixel row scale used to normalize the forward input.
    pub(crate) v_scale: f64,
    /// Forward coefficients producing CRS `x` from the monomial basis in `(u, v)`.
    pub(crate) fwd_x: [f64; 10],
    /// Forward coefficients producing CRS `y` from the monomial basis in `(u, v)`.
    pub(crate) fwd_y: [f64; 10],
    // Inverse: CRS (x, y) -> pixel (col, row)
    /// Mean CRS `x` used to normalize the inverse input: `xn = (x - x_mean) / x_scale`.
    pub(crate) x_mean: f64,
    /// CRS `x` scale used to normalize the inverse input.
    pub(crate) x_scale: f64,
    /// Mean CRS `y` used to normalize the inverse input: `yn = (y - y_mean) / y_scale`.
    pub(crate) y_mean: f64,
    /// CRS `y` scale used to normalize the inverse input.
    pub(crate) y_scale: f64,
    /// Inverse coefficients producing pixel column from the monomial basis in `(xn, yn)`.
    pub(crate) inv_c: [f64; 10],
    /// Inverse coefficients producing pixel row from the monomial basis in `(xn, yn)`.
    pub(crate) inv_r: [f64; 10],
}

/// Result of fitting GCPs from TIFF `ModelTiepointTag` (33922) or equivalent 6-tuples.
#[derive(Debug, Clone, PartialEq)]
pub struct GcpFit {
    /// Best-fit order-1 affine (exact when `poly.is_none()`, approximate for resolution/overview
    /// selection when `poly.is_some()`).
    pub(crate) affine: Affine2D,
    /// `None` when the affine residual is `< 0.05 px` (zero overhead on hot loops);
    /// `Some(GcpPoly)` when an order-2 or order-3 polynomial warp is needed.
    pub(crate) poly: Option<GcpPoly>,
    /// Maximum pixel residual `hypot(pred_col - col, pred_row - row)` across all GCPs.
    pub(crate) residual_px: f64,
}

#[inline(always)]
fn term_count(order: u8) -> usize {
    match order {
        1 => 3,
        2 => 6,
        _ => 10,
    }
}

#[inline(always)]
fn eval_basis(u: f64, v: f64, order: u8) -> [f64; 10] {
    let mut b = [0.0f64; 10];
    b[0] = 1.0;
    b[1] = u;
    b[2] = v;
    if order >= 2 {
        let u2 = u * u;
        let uv = u * v;
        let v2 = v * v;
        b[3] = u2;
        b[4] = uv;
        b[5] = v2;
        if order >= 3 {
            b[6] = u2 * u;
            b[7] = u2 * v;
            b[8] = u * v2;
            b[9] = v2 * v;
        }
    }
    b
}

#[inline(always)]
fn dot_terms(coefs: &[f64; 10], basis: &[f64; 10], n: usize) -> f64 {
    let mut sum = 0.0;
    for i in 0..n {
        sum += coefs[i] * basis[i];
    }
    sum
}

/// Derivatives with respect to the normalized polynomial inputs.
fn gradient(c: &[f64; 10], u: f64, v: f64, order: u8) -> (f64, f64) {
    let (mut du, mut dv) = (c[1], c[2]);
    if order >= 2 {
        du += 2.0 * c[3] * u + c[4] * v;
        dv += c[4] * u + 2.0 * c[5] * v;
    }
    if order >= 3 {
        du += 3.0 * c[6] * u * u + 2.0 * c[7] * u * v + c[8] * v * v;
        dv += c[7] * u * u + 2.0 * c[8] * u * v + 3.0 * c[9] * v * v;
    }
    (du, dv)
}

impl GcpFit {
    /// Best-fit order-1 affine: exact when [`Self::poly`] is `None`, otherwise an approximation
    /// suitable for resolution and overview selection.
    #[inline]
    pub fn affine(&self) -> &Affine2D {
        &self.affine
    }

    /// The order-2 or order-3 polynomial warp, or `None` when the affine residual is below
    /// 0.05 px (zero overhead on hot loops).
    #[inline]
    pub fn poly(&self) -> Option<&GcpPoly> {
        self.poly.as_ref()
    }

    /// Consume the fit, returning the affine and the optional polynomial warp.
    #[inline]
    pub fn into_parts(self) -> (Affine2D, Option<GcpPoly>) {
        (self.affine, self.poly)
    }

    /// Maximum pixel residual `hypot(pred_col - col, pred_row - row)` across all GCPs.
    #[inline]
    pub fn residual_px(&self) -> f64 {
        self.residual_px
    }
}

impl GcpPoly {
    /// Forward pixel-column normalization `(mean, scale)`: `u = (col - mean) / scale`.
    #[inline]
    #[must_use]
    pub fn col_normalization(&self) -> (f64, f64) {
        (self.u_mean, self.u_scale)
    }

    /// Forward pixel-row normalization `(mean, scale)`: `v = (row - mean) / scale`.
    #[inline]
    #[must_use]
    pub fn row_normalization(&self) -> (f64, f64) {
        (self.v_mean, self.v_scale)
    }

    /// Inverse CRS-`x` normalization `(mean, scale)`: `xn = (x - mean) / scale`.
    #[inline]
    #[must_use]
    pub fn x_normalization(&self) -> (f64, f64) {
        (self.x_mean, self.x_scale)
    }

    /// Inverse CRS-`y` normalization `(mean, scale)`: `yn = (y - mean) / scale`.
    #[inline]
    #[must_use]
    pub fn y_normalization(&self) -> (f64, f64) {
        (self.y_mean, self.y_scale)
    }

    /// Forward CRS `x` polynomial coefficients in the monomial basis
    /// `[1, u, v, u^2, u*v, v^2, u^3, u^2*v, u*v^2, v^3]` (indices `6..10` are `0.0` for
    /// quadratic fits).
    #[inline]
    #[must_use]
    pub fn forward_x_coeffs(&self) -> &[f64; 10] {
        &self.fwd_x
    }

    /// Forward CRS `y` polynomial coefficients in the same monomial basis as
    /// [`Self::forward_x_coeffs`].
    #[inline]
    #[must_use]
    pub fn forward_y_coeffs(&self) -> &[f64; 10] {
        &self.fwd_y
    }

    /// Inverse pixel-column polynomial coefficients in the normalized `(xn, yn)` monomial basis.
    #[inline]
    #[must_use]
    pub fn inverse_col_coeffs(&self) -> &[f64; 10] {
        &self.inv_c
    }

    /// Inverse pixel-row polynomial coefficients in the normalized `(xn, yn)` monomial basis.
    #[inline]
    #[must_use]
    pub fn inverse_row_coeffs(&self) -> &[f64; 10] {
        &self.inv_r
    }

    /// Polynomial order (1, 2, or 3).
    #[inline]
    pub fn order(&self) -> u8 {
        self.order
    }

    /// Evaluate forward: pixel `(col, row)` -> CRS `(x, y)`.
    #[inline(always)]
    pub fn pixel_to_crs(&self, col: f64, row: f64) -> (f64, f64) {
        let u = (col - self.u_mean) / self.u_scale;
        let v = (row - self.v_mean) / self.v_scale;
        let b = eval_basis(u, v, self.order);
        let n = term_count(self.order);
        (dot_terms(&self.fwd_x, &b, n), dot_terms(&self.fwd_y, &b, n))
    }

    /// Refine the reverse fit against the forward map, keeping the best estimate if the
    /// local Jacobian is singular or a Newton step fails to reduce the residual.
    #[inline]
    pub fn crs_to_pixel(&self, x: f64, y: f64) -> (f64, f64) {
        const MAX_NEWTON_ITERS: usize = 32;
        const MAX_BACKTRACK_STEPS: usize = 32;

        let xn = (x - self.x_mean) / self.x_scale;
        let yn = (y - self.y_mean) / self.y_scale;
        let b = eval_basis(xn, yn, self.order);
        let n = term_count(self.order);
        let mut pixel = (dot_terms(&self.inv_c, &b, n), dot_terms(&self.inv_r, &b, n));
        let mut projected = self.pixel_to_crs(pixel.0, pixel.1);
        let mut err = hypot(x - projected.0, y - projected.1);
        for _ in 0..MAX_NEWTON_ITERS {
            let (dx, dy) = (x - projected.0, y - projected.1);
            if (dx == 0.0 && dy == 0.0) || !err.is_finite() {
                break;
            }
            let u = (pixel.0 - self.u_mean) / self.u_scale;
            let v = (pixel.1 - self.v_mean) / self.v_scale;
            let (xu, xv) = gradient(&self.fwd_x, u, v, self.order);
            let (yu, yv) = gradient(&self.fwd_y, u, v, self.order);
            let det = xu * yv - xv * yu;
            if det == 0.0 || !det.is_finite() {
                break;
            }
            let dcol = (yv * dx - xv * dy) / det * self.u_scale;
            let drow = (xu * dy - yu * dx) / det * self.v_scale;
            if !dcol.is_finite() || !drow.is_finite() || (dcol == 0.0 && drow == 0.0) {
                break;
            }
            let step_px = hypot(dcol, drow);
            if step_px <= 1e-12 || err <= 1e-12 * (x.abs() + y.abs() + self.x_scale + self.y_scale)
            {
                let col = pixel.0 + dcol;
                let row = pixel.1 + drow;
                let next = self.pixel_to_crs(col, row);
                if hypot(x - next.0, y - next.1) < err {
                    pixel = (col, row);
                }
                break;
            }
            let mut step = 1.0;
            let mut improved = false;
            for _ in 0..MAX_BACKTRACK_STEPS {
                let col = pixel.0 + step * dcol;
                let row = pixel.1 + step * drow;
                if col == pixel.0 && row == pixel.1 {
                    break;
                }
                let next = self.pixel_to_crs(col, row);
                let next_err = hypot(x - next.0, y - next.1);
                if next_err < err {
                    pixel = (col, row);
                    projected = next;
                    err = next_err;
                    improved = true;
                    break;
                }
                step *= 0.5;
                if step * step_px <= 1e-12 {
                    break;
                }
            }
            if !improved {
                break;
            }
        }
        pixel
    }

    /// Scale this polynomial from full-resolution pixel coordinates to an overview level where
    /// `col_full = col_ov * scale_x` and `row_full = row_ov * scale_y`.
    #[must_use]
    pub fn scaled_for_overview(&self, scale_x: f64, scale_y: f64) -> Self {
        let mut out = self.clone();
        out.u_mean /= scale_x;
        out.u_scale /= scale_x;
        out.v_mean /= scale_y;
        out.v_scale /= scale_y;
        let inv_sx = 1.0 / scale_x;
        let inv_sy = 1.0 / scale_y;
        for c in &mut out.inv_c {
            *c *= inv_sx;
        }
        for r in &mut out.inv_r {
            *r *= inv_sy;
        }
        out
    }
}

fn solve_linear(n: usize, a_in: &[[f64; 10]; 10], b_in: &[f64; 10]) -> Option<[f64; 10]> {
    let mut a = *a_in;
    let mut b = *b_in;

    for col in 0..n {
        let mut piv_row = col;
        let mut piv_val = a[col][col].abs();
        for (r, row) in a.iter().enumerate().take(n).skip(col + 1) {
            let v = row[col].abs();
            if v > piv_val {
                piv_val = v;
                piv_row = r;
            }
        }
        if !piv_val.is_finite() || piv_val < 1e-12 {
            return None;
        }
        if piv_row != col {
            a.swap(col, piv_row);
            b.swap(col, piv_row);
        }
        let diag = a[col][col];
        for r in (col + 1)..n {
            let factor = a[r][col] / diag;
            a[r][col] = 0.0;
            let (before, current) = a.split_at_mut(r);
            for (value, pivot) in current[0][col + 1..n]
                .iter_mut()
                .zip(&before[col][col + 1..n])
            {
                *value -= factor * pivot;
            }
            b[r] -= factor * b[col];
        }
    }

    let mut x = [0.0f64; 10];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in (r + 1)..n {
            s -= a[r][c] * x[c];
        }
        let val = s / a[r][r];
        if !val.is_finite() {
            return None;
        }
        x[r] = val;
    }
    Some(x)
}

fn mean_scale(vals: impl Iterator<Item = f64> + Clone) -> Option<(f64, f64)> {
    let mut sum = 0.0;
    let mut cnt = 0usize;
    for v in vals.clone() {
        if !v.is_finite() {
            return None;
        }
        sum += v;
        cnt += 1;
    }
    if cnt == 0 {
        return None;
    }
    let mean = sum / (cnt as f64);
    let mut max_dev = 0.0f64;
    for v in vals {
        max_dev = max_dev.max((v - mean).abs());
    }
    let scale = if max_dev > 1e-12 { max_dev } else { 1.0 };
    Some((mean, scale))
}

type PolyPairFit = (f64, f64, f64, f64, [f64; 10], [f64; 10]);

fn fit_poly_pair(pts: &[(f64, f64, f64, f64)], order: u8) -> Option<PolyPairFit> {
    let n = term_count(order);
    if pts.len() < n {
        return None;
    }
    let (mx, sx) = mean_scale(pts.iter().map(|p| p.0))?;
    let (my, sy) = mean_scale(pts.iter().map(|p| p.1))?;

    let mut ata = [[0.0f64; 10]; 10];
    let mut atbx = [0.0f64; 10];
    let mut atby = [0.0f64; 10];

    for &(ix, iy, ox, oy) in pts {
        let u = (ix - mx) / sx;
        let v = (iy - my) / sy;
        let b = eval_basis(u, v, order);
        for r in 0..n {
            let br = b[r];
            atbx[r] += br * ox;
            atby[r] += br * oy;
            for c in r..n {
                ata[r][c] += br * b[c];
            }
        }
    }
    for r in 0..n {
        let (before, current) = ata.split_at_mut(r);
        for (value, row) in current[0].iter_mut().zip(before) {
            *value = row[r];
        }
    }

    let cx = solve_linear(n, &ata, &atbx)?;
    let cy = solve_linear(n, &ata, &atby)?;
    Some((mx, sx, my, sy, cx, cy))
}

/// Fit an affine (or order 2–3 polynomial when residuals exceed 0.05 px) to TIFF `ModelTiepointTag`
/// 6-tuples `(col, row, z_px, x, y, z)`.
/// PixelIsPoint adds half a pixel to both raster coordinates.
/// The fitted affine is inverted with [`InversionPolicy::Absolute`]; see [`fit_gcps_with`].
pub fn fit_gcps(tiepoints: &[f64], pixel_is_point: bool) -> Result<GcpFit, &'static str> {
    fit_gcps_with(tiepoints, pixel_is_point, InversionPolicy::Absolute)
}

/// Finite-sample penalized information criterion (BIC with AICc small-sample correction) for
/// selecting among nested 2D polynomial GCP models (orders 1, 2, 3).
///
/// `n_gcps` tiepoints provide `N = 2 * n_gcps` scalar observations (column and row), and a
/// polynomial of `p` terms per axis uses `K = 2 * p` parameters. Requires `N > K + 1` (strictly
/// positive residual degrees of freedom, i.e. `n_gcps > p`) so an interpolating fit with zero
/// degrees of freedom can never beat a lower-order model on noise.
fn poly_info_criterion(rss: f64, n_gcps: usize, terms_per_axis: usize) -> Option<f64> {
    let n = (2 * n_gcps) as f64;
    let k = (2 * terms_per_axis) as f64;
    let denom = n - k - 1.0;
    if denom <= 0.0 {
        return None;
    }
    let mse = (rss / n).max(1e-24);
    let penalty_per_param = ln(n).max(2.0);
    Some(n * ln(mse) + k * penalty_per_param + 2.0 * k * (k + 1.0) / denom)
}

/// [`fit_gcps`] with an explicit [`InversionPolicy`] for the fitted affine's singularity test.
pub fn fit_gcps_with(
    tiepoints: &[f64],
    pixel_is_point: bool,
    policy: InversionPolicy,
) -> Result<GcpFit, &'static str> {
    let (records, remainder) = tiepoints.as_chunks::<6>();
    let n_gcps = records.len();
    if !remainder.is_empty() {
        return Err("tiepoints slice length must be a multiple of 6");
    }
    if n_gcps < 3 {
        return Err("at least 3 tiepoints are required");
    }
    let shift = if pixel_is_point { 0.5 } else { 0.0 };
    let mut fwd_pts = Vec::with_capacity(n_gcps);
    let mut inv_pts = Vec::with_capacity(n_gcps);
    for &[col, row, _, x, y, _] in records {
        let col = col + shift;
        let row = row + shift;
        if !col.is_finite() || !row.is_finite() || !x.is_finite() || !y.is_finite() {
            return Err("tiepoint coordinates must be finite");
        }
        fwd_pts.push((col, row, x, y));
        inv_pts.push((x, y, col, row));
    }

    let Some((u_mean, u_scale, v_mean, v_scale, fx, fy)) = fit_poly_pair(&fwd_pts, 1) else {
        return Err("tiepoints are collinear or degenerate");
    };
    let a = fx[1] / u_scale;
    let b = fx[2] / v_scale;
    let c = fx[0] - a * u_mean - b * v_mean;
    let d = fy[1] / u_scale;
    let e = fy[2] / v_scale;
    let f = fy[0] - d * u_mean - e * v_mean;
    let affine = Affine2D { a, b, c, d, e, f };
    let Some(inv_affine) = affine.invert_with(policy) else {
        return Err("fitted affine transform is singular");
    };

    let mut affine_max_err = 0.0f64;
    let mut affine_rss = 0.0f64;
    for &(col, row, x, y) in &fwd_pts {
        let (pc, pr) = inv_affine.forward(x, y);
        let dc = pc - col;
        let dr = pr - row;
        affine_max_err = affine_max_err.max(hypot(dc, dr));
        affine_rss += dc * dc + dr * dr;
    }

    if affine_max_err < AFFINE_RESIDUAL_THRESHOLD_PX || n_gcps <= term_count(2) {
        return Ok(GcpFit {
            affine,
            poly: None,
            residual_px: affine_max_err,
        });
    }

    let mut best_poly: Option<GcpPoly> = None;
    let mut best_max_err = affine_max_err;
    let mut best_score =
        poly_info_criterion(affine_rss, n_gcps, term_count(1)).unwrap_or(f64::INFINITY);

    for order in 2u8..=3u8 {
        let p = term_count(order);
        if n_gcps <= p {
            break;
        }
        if let (Some((um, us, vm, vs, fwd_x, fwd_y)), Some((xm, xs, ym, ys, inv_c, inv_r))) = (
            fit_poly_pair(&fwd_pts, order),
            fit_poly_pair(&inv_pts, order),
        ) {
            let poly = GcpPoly {
                order,
                u_mean: um,
                u_scale: us,
                v_mean: vm,
                v_scale: vs,
                fwd_x,
                fwd_y,
                x_mean: xm,
                x_scale: xs,
                y_mean: ym,
                y_scale: ys,
                inv_c,
                inv_r,
            };
            let mut poly_max_err = 0.0f64;
            let mut poly_rss = 0.0f64;
            for &(col, row, x, y) in &fwd_pts {
                let (pc, pr) = poly.crs_to_pixel(x, y);
                let dc = pc - col;
                let dr = pr - row;
                poly_max_err = poly_max_err.max(hypot(dc, dr));
                poly_rss += dc * dc + dr * dr;
            }
            if poly_max_err < best_max_err
                && let Some(score) = poly_info_criterion(poly_rss, n_gcps, p)
                && score < best_score
            {
                best_poly = Some(poly);
                best_max_err = poly_max_err;
                best_score = score;
                if best_max_err < AFFINE_RESIDUAL_THRESHOLD_PX {
                    break;
                }
            }
        }
    }

    Ok(GcpFit {
        affine,
        poly: best_poly,
        residual_px: best_max_err,
    })
}
