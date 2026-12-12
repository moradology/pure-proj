//! Ground Control Point (GCP) polynomial fitting and evaluation: [`fit_gcps`], [`GcpPoly`],
//! and [`GcpFit`].

use crate::CrsError;
/// Ground control point fit using the absolute determinant guard.
pub use pure_proj_sensor::absolute::GcpFit;
pub use pure_proj_sensor::absolute::GcpPoly;

/// Fit an affine (or order 2–3 polynomial when residuals exceed 0.05 px) to TIFF `ModelTiepointTag`
/// 6-tuples `(col, row, z_px, x, y, z)`.
///
/// # Examples
///
/// ```
/// use pure_proj::sensor::fit_gcps;
///
/// // Three non-collinear tiepoints: (col, row, 0) -> (10 * col, -10 * row, 0)
/// let tiepoints = [
///     0.0, 0.0, 0.0,   0.0,    0.0, 0.0,
///     10.0, 0.0, 0.0, 100.0,   0.0, 0.0,
///     0.0, 10.0, 0.0,  0.0, -100.0, 0.0,
/// ];
/// let fit = fit_gcps(&tiepoints, false)?;
/// assert!(fit.residual_px() < 1e-9);
/// let (x, y) = fit.affine().forward(5.0, 2.0);
/// assert!((x - 50.0).abs() < 1e-9 && (y + 20.0).abs() < 1e-9);
/// # Ok::<(), pure_proj::CrsError>(())
/// ```
///
/// # Errors
///
/// [`CrsError::InvalidGcp`] when `tiepoints.len()` is not a multiple of 6, fewer than 3
/// tiepoints are supplied, any coordinate is non-finite, or the tiepoints are collinear/singular.
pub fn fit_gcps(tiepoints: &[f64], pixel_is_point: bool) -> Result<GcpFit, CrsError> {
    pure_proj_sensor::absolute::fit_gcps(tiepoints, pixel_is_point)
        .map_err(|reason| CrsError::InvalidGcp { reason })
}

#[cfg(test)]
mod tests;
