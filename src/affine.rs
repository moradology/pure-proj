//! 2D affine pixel→CRS transform.

/// Pixel-to-CRS affine; [`Affine2D::invert`] uses the absolute determinant guard.
pub use pure_proj_core::Affine2D;

#[cfg(test)]
mod tests;
