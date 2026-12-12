//! 2D affine pixel→CRS transform.

/// Pixel-to-CRS affine with the absolute determinant guard.
pub use pure_proj_sensor::absolute::Affine2D;

#[cfg(test)]
mod tests;
