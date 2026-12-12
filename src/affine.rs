//! 2D affine pixel→CRS transform.

/// Pixel-to-CRS affine with the absolute determinant guard.
pub type Affine2D = pure_proj_sensor::Affine2D<false>;

#[cfg(test)]
mod tests;
