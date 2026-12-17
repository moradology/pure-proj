//! WGS84 geodesics, raster geometry and GeoTIFF metadata, independent of CRS resolution.
#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
extern crate alloc;

mod affine;
pub mod geodesic;
pub mod geotiff;
pub mod tiles;
mod vocab;
pub use affine::{Affine2D, InversionPolicy};
pub use geotiff::GeoKeys;
pub use vocab::{Bounds, LonSpan};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inversion_policies_remain_distinct() {
        // A tiny, well-conditioned matrix is invertible only after normalization.
        let tiny = [0., 1e-16, 0., 0., 0., 1e-16];
        let tiny = Affine2D::from_gdal(tiny);
        assert!(tiny.invert().is_none());
        assert!(tiny.invert_absolute().is_none());
        assert!(tiny.invert_normalized().is_some());
        // An ill-conditioned matrix can pass the absolute determinant threshold.
        let thin = [0., 1., 0., 0., 0., 1e-14];
        let thin = Affine2D::from_gdal(thin);
        assert!(thin.invert().is_some());
        assert!(thin.invert_with(InversionPolicy::Absolute).is_some());
        assert!(thin.invert_with(InversionPolicy::Normalized).is_none());
    }
}
