//! Raster geometry and GeoTIFF metadata, independent of CRS resolution.
#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
// Keep distinct concrete affine types for the two inversion policies.
#![allow(clippy::duplicate_mod)]
extern crate alloc;

pub mod geotiff;
pub mod tiles;
mod vocab;
pub use absolute::Affine2D;
pub use geotiff::GeoKeys;
pub use vocab::{Bounds, LonSpan};

/// Reject absolute determinants smaller than 1e-30.
pub mod absolute;
/// Normalize by the largest linear coefficient before testing against 1e-12.
pub mod normalized;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inversion_policies_remain_distinct() {
        // A tiny, well-conditioned matrix is invertible only after normalization.
        let tiny = [0., 1e-16, 0., 0., 0., 1e-16];
        assert!(Affine2D::from_gdal(tiny).invert().is_none());
        assert!(normalized::Affine2D::from_gdal(tiny).invert().is_some());
        // An ill-conditioned matrix can pass the absolute determinant threshold.
        let thin = [0., 1., 0., 0., 0., 1e-14];
        assert!(Affine2D::from_gdal(thin).invert().is_some());
        assert!(normalized::Affine2D::from_gdal(thin).invert().is_none());
    }
}
