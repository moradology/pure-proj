//! Shared raster geometry without a TIFF parser, CRS engine or EPSG tables.
//! Pick a module to keep the same inversion policy across affine, GCP
//! and RPC operations. Each exports concrete structs for downstream re-export.
#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
// Both modules must declare concrete public structs with distinct inversion
// semantics. A type alias to a generic struct breaks downstream semver checks.
#![allow(clippy::duplicate_mod)]
extern crate alloc;
/// Use an absolute determinant threshold of 1e-30.
pub mod absolute;
mod math;
/// Normalize the linear matrix by its largest entry before testing against 1e-12.
pub mod normalized;

/// Reason an RPC camera cannot be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RpcError {
    NonFiniteParameter,
    ZeroScale,
    NonFiniteCoefficient,
    ZeroDenominator,
    SingularTangent,
}
