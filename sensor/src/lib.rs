//! Shared raster geometry without a TIFF parser, CRS engine or EPSG tables.
//!
//! Every operation that inverts an affine basis defaults to
//! [`InversionPolicy::Absolute`]; the `*_with` variants take an explicit policy.
#![cfg_attr(not(feature = "std"), no_std)]
#![forbid(unsafe_code)]
extern crate alloc;
mod gcp;
mod math;
mod rpc;

pub use gcp::{GcpFit, GcpPoly, fit_gcps, fit_gcps_with};
pub use pure_proj_core::{Affine2D, InversionPolicy};
pub use rpc::RpcCoeffs;

/// Reason an RPC camera cannot be used.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RpcError {
    /// An offset, error, or scale parameter is non-finite.
    NonFiniteParameter,
    /// One of the five scale parameters is zero.
    ZeroScale,
    /// A polynomial coefficient is non-finite.
    NonFiniteCoefficient,
    /// A denominator polynomial is identically zero.
    ZeroDenominator,
    /// The nominal tangent affine is singular or non-finite.
    SingularTangent,
}

impl RpcError {
    /// Static human-readable diagnostic for this error (same text as [`core::fmt::Display`]).
    pub const fn message(self) -> &'static str {
        match self {
            Self::NonFiniteParameter => "RPC offset, error, or scale parameter is non-finite",
            Self::ZeroScale => "RPC scale parameters must be non-zero",
            Self::NonFiniteCoefficient => "RPC polynomial coefficient is non-finite",
            Self::ZeroDenominator => "RPC denominator polynomial is identically zero",
            Self::SingularTangent => "RPC nominal tangent affine is singular or non-finite",
        }
    }
}

impl core::fmt::Display for RpcError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.message())
    }
}

impl core::error::Error for RpcError {}
