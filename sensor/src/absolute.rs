const NORMALIZED: bool = false;
// Compile the same implementation with this module's inversion policy.
#[path = "affine.rs"]
mod affine;
#[path = "gcp.rs"]
mod gcp;
#[path = "rpc.rs"]
mod rpc;
pub use affine::Affine2D;
pub use gcp::{GcpFit, GcpPoly, fit_gcps};
pub use rpc::RpcCoeffs;
