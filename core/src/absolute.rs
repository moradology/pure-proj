const NORMALIZED: bool = false;
// Compile the same implementation with this module's inversion policy.
#[path = "affine.rs"]
mod affine;
pub use affine::Affine2D;
