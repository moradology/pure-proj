//! WGS84 ellipsoidal geodesics and local tangent frames.
//!
//! The Karney inverse and direct solvers are also available in `pure-proj-core`
//! without the CRS engine.
//!
//! ```
//! use pure_proj::geodesic::{direct, inverse};
//!
//! let route = inverse(179.0, 0.0, -179.0, 0.0);
//! let end = direct(179.0, 0.0, route.azi1_deg, route.distance_m);
//! assert!((end.lon_deg + 179.0).abs() < 1e-9);
//! ```

pub use crate::local_frame::LocalFrame;
pub use pure_proj_core::geodesic::{
    GeodesicDirect, GeodesicInverse, WGS84_A, WGS84_B, WGS84_E2, WGS84_F, direct, distance_m,
    inverse, normalize_geographic_lon, unwrap_lon_near,
};

#[test]
fn core_constants_match_wgs84() {
    let wgs84 = crate::Ellipsoid::WGS84;
    assert_eq!(WGS84_A, wgs84.a());
    assert_eq!(WGS84_F, wgs84.f());
    assert_eq!(WGS84_B, wgs84.a() * (1.0 - wgs84.f()));
    assert_eq!(WGS84_E2, wgs84.e2());
}
