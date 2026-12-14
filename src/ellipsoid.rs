//! Closed-form ellipsoidal and spherical map projection kernels and 7-parameter Helmert datum
//! transforms.
//!
//! # Angle & Unit Conventions
//!
//! - **Constructors** (`new`, `new_1sp`, `new_2sp`, `utm`, `sjtsk`, etc.) accept angular
//!   parameters (`lon0_deg`, `lat0_deg`, standard parallels, azimuths) in **degrees** and false
//!   origins in the CRS's linear units (`unit` defaults to `1.0` metre).
//! - **Projection kernels (`forward` / `inverse`)** operate on geodetic `(lon, lat)` in
//!   **radians** and projected `(x, y)` in CRS linear units (with one exception: [`RotatedPole`]
//!   projects to/from rotated `(rlon_deg, rlat_deg)` in **degrees**, while its geodetic inputs
//!   and outputs are still in **radians**).
//! - **Domain / error behavior**: low-level kernels return `(f64::NAN, f64::NAN)` (or non-finite
//!   values) for non-finite or out-of-domain inputs. For a checked, degree-based API with a
//!   failure reason, use [`crate::Transformer::point`].

mod conformal;
mod cylindrical;
mod equal_area;
mod geocentric;
mod geostationary;
mod helmert;
mod oblique;
mod pseudocylindrical;

pub use conformal::{LambertConformalConic, Mercator, PolarStereographic, TransverseMercator};
pub(crate) use conformal::{clenshaw_sin2_complex, sinh_cosh_fast};
pub use cylindrical::Equirectangular;
pub use equal_area::{AlbersEqualArea, CylindricalEqualArea, LambertAzimuthalEqualArea};
pub use geostationary::{Geostationary, SweepAxis};
pub use helmert::HelmertTransform;
pub use oblique::{
    HotineObliqueMercator, HotineObliqueMercatorParams, Krovak, KrovakParams, ObliqueStereographic,
    RotatedPole, SwissObliqueMercator,
};
pub use pseudocylindrical::{EqualEarth, Mollweide, Sinusoidal};

/// Why an iterative inverse produced no position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum InverseFailure {
    /// The input is outside the projection's domain (or not finite).
    Domain,
    /// The iteration did not converge.
    NotConverged,
}

/// Shared read accessors for projection parameter structs with a linear unit and false origin.
macro_rules! linear_projection_accessors {
    ($($T:ident),+ $(,)?) => {$(
        impl $T {
            /// Central meridian (longitude of origin or projection centre), in degrees.
            #[inline]
            pub fn lon0_deg(&self) -> f64 {
                self.lon0.to_degrees()
            }

            /// False easting, in CRS linear units.
            #[inline]
            pub fn false_easting(&self) -> f64 {
                self.false_easting
            }

            /// False northing, in CRS linear units.
            #[inline]
            pub fn false_northing(&self) -> f64 {
                self.false_northing
            }

            /// Metres per CRS linear unit.
            #[inline]
            pub fn linear_unit(&self) -> crate::LinearUnit {
                crate::LinearUnit::new(self.unit).unwrap_or(crate::LinearUnit::METRE)
            }
        }
    )+};
}

linear_projection_accessors!(
    TransverseMercator,
    AlbersEqualArea,
    LambertConformalConic,
    PolarStereographic,
    LambertAzimuthalEqualArea,
    Sinusoidal,
    CylindricalEqualArea,
    EqualEarth,
    Mollweide,
    Equirectangular,
    Mercator,
    ObliqueStereographic,
    SwissObliqueMercator,
    Geostationary,
    HotineObliqueMercator,
    Krovak,
);

/// Ellipsoid parameters for closed-form geodetic projections.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipsoid {
    /// Semi-major axis (equatorial radius), in metres.
    pub(crate) a: f64,
    /// Flattening `f = (a - b) / a` (dimensionless; `0` for a sphere).
    pub(crate) f: f64,
    /// First eccentricity `e = sqrt(e2)`.
    pub(crate) e: f64,
    /// First eccentricity squared `e2 = f * (2 - f)`.
    pub(crate) e2: f64,
}

impl Ellipsoid {
    /// Semi-major axis (equatorial radius), in metres.
    #[inline]
    pub const fn a(&self) -> f64 {
        self.a
    }

    /// Flattening `f = (a - b) / a` (`0` for a sphere).
    #[inline]
    pub const fn f(&self) -> f64 {
        self.f
    }

    /// Inverse flattening `1 / f` (`0` for a sphere, by convention).
    #[inline]
    pub fn inv_f(&self) -> f64 {
        if self.f == 0.0 { 0.0 } else { 1.0 / self.f }
    }

    /// First eccentricity squared `e² = f (2 - f)`.
    #[inline]
    pub const fn e2(&self) -> f64 {
        self.e2
    }

    /// WGS 84 ellipsoid (`a = 6378137 m`, `1/f = 298.257223563`).
    pub const WGS84: Self = Self::from_a_inv_f(6_378_137.0, 298.257_223_563);
    /// GRS 1980 ellipsoid (`a = 6378137 m`, `1/f = 298.257222101`).
    pub const GRS80: Self = Self::from_a_inv_f(6_378_137.0, 298.257_222_101);
    /// Airy 1830 ellipsoid (`a = 6377563.396 m`, `1/f = 299.3249646`).
    pub const AIRY_1830: Self = Self::from_a_inv_f(6_377_563.396, 299.324_964_6);
    /// Bessel 1841 ellipsoid (`a = 6377397.155 m`, `1/f = 299.1528128`).
    pub const BESSEL_1841: Self = Self::from_a_inv_f(6_377_397.155, 299.152_812_8);
    /// Clarke 1866 ellipsoid (`a = 6378206.4 m`, `1/f = 294.9786982138982`).
    pub const CLARKE_1866: Self = Self::from_a_inv_f(6_378_206.4, 294.978_698_213_898_2);
    /// International 1924 (Hayford) ellipsoid (`a = 6378388 m`, `1/f = 297`).
    pub const INTL_1924: Self = Self::from_a_inv_f(6_378_388.0, 297.0);
    /// Everest 1830 (RSO 1969) ellipsoid (`a = 6377295.664 m`, `1/f = 300.8017`).
    pub const EVEREST_1830_RSO: Self = Self::from_a_inv_f(6_377_295.664, 300.8017);

    /// Build an ellipsoid from semi-major axis `a` (metres) and inverse flattening `inv_f`, usable
    /// in `const` contexts.
    ///
    /// `inv_f` must be non-zero; unlike [`Ellipsoid::new`], `0.0` is not mapped to a sphere
    /// (use [`Ellipsoid::sphere`] instead).
    pub const fn from_a_inv_f(a: f64, inv_f: f64) -> Self {
        // `inv_f == 0.0` denotes a sphere, consistent with `Ellipsoid::new`.
        let f = if inv_f == 0.0 { 0.0 } else { 1.0 / inv_f };
        let e2 = f * (2.0 - f);
        // Const sqrt on the minimum supported Rust version. Start above the root and
        // stop when Newton's iteration can no longer decrease the estimate.
        let mut e = if e2 == 0.0 { 0.0 } else { f64::NAN };
        if e2 > 0.0 {
            e = 1.0;
            loop {
                let next = 0.5 * (e + e2 / e);
                if next >= e {
                    break;
                }
                e = next;
            }
        }
        Self { a, f, e, e2 }
    }

    /// A sphere of radius `r`.
    pub fn sphere(r: f64) -> Self {
        Self {
            a: r,
            f: 0.0,
            e: 0.0,
            e2: 0.0,
        }
    }

    /// Returns `true` if `r` is a plausible Earth sphere radius in metres (`6.35e6..=6.40e6`).
    #[inline]
    pub(crate) fn is_earth_sphere_radius(r: f64) -> bool {
        (6.35e6..=6.40e6).contains(&r)
    }

    /// Resolve a `(a, inv_f)` pair as either an Earth-radius sphere (`inv_f == 0.0`) or a
    /// WGS84/GRS80-compatible ellipsoid (`|a - WGS84.a| <= 1.0`, `|inv_f - 298.257223563| <= 0.01`).
    pub(crate) fn resolve_wgs84_or_sphere(
        a: f64,
        inv_f: f64,
        proj_label: &str,
    ) -> Result<Self, String> {
        if !a.is_finite() || a <= 0.0 || !inv_f.is_finite() || inv_f < 0.0 {
            return Err(format!("invalid ellipsoid (a={a}, 1/f={inv_f})"));
        }
        if inv_f == 0.0 {
            if !Self::is_earth_sphere_radius(a) {
                return Err(format!("sphere radius {a} m is outside Earth range"));
            }
            Ok(Self::sphere(a))
        } else if (a - Self::WGS84.a).abs() <= 1.0 && (inv_f - 298.257_223_563).abs() <= 0.01 {
            Ok(Self::new(a, inv_f))
        } else {
            Err(format!(
                "unsupported ellipsoid (a={a}, 1/f={inv_f}) for {proj_label}"
            ))
        }
    }

    /// Build an ellipsoid from semi-major axis `a` (metres) and inverse flattening `inv_f`.
    ///
    /// An `inv_f` of `0.0` yields a sphere of radius `a`.
    pub fn new(a: f64, inv_f: f64) -> Self {
        if inv_f == 0.0 {
            return Self::sphere(a);
        }
        let f = 1.0 / inv_f;
        let e2 = f * (2.0 - f);
        Self {
            a,
            f,
            e: e2.sqrt(),
            e2,
        }
    }

    /// Approximate `(meters_per_deg_lon, meters_per_deg_lat)` on this ellipsoid at `lat_deg`.
    ///
    /// Uses the local prime-vertical and meridional radii of curvature so geographic degree
    /// pixel steps convert cleanly to ground metres for physically scaled terrain derivatives.
    /// Clamped away from exact poles (`±89.9°`) so longitudinal scaling stays strictly positive.
    #[inline]
    pub fn meters_per_degree(self, lat_deg: f64) -> (f64, f64) {
        let lat_rad = lat_deg.clamp(-89.9, 89.9).to_radians();
        let (sin_lat, cos_lat) = lat_rad.sin_cos();
        let denom_sq = (1.0 - self.e2 * sin_lat * sin_lat).max(1e-12);
        let denom = denom_sq.sqrt();
        let rad_per_deg = std::f64::consts::PI / 180.0;
        let m_lon = rad_per_deg * self.a * cos_lat / denom;
        let m_lat = rad_per_deg * self.a * (1.0 - self.e2) / (denom_sq * denom);
        (m_lon, m_lat)
    }
}

/// Wrap a longitude difference into `[-pi, pi]`, so a projection whose central
/// meridian is near the antimeridian still sees nearby points as nearby.
#[inline(always)]
pub(crate) fn wrap_dlon(dlon: f64) -> f64 {
    use std::f64::consts::{PI, TAU};
    if dlon > PI {
        dlon - TAU
    } else if dlon < -PI {
        dlon + TAU
    } else {
        dlon
    }
}

/// Ellipsoidal parallel scale factor `m(lat) = cos(lat) / sqrt(1 - e^2 sin^2(lat))`.
#[inline(always)]
fn conformal_m(e2: f64, lat: f64) -> f64 {
    let (s, c) = lat.sin_cos();
    c / (1.0 - e2 * s * s).sqrt()
}

/// Conformal colatitude parameter `t(lat) = tan(pi/4 - lat/2) / ((1 - e sin(lat)) / (1 + e sin(lat)))^(e/2)`.
#[inline(always)]
fn isometric_t(e: f64, lat: f64) -> f64 {
    let es = e * lat.sin();
    (std::f64::consts::FRAC_PI_4 - 0.5 * lat).tan() / ((1.0 - es) / (1.0 + es)).powf(0.5 * e)
}

/// Fourth-order Krüger/Snyder conformal-to-geodetic latitude series coefficients from `e`.
#[inline(always)]
pub(crate) fn conformal_delta_from_e(e: f64) -> [f64; 4] {
    let e2 = e * e;
    let one_p = 1.0 + (1.0 - e2).sqrt();
    let n = e2 / (one_p * one_p);
    let n2 = n * n;
    let n3 = n2 * n;
    let n4 = n2 * n2;
    [
        2.0 * n - (2.0 / 3.0) * n2 - 2.0 * n3 + (116.0 / 45.0) * n4,
        (7.0 / 3.0) * n2 - (8.0 / 5.0) * n3 - (227.0 / 45.0) * n4,
        (56.0 / 15.0) * n3 - (136.0 / 35.0) * n4,
        (4279.0 / 630.0) * n4,
    ]
}

/// Fourth-order Karney authalic-to-geodetic latitude series coefficients from `e2`.
#[inline(always)]
pub(crate) fn authalic_beta_from_e2(e2: f64) -> [f64; 4] {
    let one_p = 1.0 + (1.0 - e2).sqrt();
    let n = e2 / (one_p * one_p);
    let n2 = n * n;
    let n3 = n2 * n;
    let n4 = n2 * n2;
    [
        (4.0 / 3.0) * n + (4.0 / 45.0) * n2 - (16.0 / 35.0) * n3 - (2582.0 / 14175.0) * n4,
        (46.0 / 45.0) * n2 + (152.0 / 945.0) * n3 - (11966.0 / 14175.0) * n4,
        (3044.0 / 2835.0) * n3 + (3802.0 / 14175.0) * n4,
        (6059.0 / 4725.0) * n4,
    ]
}

/// Invert `isometric_t(e, lat) = t` for geodetic latitude `lat` (rad), using precomputed
/// conformal-to-geodetic series coefficients `delta` on Earth-like ellipsoids (`e <= 0.2`).
#[inline(always)]
pub(crate) fn lat_from_isometric_t_with_delta(e: f64, delta: &[f64; 4], t: f64) -> f64 {
    if e == 0.0 {
        return std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
    }
    if e <= 0.2 {
        if t.is_nan() {
            return f64::NAN;
        }
        if t > 1e100 {
            return -std::f64::consts::FRAC_PI_2;
        }
        let chi = std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
        let t2 = t * t;
        let inv = 1.0 / (1.0 + t2);
        let sin_chi = (1.0 - t2) * inv;
        let cos_chi = (2.0 * t) * inv;
        return eval_sin2_series_from_sc(
            chi,
            2.0 * sin_chi * cos_chi,
            1.0 - 2.0 * sin_chi * sin_chi,
            delta,
        );
    }
    let mut lat = std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
    for _ in 0..7 {
        let es = e * lat.sin();
        lat = std::f64::consts::FRAC_PI_2
            - 2.0 * (t * ((1.0 - es) / (1.0 + es)).powf(0.5 * e)).atan();
    }
    lat
}

/// Invert `isometric_t(e, lat) = t` for geodetic latitude `lat` (rad).
#[inline(always)]
fn lat_from_isometric_t(e: f64, t: f64) -> f64 {
    if e == 0.0 {
        return std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
    }
    if e <= 0.2 {
        let delta = conformal_delta_from_e(e);
        return lat_from_isometric_t_with_delta(e, &delta, t);
    }
    let mut lat = std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
    for _ in 0..7 {
        let es = e * lat.sin();
        lat = std::f64::consts::FRAC_PI_2
            - 2.0 * (t * ((1.0 - es) / (1.0 + es)).powf(0.5 * e)).atan();
    }
    lat
}

/// Evaluate `angle + sum_{i=0..4} coeffs[i] * sin(2 * (i + 1) * angle)` via Clenshaw summation
/// given precomputed `(sin(2 * angle), cos(2 * angle))`.
#[inline(always)]
pub(crate) fn eval_sin2_series_from_sc(
    angle: f64,
    sin_2a: f64,
    cos_2a: f64,
    coeffs: &[f64; 4],
) -> f64 {
    let x = 2.0 * cos_2a;
    let b3 = coeffs[3];
    let b2 = coeffs[2] + x * b3;
    let b1 = coeffs[1] + x * b2 - b3;
    let b0 = coeffs[0] + x * b1 - b2;
    angle + b0 * sin_2a
}

/// Evaluate `angle + sum_{i=0..4} coeffs[i] * sin(2 * (i + 1) * angle)` via Clenshaw summation.
#[inline(always)]
fn eval_sin2_series(angle: f64, coeffs: &[f64; 4]) -> f64 {
    let (s2, c2) = (2.0 * angle).sin_cos();
    eval_sin2_series_from_sc(angle, s2, c2, coeffs)
}

/// Authalic `q` (Snyder 3-12). On a sphere it reduces to `2 sin(lat)`.
#[inline(always)]
pub(crate) fn authalic_q(e: f64, e2: f64, sin_lat: f64) -> f64 {
    if e < 1e-12 {
        return 2.0 * sin_lat;
    }
    let es = e * sin_lat;
    (1.0 - e2) * (sin_lat / (1.0 - es * es) + es.atanh() / e)
}

/// Cancellation-free `q(π/2) - q(|lat|)` for `abs_lat_rad in [0, π/2]`.
///
/// Uses `1 - sin(φ) = cos²(φ) / (1 + sin(φ))` and the exact identity
/// `atanh(e) - atanh(e sin φ) = atanh(e (1 - sin φ) / (1 - e² sin φ))` so polar LAEA
/// retains full precision all the way to `±90°` and evaluates to exact `0.0` at the poles.
#[inline(always)]
pub(crate) fn authalic_qp_minus_q(e: f64, e2: f64, abs_lat_rad: f64) -> f64 {
    if abs_lat_rad >= std::f64::consts::FRAC_PI_2 {
        return 0.0;
    }
    let (s, c) = abs_lat_rad.sin_cos();
    let one_minus_s = (c * c) / (1.0 + s);
    if e < 1e-12 {
        return 2.0 * one_minus_s;
    }
    let t1 = one_minus_s * (1.0 + e2 * s) / (1.0 - e2 * s * s);
    let t2 = ((1.0 - e2) / e) * (e * one_minus_s / (1.0 - e2 * s)).atanh();
    t1 + t2
}

/// Geodetic latitude `φ` in `[-π/2, π/2]` from authalic colatitude `colat = π/2 - β` in `[0, π]`,
/// avoiding `qp - ρ²` absorption near the pole (`colat -> 0`).
#[inline(always)]
pub(crate) fn lat_from_authalic_colat(e: f64, e2: f64, colat: f64, qp: f64) -> f64 {
    let beta = std::f64::consts::FRAC_PI_2 - colat;
    if e < 1e-12 {
        return beta.clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    }
    if e2 <= 0.02 {
        // `sin(2β) = sin(π - 2α) = sin(2α)` and `cos(2β) = cos(π - 2α) = -cos(2α)`.
        let (sin_2a, cos_2a) = (2.0 * colat).sin_cos();
        let coeffs = authalic_beta_from_e2(e2);
        let delta = eval_sin2_series_from_sc(0.0, sin_2a, -cos_2a, &coeffs);
        return (std::f64::consts::FRAC_PI_2 - (colat - delta))
            .clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    }
    let q = qp * colat.cos();
    lat_from_authalic_q(e, e2, q, qp)
}

/// Latitude whose authalic `q` is `q`, using precomputed `inv_qp = 1 / qp` and Karney series
/// `beta_coeffs` on Earth-like ellipsoids (`e2 <= 0.02`).
#[inline(always)]
pub(crate) fn lat_from_authalic_q_with_coeffs(
    e: f64,
    e2: f64,
    q: f64,
    qp: f64,
    inv_qp: f64,
    beta_coeffs: &[f64; 4],
) -> f64 {
    let sin_beta = (q * inv_qp).clamp(-1.0, 1.0);
    let beta = sin_beta.asin();
    if e < 1e-12 {
        return beta;
    }
    if e2 <= 0.02 {
        let cos_beta = (1.0 - sin_beta * sin_beta).max(0.0).sqrt();
        return eval_sin2_series_from_sc(
            beta,
            2.0 * sin_beta * cos_beta,
            1.0 - 2.0 * sin_beta * sin_beta,
            beta_coeffs,
        );
    }
    let mut lat = beta;
    for _ in 0..6 {
        let (s, c) = lat.sin_cos();
        if c.abs() < 1e-12 {
            break;
        }
        let one_m = 1.0 - e2 * s * s;
        let step = (authalic_q(e, e2, s) - q) * one_m * one_m / ((1.0 - e2) * 2.0 * c);
        lat = (lat - step).clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
        if step.abs() < 1e-15 {
            break;
        }
    }
    let _ = qp;
    lat
}

/// Latitude whose authalic `q` is `q`.
#[inline(always)]
fn lat_from_authalic_q(e: f64, e2: f64, q: f64, qp: f64) -> f64 {
    if e < 1e-12 {
        return (q / qp).clamp(-1.0, 1.0).asin();
    }
    if e2 <= 0.02 {
        let coeffs = authalic_beta_from_e2(e2);
        return lat_from_authalic_q_with_coeffs(e, e2, q, qp, 1.0 / qp, &coeffs);
    }
    let mut lat = (q / qp).clamp(-1.0, 1.0).asin();
    for _ in 0..6 {
        let (s, c) = lat.sin_cos();
        if c.abs() < 1e-12 {
            break;
        }
        let one_m = 1.0 - e2 * s * s;
        let step = (authalic_q(e, e2, s) - q) * one_m * one_m / ((1.0 - e2) * 2.0 * c);
        lat = (lat - step).clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
        if step.abs() < 1e-15 {
            break;
        }
    }
    lat
}

/// Krüger 4th-order third-flattening series for meridian distance:
/// returns `(rect_a, to_mu, from_mu)` where meridian arc length from the equator is
/// `M(lat) = rect_a * mu(lat)` and `mu(lat) = lat + Σ to_mu[i] * sin(2*(i+1)*lat)`.
/// On a sphere (`f == 0`), `rect_a == a` and both coefficient arrays are zero.
fn meridional_arc_series(ellip: Ellipsoid) -> (f64, [f64; 4], [f64; 4]) {
    let n = ellip.f / (2.0 - ellip.f);
    let (n2, n3, n4) = (n * n, n * n * n, n * n * n * n);
    let rect_a = (ellip.a / (1.0 + n)) * (1.0 + n2 / 4.0 + n4 / 64.0);
    let to_mu = [
        -1.5 * n + (9.0 / 16.0) * n3,
        (15.0 / 16.0) * n2 - (15.0 / 32.0) * n4,
        -(35.0 / 48.0) * n3,
        (315.0 / 512.0) * n4,
    ];
    let from_mu = [
        1.5 * n - (27.0 / 32.0) * n3,
        (21.0 / 16.0) * n2 - (55.0 / 32.0) * n4,
        (151.0 / 96.0) * n3,
        (1097.0 / 512.0) * n4,
    ];
    (rect_a, to_mu, from_mu)
}

/// Solve `asinh(tan(lat)) - e * atanh(e * sin(lat)) = psi` for geodetic latitude `lat` (rad),
/// using precomputed conformal-to-geodetic `delta` series on Earth-like ellipsoids.
#[inline(always)]
pub(crate) fn inverse_isometric_lat_with_delta(psi: f64, e: f64, delta: &[f64; 4]) -> f64 {
    if !psi.is_finite() {
        return if psi.is_nan() {
            f64::NAN
        } else {
            psi.signum() * std::f64::consts::FRAC_PI_2
        };
    }
    if psi.abs() > 35.0 {
        return psi.signum() * std::f64::consts::FRAC_PI_2;
    }
    let sinh_psi = psi.sinh();
    let chi = sinh_psi.atan();
    if e == 0.0 {
        return chi;
    }
    if e <= 0.2 {
        let cosh_psi = (1.0 + sinh_psi * sinh_psi).sqrt();
        let inv_cosh = 1.0 / cosh_psi;
        let sin_chi = sinh_psi * inv_cosh;
        return eval_sin2_series_from_sc(
            chi,
            2.0 * sin_chi * inv_cosh,
            1.0 - 2.0 * sin_chi * sin_chi,
            delta,
        );
    }
    let e2 = e * e;
    let mut lat = chi;
    for _ in 0..6 {
        let (sin_lat, cos_lat) = lat.sin_cos();
        if cos_lat.abs() < 1e-15 {
            break;
        }
        let f = (sin_lat / cos_lat).asinh() - e * (e * sin_lat).atanh() - psi;
        let df = (1.0 - e2) / (cos_lat * (1.0 - e2 * sin_lat * sin_lat));
        let step = f / df;
        lat = (lat - step).clamp(
            -std::f64::consts::FRAC_PI_2 + 1e-15,
            std::f64::consts::FRAC_PI_2 - 1e-15,
        );
        if step.abs() < 1e-13 {
            break;
        }
    }
    lat
}

/// Solve `asinh(tan(lat)) - e * atanh(e * sin(lat)) = psi` for geodetic latitude `lat` (rad).
#[inline(always)]
fn inverse_isometric_lat(psi: f64, e: f64) -> f64 {
    if e == 0.0 {
        if !psi.is_finite() {
            return if psi.is_nan() {
                f64::NAN
            } else {
                psi.signum() * std::f64::consts::FRAC_PI_2
            };
        }
        if psi.abs() > 35.0 {
            return psi.signum() * std::f64::consts::FRAC_PI_2;
        }
        return psi.sinh().atan();
    }
    let delta = conformal_delta_from_e(e);
    inverse_isometric_lat_with_delta(psi, e, &delta)
}

/// Structural bit-exact equality for CRS and projection parameter types.
///
/// Compares every `f64` field via [`f64::to_bits`] (distinguishing `-0.0` from `+0.0`) while
/// rejecting `NaN` (`false` if either side is `NaN`).
pub(crate) trait BitEq {
    fn bit_eq(&self, other: &Self) -> bool;
}

impl BitEq for f64 {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        !self.is_nan() && self.to_bits() == other.to_bits()
    }
}

impl<const N: usize> BitEq for [f64; N] {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        self.iter().zip(other.iter()).all(|(a, b)| a.bit_eq(b))
    }
}

impl BitEq for bool {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        self == other
    }
}

impl BitEq for i8 {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        self == other
    }
}

impl BitEq for SweepAxis {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        match self {
            Self::X => matches!(other, Self::X),
            Self::Y => matches!(other, Self::Y),
        }
    }
}

/// Exhaustive structural [`BitEq`] implementation: any newly added struct field fails to compile
/// until added here.
macro_rules! impl_bit_eq_struct {
    ($ty:ty { $($field:ident),+ $(,)? }) => {
        impl BitEq for $ty {
            #[inline]
            fn bit_eq(&self, other: &Self) -> bool {
                let Self { $($field),+ } = self;
                $(
                    if !BitEq::bit_eq($field, &other.$field) {
                        return false;
                    }
                )+
                true
            }
        }
    };
}

impl_bit_eq_struct!(Ellipsoid { a, f, e, e2 });

impl_bit_eq_struct!(HelmertTransform {
    local_ellip,
    dx,
    dy,
    dz,
    rx,
    ry,
    rz,
    scale,
});

impl_bit_eq_struct!(TransverseMercator {
    lon0,
    k0,
    false_easting,
    false_northing,
    e,
    rect_a,
    alpha,
    beta,
    delta,
    m0,
    unit,
});

impl_bit_eq_struct!(LambertConformalConic {
    a,
    e,
    lon0,
    n,
    f_const,
    rho0,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(PolarStereographic {
    a,
    e,
    lon0,
    south,
    scale_factor,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(Mercator {
    e,
    lon0,
    ak,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(Equirectangular {
    a,
    e2,
    lon0,
    lat0,
    cos_lat_ts,
    r_parallel,
    rect_a,
    m0,
    to_mu,
    from_mu,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(AlbersEqualArea {
    a,
    e,
    e2,
    lon0,
    n,
    c,
    rho0,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(LambertAzimuthalEqualArea {
    a,
    e,
    e2,
    lon0,
    lat0,
    pole,
    qp,
    rq,
    sin_b1,
    cos_b1,
    d,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(CylindricalEqualArea {
    a,
    e,
    e2,
    lon0,
    k0,
    qp,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(Geostationary {
    a,
    b,
    e2,
    ab2,
    ba2,
    h,
    big_h,
    lon0,
    sweep,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(ObliqueStereographic {
    e,
    lon0,
    k0,
    r,
    n,
    c,
    ln_c,
    chi0,
    sin_chi0,
    cos_chi0,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(SwissObliqueMercator {
    e,
    lon0,
    alpha,
    b0,
    sin_b0,
    cos_b0,
    k,
    r,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(HotineObliqueMercator {
    e,
    big_a,
    big_b,
    big_e,
    lat_c,
    lon_c,
    k0,
    lon0,
    gamma0,
    sin_gamma0,
    cos_gamma0,
    alpha_c,
    gamma_c,
    sin_gamma_c,
    cos_gamma_c,
    u_c,
    no_uoff,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(RotatedPole {
    grid_north_pole_lat,
    grid_north_pole_lon,
    north_pole_grid_lon,
    sin_phi_p,
    cos_phi_p,
    lam_p,
    lam_r0,
});

impl_bit_eq_struct!(Krovak {
    e,
    lat0,
    lon0,
    k0,
    alpha,
    sin_alpha_c,
    cos_alpha_c,
    s0,
    ln_k,
    n,
    rho0,
    east_north,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(Sinusoidal {
    a,
    e2,
    lon0,
    rect_a,
    to_mu,
    from_mu,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(EqualEarth {
    a,
    e,
    e2,
    lon0,
    qp,
    rq,
    false_easting,
    false_northing,
    unit,
});

impl_bit_eq_struct!(Mollweide {
    a,
    lon0,
    false_easting,
    false_northing,
    unit,
});

#[cfg(test)]
mod tests;
