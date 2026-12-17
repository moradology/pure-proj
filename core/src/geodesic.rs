//! Pure-Rust WGS84 ellipsoidal geodesic inverse and direct solvers.
//!
//! Implements Charles Karney's ellipsoidal geodesic algorithms (2013, *Algorithms for geodesics*,
//! Journal of Geodesy 87:43–55) on the WGS84 reference ellipsoid, including the antipodal astroid
//! starting guess and bracketed Newton iteration so all pairs — including nearly antipodal,
//! exact antipodal, polar, equatorial, coincident, and antimeridian-crossing pairs — converge to
//! sub-millimetre accuracy.

use core::f64::consts::PI;

#[cfg(feature = "std")]
use core::primitive::f64 as math;
#[cfg(not(feature = "std"))]
use libm as math;

#[inline]
fn sin_cos(x: f64) -> (f64, f64) {
    #[cfg(feature = "std")]
    return x.sin_cos();
    #[cfg(not(feature = "std"))]
    libm::sincos(x)
}

/// WGS84 semi-major axis in metres.
pub const WGS84_A: f64 = 6_378_137.0;
/// WGS84 flattening.
pub const WGS84_F: f64 = 1.0 / 298.257_223_563;
/// WGS84 semi-minor axis in metres.
pub const WGS84_B: f64 = WGS84_A * F1;
/// WGS84 first eccentricity squared.
pub const WGS84_E2: f64 = WGS84_F * (2.0 - WGS84_F);

/// Wrap a finite angle into `[-180, 180]`, preserving both endpoints.
#[doc(hidden)]
#[inline]
pub fn wrap_degrees(angle: f64) -> f64 {
    if (-180.0..=180.0).contains(&angle) {
        return angle;
    }
    let w = angle % 360.0;
    if w > 180.0 {
        w - 360.0
    } else if w < -180.0 {
        w + 360.0
    } else {
        w
    }
}

#[inline]
fn square(x: f64) -> f64 {
    x * x
}

/// Symmetric longitude normalisation for geographic (`EPSG:4326` / CRS84) coordinates.
///
/// Accepts finite longitudes within ±2 full turns (`[-720°, +720°]`) and wraps them
/// symmetrically into `[-180°, +180°]` (preserving `-180.0` and `+180.0`). Returns `None`
/// for non-finite or out-of-range values (`|lon| > 720°`).
#[inline]
pub fn normalize_geographic_lon(lon: f64) -> Option<f64> {
    if !lon.is_finite() || lon.abs() > 720.0 {
        return None;
    }
    Some(wrap_degrees(lon))
}

/// `1 - f` on WGS84.
const F1: f64 = 1.0 - WGS84_F;
/// Second eccentricity squared `e'^2 = e^2 / (1 - e^2)`.
const EP2: f64 = WGS84_E2 / (1.0 - WGS84_E2);
/// Third flattening `n = f / (2 - f)`.
const N: f64 = WGS84_F / (2.0 - WGS84_F);
/// Floor for `cos(beta)` at exact poles (`sqrt(f64::MIN_POSITIVE)`).
const TINY: f64 = 1.491_668_146_240_041_3e-154;
/// Machine-precision convergence tolerances (Karney 2013).
const TOL0: f64 = f64::EPSILON;
const TOL1: f64 = 200.0 * TOL0;
const TOL2: f64 = 1.490_116_119_384_765_6e-8; // sqrt(f64::EPSILON)
const TOLB: f64 = TOL0 * TOL2;
const XTHRESH: f64 = 1000.0 * TOL2;

/// Result of solving the WGS84 inverse geodesic problem between two points.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeodesicInverse {
    /// Geodesic arc length along the WGS84 ellipsoid in metres (`>= 0`).
    pub distance_m: f64,
    /// Initial forward azimuth at point 1 in degrees clockwise from north (`[-180, 180]`).
    pub azi1_deg: f64,
    /// Forward azimuth arriving at point 2 in degrees clockwise from north (`[-180, 180]`).
    pub azi2_deg: f64,
}

/// Result of solving the WGS84 direct geodesic problem from a start point, azimuth, and distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeodesicDirect {
    /// Destination longitude normalized into `[-180°, +180°]`.
    pub lon_deg: f64,
    /// Destination latitude in degrees (`[-90°, +90°]`).
    pub lat_deg: f64,
    /// Forward azimuth arriving at destination in degrees clockwise from north (`[-180, 180]`).
    pub azi2_deg: f64,
}

/// Unwrap `lon_deg` by whole multiples of 360° so it lies within `[-180°, +180°]` of `ref_lon_deg`.
#[inline]
pub fn unwrap_lon_near(lon_deg: f64, ref_lon_deg: f64) -> f64 {
    let r = (lon_deg - ref_lon_deg + 180.0) % 360.0;
    let diff = (if r < 0.0 { r + 360.0 } else { r }) - 180.0;
    ref_lon_deg + diff
}

/// Exact quadrant-reduced `(sin(deg), cos(deg))` so cardinal angles (`0°`, `±90°`, `±180°`)
/// yield exact `0.0` and `±1.0`.
#[inline]
fn sincosd(x_deg: f64) -> (f64, f64) {
    let mut r = x_deg % 360.0;
    let q = math::round(r / 90.0) as i64;
    r -= 90.0 * (q as f64);
    let (s, c) = sin_cos(r.to_radians());
    let (sinx, cosx) = match q.rem_euclid(4) {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    };
    (
        if sinx == 0.0 { 0.0 } else { sinx },
        if cosx == 0.0 { 0.0 } else { cosx },
    )
}

/// `max(v, +0.0)` that always yields `+0.0` (never `-0.0`) for zero or negative `v`.
///
/// `f64::max(-0.0, 0.0)` may return either signed zero (Rust 1.88 returns `-0.0`); feeding `-0.0`
/// into `atan2(y, -1)` gives `-pi` instead of `pi`, which collapsed exact antipodal distances to 0.
#[inline]
fn clamp_nonneg(v: f64) -> f64 {
    if v > 0.0 { v } else { 0.0 }
}

/// `atan2(y, x)` in degrees in `[-180, 180]` with exact quadrant symmetry.
#[inline]
fn atan2d(mut y: f64, mut x: f64) -> f64 {
    let mut q = 0_i32;
    if y.abs() > x.abs() {
        core::mem::swap(&mut x, &mut y);
        q = 2;
    }
    if x < 0.0 {
        q += 1;
        x = -x;
    }
    let ang = math::atan2(y, x).to_degrees();
    match q {
        1 => {
            if y >= 0.0 {
                180.0 - ang
            } else {
                -180.0 - ang
            }
        }
        2 => 90.0 - ang,
        3 => -90.0 + ang,
        _ => ang,
    }
}

/// Normalize `(x, y)` to a unit vector.
#[inline]
fn norm2(x: f64, y: f64) -> (f64, f64) {
    let r = math::hypot(x, y);
    if r == 0.0 { (0.0, 1.0) } else { (x / r, y / r) }
}

/// Normalize angle difference `lon2_deg - lon1_deg` into `(-180, 180]`.
#[inline]
fn ang_diff(lon1_deg: f64, lon2_deg: f64) -> f64 {
    let mut d = ((lon2_deg % 360.0) - (lon1_deg % 360.0)) % 360.0;
    if d <= -180.0 {
        d += 360.0;
    } else if d > 180.0 {
        d -= 360.0;
    }
    if d == -180.0 { 180.0 } else { d }
}

/// Clenshaw summation for `sum_{k=1..=n} c[k-1] * sin(2 * k * x)`.
#[inline]
fn sin_cos_series(sinx: f64, cosx: f64, c: &[f64]) -> f64 {
    let ar = 2.0 * (cosx - sinx) * (cosx + sinx);
    let mut y0 = 0.0;
    let mut y1 = 0.0;
    for &ck in c.iter().rev() {
        let y2 = y1;
        y1 = y0;
        y0 = ar * y1 - y2 + ck;
    }
    2.0 * sinx * cosx * y0
}

/// `A1(eps) - 1` (Karney 2013, Eq. 17).
#[inline]
fn a1m1f(eps: f64) -> f64 {
    let eps2 = eps * eps;
    let t = eps2 * (0.25 + eps2 * (1.0 / 64.0 + eps2 / 256.0));
    (t + eps) / (1.0 - eps)
}

/// `C1_l(eps)` for `l = 1..=6` (Karney 2013, Eq. 18).
#[inline]
fn c1f(eps: f64) -> [f64; 6] {
    let eps2 = eps * eps;
    let eps3 = eps2 * eps;
    let eps4 = eps2 * eps2;
    let eps5 = eps4 * eps;
    let eps6 = eps4 * eps2;
    [
        -0.5 * eps + (3.0 / 16.0) * eps3 - (1.0 / 32.0) * eps5,
        -(1.0 / 16.0) * eps2 + (1.0 / 32.0) * eps4 - (9.0 / 2048.0) * eps6,
        -(1.0 / 48.0) * eps3 + (3.0 / 256.0) * eps5,
        -(5.0 / 512.0) * eps4 + (3.0 / 512.0) * eps6,
        -(7.0 / 1280.0) * eps5,
        -(7.0 / 2048.0) * eps6,
    ]
}

/// `C1'_l(eps)` for `l = 1..=6` (Karney 2013, Eq. 21).
#[inline]
fn c1pf(eps: f64) -> [f64; 6] {
    let eps2 = eps * eps;
    let eps3 = eps2 * eps;
    let eps4 = eps2 * eps2;
    let eps5 = eps4 * eps;
    let eps6 = eps4 * eps2;
    [
        0.5 * eps - (9.0 / 32.0) * eps3 + (205.0 / 1536.0) * eps5,
        (5.0 / 16.0) * eps2 - (37.0 / 96.0) * eps4 + (1335.0 / 4096.0) * eps6,
        (29.0 / 96.0) * eps3 - (75.0 / 128.0) * eps5,
        (539.0 / 1536.0) * eps4 - (2391.0 / 2560.0) * eps6,
        (3467.0 / 7680.0) * eps5,
        (38081.0 / 61440.0) * eps6,
    ]
}

/// `A2(eps) - 1` (Karney 2013, Eq. 42).
#[inline]
fn a2m1f(eps: f64) -> f64 {
    let eps2 = eps * eps;
    let t = eps2 * (-0.75 + eps2 * (-7.0 / 64.0 - 11.0 * eps2 / 256.0));
    (t - eps) / (1.0 + eps)
}

/// `C2_l(eps)` for `l = 1..=6` (Karney 2013, Eq. 43).
#[inline]
fn c2f(eps: f64) -> [f64; 6] {
    let eps2 = eps * eps;
    let eps3 = eps2 * eps;
    let eps4 = eps2 * eps2;
    let eps5 = eps4 * eps;
    let eps6 = eps4 * eps2;
    [
        0.5 * eps + (1.0 / 16.0) * eps3 + (1.0 / 32.0) * eps5,
        (3.0 / 16.0) * eps2 + (1.0 / 32.0) * eps4 + (9.0 / 2048.0) * eps6,
        (5.0 / 48.0) * eps3 + (5.0 / 256.0) * eps5,
        (35.0 / 512.0) * eps4 + (7.0 / 512.0) * eps6,
        (63.0 / 1280.0) * eps5,
        (77.0 / 2048.0) * eps6,
    ]
}

/// `A3(eps)` for WGS84 third flattening `N` (Karney 2013, Eq. 24).
#[inline]
fn a3f(eps: f64) -> f64 {
    const A3_0: f64 = 1.0;
    const A3_1: f64 = -(0.5 - 0.5 * N);
    const A3_2: f64 = -(0.25 + 0.125 * N - 0.375 * N * N);
    const A3_3: f64 = -(1.0 / 16.0 + 3.0 * N / 16.0 + N * N / 16.0 - 5.0 * N * N * N / 16.0);
    const A3_4: f64 = -(3.0 / 64.0 + N / 32.0 + 5.0 * N * N / 32.0 + 5.0 * N * N * N / 128.0);
    const A3_5: f64 = -(3.0 / 128.0 + 5.0 * N / 128.0 + 5.0 * N * N / 256.0);
    A3_0 + eps * (A3_1 + eps * (A3_2 + eps * (A3_3 + eps * (A3_4 + eps * A3_5))))
}

/// `C3_l(eps)` for `l = 1..=5` on WGS84 (Karney 2013, Eq. 25).
#[inline]
fn c3f(eps: f64) -> [f64; 5] {
    let eps2 = eps * eps;
    let eps3 = eps2 * eps;
    let eps4 = eps2 * eps2;
    let eps5 = eps4 * eps;
    const N2: f64 = N * N;
    const N3: f64 = N2 * N;
    [
        (0.25 - 0.25 * N) * eps
            + (0.125 - 0.125 * N2) * eps2
            + (3.0 / 64.0 + 3.0 * N / 64.0 - N2 / 64.0 - 5.0 * N3 / 64.0) * eps3
            + (5.0 / 128.0 + N / 64.0 + N2 / 64.0) * eps4
            + (3.0 / 128.0 + 11.0 * N / 512.0) * eps5,
        (1.0 / 16.0 - 3.0 * N / 32.0 + N2 / 32.0) * eps2
            + (3.0 / 64.0 - N / 32.0 - 3.0 * N2 / 64.0 + N3 / 32.0) * eps3
            + (3.0 / 128.0 + N / 128.0 - 9.0 * N2 / 256.0) * eps4
            + (5.0 / 256.0 + N / 256.0) * eps5,
        (5.0 / 192.0 - 3.0 * N / 64.0 + 5.0 * N2 / 192.0 - N3 / 192.0) * eps3
            + (3.0 / 128.0 - 5.0 * N / 192.0 - N2 / 64.0) * eps4
            + (7.0 / 512.0 - N / 512.0) * eps5,
        (7.0 / 512.0 - 7.0 * N / 256.0 + 5.0 * N2 / 256.0) * eps4
            + (7.0 / 512.0 - 7.0 * N / 512.0) * eps5,
        (21.0 / 2560.0 - 9.0 * N / 512.0) * eps5,
    ]
}

/// Positive root `k` of the antipodal astroid quartic
/// `k^4 + 2*k^3 - (x^2 + y^2 - 1)*k^2 - 2*y^2*k - y^2 = 0` (Karney 2013, Appendix).
fn astroid(x: f64, y: f64) -> f64 {
    let p = x * x;
    let q = y * y;
    let r = (p + q - 1.0) / 6.0;
    if !(q == 0.0 && r <= 0.0) {
        let s = p * q / 4.0;
        let r2 = r * r;
        let r3 = r * r2;
        let disc = s * (s + 2.0 * r3);
        let mut u = r;
        if disc >= 0.0 {
            let mut t3 = s + r3;
            t3 += if t3 < 0.0 {
                -math::sqrt(disc)
            } else {
                math::sqrt(disc)
            };
            let t = math::cbrt(t3);
            u += t + if t != 0.0 { r2 / t } else { 0.0 };
        } else {
            let ang = math::atan2(math::sqrt(-disc), -(s + r3));
            u += 2.0 * r * math::cos(ang / 3.0);
        }
        let v = math::sqrt(u * u + q);
        let uv = if u < 0.0 { q / (v - u) } else { u + v };
        let w = (uv - q) / (2.0 * v);
        uv / (math::sqrt(uv + w * w) + w)
    } else {
        0.0
    }
}

/// Endpoint on the auxiliary sphere along a geodesic arc (`sin(sigma)`, `cos(sigma)`, `dn`).
#[derive(Clone, Copy)]
struct ArcEndpoint {
    ssig: f64,
    csig: f64,
    dn: f64,
}

/// Reduced-latitude endpoint for the inverse geodesic solver (`sin(beta)`, `cos(beta)`, `dn`).
#[derive(Clone, Copy)]
struct ReducedEndpoint {
    sbet: f64,
    cbet: f64,
    dn: f64,
}

/// Compute scaled distance `s12 / b` and reduced length `m12 / b` along the auxiliary sphere arc.
fn lengths(eps: f64, sig12: f64, p1: ArcEndpoint, p2: ArcEndpoint, need_m12: bool) -> (f64, f64) {
    let a1m1 = a1m1f(eps);
    let c1 = c1f(eps);
    let ab1 = (1.0 + a1m1)
        * (sin_cos_series(p2.ssig, p2.csig, &c1) - sin_cos_series(p1.ssig, p1.csig, &c1));
    let s12b = (1.0 + a1m1) * sig12 + ab1;
    let m12b = if need_m12 {
        let a2m1 = a2m1f(eps);
        let c2 = c2f(eps);
        let ab2 = (1.0 + a2m1)
            * (sin_cos_series(p2.ssig, p2.csig, &c2) - sin_cos_series(p1.ssig, p1.csig, &c2));
        let j12 = (a1m1 - a2m1) * sig12 + (ab1 - ab2);
        p2.dn * (p1.csig * p2.ssig) - p1.dn * (p1.ssig * p2.csig) - p1.csig * p2.csig * j12
    } else {
        0.0
    };
    (s12b, m12b)
}

/// Result of evaluating `lambda12(alpha1) - target` and its derivative `d(lambda12)/d(alpha1)`.
struct Lambda12Eval {
    v: f64,
    dv: f64,
    salp2: f64,
    calp2: f64,
    sig12: f64,
    ssig1: f64,
    csig1: f64,
    ssig2: f64,
    csig2: f64,
    eps: f64,
}

/// Evaluate `lambda12(alpha1) - lam12_target` and `d(lambda12)/d(alpha1)` in the canonical domain
/// (`lat1 <= 0`, `lat1 <= lat2 <= -lat1`, `lon12 in (0, 180)`).
fn eval_lambda12(
    p1: ReducedEndpoint,
    p2: ReducedEndpoint,
    alp1: (f64, f64),
    lam120: (f64, f64),
    diffp: bool,
) -> Lambda12Eval {
    let (salp1, mut calp1) = alp1;
    let (slam120, clam120) = lam120;
    let ReducedEndpoint {
        sbet: sbet1,
        cbet: cbet1,
        dn: dn1,
    } = p1;
    let ReducedEndpoint {
        sbet: sbet2,
        cbet: cbet2,
        dn: dn2,
    } = p2;
    if sbet1 == 0.0 && calp1 == 0.0 {
        // Break degeneracy on the equator.
        calp1 = -TINY;
    }

    let salp0 = salp1 * cbet1;
    let calp0 = math::hypot(calp1, salp1 * sbet1);

    let (ssig1, csig1) = norm2(sbet1, calp1 * cbet1);
    let somg1 = salp0 * ssig1;
    let comg1 = csig1;

    // cos(bet2)^2 - cos(bet1)^2 >= 0 computed without cancellation.
    let cbet2_sq_m_cbet1_sq = if cbet1 < -sbet1 {
        (cbet2 - cbet1) * (cbet2 + cbet1)
    } else {
        (sbet1 - sbet2) * (sbet1 + sbet2)
    };
    let salp2 = if cbet2 != cbet1 { salp0 / cbet2 } else { salp1 };
    let calp2 = if cbet2 != cbet1 || sbet2.abs() != -sbet1 {
        math::sqrt(square(calp1 * cbet1) + clamp_nonneg(cbet2_sq_m_cbet1_sq)) / cbet2
    } else {
        calp1.abs()
    };

    let (ssig2, csig2) = norm2(sbet2, calp2 * cbet2);
    let somg2 = salp0 * ssig2;
    let comg2 = csig2;

    let ssig12 = clamp_nonneg(csig1 * ssig2 - ssig1 * csig2);
    let csig12 = csig1 * csig2 + ssig1 * ssig2;
    let sig12 = math::atan2(ssig12, csig12);

    let somg12 = clamp_nonneg(comg1 * somg2 - somg1 * comg2);
    let comg12 = comg1 * comg2 + somg1 * somg2;

    let k2 = calp0 * calp0 * EP2;
    let eps = k2 / (2.0 * (1.0 + math::sqrt(1.0 + k2)) + k2);
    let c3 = c3f(eps);
    let b312 = sin_cos_series(ssig2, csig2, &c3) - sin_cos_series(ssig1, csig1, &c3);
    let eta = -WGS84_F * salp0 * a3f(eps) * (sig12 + b312);

    // Residual v = (omg12 - lam12_target) + eta, computed via angle subtraction to avoid
    // cancellation near pi.
    let domg12 = math::atan2(
        somg12 * clam120 - comg12 * slam120,
        comg12 * clam120 + somg12 * slam120,
    );
    let v = domg12 + eta;

    let dv = if diffp {
        if calp2 == 0.0 {
            -2.0 * F1 * dn1 / sbet1
        } else {
            let (_, m12b) = lengths(
                eps,
                sig12,
                ArcEndpoint {
                    ssig: ssig1,
                    csig: csig1,
                    dn: dn1,
                },
                ArcEndpoint {
                    ssig: ssig2,
                    csig: csig2,
                    dn: dn2,
                },
                true,
            );
            F1 * dn2 * (m12b / (calp2 * cbet2))
        }
    } else {
        0.0
    };

    Lambda12Eval {
        v,
        dv,
        salp2,
        calp2,
        sig12,
        ssig1,
        csig1,
        ssig2,
        csig2,
        eps,
    }
}

/// Initial azimuth guess for Newton iteration in the canonical domain (Karney 2013, Section 5).
fn inverse_start(
    p1: ReducedEndpoint,
    p2: ReducedEndpoint,
    lam12: f64,
    slam12: f64,
    clam12: f64,
) -> (f64, f64) {
    let ReducedEndpoint {
        sbet: sbet1,
        cbet: cbet1,
        dn: dn1,
    } = p1;
    let ReducedEndpoint {
        sbet: sbet2,
        cbet: cbet2,
        dn: dn2,
    } = p2;
    let sbet12 = sbet2 * cbet1 - cbet2 * sbet1;
    let cbet12 = cbet2 * cbet1 + sbet2 * sbet1;
    let sbet12a = sbet2 * cbet1 + cbet2 * sbet1;

    let shortline = cbet12 >= 0.0 && sbet12 < 0.5 && cbet2 * lam12 < 0.5;
    let (somg12, comg12) = if shortline {
        let sbetm2 = square((sbet1 + sbet2) * 0.5);
        let cbetm2 = square((cbet1 + cbet2) * 0.5);
        let dnm = math::sqrt(1.0 + EP2 * sbetm2 / (sbetm2 + cbetm2));
        let omg12 = lam12 / (F1 * dnm);
        sin_cos(omg12)
    } else {
        (slam12, clam12)
    };

    let salp1 = cbet2 * somg12;
    let calp1 = if comg12 >= 0.0 {
        sbet12 + cbet2 * sbet1 * somg12 * somg12 / (1.0 + comg12)
    } else {
        sbet12a - cbet2 * sbet1 * somg12 * somg12 / (1.0 - comg12)
    };

    let ssig12 = math::hypot(salp1, calp1);
    let csig12 = sbet1 * sbet2 + cbet1 * cbet2 * comg12;

    if shortline || csig12 >= 0.0 || ssig12 >= 6.0 * WGS84_F * PI * cbet1 * cbet1 {
        return if salp1 > 0.0 {
            norm2(salp1, calp1)
        } else {
            (1.0, 0.0)
        };
    }

    // Nearly antipodal regime: solve the astroid equation on the auxiliary sphere.
    let lam12s = math::atan2(slam12, -clam12);
    let k2 = cbet1 * cbet1 * EP2;
    let eps = k2 / (2.0 * (1.0 + math::sqrt(1.0 + k2)) + k2);
    let lamscale = WGS84_F * cbet1 * a3f(eps) * PI;
    let betscale = lamscale * cbet1;
    let x = -lam12s / lamscale;
    let y = sbet12a / betscale;

    if y > -TOL1 && x > -1.0 - XTHRESH {
        let s = (-x).clamp(0.0, 1.0);
        let c = -math::sqrt(clamp_nonneg(1.0 - s * s));
        let _ = (dn1, dn2);
        (s, c)
    } else {
        let k = astroid(x, y);
        norm2(-x / (1.0 + k), y / k)
    }
}

/// Solve the WGS84 inverse geodesic problem from `(lon1_deg, lat1_deg)` to `(lon2_deg, lat2_deg)`.
///
/// Returns `NaN` for all fields when any input coordinate is non-finite or either latitude is
/// outside `[-90°, +90°]`.
///
/// # Examples
///
/// ```
/// use pure_proj_core::geodesic::inverse;
///
/// let inv = inverse(0.0, 0.0, 1.0, 0.0);
/// assert!((inv.distance_m - 111_319.491).abs() < 1e-3);
/// assert!((inv.azi1_deg - 90.0).abs() < 1e-9);
/// ```
pub fn inverse(lon1_deg: f64, lat1_deg: f64, lon2_deg: f64, lat2_deg: f64) -> GeodesicInverse {
    let solution = inverse_solution(lon1_deg, lat1_deg, lon2_deg, lat2_deg);
    GeodesicInverse {
        distance_m: solution.distance_m,
        azi1_deg: atan2d(solution.salp1, solution.calp1),
        azi2_deg: atan2d(solution.salp2, solution.calp2),
    }
}

/// Return WGS84 geodesic distance in metres without converting the endpoint
/// directions to bearings. Coordinates are longitude and latitude in degrees.
/// Invalid coordinates return NaN, as in [`inverse`].
///
/// ```
/// use pure_proj_core::geodesic::distance_m;
/// assert!((distance_m(0., 0., 1., 0.) - 111_319.491).abs() < 0.001);
/// ```
pub fn distance_m(lon1_deg: f64, lat1_deg: f64, lon2_deg: f64, lat2_deg: f64) -> f64 {
    inverse_solution(lon1_deg, lat1_deg, lon2_deg, lat2_deg).distance_m
}

// Keep the directions in sine/cosine form until a caller needs azimuths.
struct InverseSolution {
    distance_m: f64,
    salp1: f64,
    calp1: f64,
    salp2: f64,
    calp2: f64,
}

fn inverse_solution(lon1_deg: f64, lat1_deg: f64, lon2_deg: f64, lat2_deg: f64) -> InverseSolution {
    if !lon1_deg.is_finite()
        || !lat1_deg.is_finite()
        || !lon2_deg.is_finite()
        || !lat2_deg.is_finite()
        || !(-90.0..=90.0).contains(&lat1_deg)
        || !(-90.0..=90.0).contains(&lat2_deg)
    {
        return InverseSolution {
            distance_m: f64::NAN,
            salp1: f64::NAN,
            calp1: f64::NAN,
            salp2: f64::NAN,
            calp2: f64::NAN,
        };
    }
    let mut lat1 = lat1_deg;
    let mut lat2 = lat2_deg;
    let mut lon12 = ang_diff(lon1_deg, lon2_deg);

    // Coincident endpoints (including same pole at any longitude).
    if lat1 == lat2 && (lon12 == 0.0 || lat1.abs() == 90.0) {
        return InverseSolution {
            distance_m: 0.0,
            salp1: 0.,
            calp1: 1.,
            salp2: 0.,
            calp2: 1.,
        };
    }

    // Canonicalize into lat1 <= 0, lat1 <= lat2 <= -lat1, lon12 in [0, 180].
    let lonsign = if lon12 < 0.0 {
        lon12 = -lon12;
        -1.0
    } else {
        1.0
    };
    let swapp = if lat1.abs() < lat2.abs() {
        core::mem::swap(&mut lat1, &mut lat2);
        -1.0
    } else {
        1.0
    };
    let latsign = if lat1 > 0.0 {
        lat1 = -lat1;
        lat2 = -lat2;
        -1.0
    } else {
        1.0
    };

    let (sphi1, cphi1) = sincosd(lat1);
    let (sphi2, cphi2) = sincosd(lat2);
    let (sbet1, mut cbet1) = norm2(F1 * sphi1, cphi1);
    let (sbet2, mut cbet2) = norm2(F1 * sphi2, cphi2);
    cbet1 = cbet1.max(TINY);
    cbet2 = cbet2.max(TINY);
    let dn1 = math::sqrt(1.0 + EP2 * sbet1 * sbet1);
    let dn2 = math::sqrt(1.0 + EP2 * sbet2 * sbet2);

    let (slam12, clam12) = sincosd(lon12);
    let lam12 = lon12.to_radians();

    let p1 = ReducedEndpoint {
        sbet: sbet1,
        cbet: cbet1,
        dn: dn1,
    };
    let p2 = ReducedEndpoint {
        sbet: sbet2,
        cbet: cbet2,
        dn: dn2,
    };

    let (s12, mut salp1, mut calp1, mut salp2, mut calp2) = if lat1 == -90.0 {
        // Meridian from South Pole (covers all polar endpoints via canonicalization).
        let (sa1, ca1) = (slam12, clam12);
        let (sa2, ca2) = (0.0, 1.0);
        let (ssig1, csig1) = (-1.0, 0.0);
        let (ssig2, csig2) = (sbet2, cbet2);
        let sig12 = math::atan2(cbet2, -sbet2);
        let eps = EP2 / (2.0 * (1.0 + math::sqrt(1.0 + EP2)) + EP2);
        let (s12b, _) = lengths(
            eps,
            sig12,
            ArcEndpoint {
                ssig: ssig1,
                csig: csig1,
                dn: dn1,
            },
            ArcEndpoint {
                ssig: ssig2,
                csig: csig2,
                dn: dn2,
            },
            false,
        );
        (WGS84_B * s12b, sa1, ca1, sa2, ca2)
    } else if lon12 == 0.0 || lon12 == 180.0 {
        // Meridian (same longitude or exact opposite meridians / antipodes).
        let ca1 = if lon12 == 0.0 { 1.0 } else { -1.0 };
        let (sa1, sa2, ca2) = (0.0, 0.0, 1.0);
        let (ssig1, csig1) = (sbet1, ca1 * cbet1);
        let (ssig2, csig2) = (sbet2, cbet2);
        let ssig12 = clamp_nonneg(csig1 * ssig2 - ssig1 * csig2);
        let csig12 = csig1 * csig2 + ssig1 * ssig2;
        let sig12 = math::atan2(ssig12, csig12);
        let eps = EP2 / (2.0 * (1.0 + math::sqrt(1.0 + EP2)) + EP2);
        let (s12b, _) = lengths(
            eps,
            sig12,
            ArcEndpoint {
                ssig: ssig1,
                csig: csig1,
                dn: dn1,
            },
            ArcEndpoint {
                ssig: ssig2,
                csig: csig2,
                dn: dn2,
            },
            false,
        );
        (WGS84_B * s12b, sa1, ca1, sa2, ca2)
    } else if lat1 == 0.0 && lat2 == 0.0 && lon12 <= 180.0 * F1 {
        // Strictly equatorial geodesic.
        (WGS84_A * lam12, 1.0, 0.0, 1.0, 0.0)
    } else {
        // General ellipsoidal inverse via Karney's bracketed Newton iteration.
        let (mut sa1, mut ca1) = inverse_start(p1, p2, lam12, slam12, clam12);
        let (mut sa1a, mut ca1a) = (TINY, 1.0);
        let (mut sa1b, mut ca1b) = (TINY, -1.0);
        let mut tripn = false;
        let mut tripb = false;

        let mut last_eval = eval_lambda12(p1, p2, (sa1, ca1), (slam12, clam12), true);

        for iter in 0..100 {
            if iter > 0 {
                last_eval = eval_lambda12(p1, p2, (sa1, ca1), (slam12, clam12), !tripn);
            }
            let v = last_eval.v;
            if tripb || v.abs() <= if tripn { 8.0 } else { 1.0 } * TOL0 {
                break;
            }
            if v > 0.0 && (iter > 10 || ca1 / sa1 > ca1b / sa1b) {
                sa1b = sa1;
                ca1b = ca1;
            } else if v < 0.0 && (iter > 10 || ca1 / sa1 < ca1a / sa1a) {
                sa1a = sa1;
                ca1a = ca1;
            }

            if !tripn && last_eval.dv > 0.0 {
                let dalp1 = -v / last_eval.dv;
                if dalp1.abs() < PI {
                    let (sd, cd) = sin_cos(dalp1);
                    let nsa1 = sa1 * cd + ca1 * sd;
                    let nca1 = ca1 * cd - sa1 * sd;
                    if nsa1 > 0.0 {
                        let (nsa1, nca1) = norm2(nsa1, nca1);
                        tripn = v.abs() <= 16.0 * TOL0;
                        sa1 = nsa1;
                        ca1 = nca1;
                        continue;
                    }
                }
            }

            // Bisect the bracket if Newton step was unusable or out of range.
            let (nsa1, nca1) = norm2(0.5 * (sa1a + sa1b), 0.5 * (ca1a + ca1b));
            tripb = (sa1a - nsa1).abs() + (ca1a - nca1).abs() < TOLB
                || (sa1b - nsa1).abs() + (ca1b - nca1).abs() < TOLB;
            sa1 = nsa1;
            ca1 = nca1;
            tripn = false;
        }

        let (s12b, _) = lengths(
            last_eval.eps,
            last_eval.sig12,
            ArcEndpoint {
                ssig: last_eval.ssig1,
                csig: last_eval.csig1,
                dn: dn1,
            },
            ArcEndpoint {
                ssig: last_eval.ssig2,
                csig: last_eval.csig2,
                dn: dn2,
            },
            false,
        );
        (WGS84_B * s12b, sa1, ca1, last_eval.salp2, last_eval.calp2)
    };

    // Undo canonicalization flips on azimuths.
    if swapp < 0.0 {
        core::mem::swap(&mut salp1, &mut salp2);
        core::mem::swap(&mut calp1, &mut calp2);
    }
    salp1 *= lonsign;
    salp2 *= lonsign;
    calp1 *= swapp * latsign;
    calp2 *= swapp * latsign;

    InverseSolution {
        distance_m: if s12.is_finite() {
            clamp_nonneg(s12)
        } else {
            f64::NAN
        },
        salp1,
        calp1,
        salp2,
        calp2,
    }
}

/// Solve the WGS84 direct geodesic problem from `(lon1_deg, lat1_deg)`, forward azimuth `azi1_deg`,
/// and arc length `distance_m` along the ellipsoid.
///
/// # Examples
///
/// ```
/// use pure_proj_core::geodesic::direct;
///
/// let end = direct(0.0, 0.0, 90.0, 111_319.490_793);
/// assert!((end.lon_deg - 1.0).abs() < 1e-7);
/// assert!(end.lat_deg.abs() < 1e-12);
/// ```
pub fn direct(lon1_deg: f64, lat1_deg: f64, azi1_deg: f64, distance_m: f64) -> GeodesicDirect {
    if !lon1_deg.is_finite()
        || !lat1_deg.is_finite()
        || !azi1_deg.is_finite()
        || !distance_m.is_finite()
        || !(-90.0..=90.0).contains(&lat1_deg)
    {
        return GeodesicDirect {
            lon_deg: f64::NAN,
            lat_deg: f64::NAN,
            azi2_deg: f64::NAN,
        };
    }
    let lon = wrap_degrees(lon1_deg);
    if distance_m.abs() <= 1e-12 {
        return GeodesicDirect {
            lon_deg: lon,
            lat_deg: lat1_deg,
            azi2_deg: wrap_degrees(azi1_deg),
        };
    }

    let lat1 = lat1_deg;
    let (sphi1, cphi1) = sincosd(lat1);
    let (sbet1, mut cbet1) = norm2(F1 * sphi1, cphi1);
    cbet1 = cbet1.max(TINY);

    let (salp1, calp1) = sincosd(azi1_deg);
    let salp0 = salp1 * cbet1;
    let calp0 = math::hypot(calp1, salp1 * sbet1);

    let (ssig1, csig1) = if sbet1 == 0.0 && calp1 == 0.0 {
        (0.0, 1.0)
    } else {
        norm2(sbet1, calp1 * cbet1)
    };
    let somg1 = salp0 * ssig1;
    let comg1 = csig1;

    let k2 = calp0 * calp0 * EP2;
    let eps = k2 / (2.0 * (1.0 + math::sqrt(1.0 + k2)) + k2);
    let a1m1 = a1m1f(eps);
    let c1 = c1f(eps);
    let c1p = c1pf(eps);

    let b11 = sin_cos_series(ssig1, csig1, &c1);
    let (s, c) = sin_cos(b11);
    let stau1 = ssig1 * c + csig1 * s;
    let ctau1 = csig1 * c - ssig1 * s;

    let tau12 = distance_m / (WGS84_B * (1.0 + a1m1));
    let (s_tau12, c_tau12) = sin_cos(tau12);
    let stau2 = stau1 * c_tau12 + ctau1 * s_tau12;
    let ctau2 = ctau1 * c_tau12 - stau1 * s_tau12;

    let b12 = -sin_cos_series(stau2, ctau2, &c1p);
    let sig12 = tau12 - (b12 - b11);
    let (ssig12, csig12) = sin_cos(sig12);

    let ssig2 = ssig1 * csig12 + csig1 * ssig12;
    let csig2 = csig1 * csig12 - ssig1 * ssig12;

    let sbet2 = calp0 * ssig2;
    let cbet2 = math::hypot(salp0, calp0 * csig2);
    let lat2_deg = atan2d(sbet2, F1 * cbet2).clamp(-90.0, 90.0);

    let somg2 = salp0 * ssig2;
    let comg2 = csig2;
    let omg12 = math::atan2(somg2 * comg1 - comg2 * somg1, comg2 * comg1 + somg2 * somg1);

    let c3 = c3f(eps);
    let b312 = sin_cos_series(ssig2, csig2, &c3) - sin_cos_series(ssig1, csig1, &c3);
    let lam12 = omg12 - WGS84_F * salp0 * a3f(eps) * (sig12 + b312);

    let lon_deg = wrap_degrees(lon + lam12.to_degrees());
    let azi2_deg = atan2d(salp0, calp0 * csig2);

    GeodesicDirect {
        lon_deg,
        lat_deg: lat2_deg,
        azi2_deg,
    }
}

#[cfg(test)]
mod tests;
