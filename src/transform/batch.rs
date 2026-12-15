//! Hoisted, zero-allocation batch coordinate transforms for [`Transformer`].
//!
//! All batch paths operate on stack-resident Structure-of-Arrays (SoA) chunks of [`CHUNK`]
//! points so LLVM can auto-vectorize arithmetic and domain checks, and hoist projection,
//! datum, unit-scale, and identity dispatch outside the per-point loop.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::{CrsModel, Transformer};

type BorrowedTransformer<'a> = Transformer<&'a CrsModel, &'a CrsModel>;
use crate::crs::{DatumBridge, Projection, normalize_lon};
use crate::ellipsoid::{
    AlbersEqualArea, LambertConformalConic, Mercator, PolarStereographic, TransverseMercator,
    authalic_beta_from_e2, authalic_q, clenshaw_sin2_complex, conformal_delta_from_e,
    inverse_isometric_lat_with_delta, lat_from_authalic_q_with_coeffs,
    lat_from_isometric_t_with_delta, wrap_dlon,
};
use crate::tiles::{ORIGIN_SHIFT, WEB_MERCATOR_R, mercator_to_lonlat_deg};

/// Stack chunk length (64 × 8 B = 512 B per coordinate array, fits comfortably in L1).
pub(super) const CHUNK: usize = 64;

const DEG_TO_RAD: f64 = PI / 180.0;
const RAD_TO_DEG: f64 = 180.0 / PI;
const INV_R: f64 = 1.0 / WEB_MERCATOR_R;
const DEG_TO_MERC: f64 = DEG_TO_RAD * WEB_MERCATOR_R;

/// Exact-to-1-ULP `atanh(x)` polynomial for `|x| <= 0.09` (covers all Earth ellipsoids).
#[inline(always)]
fn atanh_small(x: f64) -> f64 {
    let x2 = x * x;
    let p = 1.0 / 13.0;
    let p = 1.0 / 11.0 + x2 * p;
    let p = 1.0 / 9.0 + x2 * p;
    let p = 1.0 / 7.0 + x2 * p;
    let p = 1.0 / 5.0 + x2 * p;
    let p = 1.0 / 3.0 + x2 * p;
    x + x * x2 * p
}

/// Exact-to-1-ULP `(sinh(u), cosh(u))` polynomial for `|u| <= 0.01` (e.g. `e * atanh(e * sin_lat)`).
#[inline(always)]
fn sinh_cosh_small(u: f64) -> (f64, f64) {
    let u2 = u * u;
    let s = u * (1.0 + u2 * (1.0 / 6.0 + u2 * (1.0 / 120.0)));
    let c = 1.0 + u2 * (0.5 + u2 * (1.0 / 24.0 + u2 * (1.0 / 720.0)));
    (s, c)
}

/// Fast, sub-ULP spherical Mercator isometric latitude `asinh(tan(lat_rad))` on `(-pi/2, pi/2)`.
#[inline(always)]
fn mercator_psi_from_rad(lat_rad: f64) -> f64 {
    let (s, c) = lat_rad.sin_cos();
    ((1.0 + s.abs()) / c).ln().copysign(s)
}

/// Returns `true` when `(dx * dx + dy * dy).sqrt()` cannot overflow or underflow to zero for
/// non-zero `(dx, dy)` (exact zero `(0.0, 0.0)` is also allowed).
#[inline(always)]
fn safe_hypot_domain(dx: f64, dy: f64) -> bool {
    let ax = dx.abs();
    let ay = dy.abs();
    (ax < 1e100) & (ay < 1e100) & ((ax > 1e-100) | (ay > 1e-100) | ((dx == 0.0) & (dy == 0.0)))
}

#[inline(always)]
fn wrap_rad(lon: f64) -> f64 {
    if lon.abs() > PI {
        ((lon + PI).rem_euclid(TAU)) - PI
    } else {
        lon
    }
}

#[inline(always)]
fn wrap_deg_fast(lon_deg: f64) -> f64 {
    if lon_deg.abs() > 180.0 {
        normalize_lon(lon_deg)
    } else {
        lon_deg
    }
}

// ---------------------------------------------------------------------------
// Precomputed loop-invariant parameter blocks + shared inline kernels
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct TmForwardPre {
    lon0: f64,
    e: f64,
    small_e: bool,
    alpha: [f64; 6],
    scale: f64,
    fe: f64,
    fn_adj: f64,
}

impl TmForwardPre {
    #[inline]
    fn from(tm: &TransverseMercator) -> Self {
        Self {
            lon0: tm.lon0,
            e: tm.e,
            small_e: tm.e <= 0.09,
            alpha: tm.alpha,
            scale: (tm.k0 * tm.rect_a) / tm.unit,
            fe: tm.false_easting,
            fn_adj: tm.false_northing - tm.m0 / tm.unit,
        }
    }

    #[inline(always)]
    fn project_from_t_dlon(&self, t: f64, dlon: f64) -> (f64, f64) {
        let (sin_dlon, cos_dlon) = dlon.sin_cos();
        let xi_p = t.atan2(cos_dlon);
        let h = (t * t + cos_dlon * cos_dlon).sqrt();
        let eta_p = ((sin_dlon.abs() + (sin_dlon * sin_dlon + h * h).sqrt()) / h)
            .ln()
            .copysign(sin_dlon);
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi_p, eta_p, &self.alpha);
        let eta = eta_p + d_eta;
        if eta.abs() > TransverseMercator::MAX_ETA {
            return (f64::NAN, f64::NAN);
        }
        (
            self.fe + self.scale * eta,
            self.fn_adj + self.scale * (xi_p + d_xi),
        )
    }

    #[inline(always)]
    fn project_rad(&self, dlon: f64, lat_rad: f64) -> (f64, f64) {
        let (sin_lat, cos_lat) = lat_rad.sin_cos();
        let (sinh_u, cosh_u) = if self.small_e {
            let u = self.e * atanh_small(self.e * sin_lat);
            sinh_cosh_small(u)
        } else {
            let u = self.e * (self.e * sin_lat).atanh();
            let su = u.sinh();
            (su, (1.0 + su * su).sqrt())
        };
        let t = (sin_lat * cosh_u - sinh_u) / cos_lat;
        self.project_from_t_dlon(t, dlon)
    }
}

#[derive(Clone, Copy)]
struct TmInversePre<'a> {
    tm: &'a TransverseMercator,
    scale_in: f64,
    m0_scaled: f64,
}

impl<'a> TmInversePre<'a> {
    #[inline]
    fn from(tm: &'a TransverseMercator) -> Self {
        let inv_kr = 1.0 / (tm.k0 * tm.rect_a);
        Self {
            tm,
            scale_in: tm.unit * inv_kr,
            m0_scaled: tm.m0 * inv_kr,
        }
    }
}

#[derive(Clone, Copy)]
struct AlbersForwardPre {
    e: f64,
    one_m_e2: f64,
    inv_2e: f64,
    is_sphere: bool,
    lon0: f64,
    n: f64,
    c: f64,
    a_over_n_unit: f64,
    fe: f64,
    fn_plus_rho0: f64,
}

impl AlbersForwardPre {
    #[inline]
    fn from(al: &AlbersEqualArea) -> Self {
        let is_sphere = al.e < 1e-12;
        Self {
            e: al.e,
            one_m_e2: 1.0 - al.e2,
            inv_2e: if is_sphere { 0.0 } else { 0.5 / al.e },
            is_sphere,
            lon0: al.lon0,
            n: al.n,
            c: al.c,
            a_over_n_unit: al.a / (al.n * al.unit),
            fe: al.false_easting,
            fn_plus_rho0: al.false_northing + al.rho0 / al.unit,
        }
    }

    #[inline(always)]
    fn project_from_sin_lat_lon(&self, sin_lat: f64, lon_rad: f64) -> (f64, f64) {
        let q = if self.is_sphere {
            2.0 * sin_lat
        } else {
            let es = self.e * sin_lat;
            self.one_m_e2
                * (sin_lat / (1.0 - es * es) - self.inv_2e * ((1.0 - es) / (1.0 + es)).ln())
        };
        let rho_u = self.a_over_n_unit * (self.c - self.n * q).max(0.0).sqrt();
        let theta = self.n * wrap_dlon(lon_rad - self.lon0);
        let (st, ct) = theta.sin_cos();
        (self.fe + rho_u * st, self.fn_plus_rho0 - rho_u * ct)
    }
}

#[derive(Clone, Copy)]
struct AlbersInversePre {
    e: f64,
    e2: f64,
    lon0: f64,
    inv_n: f64,
    n_over_a: f64,
    c: f64,
    rho0: f64,
    sign: f64,
    fe: f64,
    fn_: f64,
    unit: f64,
    qp: f64,
    qp_scalar: f64,
    inv_qp: f64,
    beta_coeffs: [f64; 4],
    al: AlbersEqualArea,
}

impl AlbersInversePre {
    /// `|q| / qp` above which a point is handed to the scalar inverse. Must stay below
    /// [`AlbersEqualArea::POLAR_Q_FRACTION`].
    const SCALAR_Q_FRACTION: f64 = 0.98;

    #[inline]
    fn from(al: &AlbersEqualArea) -> Self {
        let qp = authalic_q(al.e, al.e2, 1.0);
        Self {
            e: al.e,
            e2: al.e2,
            lon0: al.lon0,
            inv_n: 1.0 / al.n,
            n_over_a: al.n / al.a,
            c: al.c,
            rho0: al.rho0,
            sign: if al.n >= 0.0 { 1.0 } else { -1.0 },
            fe: al.false_easting,
            fn_: al.false_northing,
            unit: al.unit,
            qp,
            qp_scalar: Self::SCALAR_Q_FRACTION * qp,
            inv_qp: 1.0 / qp,
            beta_coeffs: authalic_beta_from_e2(al.e2),
            al: *al,
        }
    }

    /// `(lon, lat)` in radians, or `None` outside the projection's domain.
    ///
    /// The fast path covers `|q| <= SCALAR_Q_FRACTION * qp`. Everything beyond it (the polar
    /// cap, the pole snap, and the domain boundary) goes through the scalar
    /// [`AlbersEqualArea::inverse_dx_dy`], because there a 1-ULP difference between this
    /// kernel's `sqrt(dx² + dy²)` and the scalar `hypot` decides between the pole and a point
    /// decimetres away from it. The margin below the scalar's own switch at
    /// [`AlbersEqualArea::POLAR_Q_FRACTION`] is many orders of magnitude wider than the
    /// rounding difference in `q`, so the two paths always take the same latitude branch.
    #[inline(always)]
    fn unproject_dx_dy(&self, dx: f64, dy: f64) -> Option<(f64, f64)> {
        let rho = (dx * dx + dy * dy).sqrt();
        let rn = rho * self.n_over_a;
        let q = (self.c - rn * rn) * self.inv_n;
        if q.is_nan() || q.abs() > self.qp_scalar {
            return self.unproject_dx_dy_scalar(dx, dy);
        }
        let dlon = if rho <= 1e-6 {
            0.0
        } else {
            let theta = (self.sign * dx).atan2(self.sign * dy);
            let dlon = theta * self.inv_n;
            if dlon.abs() > PI + 1e-9 {
                return None;
            }
            dlon
        };
        let lat = lat_from_authalic_q_with_coeffs(
            self.e,
            self.e2,
            q,
            self.qp,
            self.inv_qp,
            &self.beta_coeffs,
        );
        Some((self.lon0 + dlon, lat))
    }

    #[cold]
    #[inline(never)]
    fn unproject_dx_dy_scalar(&self, dx: f64, dy: f64) -> Option<(f64, f64)> {
        let (lon, lat) = self.al.inverse_dx_dy(dx, dy);
        (lon.is_finite() && lat.is_finite()).then_some((lon, lat))
    }
}

#[derive(Clone, Copy)]
struct LccForwardPre {
    e: f64,
    small_e: bool,
    lon0: f64,
    n: f64,
    neg_n: f64,
    af_over_unit: f64,
    fe: f64,
    fn_plus_rho0: f64,
}

impl LccForwardPre {
    #[inline]
    fn from(lcc: &LambertConformalConic) -> Self {
        Self {
            e: lcc.e,
            small_e: lcc.e <= 0.09,
            lon0: lcc.lon0,
            n: lcc.n,
            neg_n: -lcc.n,
            af_over_unit: (lcc.a * lcc.f_const) / lcc.unit,
            fe: lcc.false_easting,
            fn_plus_rho0: lcc.false_northing + lcc.rho0 / lcc.unit,
        }
    }

    #[inline(always)]
    fn project_from_psi_lon(&self, psi: f64, lon_rad: f64) -> (f64, f64) {
        let rho_u = self.af_over_unit * (self.neg_n * psi).exp();
        let theta = self.n * wrap_dlon(lon_rad - self.lon0);
        let (st, ct) = theta.sin_cos();
        (self.fe + rho_u * st, self.fn_plus_rho0 - rho_u * ct)
    }
}

#[derive(Clone, Copy)]
struct LccInversePre {
    e: f64,
    lon0: f64,
    inv_n: f64,
    inv_af: f64,
    rho0: f64,
    sign: f64,
    fe: f64,
    fn_: f64,
    unit: f64,
    delta: [f64; 4],
}

impl LccInversePre {
    #[inline]
    fn from(lcc: &LambertConformalConic) -> Self {
        Self {
            e: lcc.e,
            lon0: lcc.lon0,
            inv_n: 1.0 / lcc.n,
            inv_af: 1.0 / (lcc.a * lcc.f_const),
            rho0: lcc.rho0,
            sign: if lcc.n >= 0.0 { 1.0 } else { -1.0 },
            fe: lcc.false_easting,
            fn_: lcc.false_northing,
            unit: lcc.unit,
            delta: conformal_delta_from_e(lcc.e),
        }
    }

    #[inline(always)]
    fn unproject_dx_dy(&self, dx: f64, dy: f64) -> Option<(f64, f64)> {
        let rho_abs = (dx * dx + dy * dy).sqrt();
        // Within 1 µm of the cone apex, `atan2(dx, dy)` is numerically indeterminate (a 1-ULP
        // rounding past `rho0` flips `theta` to ±π and makes `|theta / n| > π` for `|n| < 1`).
        if rho_abs <= 1e-6 {
            return Some((self.lon0, self.sign * FRAC_PI_2));
        }
        let rho = self.sign * rho_abs;
        let theta = (self.sign * dx).atan2(self.sign * dy);
        let dlon = theta * self.inv_n;
        if dlon.abs() <= PI + 1e-9 {
            let t = ((rho * self.inv_af).max(1e-15).ln() * self.inv_n).exp();
            let lat = lat_from_isometric_t_with_delta(self.e, &self.delta, t);
            Some((self.lon0 + dlon, lat))
        } else {
            None
        }
    }
}

#[derive(Clone, Copy)]
struct MercForwardPre {
    e: f64,
    lon0: f64,
    ak_over_unit: f64,
    fe: f64,
    fn_: f64,
}

impl MercForwardPre {
    #[inline]
    fn from(m: &Mercator) -> Self {
        Self {
            e: m.e,
            lon0: m.lon0,
            ak_over_unit: m.ak / m.unit,
            fe: m.false_easting,
            fn_: m.false_northing,
        }
    }
}

#[derive(Clone, Copy)]
struct MercInversePre {
    e: f64,
    lon0: f64,
    unit_over_ak: f64,
    fe: f64,
    fn_: f64,
    delta: [f64; 4],
}

impl MercInversePre {
    #[inline]
    fn from(m: &Mercator) -> Self {
        Self {
            e: m.e,
            lon0: m.lon0,
            unit_over_ak: m.unit / m.ak,
            fe: m.false_easting,
            fn_: m.false_northing,
            delta: conformal_delta_from_e(m.e),
        }
    }
}

#[derive(Clone, Copy)]
struct PolarForwardPre {
    e: f64,
    lon0: f64,
    south: bool,
    sign: f64,
    scale_over_unit: f64,
    fe: f64,
    fn_: f64,
}

impl PolarForwardPre {
    #[inline]
    fn from(ps: &PolarStereographic) -> Self {
        Self {
            e: ps.e,
            lon0: ps.lon0,
            south: ps.south,
            sign: if ps.south { -1.0 } else { 1.0 },
            scale_over_unit: ps.scale_factor / ps.unit,
            fe: ps.false_easting,
            fn_: ps.false_northing,
        }
    }
}

#[derive(Clone, Copy)]
struct PolarInversePre {
    e: f64,
    lon0: f64,
    south: bool,
    unit_over_scale: f64,
    fe: f64,
    fn_: f64,
    delta: [f64; 4],
}

impl PolarInversePre {
    #[inline]
    fn from(ps: &PolarStereographic) -> Self {
        Self {
            e: ps.e,
            lon0: ps.lon0,
            south: ps.south,
            unit_over_scale: ps.unit / ps.scale_factor,
            fe: ps.false_easting,
            fn_: ps.false_northing,
            delta: conformal_delta_from_e(ps.e),
        }
    }
}

/// Safe-interior affine linear unit conversion between two WGS84 projections that share all
/// projection parameters except linear unit / false origin.
#[derive(Clone, Copy)]
struct UnitScalePre {
    ratio: f64,
    x_off: f64,
    y_off: f64,
    src_fe: f64,
    src_fn: f64,
    src_unit: f64,
    m0: f64,
    max_abs_x_m: f64,
    max_abs_y_m: f64,
}

impl UnitScalePre {
    fn try_from(src: &Projection, dst: &Projection) -> Option<Self> {
        match (src, dst) {
            (Projection::TransverseMercator(a), Projection::TransverseMercator(b))
                if a.lon0 == b.lon0
                    && a.k0 == b.k0
                    && a.e == b.e
                    && a.rect_a == b.rect_a
                    && a.alpha == b.alpha
                    && a.m0 == b.m0 =>
            {
                let ratio = a.unit / b.unit;
                let kr = a.k0 * a.rect_a;
                // At |eta| <= 0.25 and |xi| <= 1.45, max |dlon| <= atan2(sinh(0.25), cos(1.45))
                // ≈ 1.126 rad < 1.32 rad, strictly inside TM's valid domain at every latitude.
                Some(Self {
                    ratio,
                    x_off: b.false_easting - a.false_easting * ratio,
                    y_off: b.false_northing - a.false_northing * ratio,
                    src_fe: a.false_easting,
                    src_fn: a.false_northing,
                    src_unit: a.unit,
                    m0: a.m0,
                    max_abs_x_m: 0.25 * kr,
                    max_abs_y_m: 1.45 * kr,
                })
            }
            (Projection::Mercator(a), Projection::Mercator(b))
                if a.e == b.e && a.lon0 == b.lon0 && a.ak == b.ak =>
            {
                let ratio = a.unit / b.unit;
                Some(Self {
                    ratio,
                    x_off: b.false_easting - a.false_easting * ratio,
                    y_off: b.false_northing - a.false_northing * ratio,
                    src_fe: a.false_easting,
                    src_fn: a.false_northing,
                    src_unit: a.unit,
                    m0: 0.0,
                    max_abs_x_m: (PI - 1e-6) * a.ak,
                    max_abs_y_m: 15.0 * a.ak,
                })
            }
            (Projection::Equirectangular(a), Projection::Equirectangular(b))
                if a.a == b.a
                    && a.e2 == b.e2
                    && a.lon0 == b.lon0
                    && a.lat0 == b.lat0
                    && a.cos_lat_ts == b.cos_lat_ts =>
            {
                let ratio = a.unit / b.unit;
                Some(Self {
                    ratio,
                    x_off: b.false_easting - a.false_easting * ratio,
                    y_off: b.false_northing - a.false_northing * ratio,
                    src_fe: a.false_easting,
                    src_fn: a.false_northing,
                    src_unit: a.unit,
                    m0: a.m0,
                    max_abs_x_m: (PI - 1e-6) * a.r_parallel,
                    max_abs_y_m: (FRAC_PI_2 - 1e-6) * a.rect_a,
                })
            }
            _ => None,
        }
    }
}

// ---------------------------------------------------------------------------
// Generic chunk runners (AoS, SoA, and geo-types Coord)
// ---------------------------------------------------------------------------

#[inline(always)]
fn run_aos<F>(xy: &mut [[f64; 2]], mut chunk_fn: F) -> usize
where
    F: FnMut(&mut [f64], &mut [f64]) -> usize,
{
    let mut ok = 0usize;
    let mut xs = [0.0f64; CHUNK];
    let mut ys = [0.0f64; CHUNK];
    for chunk in xy.chunks_mut(CHUNK) {
        let len = chunk.len();
        for i in 0..len {
            xs[i] = chunk[i][0];
            ys[i] = chunk[i][1];
        }
        ok += chunk_fn(&mut xs[..len], &mut ys[..len]);
        for i in 0..len {
            chunk[i] = [xs[i], ys[i]];
        }
    }
    ok
}

#[inline(always)]
fn run_soa<F>(xs: &mut [f64], ys: &mut [f64], mut chunk_fn: F) -> usize
where
    F: FnMut(&mut [f64], &mut [f64]) -> usize,
{
    let n = xs.len().min(ys.len());
    let mut ok = 0usize;
    let mut off = 0usize;
    while off < n {
        let end = (off + CHUNK).min(n);
        ok += chunk_fn(&mut xs[off..end], &mut ys[off..end]);
        off = end;
    }
    ok
}

#[cfg(feature = "geo-types")]
#[inline(always)]
fn run_coords<F>(coords: &mut [geo_types::Coord<f64>], mut chunk_fn: F) -> usize
where
    F: FnMut(&mut [f64], &mut [f64]) -> usize,
{
    let mut ok = 0usize;
    let mut xs = [0.0f64; CHUNK];
    let mut ys = [0.0f64; CHUNK];
    for chunk in coords.chunks_mut(CHUNK) {
        let len = chunk.len();
        for i in 0..len {
            xs[i] = chunk[i].x;
            ys[i] = chunk[i].y;
        }
        ok += chunk_fn(&mut xs[..len], &mut ys[..len]);
        for i in 0..len {
            chunk[i].x = xs[i];
            chunk[i].y = ys[i];
        }
    }
    ok
}

#[inline]
fn fallback_chunk(tr: &BorrowedTransformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len().min(ys.len());
    let mut ok = 0usize;
    for (x, y) in xs[..len].iter_mut().zip(ys[..len].iter_mut()) {
        match tr.point(*x, *y) {
            Ok((ox, oy)) => {
                *x = ox;
                *y = oy;
                ok += 1;
            }
            Err(_) => {
                *x = f64::NAN;
                *y = f64::NAN;
            }
        }
    }
    ok
}

// ---------------------------------------------------------------------------
// Identity kernels (zero memory writes on all-valid chunks)
// ---------------------------------------------------------------------------

#[inline]
fn identity_aos(xy: &mut [[f64; 2]], check_lat: bool) -> usize {
    let mut ok = 0usize;
    for chunk in xy.chunks_mut(CHUNK) {
        let mut all_ok = true;
        if check_lat {
            for p in chunk.iter() {
                all_ok &= p[0].is_finite() & (p[1].abs() <= 90.0);
            }
        } else {
            for p in chunk.iter() {
                all_ok &= p[0].is_finite() & p[1].is_finite();
            }
        }
        if all_ok {
            ok += chunk.len();
        } else {
            for p in chunk.iter_mut() {
                let valid = if check_lat {
                    p[0].is_finite() && p[1].abs() <= 90.0
                } else {
                    p[0].is_finite() && p[1].is_finite()
                };
                if valid {
                    ok += 1;
                } else {
                    *p = [f64::NAN, f64::NAN];
                }
            }
        }
    }
    ok
}

#[inline]
fn identity_soa(xs: &mut [f64], ys: &mut [f64], check_lat: bool) -> usize {
    let n = xs.len().min(ys.len());
    let mut ok = 0usize;
    let mut off = 0usize;
    while off < n {
        let end = (off + CHUNK).min(n);
        let xc = &mut xs[off..end];
        let yc = &mut ys[off..end];
        let mut all_ok = true;
        if check_lat {
            for (&x, &y) in xc.iter().zip(yc.iter()) {
                all_ok &= x.is_finite() & (y.abs() <= 90.0);
            }
        } else {
            for (&x, &y) in xc.iter().zip(yc.iter()) {
                all_ok &= x.is_finite() & y.is_finite();
            }
        }
        if all_ok {
            ok += end - off;
        } else {
            for (x, y) in xc.iter_mut().zip(yc.iter_mut()) {
                let valid = if check_lat {
                    x.is_finite() && y.abs() <= 90.0
                } else {
                    x.is_finite() && y.is_finite()
                };
                if valid {
                    ok += 1;
                } else {
                    *x = f64::NAN;
                    *y = f64::NAN;
                }
            }
        }
        off = end;
    }
    ok
}

#[cfg(feature = "geo-types")]
#[inline]
fn identity_coords(coords: &mut [geo_types::Coord<f64>], check_lat: bool) -> usize {
    let mut ok = 0usize;
    for chunk in coords.chunks_mut(CHUNK) {
        let mut all_ok = true;
        if check_lat {
            for c in chunk.iter() {
                all_ok &= c.x.is_finite() & (c.y.abs() <= 90.0);
            }
        } else {
            for c in chunk.iter() {
                all_ok &= c.x.is_finite() & c.y.is_finite();
            }
        }
        if all_ok {
            ok += chunk.len();
        } else {
            for c in chunk.iter_mut() {
                let valid = if check_lat {
                    c.x.is_finite() && c.y.abs() <= 90.0
                } else {
                    c.x.is_finite() && c.y.is_finite()
                };
                if valid {
                    ok += 1;
                } else {
                    c.x = f64::NAN;
                    c.y = f64::NAN;
                }
            }
        }
    }
    ok
}

// ---------------------------------------------------------------------------
// Specialized WGS84 chunk kernels
// ---------------------------------------------------------------------------

/// `EPSG:4326 -> EPSG:3857`
#[inline(always)]
fn chunk_4326_to_3857(tr: &BorrowedTransformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() <= 180.0) & (y.abs() < 90.0);
    }
    if all_fast {
        for x in xs.iter_mut() {
            *x *= DEG_TO_MERC;
        }
        for y in ys.iter_mut() {
            *y = mercator_psi_from_rad(*y * DEG_TO_RAD) * WEB_MERCATOR_R;
        }
        len
    } else {
        fallback_chunk(tr, xs, ys)
    }
}

/// `EPSG:3857 -> EPSG:4326`
#[inline(always)]
fn chunk_3857_to_4326(tr: &BorrowedTransformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() < ORIGIN_SHIFT) & y.is_finite();
    }
    if all_fast {
        // Use the scalar formula (division by R, not reciprocal multiplication)
        // so a fallback at the antimeridian cannot change adjacent pixels.
        for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
            (*x, *y) = mercator_to_lonlat_deg(*x, *y);
        }
        len
    } else {
        fallback_chunk(tr, xs, ys)
    }
}

/// Scalar transform of one element; `(NaN, NaN)` on failure. Bumps `ok` on success.
#[inline(never)]
fn scalar_or_nan(tr: &BorrowedTransformer<'_>, x: f64, y: f64, ok: &mut usize) -> (f64, f64) {
    match tr.point(x, y) {
        Ok(p) => {
            *ok += 1;
            p
        }
        Err(_) => (f64::NAN, f64::NAN),
    }
}

/// `EPSG:4326 -> TransverseMercator` (UTM)
#[inline(always)]
fn chunk_4326_to_tm(
    tr: &BorrowedTransformer<'_>,
    pre: &TmForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dlons = [0.0f64; CHUNK];
    let mut lats = [0.0f64; CHUNK];
    let mut fast = [false; CHUNK];
    for i in 0..len {
        let lon_deg = xs[i];
        let lat_deg = ys[i];
        let dlon = wrap_dlon(lon_deg * DEG_TO_RAD - pre.lon0);
        let lat = lat_deg * DEG_TO_RAD;
        dlons[i] = dlon;
        lats[i] = lat;
        fast[i] = (lon_deg.abs() <= 180.0) & (lat_deg.abs() <= 89.3) & (dlon.abs() <= 1.32);
    }
    // Write results into stack scratch first to avoid 4K-aliasing / store-to-load stalls
    // when caller SoA slices `xs` and `ys` sit at a 4 KiB-multiple stride.
    let mut ox = [0.0f64; CHUNK];
    let mut oy = [0.0f64; CHUNK];
    let mut ok = 0usize;
    for i in 0..len {
        if fast[i] {
            let (x, y) = pre.project_rad(dlons[i], lats[i]);
            if x.is_finite() && y.is_finite() {
                ox[i] = x;
                oy[i] = y;
                ok += 1;
                continue;
            }
        }
        (ox[i], oy[i]) = scalar_or_nan(tr, xs[i], ys[i], &mut ok);
    }
    xs.copy_from_slice(&ox[..len]);
    ys.copy_from_slice(&oy[..len]);
    ok
}

/// `TransverseMercator (UTM) -> EPSG:4326`
#[inline(always)]
fn chunk_tm_to_4326(
    tr: &BorrowedTransformer<'_>,
    pre: &TmInversePre<'_>,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut etas = [0.0f64; CHUNK];
    let mut xis = [0.0f64; CHUNK];
    let mut fast = [false; CHUNK];
    for i in 0..len {
        let eta = (xs[i] - pre.tm.false_easting) * pre.scale_in;
        let xi = (ys[i] - pre.tm.false_northing) * pre.scale_in + pre.m0_scaled;
        etas[i] = eta;
        xis[i] = xi;
        fast[i] = (eta.abs() <= 2.0) & (xi.abs() <= 1.55);
    }
    let mut ox = [0.0f64; CHUNK];
    let mut oy = [0.0f64; CHUNK];
    let mut ok = 0usize;
    for i in 0..len {
        if fast[i] {
            let (lon, lat) = pre.tm.inverse_normalized(etas[i], xis[i]);
            ox[i] = wrap_deg_fast(lon * RAD_TO_DEG);
            oy[i] = lat * RAD_TO_DEG;
            ok += 1;
        } else {
            (ox[i], oy[i]) = scalar_or_nan(tr, xs[i], ys[i], &mut ok);
        }
    }
    xs.copy_from_slice(&ox[..len]);
    ys.copy_from_slice(&oy[..len]);
    ok
}

/// Fused `EPSG:3857 -> TransverseMercator` (UTM): uses `psi = my / R` and `sin_lat = tanh(psi)`
/// directly, bypassing `exp`, `atan`, `to_degrees`, `to_radians`, `sin`, `cos`, `tan`, `asinh`.
#[inline(always)]
fn chunk_3857_to_tm(
    tr: &BorrowedTransformer<'_>,
    pre: &TmForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dlons = [0.0f64; CHUNK];
    let mut psis = [0.0f64; CHUNK];
    let mut fast = [false; CHUNK];
    for i in 0..len {
        let mx = xs[i];
        let psi = ys[i] * INV_R;
        let dlon = wrap_dlon(mx * INV_R - pre.lon0);
        dlons[i] = dlon;
        psis[i] = psi;
        fast[i] = (mx.abs() < ORIGIN_SHIFT) & (psi.abs() <= 5.0) & (dlon.abs() <= 1.32);
    }
    let mut ox = [0.0f64; CHUNK];
    let mut oy = [0.0f64; CHUNK];
    let mut ok = 0usize;
    for i in 0..len {
        if !fast[i] {
            (ox[i], oy[i]) = scalar_or_nan(tr, xs[i], ys[i], &mut ok);
            continue;
        }
        let psi = psis[i];
        let sin_lat = psi.tanh();
        let u = if pre.small_e {
            pre.e * atanh_small(pre.e * sin_lat)
        } else {
            pre.e * (pre.e * sin_lat).atanh()
        };
        let (x, y) = pre.project_from_t_dlon((psi - u).sinh(), dlons[i]);
        if x.is_finite() && y.is_finite() {
            ox[i] = x;
            oy[i] = y;
            ok += 1;
        } else {
            (ox[i], oy[i]) = scalar_or_nan(tr, xs[i], ys[i], &mut ok);
        }
    }
    xs.copy_from_slice(&ox[..len]);
    ys.copy_from_slice(&oy[..len]);
    ok
}

/// Fused `TransverseMercator (UTM) -> EPSG:3857`: stays in radians end-to-end.
#[inline(always)]
fn chunk_tm_to_3857(
    tr: &BorrowedTransformer<'_>,
    pre: &TmInversePre<'_>,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut etas = [0.0f64; CHUNK];
    let mut xis = [0.0f64; CHUNK];
    let mut fast = [false; CHUNK];
    for i in 0..len {
        let eta = (xs[i] - pre.tm.false_easting) * pre.scale_in;
        let xi = (ys[i] - pre.tm.false_northing) * pre.scale_in + pre.m0_scaled;
        etas[i] = eta;
        xis[i] = xi;
        fast[i] = (eta.abs() <= 2.0) & (xi.abs() <= 1.55);
    }
    let mut ox = [0.0f64; CHUNK];
    let mut oy = [0.0f64; CHUNK];
    let mut ok = 0usize;
    for i in 0..len {
        if fast[i] {
            let (lon, lat) = pre.tm.inverse_normalized(etas[i], xis[i]);
            ox[i] = wrap_rad(lon) * WEB_MERCATOR_R;
            oy[i] = mercator_psi_from_rad(lat) * WEB_MERCATOR_R;
            ok += 1;
        } else {
            (ox[i], oy[i]) = scalar_or_nan(tr, xs[i], ys[i], &mut ok);
        }
    }
    xs.copy_from_slice(&ox[..len]);
    ys.copy_from_slice(&oy[..len]);
    ok
}

/// `EPSG:4326 -> AlbersEqualArea`
#[inline(always)]
fn chunk_4326_to_albers(
    tr: &BorrowedTransformer<'_>,
    pre: &AlbersForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() <= 180.0) & (y.abs() <= 90.0);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
        let (ox, oy) = pre.project_from_sin_lat_lon((*y * DEG_TO_RAD).sin(), *x * DEG_TO_RAD);
        *x = ox;
        *y = oy;
    }
    len
}

/// `AlbersEqualArea -> EPSG:4326`
#[inline(always)]
fn chunk_albers_to_4326(
    tr: &BorrowedTransformer<'_>,
    pre: &AlbersInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_safe = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_safe &= safe_hypot_domain(dx, dy);
    }
    if !all_safe {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        if let Some((lon, lat)) = pre.unproject_dx_dy(dxs[i], dys[i]) {
            xs[i] = wrap_deg_fast(lon * RAD_TO_DEG);
            ys[i] = lat * RAD_TO_DEG;
            ok += 1;
        } else {
            xs[i] = f64::NAN;
            ys[i] = f64::NAN;
        }
    }
    ok
}

/// Fused `EPSG:3857 -> AlbersEqualArea`: computes `sin_lat = tanh(my / R)` directly.
#[inline(always)]
fn chunk_3857_to_albers(
    tr: &BorrowedTransformer<'_>,
    pre: &AlbersForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() < ORIGIN_SHIFT) & y.is_finite();
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
        let (ox, oy) = pre.project_from_sin_lat_lon((*y * INV_R).tanh(), *x * INV_R);
        *x = ox;
        *y = oy;
    }
    len
}

/// Fused `AlbersEqualArea -> EPSG:3857`
#[inline(always)]
fn chunk_albers_to_3857(
    tr: &BorrowedTransformer<'_>,
    pre: &AlbersInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_safe = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_safe &= safe_hypot_domain(dx, dy);
    }
    if !all_safe {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        if let Some((lon, lat)) = pre.unproject_dx_dy(dxs[i], dys[i])
            && lat.abs() < FRAC_PI_2
        {
            let mx = wrap_rad(lon) * WEB_MERCATOR_R;
            let my = mercator_psi_from_rad(lat) * WEB_MERCATOR_R;
            if mx.is_finite() && my.is_finite() {
                xs[i] = mx;
                ys[i] = my;
                ok += 1;
                continue;
            }
        }
        xs[i] = f64::NAN;
        ys[i] = f64::NAN;
    }
    ok
}

/// `EPSG:4326 -> LambertConformalConic`
#[inline(always)]
fn chunk_4326_to_lcc(
    tr: &BorrowedTransformer<'_>,
    pre: &LccForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() <= 180.0) & (y.abs() <= 89.9);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
        let (sin_lat, cos_lat) = (*y * DEG_TO_RAD).sin_cos();
        let e_atanh = if pre.small_e {
            pre.e * atanh_small(pre.e * sin_lat)
        } else {
            pre.e * (pre.e * sin_lat).atanh()
        };
        let psi = ((1.0 + sin_lat.abs()) / cos_lat).ln().copysign(sin_lat) - e_atanh;
        let (ox, oy) = pre.project_from_psi_lon(psi, *x * DEG_TO_RAD);
        *x = ox;
        *y = oy;
    }
    len
}

/// `LambertConformalConic -> EPSG:4326`
#[inline(always)]
fn chunk_lcc_to_4326(
    tr: &BorrowedTransformer<'_>,
    pre: &LccInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_safe = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_safe &= safe_hypot_domain(dx, dy);
    }
    if !all_safe {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        if let Some((lon, lat)) = pre.unproject_dx_dy(dxs[i], dys[i]) {
            xs[i] = wrap_deg_fast(lon * RAD_TO_DEG);
            ys[i] = lat * RAD_TO_DEG;
            ok += 1;
        } else {
            xs[i] = f64::NAN;
            ys[i] = f64::NAN;
        }
    }
    ok
}

/// Fused `EPSG:3857 -> LambertConformalConic`: uses `psi_sphere = my / R` and `tanh(psi_sphere)`
/// directly.
#[inline(always)]
fn chunk_3857_to_lcc(
    tr: &BorrowedTransformer<'_>,
    pre: &LccForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() < ORIGIN_SHIFT) & (y.abs() <= 4.0e7);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
        let psi_s = *y * INV_R;
        let sin_lat = psi_s.tanh();
        let e_atanh = if pre.small_e {
            pre.e * atanh_small(pre.e * sin_lat)
        } else {
            pre.e * (pre.e * sin_lat).atanh()
        };
        let (ox, oy) = pre.project_from_psi_lon(psi_s - e_atanh, *x * INV_R);
        *x = ox;
        *y = oy;
    }
    len
}

/// Fused `LambertConformalConic -> EPSG:3857`
#[inline(always)]
fn chunk_lcc_to_3857(
    tr: &BorrowedTransformer<'_>,
    pre: &LccInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_safe = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_safe &= safe_hypot_domain(dx, dy);
    }
    if !all_safe {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        if let Some((lon, lat)) = pre.unproject_dx_dy(dxs[i], dys[i])
            && lat.abs() < FRAC_PI_2
        {
            let mx = wrap_rad(lon) * WEB_MERCATOR_R;
            let my = mercator_psi_from_rad(lat) * WEB_MERCATOR_R;
            if mx.is_finite() && my.is_finite() {
                xs[i] = mx;
                ys[i] = my;
                ok += 1;
                continue;
            }
        }
        xs[i] = f64::NAN;
        ys[i] = f64::NAN;
    }
    ok
}

/// `EPSG:4326 -> Mercator`
#[inline(always)]
fn chunk_4326_to_merc(
    tr: &BorrowedTransformer<'_>,
    pre: &MercForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() <= 180.0) & (y.abs() <= 89.99);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for x in xs.iter_mut() {
        *x = pre.ak_over_unit * wrap_dlon(*x * DEG_TO_RAD - pre.lon0) + pre.fe;
    }
    for y in ys.iter_mut() {
        let (sin_lat, cos_lat) = (*y * DEG_TO_RAD).sin_cos();
        let psi = (sin_lat / cos_lat).asinh() - pre.e * (pre.e * sin_lat).atanh();
        *y = pre.ak_over_unit * psi + pre.fn_;
    }
    len
}

/// `Mercator -> EPSG:4326`
#[inline(always)]
fn chunk_merc_to_4326(
    tr: &BorrowedTransformer<'_>,
    pre: &MercInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dlons = [0.0f64; CHUNK];
    let mut psis = [0.0f64; CHUNK];
    let mut all_fast = true;
    for i in 0..len {
        let dlon = (xs[i] - pre.fe) * pre.unit_over_ak;
        let psi = (ys[i] - pre.fn_) * pre.unit_over_ak;
        dlons[i] = dlon;
        psis[i] = psi;
        all_fast &= (dlon.abs() <= PI + 1e-9) & psi.is_finite();
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        xs[i] = wrap_deg_fast((pre.lon0 + dlons[i]) * RAD_TO_DEG);
    }
    for i in 0..len {
        ys[i] = inverse_isometric_lat_with_delta(psis[i], pre.e, &pre.delta) * RAD_TO_DEG;
    }
    len
}

/// `EPSG:4326 -> PolarStereographic`
#[inline(always)]
fn chunk_4326_to_polar(
    tr: &BorrowedTransformer<'_>,
    pre: &PolarForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_fast = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        all_fast &= (x.abs() <= 180.0) & (y.abs() <= 89.9);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    let small_e = pre.e <= 0.09;
    for (x, y) in xs.iter_mut().zip(ys.iter_mut()) {
        let phi = pre.sign * (*y * DEG_TO_RAD);
        let (sin_phi, cos_phi) = phi.sin_cos();
        let e_atanh = if small_e {
            pre.e * atanh_small(pre.e * sin_phi)
        } else {
            pre.e * (pre.e * sin_phi).atanh()
        };
        let psi = ((1.0 + sin_phi.abs()) / cos_phi).ln().copysign(sin_phi) - e_atanh;
        let rho_u = pre.scale_over_unit * (-psi).exp();
        let (s, c) = (*x * DEG_TO_RAD - pre.lon0).sin_cos();
        *x = pre.fe + rho_u * s;
        *y = pre.fn_ + if pre.south { rho_u * c } else { -rho_u * c };
    }
    len
}

/// `PolarStereographic -> EPSG:4326`
#[inline(always)]
fn chunk_polar_to_4326(
    tr: &BorrowedTransformer<'_>,
    pre: &PolarInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_safe = true;
    for i in 0..len {
        let dx = xs[i] - pre.fe;
        let dy = ys[i] - pre.fn_;
        dxs[i] = dx;
        dys[i] = dy;
        all_safe &= safe_hypot_domain(dx, dy);
    }
    if !all_safe {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let dx = dxs[i];
        let dy = dys[i];
        let t = (dx * dx + dy * dy).sqrt() * pre.unit_over_scale;
        let phi = lat_from_isometric_t_with_delta(pre.e, &pre.delta, t);
        let dlon = if pre.south {
            dx.atan2(dy)
        } else {
            dx.atan2(-dy)
        };
        xs[i] = wrap_deg_fast((pre.lon0 + dlon) * RAD_TO_DEG);
        ys[i] = (if pre.south { -phi } else { phi }) * RAD_TO_DEG;
    }
    len
}

/// Same-projection, same-datum linear unit conversion with safe-interior fast path.
#[inline(always)]
fn chunk_unit_scale(
    tr: &BorrowedTransformer<'_>,
    pre: &UnitScalePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut all_safe = true;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let xm = (x - pre.src_fe) * pre.src_unit;
        let ym = (y - pre.src_fn) * pre.src_unit + pre.m0;
        all_safe &= (xm.abs() <= pre.max_abs_x_m) & (ym.abs() <= pre.max_abs_y_m);
    }
    if all_safe {
        for x in xs.iter_mut() {
            *x = *x * pre.ratio + pre.x_off;
        }
        for y in ys.iter_mut() {
            *y = *y * pre.ratio + pre.y_off;
        }
        len
    } else {
        fallback_chunk(tr, xs, ys)
    }
}

// ---------------------------------------------------------------------------
// Hoisted general 4-stage pipeline (any projection / Helmert / ShiftGrid)
// ---------------------------------------------------------------------------

#[inline]
fn stage_src_inverse(
    proj: &Projection,
    check_lat: bool,
    xs: &mut [f64],
    ys: &mut [f64],
    valid: &mut [bool; CHUNK],
) {
    let len = xs.len();
    if check_lat {
        for i in 0..len {
            valid[i] = xs[i].is_finite() & (ys[i].abs() <= 90.0);
        }
    } else {
        for i in 0..len {
            valid[i] = xs[i].is_finite() & ys[i].is_finite();
        }
    }

    match proj {
        Projection::Geographic => {
            for i in 0..len {
                if valid[i] {
                    xs[i] = wrap_deg_fast(xs[i]);
                }
            }
        }
        Projection::WebMercator => {
            for i in 0..len {
                if valid[i] {
                    let (lon, lat) = mercator_to_lonlat_deg(xs[i], ys[i]);
                    xs[i] = wrap_deg_fast(lon);
                    ys[i] = lat;
                }
            }
        }
        Projection::TransverseMercator(tm) => {
            let pre = TmInversePre::from(tm);
            for i in 0..len {
                if valid[i] {
                    let eta = (xs[i] - pre.tm.false_easting) * pre.scale_in;
                    let xi = (ys[i] - pre.tm.false_northing) * pre.scale_in + pre.m0_scaled;
                    let (lon, lat) = pre.tm.inverse_normalized(eta, xi);
                    let lon_deg = lon * RAD_TO_DEG;
                    let lat_deg = lat * RAD_TO_DEG;
                    if lon_deg.is_finite() && lat_deg.is_finite() {
                        xs[i] = wrap_deg_fast(lon_deg);
                        ys[i] = lat_deg;
                    } else {
                        valid[i] = false;
                    }
                }
            }
        }
        other => {
            for i in 0..len {
                if valid[i] {
                    match other.try_inverse_deg(xs[i], ys[i]) {
                        Ok((lon, lat)) => {
                            xs[i] = normalize_lon(lon);
                            ys[i] = lat;
                        }
                        Err(_) => valid[i] = false,
                    }
                }
            }
        }
    }
}

#[inline]
fn stage_datum_to_wgs84(
    datum: &DatumBridge,
    xs: &mut [f64],
    ys: &mut [f64],
    valid: &mut [bool; CHUNK],
) {
    let len = xs.len();
    match datum {
        DatumBridge::Wgs84 => {}
        DatumBridge::Helmert(h) => {
            for i in 0..len {
                if valid[i] {
                    let (lon, lat) = h.datum_to_wgs84_deg(xs[i], ys[i]);
                    if lon.is_finite() && lat.is_finite() {
                        xs[i] = wrap_deg_fast(lon);
                        ys[i] = lat;
                    } else {
                        valid[i] = false;
                    }
                }
            }
        }
        DatumBridge::Grid { .. } => {
            for i in 0..len {
                if valid[i] {
                    match datum.try_to_wgs84(xs[i], ys[i]) {
                        Ok((lon, lat)) if lon.is_finite() && lat.is_finite() => {
                            xs[i] = wrap_deg_fast(lon);
                            ys[i] = lat;
                        }
                        _ => valid[i] = false,
                    }
                }
            }
        }
    }
}

#[inline]
fn stage_datum_to_local(
    datum: &DatumBridge,
    xs: &mut [f64],
    ys: &mut [f64],
    valid: &mut [bool; CHUNK],
) {
    let len = xs.len();
    match datum {
        DatumBridge::Wgs84 => {}
        DatumBridge::Helmert(h) => {
            for i in 0..len {
                if valid[i] {
                    let (lon, lat) = h.wgs84_to_datum_deg(xs[i], ys[i]);
                    if lon.is_finite() && lat.is_finite() {
                        xs[i] = lon;
                        ys[i] = lat;
                    } else {
                        valid[i] = false;
                    }
                }
            }
        }
        DatumBridge::Grid { .. } => {
            for i in 0..len {
                if valid[i] {
                    match datum.try_wgs84_to_local(xs[i], ys[i]) {
                        Ok((lon, lat)) if lon.is_finite() && lat.is_finite() => {
                            xs[i] = lon;
                            ys[i] = lat;
                        }
                        _ => valid[i] = false,
                    }
                }
            }
        }
    }
}

#[inline]
fn stage_dst_forward(
    proj: &Projection,
    xs: &mut [f64],
    ys: &mut [f64],
    valid: &mut [bool; CHUNK],
) -> usize {
    let len = xs.len();
    let mut ok = 0usize;
    match proj {
        Projection::Geographic => {
            for i in 0..len {
                if valid[i] && xs[i].is_finite() && ys[i].abs() <= 90.0 {
                    ok += 1;
                } else {
                    xs[i] = f64::NAN;
                    ys[i] = f64::NAN;
                }
            }
        }
        Projection::WebMercator => {
            for i in 0..len {
                if valid[i] && xs[i].is_finite() && ys[i].abs() < 90.0 {
                    let mx = xs[i] * DEG_TO_MERC;
                    let my = mercator_psi_from_rad(ys[i] * DEG_TO_RAD) * WEB_MERCATOR_R;
                    if mx.is_finite() && my.is_finite() {
                        xs[i] = mx;
                        ys[i] = my;
                        ok += 1;
                        continue;
                    }
                }
                xs[i] = f64::NAN;
                ys[i] = f64::NAN;
            }
        }
        Projection::TransverseMercator(tm) => {
            let pre = TmForwardPre::from(tm);
            for i in 0..len {
                if valid[i] && xs[i].is_finite() && ys[i].abs() <= 90.0 {
                    let dlon = wrap_dlon(xs[i] * DEG_TO_RAD - pre.lon0);
                    let lat = ys[i] * DEG_TO_RAD;
                    // The polar caps take the scalar path, which owns their domain rule
                    // and the exact pole.
                    let (ox, oy) = if dlon.abs() <= TransverseMercator::MAX_DLON
                        && lat.abs() <= TransverseMercator::POLAR_CAP_LAT
                    {
                        pre.project_rad(dlon, lat)
                    } else {
                        tm.forward(xs[i] * DEG_TO_RAD, lat)
                    };
                    if ox.is_finite() && oy.is_finite() {
                        xs[i] = ox;
                        ys[i] = oy;
                        ok += 1;
                        continue;
                    }
                }
                xs[i] = f64::NAN;
                ys[i] = f64::NAN;
            }
        }
        other => {
            for i in 0..len {
                if valid[i]
                    && let Some((ox, oy)) = other.forward_deg_checked(xs[i], ys[i])
                {
                    xs[i] = ox;
                    ys[i] = oy;
                    ok += 1;
                } else {
                    xs[i] = f64::NAN;
                    ys[i] = f64::NAN;
                }
            }
        }
    }
    ok
}

#[inline]
fn chunk_general(tr: &BorrowedTransformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len().min(ys.len());
    let (xs, ys) = (&mut xs[..len], &mut ys[..len]);
    let mut valid = [false; CHUNK];
    stage_src_inverse(
        tr.src.projection(),
        tr.src.has_latitude_axis(),
        xs,
        ys,
        &mut valid,
    );
    if !tr.same_datum {
        stage_datum_to_wgs84(tr.src.datum_bridge(), xs, ys, &mut valid);
    }
    // Match `Transformer::point`: intermediate latitude must be in `[-90, 90]`.
    for i in 0..len {
        valid[i] &= ys[i].abs() <= 90.0;
    }
    if !tr.same_datum {
        stage_datum_to_local(tr.dst.datum_bridge(), xs, ys, &mut valid);
    }
    stage_dst_forward(tr.dst.projection(), xs, ys, &mut valid)
}

// ---------------------------------------------------------------------------
// Top-level hoisted dispatch for AoS (`points`), SoA (`points_soa`), and `coords`
// ---------------------------------------------------------------------------

macro_rules! dispatch_batch {
    ($tr:expr, $runner:ident, $($args:expr),+) => {{
        let tr = $tr;
        if tr.same_datum {
            if let Some(pre) = UnitScalePre::try_from(tr.src.projection(), tr.dst.projection()) {
                return $runner($($args),+, |xs, ys| chunk_unit_scale(tr, &pre, xs, ys));
            }
            match (tr.src.projection(), tr.dst.projection()) {
                (Projection::Geographic, Projection::WebMercator) => {
                    return $runner($($args),+, |xs, ys| chunk_4326_to_3857(tr, xs, ys));
                }
                (Projection::WebMercator, Projection::Geographic) => {
                    return $runner($($args),+, |xs, ys| chunk_3857_to_4326(tr, xs, ys));
                }
                (Projection::Geographic, Projection::TransverseMercator(tm)) => {
                    let pre = TmForwardPre::from(tm);
                    return $runner($($args),+, |xs, ys| chunk_4326_to_tm(tr, &pre, xs, ys));
                }
                (Projection::TransverseMercator(tm), Projection::Geographic) => {
                    let pre = TmInversePre::from(tm);
                    return $runner($($args),+, |xs, ys| chunk_tm_to_4326(tr, &pre, xs, ys));
                }
                (Projection::WebMercator, Projection::TransverseMercator(tm)) => {
                    let pre = TmForwardPre::from(tm);
                    return $runner($($args),+, |xs, ys| chunk_3857_to_tm(tr, &pre, xs, ys));
                }
                (Projection::TransverseMercator(tm), Projection::WebMercator) => {
                    let pre = TmInversePre::from(tm);
                    return $runner($($args),+, |xs, ys| chunk_tm_to_3857(tr, &pre, xs, ys));
                }
                (Projection::Geographic, Projection::Albers(al)) => {
                    let pre = AlbersForwardPre::from(al);
                    return $runner($($args),+, |xs, ys| chunk_4326_to_albers(tr, &pre, xs, ys));
                }
                (Projection::Albers(al), Projection::Geographic) => {
                    let pre = AlbersInversePre::from(al);
                    return $runner($($args),+, |xs, ys| chunk_albers_to_4326(tr, &pre, xs, ys));
                }
                (Projection::WebMercator, Projection::Albers(al)) => {
                    let pre = AlbersForwardPre::from(al);
                    return $runner($($args),+, |xs, ys| chunk_3857_to_albers(tr, &pre, xs, ys));
                }
                (Projection::Albers(al), Projection::WebMercator) => {
                    let pre = AlbersInversePre::from(al);
                    return $runner($($args),+, |xs, ys| chunk_albers_to_3857(tr, &pre, xs, ys));
                }
                (Projection::Geographic, Projection::LambertConformalConic(lcc)) => {
                    let pre = LccForwardPre::from(lcc);
                    return $runner($($args),+, |xs, ys| chunk_4326_to_lcc(tr, &pre, xs, ys));
                }
                (Projection::LambertConformalConic(lcc), Projection::Geographic) => {
                    let pre = LccInversePre::from(lcc);
                    return $runner($($args),+, |xs, ys| chunk_lcc_to_4326(tr, &pre, xs, ys));
                }
                (Projection::WebMercator, Projection::LambertConformalConic(lcc)) => {
                    let pre = LccForwardPre::from(lcc);
                    return $runner($($args),+, |xs, ys| chunk_3857_to_lcc(tr, &pre, xs, ys));
                }
                (Projection::LambertConformalConic(lcc), Projection::WebMercator) => {
                    let pre = LccInversePre::from(lcc);
                    return $runner($($args),+, |xs, ys| chunk_lcc_to_3857(tr, &pre, xs, ys));
                }
                (Projection::Geographic, Projection::Mercator(m)) => {
                    let pre = MercForwardPre::from(m);
                    return $runner($($args),+, |xs, ys| chunk_4326_to_merc(tr, &pre, xs, ys));
                }
                (Projection::Mercator(m), Projection::Geographic) => {
                    let pre = MercInversePre::from(m);
                    return $runner($($args),+, |xs, ys| chunk_merc_to_4326(tr, &pre, xs, ys));
                }
                (Projection::Geographic, Projection::PolarStereographic(ps)) => {
                    let pre = PolarForwardPre::from(ps);
                    return $runner($($args),+, |xs, ys| chunk_4326_to_polar(tr, &pre, xs, ys));
                }
                (Projection::PolarStereographic(ps), Projection::Geographic) => {
                    let pre = PolarInversePre::from(ps);
                    return $runner($($args),+, |xs, ys| chunk_polar_to_4326(tr, &pre, xs, ys));
                }
                _ => {}
            }
        }
        $runner($($args),+, |xs, ys| chunk_general(tr, xs, ys))
    }};
}

/// Transform an AoS slice `&mut [[f64; 2]]` in place, returning the number of succeeded points.
pub(super) fn transform_points_aos(tr: &BorrowedTransformer<'_>, xy: &mut [[f64; 2]]) -> usize {
    if xy.is_empty() {
        return 0;
    }
    if tr.identity {
        return identity_aos(xy, tr.src.has_latitude_axis());
    }
    dispatch_batch!(tr, run_aos, xy)
}

/// Transform SoA slices `(&mut [f64], &mut [f64])` in place, returning the number of succeeded
/// points (processing `xs.len().min(ys.len())` pairs).
pub(super) fn transform_points_soa(
    tr: &BorrowedTransformer<'_>,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let n = xs.len().min(ys.len());
    if n == 0 {
        return 0;
    }
    let xs = &mut xs[..n];
    let ys = &mut ys[..n];
    if tr.identity {
        return identity_soa(xs, ys, tr.src.has_latitude_axis());
    }
    dispatch_batch!(tr, run_soa, xs, ys)
}

/// Transform a slice of [`geo_types::Coord`] in place, returning the number of succeeded points.
#[cfg(feature = "geo-types")]
pub(super) fn transform_coords(
    tr: &BorrowedTransformer<'_>,
    coords: &mut [geo_types::Coord<f64>],
) -> usize {
    if coords.is_empty() {
        return 0;
    }
    if tr.identity {
        return identity_coords(coords, tr.src.has_latitude_axis());
    }
    dispatch_batch!(tr, run_coords, coords)
}
