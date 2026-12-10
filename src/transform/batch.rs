//! Hoisted, zero-allocation batch coordinate transforms for [`Transformer`].
//!
//! All batch paths operate on stack-resident Structure-of-Arrays (SoA) chunks of [`CHUNK`]
//! points so LLVM can auto-vectorize arithmetic and domain checks, and hoist projection,
//! datum, unit-scale, and identity dispatch outside the per-point loop.

use std::f64::consts::{FRAC_PI_2, PI, TAU};

use crate::Transformer;
use crate::crs::{DatumBridge, Projection, normalize_lon};
use crate::ellipsoid::{
    AlbersEqualArea, LambertConformalConic, Mercator, PolarStereographic, TransverseMercator,
    authalic_beta_from_e2, authalic_q, clenshaw_sin2_complex, conformal_delta_from_e,
    eval_sin2_series_from_sc, inverse_isometric_lat_with_delta, lat_from_authalic_q_with_coeffs,
    lat_from_isometric_t_with_delta, sinh_cosh_fast, wrap_dlon,
};
use crate::tiles::{ORIGIN_SHIFT, WEB_MERCATOR_R};

/// Stack chunk length (64 × 8 B = 512 B per coordinate array, fits comfortably in L1).
const CHUNK: usize = 64;

const DEG_TO_RAD: f64 = PI / 180.0;
const RAD_TO_DEG: f64 = 180.0 / PI;
const INV_R: f64 = 1.0 / WEB_MERCATOR_R;
const DEG_TO_MERC: f64 = DEG_TO_RAD * WEB_MERCATOR_R;
const MERC_TO_DEG: f64 = 180.0 / ORIGIN_SHIFT;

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

// ---------------------------------------------------------------------------
// Precomputed loop-invariant parameter blocks
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct TmForwardPre {
    lon0: f64,
    e: f64,
    alpha: [f64; 4],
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
            alpha: tm.alpha,
            scale: (tm.k0 * tm.rect_a) / tm.unit,
            fe: tm.false_easting,
            fn_adj: tm.false_northing - tm.m0 / tm.unit,
        }
    }
}

#[derive(Clone, Copy)]
struct TmInversePre {
    lon0: f64,
    beta: [f64; 4],
    delta: [f64; 4],
    scale_in: f64,
    m0_scaled: f64,
    fe: f64,
    fn_: f64,
}

impl TmInversePre {
    #[inline]
    fn from(tm: &TransverseMercator) -> Self {
        let inv_kr = 1.0 / (tm.k0 * tm.rect_a);
        Self {
            lon0: tm.lon0,
            beta: tm.beta,
            delta: tm.delta,
            scale_in: tm.unit * inv_kr,
            m0_scaled: tm.m0 * inv_kr,
            fe: tm.false_easting,
            fn_: tm.false_northing,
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
    fn authalic_q(&self, sin_lat: f64) -> f64 {
        if self.is_sphere {
            return 2.0 * sin_lat;
        }
        let es = self.e * sin_lat;
        self.one_m_e2 * (sin_lat / (1.0 - es * es) - self.inv_2e * ((1.0 - es) / (1.0 + es)).ln())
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
    inv_qp: f64,
    beta_coeffs: [f64; 4],
}

impl AlbersInversePre {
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
            inv_qp: 1.0 / qp,
            beta_coeffs: authalic_beta_from_e2(al.e2),
        }
    }
}

#[derive(Clone, Copy)]
struct LccForwardPre {
    e: f64,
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
            lon0: lcc.lon0,
            n: lcc.n,
            neg_n: -lcc.n,
            af_over_unit: (lcc.a * lcc.f_const) / lcc.unit,
            fe: lcc.false_easting,
            fn_plus_rho0: lcc.false_northing + lcc.rho0 / lcc.unit,
        }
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
                Some(Self {
                    ratio,
                    x_off: b.false_easting - a.false_easting * ratio,
                    y_off: b.false_northing - a.false_northing * ratio,
                    src_fe: a.false_easting,
                    src_fn: a.false_northing,
                    src_unit: a.unit,
                    m0: a.m0,
                    max_abs_x_m: 0.5 * kr,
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
// Generic chunk runners (AoS and SoA)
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

#[inline]
fn fallback_chunk(tr: &Transformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len();
    let mut ok = 0usize;
    for i in 0..len {
        match tr.point(xs[i], ys[i]) {
            Ok((ox, oy)) => {
                xs[i] = ox;
                ys[i] = oy;
                ok += 1;
            }
            Err(_) => {
                xs[i] = f64::NAN;
                ys[i] = f64::NAN;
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
    if check_lat {
        for chunk in xy.chunks_mut(CHUNK) {
            let mut all_ok = true;
            for p in chunk.iter() {
                all_ok &= p[0].is_finite() & (p[1].abs() <= 90.0);
            }
            if all_ok {
                ok += chunk.len();
            } else {
                for p in chunk.iter_mut() {
                    if p[0].is_finite() && p[1].abs() <= 90.0 {
                        ok += 1;
                    } else {
                        *p = [f64::NAN, f64::NAN];
                    }
                }
            }
        }
    } else {
        for chunk in xy.chunks_mut(CHUNK) {
            let mut all_ok = true;
            for p in chunk.iter() {
                all_ok &= p[0].is_finite() & p[1].is_finite();
            }
            if all_ok {
                ok += chunk.len();
            } else {
                for p in chunk.iter_mut() {
                    if p[0].is_finite() && p[1].is_finite() {
                        ok += 1;
                    } else {
                        *p = [f64::NAN, f64::NAN];
                    }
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
    if check_lat {
        while off < n {
            let end = (off + CHUNK).min(n);
            let xc = &mut xs[off..end];
            let yc = &mut ys[off..end];
            let len = end - off;
            let mut all_ok = true;
            for i in 0..len {
                all_ok &= xc[i].is_finite() & (yc[i].abs() <= 90.0);
            }
            if all_ok {
                ok += len;
            } else {
                for i in 0..len {
                    if xc[i].is_finite() && yc[i].abs() <= 90.0 {
                        ok += 1;
                    } else {
                        xc[i] = f64::NAN;
                        yc[i] = f64::NAN;
                    }
                }
            }
            off = end;
        }
    } else {
        while off < n {
            let end = (off + CHUNK).min(n);
            let xc = &mut xs[off..end];
            let yc = &mut ys[off..end];
            let len = end - off;
            let mut all_ok = true;
            for i in 0..len {
                all_ok &= xc[i].is_finite() & yc[i].is_finite();
            }
            if all_ok {
                ok += len;
            } else {
                for i in 0..len {
                    if xc[i].is_finite() && yc[i].is_finite() {
                        ok += 1;
                    } else {
                        xc[i] = f64::NAN;
                        yc[i] = f64::NAN;
                    }
                }
            }
            off = end;
        }
    }
    ok
}

// ---------------------------------------------------------------------------
// Specialized WGS84 chunk kernels
// ---------------------------------------------------------------------------

/// `EPSG:4326 -> EPSG:3857`
#[inline(always)]
fn chunk_4326_to_3857(tr: &Transformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() <= 180.0) & (ys[i].abs() < 90.0);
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
fn chunk_3857_to_4326(tr: &Transformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() < ORIGIN_SHIFT) & ys[i].is_finite();
    }
    if all_fast {
        for x in xs.iter_mut() {
            *x *= MERC_TO_DEG;
        }
        for y in ys.iter_mut() {
            let psi = *y * INV_R;
            *y = (2.0 * psi.exp().atan() - FRAC_PI_2) * RAD_TO_DEG;
        }
        len
    } else {
        fallback_chunk(tr, xs, ys)
    }
}

/// `EPSG:4326 -> TransverseMercator` (UTM)
#[inline(always)]
fn chunk_4326_to_tm(
    tr: &Transformer<'_>,
    pre: &TmForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dlons = [0.0f64; CHUNK];
    let mut lats = [0.0f64; CHUNK];
    let mut all_fast = true;
    for i in 0..len {
        let lon_deg = xs[i];
        let lat_deg = ys[i];
        let dlon = wrap_dlon(lon_deg * DEG_TO_RAD - pre.lon0);
        let lat = lat_deg * DEG_TO_RAD;
        dlons[i] = dlon;
        lats[i] = lat;
        all_fast &= (lon_deg.abs() <= 180.0) & (lat_deg.abs() <= 89.3) & (dlon.abs() <= 1.32);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    let small_e = pre.e <= 0.09;
    for i in 0..len {
        let (sin_lat, cos_lat) = lats[i].sin_cos();
        let (sinh_u, cosh_u) = if small_e {
            let u = pre.e * atanh_small(pre.e * sin_lat);
            sinh_cosh_small(u)
        } else {
            let u = pre.e * (pre.e * sin_lat).atanh();
            let su = u.sinh();
            (su, (1.0 + su * su).sqrt())
        };
        let t = (sin_lat * cosh_u - sinh_u) / cos_lat;
        let (sin_dlon, cos_dlon) = dlons[i].sin_cos();
        let xi_p = t.atan2(cos_dlon);
        let h = (t * t + cos_dlon * cos_dlon).sqrt();
        let eta_p = ((sin_dlon.abs() + (sin_dlon * sin_dlon + h * h).sqrt()) / h)
            .ln()
            .copysign(sin_dlon);
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi_p, eta_p, &pre.alpha);
        xs[i] = pre.fe + pre.scale * (eta_p + d_eta);
        ys[i] = pre.fn_adj + pre.scale * (xi_p + d_xi);
    }
    len
}

/// `TransverseMercator (UTM) -> EPSG:4326`
#[inline(always)]
fn chunk_tm_to_4326(
    tr: &Transformer<'_>,
    pre: &TmInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut etas = [0.0f64; CHUNK];
    let mut xis = [0.0f64; CHUNK];
    let mut all_fast = true;
    for i in 0..len {
        let eta = (xs[i] - pre.fe) * pre.scale_in;
        let xi = (ys[i] - pre.fn_) * pre.scale_in + pre.m0_scaled;
        etas[i] = eta;
        xis[i] = xi;
        all_fast &= (eta.abs() <= 2.0) & (xi.abs() <= 1.55);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let eta = etas[i];
        let xi = xis[i];
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi, eta, &pre.beta);
        let xi_p = xi - d_xi;
        let eta_p = eta - d_eta;
        let (sin_xi_p, cos_xi_p) = xi_p.sin_cos();
        let (sinh_eta_p, cosh_eta_p) = sinh_cosh_fast(eta_p);
        let sin_chi = sin_xi_p / cosh_eta_p;
        let chi = sin_chi.asin();
        let cos_chi = (1.0 - sin_chi * sin_chi).max(0.0).sqrt();
        let lat = eval_sin2_series_from_sc(
            chi,
            2.0 * sin_chi * cos_chi,
            1.0 - 2.0 * sin_chi * sin_chi,
            &pre.delta,
        );
        let mut lon_deg = (pre.lon0 + sinh_eta_p.atan2(cos_xi_p)) * RAD_TO_DEG;
        if lon_deg.abs() > 180.0 {
            lon_deg = normalize_lon(lon_deg);
        }
        xs[i] = lon_deg;
        ys[i] = lat * RAD_TO_DEG;
    }
    len
}

/// Fused `EPSG:3857 -> TransverseMercator` (UTM): uses `psi = my / R` and `sin_lat = tanh(psi)`
/// directly, bypassing `exp`, `atan`, `to_degrees`, `to_radians`, `sin`, `cos`, `tan`, `asinh`.
#[inline(always)]
fn chunk_3857_to_tm(
    tr: &Transformer<'_>,
    pre: &TmForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dlons = [0.0f64; CHUNK];
    let mut psis = [0.0f64; CHUNK];
    let mut all_fast = true;
    for i in 0..len {
        let mx = xs[i];
        let psi = ys[i] * INV_R;
        let dlon = wrap_dlon(mx * INV_R - pre.lon0);
        dlons[i] = dlon;
        psis[i] = psi;
        all_fast &= (mx.abs() < ORIGIN_SHIFT) & (psi.abs() <= 5.0) & (dlon.abs() <= 1.32);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    let small_e = pre.e <= 0.09;
    for i in 0..len {
        let psi = psis[i];
        let sin_lat = psi.tanh();
        let u = if small_e {
            pre.e * atanh_small(pre.e * sin_lat)
        } else {
            pre.e * (pre.e * sin_lat).atanh()
        };
        let t = (psi - u).sinh();
        let (sin_dlon, cos_dlon) = dlons[i].sin_cos();
        let xi_p = t.atan2(cos_dlon);
        let h = (t * t + cos_dlon * cos_dlon).sqrt();
        let eta_p = ((sin_dlon.abs() + (sin_dlon * sin_dlon + h * h).sqrt()) / h)
            .ln()
            .copysign(sin_dlon);
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi_p, eta_p, &pre.alpha);
        xs[i] = pre.fe + pre.scale * (eta_p + d_eta);
        ys[i] = pre.fn_adj + pre.scale * (xi_p + d_xi);
    }
    len
}

/// Fused `TransverseMercator (UTM) -> EPSG:3857`: stays in radians end-to-end.
#[inline(always)]
fn chunk_tm_to_3857(
    tr: &Transformer<'_>,
    pre: &TmInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut etas = [0.0f64; CHUNK];
    let mut xis = [0.0f64; CHUNK];
    let mut all_fast = true;
    for i in 0..len {
        let eta = (xs[i] - pre.fe) * pre.scale_in;
        let xi = (ys[i] - pre.fn_) * pre.scale_in + pre.m0_scaled;
        etas[i] = eta;
        xis[i] = xi;
        all_fast &= (eta.abs() <= 2.0) & (xi.abs() <= 1.55);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let eta = etas[i];
        let xi = xis[i];
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi, eta, &pre.beta);
        let xi_p = xi - d_xi;
        let eta_p = eta - d_eta;
        let (sin_xi_p, cos_xi_p) = xi_p.sin_cos();
        let (sinh_eta_p, cosh_eta_p) = sinh_cosh_fast(eta_p);
        let sin_chi = sin_xi_p / cosh_eta_p;
        let chi = sin_chi.asin();
        let cos_chi = (1.0 - sin_chi * sin_chi).max(0.0).sqrt();
        let lat = eval_sin2_series_from_sc(
            chi,
            2.0 * sin_chi * cos_chi,
            1.0 - 2.0 * sin_chi * sin_chi,
            &pre.delta,
        );
        let mut lon = pre.lon0 + sinh_eta_p.atan2(cos_xi_p);
        if lon.abs() > PI {
            lon = ((lon + PI).rem_euclid(TAU)) - PI;
        }
        xs[i] = lon * WEB_MERCATOR_R;
        ys[i] = mercator_psi_from_rad(lat) * WEB_MERCATOR_R;
    }
    len
}

/// `EPSG:4326 -> AlbersEqualArea`
#[inline(always)]
fn chunk_4326_to_albers(
    tr: &Transformer<'_>,
    pre: &AlbersForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() <= 180.0) & (ys[i].abs() <= 90.0);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let sin_lat = (ys[i] * DEG_TO_RAD).sin();
        let q = pre.authalic_q(sin_lat);
        let rho_u = pre.a_over_n_unit * (pre.c - pre.n * q).max(0.0).sqrt();
        let theta = pre.n * wrap_dlon(xs[i] * DEG_TO_RAD - pre.lon0);
        let (st, ct) = theta.sin_cos();
        xs[i] = pre.fe + rho_u * st;
        ys[i] = pre.fn_plus_rho0 - rho_u * ct;
    }
    len
}

/// `AlbersEqualArea -> EPSG:4326`
#[inline(always)]
fn chunk_albers_to_4326(
    tr: &Transformer<'_>,
    pre: &AlbersInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_finite = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_finite &= dx.is_finite() & dy.is_finite();
    }
    if !all_finite {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    let qp_lim = pre.qp + 1e-12;
    for i in 0..len {
        let dx = dxs[i];
        let dy = dys[i];
        let rho = (dx * dx + dy * dy).sqrt();
        let theta = (pre.sign * dx).atan2(pre.sign * dy);
        let dlon = theta * pre.inv_n;
        let rn = rho * pre.n_over_a;
        let q = (pre.c - rn * rn) * pre.inv_n;
        if dlon.abs() <= PI + 1e-9 && q.abs() <= qp_lim {
            let lat = lat_from_authalic_q_with_coeffs(
                pre.e,
                pre.e2,
                q,
                pre.qp,
                pre.inv_qp,
                &pre.beta_coeffs,
            );
            let mut lon_deg = (pre.lon0 + dlon) * RAD_TO_DEG;
            if lon_deg.abs() > 180.0 {
                lon_deg = normalize_lon(lon_deg);
            }
            xs[i] = lon_deg;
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
    tr: &Transformer<'_>,
    pre: &AlbersForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() < ORIGIN_SHIFT) & ys[i].is_finite();
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let sin_lat = (ys[i] * INV_R).tanh();
        let q = pre.authalic_q(sin_lat);
        let rho_u = pre.a_over_n_unit * (pre.c - pre.n * q).max(0.0).sqrt();
        let theta = pre.n * wrap_dlon(xs[i] * INV_R - pre.lon0);
        let (st, ct) = theta.sin_cos();
        xs[i] = pre.fe + rho_u * st;
        ys[i] = pre.fn_plus_rho0 - rho_u * ct;
    }
    len
}

/// Fused `AlbersEqualArea -> EPSG:3857`
#[inline(always)]
fn chunk_albers_to_3857(
    tr: &Transformer<'_>,
    pre: &AlbersInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_finite = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_finite &= dx.is_finite() & dy.is_finite();
    }
    if !all_finite {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    let qp_lim = pre.qp + 1e-12;
    for i in 0..len {
        let dx = dxs[i];
        let dy = dys[i];
        let rho = (dx * dx + dy * dy).sqrt();
        let theta = (pre.sign * dx).atan2(pre.sign * dy);
        let dlon = theta * pre.inv_n;
        let rn = rho * pre.n_over_a;
        let q = (pre.c - rn * rn) * pre.inv_n;
        if dlon.abs() <= PI + 1e-9 && q.abs() <= qp_lim {
            let lat = lat_from_authalic_q_with_coeffs(
                pre.e,
                pre.e2,
                q,
                pre.qp,
                pre.inv_qp,
                &pre.beta_coeffs,
            );
            if lat.abs() < FRAC_PI_2 {
                let mut lon = pre.lon0 + dlon;
                if lon.abs() > PI {
                    lon = ((lon + PI).rem_euclid(TAU)) - PI;
                }
                let mx = lon * WEB_MERCATOR_R;
                let my = lat.tan().asinh() * WEB_MERCATOR_R;
                if mx.is_finite() && my.is_finite() {
                    xs[i] = mx;
                    ys[i] = my;
                    ok += 1;
                    continue;
                }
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
    tr: &Transformer<'_>,
    pre: &LccForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() <= 180.0) & (ys[i].abs() <= 89.9);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    let small_e = pre.e <= 0.09;
    for i in 0..len {
        let (sin_lat, cos_lat) = (ys[i] * DEG_TO_RAD).sin_cos();
        let e_atanh = if small_e {
            pre.e * atanh_small(pre.e * sin_lat)
        } else {
            pre.e * (pre.e * sin_lat).atanh()
        };
        let psi = ((1.0 + sin_lat.abs()) / cos_lat).ln().copysign(sin_lat) - e_atanh;
        let rho_u = pre.af_over_unit * (pre.neg_n * psi).exp();
        let theta = pre.n * wrap_dlon(xs[i] * DEG_TO_RAD - pre.lon0);
        let (st, ct) = theta.sin_cos();
        xs[i] = pre.fe + rho_u * st;
        ys[i] = pre.fn_plus_rho0 - rho_u * ct;
    }
    len
}

/// `LambertConformalConic -> EPSG:4326`
#[inline(always)]
fn chunk_lcc_to_4326(
    tr: &Transformer<'_>,
    pre: &LccInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_finite = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_finite &= dx.is_finite() & dy.is_finite();
    }
    if !all_finite {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        let dx = dxs[i];
        let dy = dys[i];
        let rho = pre.sign * (dx * dx + dy * dy).sqrt();
        if rho == 0.0 {
            let mut lon_deg = pre.lon0 * RAD_TO_DEG;
            if lon_deg.abs() > 180.0 {
                lon_deg = normalize_lon(lon_deg);
            }
            xs[i] = lon_deg;
            ys[i] = pre.sign * 90.0;
            ok += 1;
            continue;
        }
        let theta = (pre.sign * dx).atan2(pre.sign * dy);
        let dlon = theta * pre.inv_n;
        if dlon.abs() <= PI + 1e-9 {
            let t = ((rho * pre.inv_af).max(1e-15).ln() * pre.inv_n).exp();
            let lat = lat_from_isometric_t_with_delta(pre.e, &pre.delta, t);
            let mut lon_deg = (pre.lon0 + dlon) * RAD_TO_DEG;
            if lon_deg.abs() > 180.0 {
                lon_deg = normalize_lon(lon_deg);
            }
            xs[i] = lon_deg;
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
    tr: &Transformer<'_>,
    pre: &LccForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() < ORIGIN_SHIFT) & (ys[i].abs() <= 4.0e7);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let psi_s = ys[i] * INV_R;
        let sin_lat = psi_s.tanh();
        let psi = psi_s - pre.e * (pre.e * sin_lat).atanh();
        let rho_u = pre.af_over_unit * (pre.neg_n * psi).exp();
        let theta = pre.n * wrap_dlon(xs[i] * INV_R - pre.lon0);
        let (st, ct) = theta.sin_cos();
        xs[i] = pre.fe + rho_u * st;
        ys[i] = pre.fn_plus_rho0 - rho_u * ct;
    }
    len
}

/// Fused `LambertConformalConic -> EPSG:3857`
#[inline(always)]
fn chunk_lcc_to_3857(
    tr: &Transformer<'_>,
    pre: &LccInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut dxs = [0.0f64; CHUNK];
    let mut dys = [0.0f64; CHUNK];
    let mut all_finite = true;
    for i in 0..len {
        let dx = (xs[i] - pre.fe) * pre.unit;
        let dy = pre.rho0 - (ys[i] - pre.fn_) * pre.unit;
        dxs[i] = dx;
        dys[i] = dy;
        all_finite &= dx.is_finite() & dy.is_finite();
    }
    if !all_finite {
        return fallback_chunk(tr, xs, ys);
    }
    let mut ok = 0usize;
    for i in 0..len {
        let dx = dxs[i];
        let dy = dys[i];
        let rho = pre.sign * (dx * dx + dy * dy).sqrt();
        if rho == 0.0 {
            xs[i] = f64::NAN;
            ys[i] = f64::NAN;
            continue;
        }
        let theta = (pre.sign * dx).atan2(pre.sign * dy);
        let dlon = theta * pre.inv_n;
        if dlon.abs() <= PI + 1e-9 {
            let t = ((rho * pre.inv_af).max(1e-15).ln() * pre.inv_n).exp();
            let lat = lat_from_isometric_t_with_delta(pre.e, &pre.delta, t);
            if lat.abs() < FRAC_PI_2 {
                let mut lon = pre.lon0 + dlon;
                if lon.abs() > PI {
                    lon = ((lon + PI).rem_euclid(TAU)) - PI;
                }
                let mx = lon * WEB_MERCATOR_R;
                let my = lat.tan().asinh() * WEB_MERCATOR_R;
                if mx.is_finite() && my.is_finite() {
                    xs[i] = mx;
                    ys[i] = my;
                    ok += 1;
                    continue;
                }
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
    tr: &Transformer<'_>,
    pre: &MercForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() <= 180.0) & (ys[i].abs() <= 89.99);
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
    tr: &Transformer<'_>,
    pre: &MercInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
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
        let mut lon_deg = (pre.lon0 + dlons[i]) * RAD_TO_DEG;
        if lon_deg.abs() > 180.0 {
            lon_deg = normalize_lon(lon_deg);
        }
        xs[i] = lon_deg;
    }
    for i in 0..len {
        ys[i] = inverse_isometric_lat_with_delta(psis[i], pre.e, &pre.delta) * RAD_TO_DEG;
    }
    len
}

/// `EPSG:4326 -> PolarStereographic`
#[inline(always)]
fn chunk_4326_to_polar(
    tr: &Transformer<'_>,
    pre: &PolarForwardPre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_fast = true;
    for i in 0..len {
        all_fast &= (xs[i].abs() <= 180.0) & (ys[i].abs() <= 89.9);
    }
    if !all_fast {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let phi = pre.sign * (ys[i] * DEG_TO_RAD);
        let (sin_phi, cos_phi) = phi.sin_cos();
        let psi = (sin_phi / cos_phi).asinh() - pre.e * (pre.e * sin_phi).atanh();
        let rho_u = pre.scale_over_unit * (-psi).exp();
        let (s, c) = (xs[i] * DEG_TO_RAD - pre.lon0).sin_cos();
        xs[i] = pre.fe + rho_u * s;
        ys[i] = pre.fn_ + if pre.south { rho_u * c } else { -rho_u * c };
    }
    len
}

/// `PolarStereographic -> EPSG:4326`
#[inline(always)]
fn chunk_polar_to_4326(
    tr: &Transformer<'_>,
    pre: &PolarInversePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_finite = true;
    for i in 0..len {
        all_finite &= xs[i].is_finite() & ys[i].is_finite();
    }
    if !all_finite {
        return fallback_chunk(tr, xs, ys);
    }
    for i in 0..len {
        let dx = xs[i] - pre.fe;
        let dy = ys[i] - pre.fn_;
        let t = (dx * dx + dy * dy).sqrt() * pre.unit_over_scale;
        let phi = lat_from_isometric_t_with_delta(pre.e, &pre.delta, t);
        let dlon = if pre.south {
            dx.atan2(dy)
        } else {
            dx.atan2(-dy)
        };
        let mut lon_deg = (pre.lon0 + dlon) * RAD_TO_DEG;
        if lon_deg.abs() > 180.0 {
            lon_deg = normalize_lon(lon_deg);
        }
        xs[i] = lon_deg;
        ys[i] = (if pre.south { -phi } else { phi }) * RAD_TO_DEG;
    }
    len
}

/// Same-projection, same-datum linear unit conversion with safe-interior fast path.
#[inline(always)]
fn chunk_unit_scale(
    tr: &Transformer<'_>,
    pre: &UnitScalePre,
    xs: &mut [f64],
    ys: &mut [f64],
) -> usize {
    let len = xs.len();
    let mut all_safe = true;
    for i in 0..len {
        let xm = (xs[i] - pre.src_fe) * pre.src_unit;
        let ym = (ys[i] - pre.src_fn) * pre.src_unit + pre.m0;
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
                if valid[i] && xs[i].abs() > 180.0 {
                    xs[i] = normalize_lon(xs[i]);
                }
            }
        }
        Projection::WebMercator => {
            for i in 0..len {
                if valid[i] {
                    let mut lon = xs[i] * MERC_TO_DEG;
                    if lon.abs() > 180.0 {
                        lon = normalize_lon(lon);
                    }
                    let lat = (2.0 * (ys[i] * INV_R).exp().atan() - FRAC_PI_2) * RAD_TO_DEG;
                    xs[i] = lon;
                    ys[i] = lat;
                }
            }
        }
        Projection::TransverseMercator(tm) => {
            let pre = TmInversePre::from(tm);
            for i in 0..len {
                if valid[i] {
                    let eta = (xs[i] - pre.fe) * pre.scale_in;
                    let xi = (ys[i] - pre.fn_) * pre.scale_in + pre.m0_scaled;
                    let (d_xi, d_eta) = clenshaw_sin2_complex(xi, eta, &pre.beta);
                    let xi_p = xi - d_xi;
                    let eta_p = eta - d_eta;
                    let (sin_xi_p, cos_xi_p) = xi_p.sin_cos();
                    let sinh_eta_p = eta_p.sinh();
                    let cosh_eta_p = (1.0 + sinh_eta_p * sinh_eta_p).sqrt();
                    let sin_chi = sin_xi_p / cosh_eta_p;
                    let chi = sin_chi.asin();
                    let cos_chi = (1.0 - sin_chi * sin_chi).max(0.0).sqrt();
                    let lat = eval_sin2_series_from_sc(
                        chi,
                        2.0 * sin_chi * cos_chi,
                        1.0 - 2.0 * sin_chi * sin_chi,
                        &pre.delta,
                    ) * RAD_TO_DEG;
                    let lon = (pre.lon0 + sinh_eta_p.atan2(cos_xi_p)) * RAD_TO_DEG;
                    if lon.is_finite() && lat.is_finite() {
                        xs[i] = normalize_lon(lon);
                        ys[i] = lat;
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
                        xs[i] = normalize_lon(lon);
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
                            xs[i] = normalize_lon(lon);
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
                    let my = (ys[i] * DEG_TO_RAD).tan().asinh() * WEB_MERCATOR_R;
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
                    if dlon.abs() <= 1.32 && lat.abs() <= 1.56 {
                        let (sin_lat, cos_lat) = lat.sin_cos();
                        let u = pre.e * (pre.e * sin_lat).atanh();
                        let sinh_u = u.sinh();
                        let cosh_u = (1.0 + sinh_u * sinh_u).sqrt();
                        let t = (sin_lat * cosh_u - sinh_u) / cos_lat;
                        let (sin_dlon, cos_dlon) = dlon.sin_cos();
                        let xi_p = t.atan2(cos_dlon);
                        let eta_p = (sin_dlon / (t * t + cos_dlon * cos_dlon).sqrt()).asinh();
                        let (d_xi, d_eta) = clenshaw_sin2_complex(xi_p, eta_p, &pre.alpha);
                        let ox = pre.fe + pre.scale * (eta_p + d_eta);
                        let oy = pre.fn_adj + pre.scale * (xi_p + d_xi);
                        if ox.is_finite() && oy.is_finite() {
                            xs[i] = ox;
                            ys[i] = oy;
                            ok += 1;
                            continue;
                        }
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
fn chunk_general(tr: &Transformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
    let len = xs.len();
    let mut valid = [false; CHUNK];
    stage_src_inverse(
        tr.src.projection(),
        tr.src.has_latitude_axis(),
        xs,
        ys,
        &mut valid,
    );
    stage_datum_to_wgs84(tr.src.datum_bridge(), xs, ys, &mut valid);
    // Match `Transformer::point`: WGS84 latitude must be in `[-90, 90]`.
    for i in 0..len {
        valid[i] &= ys[i].abs() <= 90.0;
    }
    stage_datum_to_local(tr.dst.datum_bridge(), xs, ys, &mut valid);
    stage_dst_forward(tr.dst.projection(), xs, ys, &mut valid)
}

// ---------------------------------------------------------------------------
// Top-level hoisted dispatch for AoS (`points`) and SoA (`points_soa`)
// ---------------------------------------------------------------------------

macro_rules! dispatch_batch {
    ($tr:expr, $runner:ident, $($args:expr),+) => {{
        let tr = $tr;
        if tr.src.datum_bridge().is_wgs84() && tr.dst.datum_bridge().is_wgs84() {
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
pub(super) fn transform_points_aos(tr: &Transformer<'_>, xy: &mut [[f64; 2]]) -> usize {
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
pub(super) fn transform_points_soa(tr: &Transformer<'_>, xs: &mut [f64], ys: &mut [f64]) -> usize {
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
