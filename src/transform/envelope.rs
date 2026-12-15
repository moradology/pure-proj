//! Interval extensions of the scalar TM kernels in ellipsoid/conformal.rs.
//! Each operation encloses its image on the Cartesian product of the operand
//! intervals. Losing correlations can enlarge the result, never shrink it.
//! In particular there is no assumption that a projected edge is monotone.

use super::{Borrow, Bounds, CrsModel, Projection, Transformer};
use crate::{
    projections::TransverseMercator,
    tiles::{ORIGIN_SHIFT, WEB_MERCATOR_R},
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::ops::{Add, Div, Mul, Sub};

#[derive(Clone, Copy)]
struct Range(f64, f64);

fn scalar(x: f64) -> Range {
    Range(x, x)
}

impl Add for Range {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self((self.0 + b.0).next_down(), (self.1 + b.1).next_up())
    }
}
impl Sub for Range {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self((self.0 - b.1).next_down(), (self.1 - b.0).next_up())
    }
}
impl Mul for Range {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let a = self.0 * b.0;
        let c = self.0 * b.1;
        let d = self.1 * b.0;
        let e = self.1 * b.1;
        Self(
            a.min(c).min(d).min(e).next_down(),
            a.max(c).max(d).max(e).next_up(),
        )
    }
}
impl Div for Range {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        debug_assert!(b.0 > 0.);
        self * Self(b.1.recip().next_down(), b.0.recip().next_up())
    }
}

impl Range {
    fn hull(self, b: Self) -> Self {
        Self(self.0.min(b.0), self.1.max(b.1))
    }
    fn clip(self, limit: f64) -> Option<Self> {
        let r = Self(self.0.max(-limit), self.1.min(limit));
        (r.0 <= r.1).then_some(r)
    }
    fn magnitude(self) -> f64 {
        self.0.abs().max(self.1.abs())
    }
    fn square(self) -> Self {
        let r = self * self;
        Self(r.0.max(0.), r.1)
    }
    // Allow 16 eps each for endpoint and interior libm error, doubled
    // for composed exp/atan (d atan(x) / d log(x) <= 1/2). The absolute
    // term also covers the Taylor path in sinh_cosh_fast: for |x| <= .15
    // the first omitted term is <= .15^11/11! < 2.2e-17.
    fn padded(self) -> Self {
        let eps = 64. * f64::EPSILON * self.magnitude().max(1.);
        self + Self(-eps, eps)
    }
    fn increasing(self, f: impl Fn(f64) -> f64) -> Self {
        Self(f(self.0), f(self.1)).padded()
    }
    fn sqrt(self) -> Self {
        Self(
            self.0.max(0.).sqrt().next_down().max(0.),
            self.1.sqrt().next_up(),
        )
    }
    // A sinusoid attains its extrema at endpoints or a critical phase
    // modulo 2pi. Expand the phase test to cover rounding of pi.
    fn trig(self, f: fn(f64) -> f64, peak: f64) -> Self {
        if self.magnitude() > 32. || self.1 - self.0 >= TAU {
            return Self(-1., 1.).padded();
        }
        let contains = |phase: f64| {
            ((self.0 - phase) / TAU - 1e-12).ceil() <= ((self.1 - phase) / TAU + 1e-12).floor()
        };
        let mut r = scalar(f(self.0)).hull(scalar(f(self.1)));
        if contains(peak) {
            r.1 = 1.;
        }
        if contains(peak - PI) {
            r.0 = -1.;
        }
        r.padded()
    }
    fn sin(self) -> Self {
        self.trig(f64::sin, FRAC_PI_2)
    }
    fn cos(self) -> Self {
        self.trig(f64::cos, 0.)
    }
    fn atan2(self, x: Self) -> Self {
        // Outside the branch cut the angle on each straight side is monotone.
        if x.0 <= 0. && self.0 <= 0. && self.1 >= 0. {
            return Self(-PI, PI).padded();
        }
        scalar(self.0.atan2(x.0))
            .hull(scalar(self.0.atan2(x.1)))
            .hull(scalar(self.1.atan2(x.0)))
            .hull(scalar(self.1.atan2(x.1)))
            .padded()
    }
    fn longitude(self) -> Self {
        if self.0 < -180. || self.1 > 180. {
            Self(-180., 180.)
        } else {
            self
        }
    }
    fn sinh_cosh(self) -> (Self, Self) {
        let s = self.increasing(f64::sinh);
        (s, (scalar(1.) + s.square()).sqrt().padded())
    }
}

// Evaluate the actual complex Clenshaw recurrence, including all six
// harmonics. This encloses both convergence and curvature corrections.
fn series(x: Range, e: Range, c: &[f64; 6]) -> Option<(Range, Range)> {
    if e.magnitude() > 3. || x.magnitude() > 32. {
        return None;
    }
    let s = (scalar(2.) * x).sin();
    let co = (scalar(2.) * x).cos();
    let (sh, ch) = (scalar(2.) * e).sinh_cosh();
    let r = scalar(2.) * co * ch;
    let i = scalar(-2.) * s * sh;
    let (mut a, mut b) = (scalar(c[5]), scalar(0.));
    let (mut u, mut v) = (scalar(0.), scalar(0.));
    for &k in c[..5].iter().rev() {
        (a, b, u, v) = (scalar(k) + r * a - i * b - u, i * a + r * b - v, a, b);
    }
    Some((a * (s * ch) - b * (co * sh), a * (co * sh) + b * (s * ch)))
}

impl TransverseMercator {
    fn envelope_params_valid(&self) -> bool {
        self.unit > 0.
            && self.unit.is_finite()
            && self.k0 * self.rect_a > 0.
            && (self.k0 * self.rect_a).is_finite()
            && self.lon0.abs() <= PI
            && (0.0..=0.2).contains(&self.e)
            && self
                .alpha
                .iter()
                .chain(&self.beta)
                .chain(&self.delta)
                .all(|c| c.abs() < 0.1)
    }

    // Geographic degrees -> projected native units.
    fn project_box(&self, lon: Range, lat: Range) -> Option<(Range, Range)> {
        if !self.envelope_params_valid() {
            return None;
        }
        let rad = scalar(1f64.to_radians());
        let mut dl = lon * rad - scalar(self.lon0);
        if dl.0 > PI {
            dl = dl - scalar(TAU);
        } else if dl.1 < -PI {
            dl = dl + scalar(TAU);
        } else if dl.magnitude() > PI {
            dl = Range(-PI, PI).padded();
        }
        let phi = lat * rad;
        // The longitude restriction disappears only in the polar caps.
        // Keep those pieces separate to avoid introducing the singularity
        // at the equator, 90 degrees from the central meridian.
        let cap = Self::POLAR_CAP_LAT;
        let mut result: Option<(Range, Range)> = None;
        for (longitude, latitude) in [
            (dl.clip(Self::MAX_DLON), phi.clip(cap)),
            (
                Some(dl),
                (phi.1 > cap).then_some(Range(phi.0.max(cap), phi.1)),
            ),
            (
                Some(dl),
                (phi.0 < -cap).then_some(Range(phi.0, phi.1.min(-cap))),
            ),
        ] {
            if let (Some(l), Some(p)) = (longitude, latitude) {
                let (x, y) = self.project_piece(l, p)?;
                result = Some(match result {
                    None => (x, y),
                    Some((u, v)) => (u.hull(x), v.hull(y)),
                });
            }
        }
        result
    }

    fn project_piece(&self, dl: Range, phi: Range) -> Option<(Range, Range)> {
        let sin = phi.sin();
        let e = scalar(self.e);
        let (sh, ch) = (e * (e * sin).increasing(f64::atanh)).sinh_cosh();
        // At exactly +/-pi/2 the kernel substitutes the pole explicitly.
        // Every other binary64 latitude has cos(phi) >= 2.8e-16 (the
        // adjacent representable angle below pi/2).
        let cos = phi.cos();
        let t = (sin * ch - sh) / Range(cos.0.max(1e-17), cos.1.max(1e-17));
        let c = dl.cos();
        let mut xi = t.atan2(c);
        let divisor = (t.square() + c.square()).sqrt();
        if divisor.0 <= 0. {
            return None;
        }
        let mut eta = (dl.sin() / divisor).increasing(f64::asinh);
        for pole in [-FRAC_PI_2, FRAC_PI_2] {
            if phi.0 <= pole && pole <= phi.1 {
                xi = xi.hull(scalar(pole));
                eta = eta.hull(scalar(0.));
            }
        }
        let (dx, de) = series(xi, eta, &self.alpha)?;
        let kr = scalar(self.k0 * self.rect_a);
        let unit = scalar(self.unit);
        Some((
            scalar(self.false_easting) + kr * (eta + de).clip(Self::MAX_ETA)? / unit,
            scalar(self.false_northing) + (kr * (xi + dx) - scalar(self.m0)) / unit,
        ))
    }

    fn inverse_box(&self, x: Range, y: Range) -> Option<(Range, Range)> {
        if !self.envelope_params_valid() {
            return None;
        }
        let scale = scalar((self.k0 * self.rect_a).recip());
        let unit = scalar(self.unit);
        let xi = ((y - scalar(self.false_northing)) * unit + scalar(self.m0)) * scale;
        let eta = ((x - scalar(self.false_easting)) * unit * scale).clip(Self::MAX_ETA)?;
        let (dx, de) = series(xi, eta, &self.beta)?;
        let (mut p, mut q) = (xi - dx, eta - de);
        // Cover both sides of the refinement threshold. A point stopping
        // early at a fixed point is unchanged by all subsequent iterations.
        if eta.magnitude() > 0.75 {
            let initial = (p, q);
            for _ in 0..8 {
                let (dx, de) = series(p, q, &self.alpha)?;
                (p, q) = (xi - dx, eta - de);
            }
            if eta.0 <= 0.75 && eta.1 >= -0.75 {
                p = p.hull(initial.0);
                q = q.hull(initial.1);
            }
        }
        if q.magnitude() > 3. {
            return None;
        }
        let (sh, ch) = q.sinh_cosh();
        let c = p.cos();
        let sin = p.sin() / ch;
        let cos = (c.square() + sh.square()).sqrt() / ch;
        let chi = sin.atan2(cos);
        let sin2 = scalar(2.) * sin * cos;
        let r = scalar(2.) * (scalar(1.) - scalar(2.) * sin * sin);
        let (mut a, mut b) = (scalar(self.delta[5]), scalar(0.));
        for &k in self.delta[..5].iter().rev() {
            (a, b) = (scalar(k) + r * a - b, a);
        }
        let deg = scalar(1f64.to_degrees());
        Some((
            ((scalar(self.lon0) + sh.atan2(c)) * deg).longitude(),
            ((chi + a * sin2) * deg).clip(90.)?,
        ))
    }
}

impl<S: Borrow<CrsModel>, D: Borrow<CrsModel>> Transformer<S, D> {
    /// Enclose every successful [`Self::point`] in a rectangle (either corner
    /// order), including the interior. Supports identity and same-datum paths
    /// between geographic, Web Mercator and Transverse Mercator (including UTM).
    /// Longitude seams may expand to the whole world.
    ///
    /// `None` means **no certificate** (unsupported transform, invalid input,
    /// singularity or excessive interval growth). Keep all candidates in that
    /// case. [`Self::bounds`] is a sampled estimate and cannot certify rejection.
    ///
    /// The enclosure uses outward-rounded interval arithmetic through the
    /// actual sixth-order series, including inverse refinement. It assumes
    /// IEEE binary64 and elementary functions accurate to 16 machine epsilons
    /// relative error (absolute for inverse trig functions). This bounds
    /// the implementation and excludes geodetic model error.
    #[must_use]
    pub fn conservative_bounds(&self, bbox: Bounds) -> Option<Bounds> {
        if !bbox.is_finite() {
            return None;
        }
        let x = scalar(bbox.min_x).hull(scalar(bbox.max_x));
        let y = scalar(bbox.min_y).hull(scalar(bbox.max_y));
        if self.identity {
            return Some(Bounds::new(x.0, y.0, x.1, y.1));
        }
        if !self.same_datum {
            return None;
        }
        let (lon, lat) = match self.source().projection() {
            Projection::Geographic => (x.longitude(), y.clip(90.)?),
            Projection::WebMercator => {
                let lon = x * scalar(180. / ORIGIN_SHIFT);
                let angle = (y / scalar(WEB_MERCATOR_R)).increasing(|v| v.exp().atan());
                (
                    lon.longitude(),
                    ((scalar(2.) * angle - scalar(FRAC_PI_2)) * scalar(1f64.to_degrees()))
                        .clip(90.)?,
                )
            }
            Projection::TransverseMercator(tm) => tm.inverse_box(x, y)?,
            _ => return None,
        };
        let (x, y) = match self.destination().projection() {
            Projection::Geographic => (lon, lat),
            Projection::WebMercator => {
                if lat.magnitude() >= 90. {
                    return None;
                }
                let rad = scalar(1f64.to_radians());
                let radius = scalar(WEB_MERCATOR_R);
                if (lat * rad).magnitude() >= FRAC_PI_2 {
                    return None;
                }
                (
                    lon * rad * radius,
                    (lat * rad).increasing(f64::tan).increasing(f64::asinh) * radius,
                )
            }
            Projection::TransverseMercator(tm) => tm.project_box(lon, lat)?,
            _ => return None,
        };
        Bounds::try_new(x.0, y.0, x.1, y.1)
    }
}
