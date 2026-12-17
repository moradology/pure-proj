use super::{
    Ellipsoid, InverseFailure, authalic_q, eval_sin2_series, lat_from_authalic_q,
    meridional_arc_series, wrap_dlon,
};

/// Sinusoidal (Sanson-Flamsteed), ellipsoidal or spherical. MODIS and VIIRS
/// land products use the spherical form.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sinusoidal {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Central meridian, in radians.
    pub(crate) lon0: f64,
    /// Rectifying radius: meridian distance is `rect_a * mu`.
    pub(crate) rect_a: f64,
    /// Series taking geodetic latitude to rectifying latitude, and back.
    pub(crate) to_mu: [f64; 4],
    /// Series coefficients taking rectifying latitude `mu` back to geodetic latitude.
    pub(crate) from_mu: [f64; 4],
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl Sinusoidal {
    /// Construct a Sinusoidal projection on `ellip` with central meridian `lon0_deg` (degrees) and
    /// false easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(ellip: Ellipsoid, lon0_deg: f64, false_easting: f64, false_northing: f64) -> Self {
        let (rect_a, to_mu, from_mu) = meridional_arc_series(ellip);
        Self {
            a: ellip.a,
            e2: ellip.e2,
            lon0: lon0_deg.to_radians(),
            rect_a,
            to_mu,
            from_mu,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Sinusoidal projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dlon = wrap_dlon(lon_rad - self.lon0);
        let (s, c) = lat_rad.sin_cos();
        let mu = eval_sin2_series(lat_rad, &self.to_mu);
        let x = self.a * dlon * c / (1.0 - self.e2 * s * s).sqrt();
        let y = self.rect_a * mu;
        (
            self.false_easting + x / self.unit,
            self.false_northing + y / self.unit,
        )
    }

    /// Inverse Sinusoidal projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the sinusoidal lobe (`|Δlon| > π`, `|lat| > π/2`)
    /// or for non-finite inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let x = (easting - self.false_easting) * self.unit;
        let y = (northing - self.false_northing) * self.unit;
        let mu = y / self.rect_a;
        if mu.abs() > std::f64::consts::FRAC_PI_2 + 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let lat = eval_sin2_series(mu, &self.from_mu);
        let (s, c) = lat.sin_cos();
        if c.abs() < 1e-12 {
            // The Sinusoidal lobe has zero width at ±90°; any nonzero x lies outside Earth.
            if x.abs() > 1e-6 {
                return (f64::NAN, f64::NAN);
            }
            return (self.lon0, lat);
        }
        let dlon = x * (1.0 - self.e2 * s * s).sqrt() / (self.a * c);
        // Outside the projection's lobe: the grid cell covers no part of the Earth.
        if dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        (
            self.lon0 + dlon.clamp(-std::f64::consts::PI, std::f64::consts::PI),
            lat,
        )
    }
}

/// Equal Earth pseudocylindrical equal-area projection (Šavrič et al., 2018; EPSG method 1078).
///
/// Covers `EPSG:8857` (Greenwich), `EPSG:8858` (Americas), and `EPSG:8859` (Asia-Pacific).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EqualEarth {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Central meridian, in radians.
    pub(crate) lon0: f64,
    /// Authalic `q` at the pole (`q(90°)`; `2` on a sphere).
    pub(crate) qp: f64,
    /// Authalic sphere radius `a * sqrt(qp / 2)`.
    pub(crate) rq: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl EqualEarth {
    const A1: f64 = 1.340264;
    const A2: f64 = -0.081106;
    const A3: f64 = 0.000893;
    const A4: f64 = 0.003796;
    /// `sqrt(3) / 2`
    const M: f64 = 0.866_025_403_784_438_6;

    /// Construct an Equal Earth projection on `ellip` with central meridian `lon0_deg` (degrees) and
    /// false easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(ellip: Ellipsoid, lon0_deg: f64, false_easting: f64, false_northing: f64) -> Self {
        let qp = authalic_q(ellip.e, ellip.e2, 1.0);
        let rq = ellip.a * (0.5 * qp).sqrt();
        Self {
            a: ellip.a,
            e: ellip.e,
            e2: ellip.e2,
            lon0: lon0_deg.to_radians(),
            qp,
            rq,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    #[inline(always)]
    fn poly(theta: f64) -> (f64, f64) {
        let t2 = theta * theta;
        let t6 = t2 * t2 * t2;
        let t8 = t6 * t2;
        (
            theta * (Self::A1 + Self::A2 * t2 + Self::A3 * t6 + Self::A4 * t8),
            Self::A1 + 3.0 * Self::A2 * t2 + 7.0 * Self::A3 * t6 + 9.0 * Self::A4 * t8,
        )
    }

    /// Forward Equal Earth projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dlon = wrap_dlon(lon_rad - self.lon0);
        let sin_b = (authalic_q(self.e, self.e2, lat_rad.sin()) / self.qp).clamp(-1.0, 1.0);
        let theta = (Self::M * sin_b).asin();
        let (p, dp) = Self::poly(theta);
        let x = self.rq * dlon * theta.cos() / (Self::M * dp);
        let y = self.rq * p;
        (
            self.false_easting + x / self.unit,
            self.false_northing + y / self.unit,
        )
    }

    /// Inverse Equal Earth projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the Equal Earth lobe, for non-finite inputs, or
    /// when the latitude iteration fails to converge.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        self.try_inverse(easting, northing)
            .unwrap_or((f64::NAN, f64::NAN))
    }

    /// [`Self::inverse`] distinguishing a domain failure from non-convergence.
    #[inline]
    pub(crate) fn try_inverse(
        &self,
        easting: f64,
        northing: f64,
    ) -> Result<(f64, f64), InverseFailure> {
        let x = (easting - self.false_easting) * self.unit / self.rq;
        let y = (northing - self.false_northing) * self.unit / self.rq;
        if !x.is_finite() || !y.is_finite() {
            return Err(InverseFailure::Domain);
        }
        // Maximum |y| at the poles (theta = asin(sqrt(3)/2) = pi/3).
        const THETA_MAX: f64 = std::f64::consts::FRAC_PI_3;
        let (y_max, _) = Self::poly(THETA_MAX);
        if y.abs() > y_max * (1.0 + 1e-9) {
            return Err(InverseFailure::Domain);
        }
        let y_clamped = y.clamp(-y_max, y_max);
        let mut theta = (y_clamped / Self::A1).clamp(-THETA_MAX, THETA_MAX);
        let mut last = f64::INFINITY;
        for _ in 0..10 {
            let (p, dp) = Self::poly(theta);
            let dt = (p - y_clamped) / dp;
            theta -= dt;
            last = dt.abs();
            if last < 1e-13 {
                break;
            }
        }
        if last.is_nan() || last >= 1e-9 {
            return Err(InverseFailure::NotConverged);
        }
        theta = theta.clamp(-THETA_MAX, THETA_MAX);
        let (_, df) = Self::poly(theta);
        let dlon = x * (Self::M * df) / theta.cos();
        if dlon.abs() > std::f64::consts::PI + 1e-9 {
            return Err(InverseFailure::Domain);
        }
        let sin_b = (theta.sin() / Self::M).clamp(-1.0, 1.0);
        let lat = lat_from_authalic_q(self.e, self.e2, self.qp * sin_b, self.qp);
        Ok((self.lon0 + dlon, lat))
    }
}

/// Mollweide pseudocylindrical equal-area projection (`+proj=moll`, `ESRI:54009`).
///
/// Matches PROJ's spherical Mollweide formulation (`src/projections/moll.cpp`), which uses
/// the ellipsoid's semi-major axis `a` as the sphere radius `R`. Used by GHSL global
/// population/settlement rasters and global equal-area datasets (`ESRI:54009`, World Mollweide).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mollweide {
    /// Sphere radius / semi-major axis in metres (`6_378_137.0` for WGS84 / `ESRI:54009`).
    pub(crate) a: f64,
    /// Central meridian in **radians**.
    pub(crate) lon0: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl Mollweide {
    /// `2 * sqrt(2) / pi`
    const C_X: f64 = 2.0 * std::f64::consts::SQRT_2 / std::f64::consts::PI;
    /// `sqrt(2)`
    const C_Y: f64 = std::f64::consts::SQRT_2;

    fn u_minus_sin(u: f64) -> f64 {
        if u < 1e-2 {
            let u2 = u * u;
            u * u2 * (1.0 / 6.0 - u2 * (1.0 / 120.0 - u2 * (1.0 / 5040.0 - u2 / 362_880.0)))
        } else {
            u - u.sin()
        }
    }

    /// Construct a Mollweide projection using `ellip.a` as the sphere radius, with central meridian
    /// `lon0_deg` (degrees) and false easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(ellip: Ellipsoid, lon0_deg: f64, false_easting: f64, false_northing: f64) -> Self {
        Self {
            a: ellip.a,
            lon0: lon0_deg.to_radians(),
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Mollweide projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Non-finite inputs or latitudes outside `[-π/2, π/2]` produce `(f64::NAN, f64::NAN)`.
    /// At the exact poles (`|lat_rad| == π/2`), `θ = ±π/2`, yielding `x = 0` and `y = ±√2 R`.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() > std::f64::consts::FRAC_PI_2 + 1e-12
        {
            return (f64::NAN, f64::NAN);
        }
        let dlon = wrap_dlon(lon_rad - self.lon0);
        let lat_abs = lat_rad.abs();
        let delta = (std::f64::consts::FRAC_PI_2 - lat_abs).max(0.0);
        if delta == 0.0 {
            let y = self.a * Self::C_Y * lat_rad.signum();
            return (self.false_easting, self.false_northing + y / self.unit);
        }

        let (sin_t, cos_t) = if lat_abs > 1.4 {
            // Near ±π/2, solve the cancellation-free complementary equation:
            //   2*eps - sin(2*eps) = 2*pi*sin^2(delta/2),  where theta = sign*(pi/2 - eps).
            let half_delta_sin = (0.5 * delta).sin();
            let rhs = 2.0 * std::f64::consts::PI * half_delta_sin * half_delta_sin;
            let mut eps = (0.75 * rhs).cbrt();
            let mut last = f64::INFINITY;
            for _ in 0..20 {
                let u = 2.0 * eps;
                let f = Self::u_minus_sin(u);
                let s_eps = eps.sin();
                let df = 4.0 * s_eps * s_eps;
                if df == 0.0 {
                    last = 0.0;
                    break;
                }
                let deps = (f - rhs) / df;
                eps -= deps;
                last = deps.abs();
                if last <= 1e-15 * eps.max(1e-15) {
                    break;
                }
            }
            if last.is_nan() || last >= 1e-9 {
                return (f64::NAN, f64::NAN);
            }
            eps = eps.clamp(0.0, std::f64::consts::FRAC_PI_2);
            let (sin_e, cos_e) = eps.sin_cos();
            (lat_rad.signum() * cos_e, sin_e)
        } else {
            // Solve 2*theta + sin(2*theta) = pi * sin(lat_rad) via Newton-Raphson.
            let k = std::f64::consts::PI * lat_rad.sin();
            let mut theta = lat_rad;
            let mut last = f64::INFINITY;
            for _ in 0..20 {
                let two_theta = 2.0 * theta;
                let (s2, c2) = two_theta.sin_cos();
                let denom = 1.0 + c2;
                if denom.abs() < 1e-15 {
                    last = 0.0;
                    break;
                }
                let dtheta = (two_theta + s2 - k) / (2.0 * denom);
                theta -= dtheta;
                last = dtheta.abs();
                if last < 1e-14 {
                    break;
                }
            }
            if last.is_nan() || last >= 1e-9 {
                return (f64::NAN, f64::NAN);
            }
            theta = theta.clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
            theta.sin_cos()
        };

        let x = self.a * Self::C_X * dlon * cos_t;
        let y = self.a * Self::C_Y * sin_t;
        (
            self.false_easting + x / self.unit,
            self.false_northing + y / self.unit,
        )
    }

    /// Inverse Mollweide projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the Mollweide ellipse (`|y| > √2 R` or
    /// `|Δlon| > π`) or for non-finite inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let x = (easting - self.false_easting) * self.unit;
        let y = (northing - self.false_northing) * self.unit;
        let height = self.a * Self::C_Y;
        let sin_t = y / height;
        if sin_t.abs() > 1.0 + 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        if sin_t.abs() >= 1.0 {
            // The Mollweide ellipse collapses to a point at ±90°; any nonzero x lies outside Earth.
            if x != 0.0 {
                return (f64::NAN, f64::NAN);
            }
            return (self.lon0, sin_t.signum() * std::f64::consts::FRAC_PI_2);
        }
        // Subtract before dividing to retain the distance to the pole.
        let cos_sq = ((height - y.abs()) / height) * (1.0 + sin_t.abs());
        let cos_t = cos_sq.sqrt();
        let mut dlon = x / (self.a * Self::C_X * cos_t);
        if dlon.abs() > std::f64::consts::PI {
            // Rounding y can amplify longitude error by 1/cos²(theta).
            // Bound the excess in the normalized ellipse equation instead.
            let nx = x / (self.a * Self::C_X * std::f64::consts::PI);
            if nx * nx > cos_sq + 8.0 * f64::EPSILON {
                return (f64::NAN, f64::NAN);
            }
            dlon = std::f64::consts::PI.copysign(x);
        }
        let lat = if cos_t < 0.1 {
            // Invert the complementary equation used by forward without
            // rounding sin(latitude) to one.
            let u = 2.0 * cos_t.asin();
            let half_delta_sin = (Self::u_minus_sin(u) / std::f64::consts::TAU).sqrt();
            (std::f64::consts::FRAC_PI_2 - 2.0 * half_delta_sin.asin()).copysign(y)
        } else {
            let u = 2.0 * sin_t.asin();
            ((u + u.sin()) / std::f64::consts::PI).asin()
        };
        (self.lon0 + dlon, lat)
    }
}
