use super::{Ellipsoid, inverse_isometric_lat, isometric_t, wrap_dlon};

/// Oblique Stereographic double projection (EPSG method 9809, PROJ `+proj=sterea`, GeoTIFF `CT_ObliqueStereographic = 16`).
///
/// Covers Dutch RD New (`EPSG:28992`), New Brunswick (`EPSG:2036`), Romania Stereo 70 (`EPSG:31700`), etc.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ObliqueStereographic {
    /// First eccentricity.
    pub(crate) e: f64,
    /// Longitude of natural origin, in radians.
    pub(crate) lon0: f64,
    /// Scale factor at the natural origin (dimensionless).
    pub(crate) k0: f64,
    /// Radius of the conformal sphere `sqrt(rho0 * nu0)` at the origin, in metres.
    pub(crate) r: f64,
    /// Exponent `n` mapping ellipsoidal to conformal-sphere longitude/latitude (EPSG 9809).
    pub(crate) n: f64,
    /// Constant `c` of the ellipsoid-to-conformal-sphere mapping (EPSG 9809).
    pub(crate) c: f64,
    /// Natural logarithm of `c`.
    pub(crate) ln_c: f64,
    /// Conformal latitude of the origin on the conformal sphere, in radians.
    pub(crate) chi0: f64,
    /// Sine of `chi0`.
    pub(crate) sin_chi0: f64,
    /// Cosine of `chi0`.
    pub(crate) cos_chi0: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl ObliqueStereographic {
    /// Construct an Oblique Stereographic projection on `ellip` with latitude/longitude of natural
    /// origin `lat0_deg`/`lon0_deg` (degrees), scale factor `k0` at the origin, and false
    /// easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat0_deg: f64,
        lon0_deg: f64,
        k0: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let lat0 = lat0_deg.to_radians();
        let lon0 = lon0_deg.to_radians();
        let e = ellip.e;
        let e2 = ellip.e2;
        let sin0 = lat0.sin();
        let cos0 = lat0.cos();
        let one_minus_e2_sin2 = 1.0 - e2 * sin0 * sin0;
        let rho0 = ellip.a * (1.0 - e2) / one_minus_e2_sin2.powf(1.5);
        let nu0 = ellip.a / one_minus_e2_sin2.sqrt();
        let r = (rho0 * nu0).sqrt();
        let n = (1.0 + e2 * cos0.powi(4) / (1.0 - e2)).sqrt();
        // EPSG 9809 simplifies to sin(chi0) = sin0 / n. Factor
        // n² - sin0² before taking the square root to retain the polar distance.
        let n_cos_chi0 = cos0 * (1.0 + e2 * cos0 * cos0 / (1.0 - e2)).sqrt();
        let chi0 = sin0.atan2(n_cos_chi0);
        // Match isometric latitudes at the origin. At either pole n tends
        // to one and the two spherical terms cancel in the limit.
        let ln_c = if lat0_deg.abs() == 90.0 {
            2.0 * e * (e * sin0).atanh()
        } else {
            let psi0 = lat0.tan().asinh() - e * (e * sin0).atanh();
            2.0 * ((sin0 / n_cos_chi0).asinh() - n * psi0)
        };
        Self {
            e,
            lon0,
            k0,
            r,
            n,
            c: ln_c.exp(),
            ln_c,
            chi0,
            sin_chi0: chi0.sin(),
            cos_chi0: chi0.cos(),
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Oblique Stereographic double projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(x, y)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the antipode, for latitudes outside `[-π/2, π/2]`,
    /// or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() > std::f64::consts::FRAC_PI_2 + 1e-12
        {
            return (f64::NAN, f64::NAN);
        }
        let lat_clamped = lat_rad.clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
        let half_colat = 0.5 * (std::f64::consts::FRAC_PI_2 - lat_clamped.abs());
        let (sin_chi, cos_chi) = if half_colat == 0.0 {
            (lat_clamped.signum(), 0.0)
        } else {
            // Cancellation-free half-angle form of `sqrt((1 + sin φ) / (1 - sin φ))` near ±π/2.
            let tan_half = half_colat.tan();
            let sin_lat = lat_clamped.sin();
            let sb = ((1.0 - self.e * sin_lat) / (1.0 + self.e * sin_lat)).powf(0.5 * self.e);
            let base = if lat_clamped >= 0.0 {
                sb / tan_half
            } else {
                tan_half * sb
            };
            let w_sqrt = self.c.sqrt() * base.powf(self.n);
            let chi = 2.0 * w_sqrt.atan() - std::f64::consts::FRAC_PI_2;
            chi.sin_cos()
        };
        let lam = self.n * wrap_dlon(lon_rad - self.lon0);
        let (sin_lam, cos_lam) = lam.sin_cos();
        let b = 1.0 + sin_chi * self.sin_chi0 + cos_chi * self.cos_chi0 * cos_lam;
        if b < 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let scale = 2.0 * self.r * self.k0 / (b * self.unit);
        let easting = self.false_easting + scale * cos_chi * sin_lam;
        let northing = self.false_northing
            + scale * (sin_chi * self.cos_chi0 - cos_chi * self.sin_chi0 * cos_lam);
        (easting, northing)
    }

    /// Inverse Oblique Stereographic double projection: `(x, y)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline(always)]
    pub fn inverse(&self, x: f64, y: f64) -> (f64, f64) {
        if !x.is_finite() || !y.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dx = (x - self.false_easting) * self.unit;
        let dy = (y - self.false_northing) * self.unit;
        let rho = dx.hypot(dy);
        let (chi, lam) = if rho < 1e-12 {
            (self.chi0, 0.0)
        } else {
            let ce = 2.0 * (rho / (2.0 * self.r * self.k0)).atan();
            let (sin_ce, cos_ce) = ce.sin_cos();
            let x = self.cos_chi0 * cos_ce - (dy / rho) * self.sin_chi0 * sin_ce;
            let y = (dx / rho) * sin_ce;
            let z = cos_ce * self.sin_chi0 + (dy / rho) * sin_ce * self.cos_chi0;
            let chi = z.atan2(x.hypot(y));
            let lam = y.atan2(x);
            (chi, lam)
        };
        let lon = self.lon0 + lam / self.n;
        let psi_chi = chi.tan().asinh();
        let iso = (psi_chi - 0.5 * self.ln_c) / self.n;
        let lat = inverse_isometric_lat(iso, self.e);
        (lon, lat)
    }
}

/// Swiss Oblique Cylindrical / Mercator projection (EPSG method 9815, PROJ `+proj=somerc`).
///
/// Covers Swiss CH1903+ / LV95 (`EPSG:2056`) and CH1903 / LV03 (`EPSG:21781`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SwissObliqueMercator {
    /// First eccentricity.
    pub(crate) e: f64,
    /// Longitude of the projection centre, in radians.
    pub(crate) lon0: f64,
    /// Exponent `alpha` mapping ellipsoidal longitude/isometric latitude to the sphere.
    pub(crate) alpha: f64,
    /// Spherical latitude of the projection centre `b0`, in radians.
    pub(crate) b0: f64,
    /// Sine of `b0`.
    pub(crate) sin_b0: f64,
    /// Cosine of `b0`.
    pub(crate) cos_b0: f64,
    /// Isometric-latitude offset constant `K` of the ellipsoid-to-sphere mapping.
    pub(crate) k: f64,
    /// Radius of the projection sphere, in metres.
    pub(crate) r: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl SwissObliqueMercator {
    /// Construct a Swiss Oblique Mercator projection on `ellip` with latitude/longitude of the
    /// projection centre `lat0_deg`/`lon0_deg` (degrees) and false easting/northing in CRS linear
    /// units (`unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat0_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let lat0 = lat0_deg.to_radians();
        let lon0 = lon0_deg.to_radians();
        let e = ellip.e;
        let e2 = ellip.e2;
        let sin0 = lat0.sin();
        let cos0 = lat0.cos();
        let alpha = (1.0 + (e2 / (1.0 - e2)) * cos0.powi(4)).sqrt();
        let b0 = (sin0 / alpha).asin();
        let k = (std::f64::consts::FRAC_PI_4 + 0.5 * b0).tan().ln()
            - alpha * (std::f64::consts::FRAC_PI_4 + 0.5 * lat0).tan().ln()
            + alpha * e * 0.5 * ((1.0 + e * sin0) / (1.0 - e * sin0)).ln();
        let r = ellip.a * (1.0 - e2).sqrt() / (1.0 - e2 * sin0 * sin0);
        Self {
            e,
            lon0,
            alpha,
            b0,
            sin_b0: b0.sin(),
            cos_b0: b0.cos(),
            k,
            r,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Swiss Oblique Mercator (`EPSG:2056` / `21781`) projection: geodetic `(lon_rad, lat_rad)`
    /// in **radians** -> `(x, y)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the poles or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() >= std::f64::consts::FRAC_PI_2 - 1e-9
        {
            return (f64::NAN, f64::NAN);
        }
        let sin_lat = lat_rad.sin();
        let s = self.alpha * (std::f64::consts::FRAC_PI_4 + 0.5 * lat_rad).tan().ln()
            - self.alpha
                * self.e
                * 0.5
                * ((1.0 + self.e * sin_lat) / (1.0 - self.e * sin_lat)).ln()
            + self.k;
        let b = 2.0 * (s.exp().atan() - std::f64::consts::FRAC_PI_4);
        let l = self.alpha * wrap_dlon(lon_rad - self.lon0);
        let (sin_l, cos_l) = l.sin_cos();
        let (sin_b, cos_b) = b.sin_cos();
        let l_rot = (cos_b * sin_l).atan2(self.sin_b0 * sin_b + self.cos_b0 * cos_b * cos_l);
        let sin_br = (self.cos_b0 * sin_b - self.sin_b0 * cos_b * cos_l).clamp(-1.0, 1.0);
        if (1.0 - sin_br.abs()) < 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let easting = self.false_easting + (self.r * l_rot) / self.unit;
        let northing = self.false_northing
            + (0.5 * self.r * ((1.0 + sin_br) / (1.0 - sin_br)).ln()) / self.unit;
        (easting, northing)
    }

    /// Inverse Swiss Oblique Mercator projection: `(x, y)` in CRS linear units -> geodetic
    /// `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside `|l_rot| <= π` or for non-finite inputs.
    #[inline(always)]
    pub fn inverse(&self, x: f64, y: f64) -> (f64, f64) {
        if !x.is_finite() || !y.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let l_rot = (x - self.false_easting) * self.unit / self.r;
        if l_rot.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let b_rot = 2.0
            * (((y - self.false_northing) * self.unit / self.r)
                .exp()
                .atan()
                - std::f64::consts::FRAC_PI_4);
        let (sin_br, cos_br) = b_rot.sin_cos();
        let (sin_lr, cos_lr) = l_rot.sin_cos();
        let b = (self.cos_b0 * sin_br + self.sin_b0 * cos_br * cos_lr)
            .clamp(-1.0, 1.0)
            .asin();
        let l = (cos_br * sin_lr).atan2(self.cos_b0 * cos_br * cos_lr - self.sin_b0 * sin_br);
        let lon = self.lon0 + l / self.alpha;
        let iso = ((std::f64::consts::FRAC_PI_4 + 0.5 * b).tan().ln() - self.k) / self.alpha;
        let lat = inverse_isometric_lat(iso, self.e);
        (lon, lat)
    }
}

/// Hotine Oblique Mercator (`+proj=omerc`, EPSG Variant A `no_uoff = true` & Variant B `no_uoff = false`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HotineObliqueMercator {
    /// First eccentricity.
    pub(crate) e: f64,
    /// EPSG constant `A = a * B * k0 * sqrt(1 - e^2) / (1 - e^2 sin^2(lat0))`, in metres.
    pub(crate) big_a: f64,
    /// EPSG constant `B` (aposphere exponent), dimensionless.
    pub(crate) big_b: f64,
    /// EPSG constant `E`, dimensionless.
    pub(crate) big_e: f64,
    /// Latitude of the projection centre `phi_c`, in radians.
    pub(crate) lat_c: f64,
    /// Longitude of the projection centre `lambda_c`, in radians.
    pub(crate) lon_c: f64,
    /// Scale factor on the initial line, dimensionless.
    pub(crate) k0: f64,
    /// Longitude of the natural origin `lambda0` (where the initial line crosses the aposphere
    /// equator), in radians.
    pub(crate) lon0: f64,
    /// Azimuth `gamma0` of the initial line at the aposphere equator, in radians.
    pub(crate) gamma0: f64,
    /// Sine of `gamma0`.
    pub(crate) sin_gamma0: f64,
    /// Cosine of `gamma0`.
    pub(crate) cos_gamma0: f64,
    /// Azimuth of the initial line at the projection centre, in radians.
    pub(crate) alpha_c: f64,
    /// Angle from the rectified grid to the skew (oblique) grid, in radians.
    pub(crate) gamma_c: f64,
    /// Sine of `gamma_c`.
    pub(crate) sin_gamma_c: f64,
    /// Cosine of `gamma_c`.
    pub(crate) cos_gamma_c: f64,
    /// Distance `u_c` along the initial line from the natural origin to the projection centre, in
    /// metres (`0.0` for Variant A).
    pub(crate) u_c: f64,
    /// `true` for EPSG Variant A (false origin at the natural origin), `false` for Variant B
    /// (false origin at the projection centre).
    pub(crate) no_uoff: bool,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

/// Parameters for constructing a [`HotineObliqueMercator`] projection.
#[derive(Debug, Clone, Copy)]
pub struct HotineObliqueMercatorParams {
    /// Ellipsoid of the projection.
    pub ellip: Ellipsoid,
    /// Latitude of the projection centre, in degrees.
    pub lat0_deg: f64,
    /// Longitude of the projection centre, in degrees.
    pub lonc_deg: f64,
    /// Azimuth of the initial line at the projection centre, in degrees.
    pub alpha_deg: f64,
    /// Angle from the rectified grid to the skew grid, in degrees.
    pub gamma_deg: f64,
    /// Scale factor on the initial line (dimensionless).
    pub k0: f64,
    /// False easting, in CRS linear units.
    pub false_easting: f64,
    /// False northing, in CRS linear units.
    pub false_northing: f64,
    /// `true` for EPSG Variant A (`+no_uoff`), `false` for Variant B.
    pub no_uoff: bool,
}

impl HotineObliqueMercator {
    /// Construct a Hotine Oblique Mercator projection from `params` (`unit` defaults to metres).
    pub fn new(params: HotineObliqueMercatorParams) -> Self {
        let HotineObliqueMercatorParams {
            ellip,
            lat0_deg,
            lonc_deg,
            alpha_deg,
            gamma_deg,
            k0,
            false_easting,
            false_northing,
            no_uoff,
        } = params;
        let phi0 = lat0_deg.to_radians();
        let lam_c = lonc_deg.to_radians();
        let alpha_c = alpha_deg.to_radians();
        let gamma_c = gamma_deg.to_radians();
        let e = ellip.e;
        let e2 = ellip.e2;
        let (sin0, cos0) = phi0.sin_cos();
        let big_b = (1.0 + (e2 / (1.0 - e2)) * cos0.powi(4)).sqrt();
        let big_a = ellip.a * big_b * k0 * (1.0 - e2).sqrt() / (1.0 - e2 * sin0 * sin0);

        let (big_e, big_d, g) = if phi0.abs() < 1e-10 {
            (1.0, 1.0, 0.0)
        } else {
            let big_d =
                (big_b * (1.0 - e2).sqrt() / (cos0 * (1.0 - e2 * sin0 * sin0).sqrt())).max(1.0);
            // G = (F - 1/F)/2 = sign(phi0) * sqrt(D² - 1).
            let g = (big_d * big_d - 1.0).sqrt().copysign(phi0);
            // F = D + G = 1/(D - G). Avoid subtracting near-equals in the south.
            let big_f = if g < 0.0 {
                1.0 / (big_d - g)
            } else {
                big_d + g
            };
            let big_e = big_f * isometric_t(e, phi0).powf(big_b);
            (big_e, big_d, g)
        };
        let (sin_alpha, cos_alpha) = alpha_c.sin_cos();
        // Both asin(sin(alpha)/D) and asin(G tan(gamma0)) can lose precision
        // at east/west azimuths. D² - G² = 1 gives the cosine components
        // directly, keeping the longitude offset and u_c consistent at ±90°.
        let gamma0 = sin_alpha.atan2(g.hypot(cos_alpha));
        let lon0 = lam_c - (g * sin_alpha).atan2(big_d * cos_alpha.abs()) / big_b;
        let u_c = if no_uoff {
            0.0
        } else {
            (big_a / big_b) * g.atan2(cos_alpha.abs())
        };
        let (sin_gamma0, cos_gamma0) = gamma0.sin_cos();
        let (sin_gamma_c, cos_gamma_c) = gamma_c.sin_cos();
        Self {
            e,
            big_a,
            big_b,
            big_e,
            lat_c: phi0,
            lon_c: lam_c,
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
            unit: 1.0,
        }
    }

    /// Forward Hotine Oblique Mercator projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at singularities, for invalid latitudes or non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() > std::f64::consts::FRAC_PI_2
        {
            return (f64::NAN, f64::NAN);
        }
        let (big_u, angle) = if lat_rad.abs() == std::f64::consts::FRAC_PI_2 {
            // S/T tends to ±1 and 1/T to zero, independent of longitude.
            (lat_rad.signum() * self.sin_gamma0, lat_rad)
        } else {
            let t = isometric_t(self.e, lat_rad);
            if t <= 0.0 || !t.is_finite() {
                return (f64::NAN, f64::NAN);
            }
            let q = self.big_e / t.powf(self.big_b);
            let s = 0.5 * (q - 1.0 / q);
            let big_t = 0.5 * (q + 1.0 / q);
            let dl = self.big_b * wrap_dlon(lon_rad - self.lon0);
            let (sin_dl, cos_dl) = dl.sin_cos();
            (
                (s * self.sin_gamma0 - sin_dl * self.cos_gamma0) / big_t,
                (s * self.cos_gamma0 + sin_dl * self.sin_gamma0).atan2(cos_dl),
            )
        };
        if big_u.abs() >= 1.0 - 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let v = (self.big_a / (2.0 * self.big_b)) * ((1.0 - big_u) / (1.0 + big_u)).ln();
        let u = (self.big_a / self.big_b) * angle - self.u_c;
        (
            self.false_easting + (v * self.cos_gamma_c + u * self.sin_gamma_c) / self.unit,
            self.false_northing + (u * self.cos_gamma_c - v * self.sin_gamma_c) / self.unit,
        )
    }

    /// Inverse Hotine Oblique Mercator projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs or out-of-domain coordinates.
    #[inline(always)]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let x = (easting - self.false_easting) * self.unit;
        let y = (northing - self.false_northing) * self.unit;
        let v = x * self.cos_gamma_c - y * self.sin_gamma_c;
        let u = y * self.cos_gamma_c + x * self.sin_gamma_c + self.u_c;
        let qp = (-self.big_b * v / self.big_a).exp();
        if !qp.is_finite() || qp <= 0.0 {
            return (f64::NAN, f64::NAN);
        }
        let sp = 0.5 * (qp - 1.0 / qp);
        let tp = 0.5 * (qp + 1.0 / qp);
        let b_u_a = self.big_b * u / self.big_a;
        let vp = b_u_a.sin();
        let up = (vp * self.cos_gamma0 + sp * self.sin_gamma0) / tp;
        // U' is the sine of the unrotated latitude. At either geographic
        // pole longitude is indeterminate. Match PROJ's tolerance and meridian.
        if (up.abs() - 1.0).abs() < 1e-10 {
            return (
                wrap_dlon(self.lon0),
                std::f64::consts::FRAC_PI_2.copysign(up),
            );
        }
        let t = (self.big_e / ((1.0 + up) / (1.0 - up)).sqrt()).powf(1.0 / self.big_b);
        if t <= 0.0 || !t.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let lat = inverse_isometric_lat(-t.ln(), self.e);
        let lon = self.lon0
            - (sp * self.cos_gamma0 - vp * self.sin_gamma0).atan2(b_u_a.cos()) / self.big_b;
        (lon, lat)
    }
}

/// CF Rotated Latitude/Longitude (`+proj=ob_tran +o_proj=longlat`, `rotated_latitude_longitude`).
///
/// Projected coordinates `(x, y)` are `(rlon_deg, rlat_deg)` in degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RotatedPole {
    /// Latitude of the rotated grid's north pole in geographic coordinates, in degrees.
    pub(crate) grid_north_pole_lat: f64,
    /// Longitude of the rotated grid's north pole in geographic coordinates, in degrees.
    pub(crate) grid_north_pole_lon: f64,
    /// Longitude of the true north pole in the rotated grid, in degrees.
    pub(crate) north_pole_grid_lon: f64,
    pub(crate) sin_phi_p: f64,
    pub(crate) cos_phi_p: f64,
    pub(crate) lam_p: f64,
    pub(crate) lam_r0: f64,
}

impl RotatedPole {
    /// Construct a CF rotated pole from `grid_north_pole_latitude`, `grid_north_pole_longitude`,
    /// and `north_pole_grid_longitude` (all in degrees).
    pub fn new(
        grid_north_pole_lat_deg: f64,
        grid_north_pole_lon_deg: f64,
        north_pole_grid_lon_deg: f64,
    ) -> Self {
        let phi_p = grid_north_pole_lat_deg.to_radians();
        let (sin_phi_p, cos_phi_p) = phi_p.sin_cos();
        Self {
            grid_north_pole_lat: grid_north_pole_lat_deg,
            grid_north_pole_lon: grid_north_pole_lon_deg,
            north_pole_grid_lon: north_pole_grid_lon_deg,
            sin_phi_p,
            cos_phi_p,
            lam_p: grid_north_pole_lon_deg.to_radians(),
            lam_r0: north_pole_grid_lon_deg.to_radians(),
        }
    }

    /// Forward CF Rotated Pole transform: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// rotated `(rlon_deg, rlat_deg)` in **degrees**.
    ///
    /// **Mixed units:** inputs are in **radians** (matching all other `projections::*::forward`
    /// kernels), while outputs are rotated grid coordinates in **degrees**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dl = lon_rad - self.lam_p - std::f64::consts::PI;
        let (sin_phi, cos_phi) = lat_rad.sin_cos();
        let (sin_dl, cos_dl) = dl.sin_cos();
        let x = self.sin_phi_p * cos_phi * cos_dl + self.cos_phi_p * sin_phi;
        let y = cos_phi * sin_dl;
        let z = self.sin_phi_p * sin_phi - self.cos_phi_p * cos_phi * cos_dl;
        let phi_r = z.atan2(x.hypot(y));
        let lam_r = wrap_dlon(y.atan2(x) + self.lam_r0);
        (lam_r.to_degrees(), phi_r.to_degrees())
    }

    /// Inverse CF Rotated Pole transform: rotated `(rlon_deg, rlat_deg)` in **degrees** ->
    /// geodetic `(lon_rad, lat_rad)` in **radians**.
    ///
    /// **Mixed units:** inputs are rotated grid coordinates in **degrees**, while outputs are
    /// geodetic coordinates in **radians** (matching all other `projections::*::inverse` kernels).
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs.
    #[inline(always)]
    pub fn inverse(&self, rlon_deg: f64, rlat_deg: f64) -> (f64, f64) {
        if !rlon_deg.is_finite() || !rlat_deg.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let phi_r = rlat_deg.to_radians();
        let dlr = rlon_deg.to_radians() - self.lam_r0;
        let (sin_pr, cos_pr) = phi_r.sin_cos();
        let (sin_dlr, cos_dlr) = dlr.sin_cos();
        let x = self.sin_phi_p * cos_pr * cos_dlr - self.cos_phi_p * sin_pr;
        let y = cos_pr * sin_dlr;
        let z = self.sin_phi_p * sin_pr + self.cos_phi_p * cos_pr * cos_dlr;
        let phi = z.atan2(x.hypot(y));
        let lam = wrap_dlon(self.lam_p + std::f64::consts::PI + y.atan2(x));
        (lam, phi)
    }
}

/// Krovak pseudo-oblique conformal conic (`EPSG:5514` East-North & `EPSG:5513` / `2065` / `5221`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Krovak {
    /// First eccentricity.
    pub(crate) e: f64,
    /// Latitude of the projection centre, in radians.
    pub(crate) lat0: f64,
    /// Longitude of origin, in radians.
    pub(crate) lon0: f64,
    /// Scale factor on the pseudo standard parallel (dimensionless).
    pub(crate) k0: f64,
    /// EPSG constant `B` (Gaussian sphere exponent), dimensionless.
    pub(crate) alpha: f64,
    /// Sine of the cone axis azimuth `alpha_c` (co-latitude of the cone axis).
    pub(crate) sin_alpha_c: f64,
    /// Cosine of the cone axis azimuth `alpha_c`.
    pub(crate) cos_alpha_c: f64,
    /// Latitude of the pseudo standard parallel, in radians.
    pub(crate) s0: f64,
    /// Natural logarithm of the EPSG constant `t0` (written `K` in some sources) of the
    /// ellipsoid-to-sphere mapping.
    pub(crate) ln_k: f64,
    /// Cone constant `n = sin(s0)`, dimensionless.
    pub(crate) n: f64,
    /// Radius of the pseudo standard parallel on the cone (includes `k0`), in metres.
    pub(crate) rho0: f64,
    /// `true` for the East-North axis order (`EPSG:5514`), `false` for the classic
    /// south-west-oriented Krovak axes (`EPSG:5513`).
    pub(crate) east_north: bool,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

/// Parameters for constructing a [`Krovak`] projection.
#[derive(Debug, Clone, Copy)]
pub struct KrovakParams {
    /// Ellipsoid of the projection.
    pub ellip: Ellipsoid,
    /// Latitude of the projection centre, in degrees.
    pub lat0_deg: f64,
    /// Longitude of origin, in degrees.
    pub lon0_deg: f64,
    /// Co-latitude of the cone axis (azimuth `alpha_c`), in degrees.
    pub azimuth_deg: f64,
    /// Latitude of the pseudo standard parallel, in degrees.
    pub pseudo_std_parallel_deg: f64,
    /// Scale factor on the pseudo standard parallel (dimensionless).
    pub k0: f64,
    /// False easting, in CRS linear units.
    pub false_easting: f64,
    /// False northing, in CRS linear units.
    pub false_northing: f64,
    /// `true` for the East-North axis order (`EPSG:5514`), `false` for the classic Krovak axes.
    pub east_north: bool,
}

impl Krovak {
    /// Construct a Krovak projection from `params` (`unit` defaults to metres).
    pub fn new(params: KrovakParams) -> Self {
        let KrovakParams {
            ellip,
            lat0_deg,
            lon0_deg,
            azimuth_deg,
            pseudo_std_parallel_deg,
            k0,
            false_easting,
            false_northing,
            east_north,
        } = params;
        let phi0 = lat0_deg.to_radians();
        let lon0 = lon0_deg.to_radians();
        let alpha_c = azimuth_deg.to_radians();
        let s0 = pseudo_std_parallel_deg.to_radians();
        let e = ellip.e;
        let e2 = ellip.e2;
        let (sin0, cos0) = phi0.sin_cos();
        let alpha = (1.0 + (e2 / (1.0 - e2)) * cos0.powi(4)).sqrt();
        let u0 = (sin0 / alpha).clamp(-1.0, 1.0).asin();
        let ln_k = (std::f64::consts::FRAC_PI_4 + 0.5 * u0).tan().ln()
            - alpha * (std::f64::consts::FRAC_PI_4 + 0.5 * phi0).tan().ln()
            + alpha * e * 0.5 * ((1.0 + e * sin0) / (1.0 - e * sin0)).ln();
        let n = s0.sin();
        let rho0 = k0 * ellip.a * (1.0 - e2).sqrt() / ((1.0 - e2 * sin0 * sin0) * s0.tan());
        let (sin_alpha_c, cos_alpha_c) = alpha_c.sin_cos();
        Self {
            e,
            lat0: phi0,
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
            unit: 1.0,
        }
    }

    /// Standard S-JTSK Krovak parameters on Bessel 1841 (`lat0=49.5°`, `lon0=24°50'E` of Greenwich).
    pub fn sjtsk(east_north: bool) -> Self {
        Self::new(KrovakParams {
            ellip: Ellipsoid::BESSEL_1841,
            lat0_deg: 49.5,
            lon0_deg: 24.0 + 50.0 / 60.0,
            azimuth_deg: 30.288_139_752_777_78,
            pseudo_std_parallel_deg: 78.5,
            k0: 0.9999,
            false_easting: 0.0,
            false_northing: 0.0,
            east_north,
        })
    }

    /// Forward Krovak pseudo-oblique conformal conic projection: geodetic `(lon_rad, lat_rad)` in
    /// **radians** -> `(x, y)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the poles or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() >= std::f64::consts::FRAC_PI_2 - 1e-9
        {
            return (f64::NAN, f64::NAN);
        }
        let sin_lat = lat_rad.sin();
        let iso = (std::f64::consts::FRAC_PI_4 + 0.5 * lat_rad).tan().ln()
            - 0.5 * self.e * ((1.0 + self.e * sin_lat) / (1.0 - self.e * sin_lat)).ln();
        let u = 2.0 * ((self.alpha * iso + self.ln_k).exp().atan() - std::f64::consts::FRAC_PI_4);
        let dv = self.alpha * wrap_dlon(self.lon0 - lon_rad);
        let (sin_u, cos_u) = u.sin_cos();
        let (sin_dv, cos_dv) = dv.sin_cos();
        let sin_s = (self.cos_alpha_c * sin_u + self.sin_alpha_c * cos_u * cos_dv).clamp(-1.0, 1.0);
        let s = sin_s.asin();
        let cos_s = s.cos();
        if cos_s.abs() < 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let d = (cos_u * sin_dv / cos_s).clamp(-1.0, 1.0).asin();
        let eps = self.n * d;
        let tan_s = (std::f64::consts::FRAC_PI_4 + 0.5 * s).tan();
        if tan_s <= 0.0 || !tan_s.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let rho =
            self.rho0 * ((std::f64::consts::FRAC_PI_4 + 0.5 * self.s0).tan() / tan_s).powf(self.n);
        let (sin_eps, cos_eps) = eps.sin_cos();
        // Apply offsets before axis ordering: southing carries FN, westing FE.
        let south = self.false_northing + rho * cos_eps / self.unit;
        let west = self.false_easting + rho * sin_eps / self.unit;
        if self.east_north {
            (-west, -south)
        } else {
            (south, west)
        }
    }

    /// Inverse Krovak projection: `(x, y)` in CRS linear units -> geodetic `(lon, lat)` in
    /// **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs or out-of-domain coordinates.
    #[inline(always)]
    pub fn inverse(&self, x: f64, y: f64) -> (f64, f64) {
        if !x.is_finite() || !y.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let (south, west) = if self.east_north { (-y, -x) } else { (x, y) };
        let xs = (south - self.false_northing) * self.unit;
        let yw = (west - self.false_easting) * self.unit;
        let rho = xs.hypot(yw);
        if rho <= 0.0 || !rho.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let eps = yw.atan2(xs);
        let d = eps / self.n;
        let s = 2.0
            * (((std::f64::consts::FRAC_PI_4 + 0.5 * self.s0).tan()
                * (self.rho0 / rho).powf(1.0 / self.n))
            .atan()
                - std::f64::consts::FRAC_PI_4);
        let (sin_s, cos_s) = s.sin_cos();
        let (sin_d, cos_d) = d.sin_cos();
        let sin_u = (self.cos_alpha_c * sin_s - self.sin_alpha_c * cos_s * cos_d).clamp(-1.0, 1.0);
        let u = sin_u.asin();
        let cos_u = u.cos();
        if cos_u.abs() < 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let dv = (cos_s * sin_d / cos_u).clamp(-1.0, 1.0).asin();
        let lon = self.lon0 - dv / self.alpha;
        let iso = ((std::f64::consts::FRAC_PI_4 + 0.5 * u).tan().ln() - self.ln_k) / self.alpha;
        let lat = inverse_isometric_lat(iso, self.e);
        (lon, lat)
    }
}
