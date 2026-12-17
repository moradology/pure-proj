use super::{
    Ellipsoid, conformal_m, eval_sin2_series_from_sc, inverse_isometric_lat, isometric_t,
    lat_from_isometric_t, wrap_dlon,
};

/// Exact-to-1-ULP `(sinh(x), cosh(x))` using a 5-term Taylor polynomial for `|x| <= 0.15`
/// (which covers the entire interior of a UTM zone) and `sinh` + `sqrt` outside.
#[inline(always)]
fn sinh_cosh_fast(x: f64) -> (f64, f64) {
    if x.abs() <= 0.15 {
        let x2 = x * x;
        let s = x
            * (1.0
                + x2 * (1.0 / 6.0
                    + x2 * (1.0 / 120.0 + x2 * (1.0 / 5_040.0 + x2 * (1.0 / 362_880.0)))));
        let c = 1.0
            + x2 * (0.5
                + x2 * (1.0 / 24.0
                    + x2 * (1.0 / 720.0 + x2 * (1.0 / 40_320.0 + x2 * (1.0 / 3_628_800.0)))));
        (s, c)
    } else {
        let s = x.sinh();
        let c = if s.abs() < 1e150 {
            (1.0 + s * s).sqrt()
        } else {
            s.abs()
        };
        (s, c)
    }
}

/// Complex Clenshaw summation of `sum_{k=1..=6} c[k-1] * sin(2k * (xi + i * eta))`.
#[inline(always)]
pub(crate) fn clenshaw_sin2_complex(xi: f64, eta: f64, c: &[f64; 6]) -> (f64, f64) {
    let (sin_2xi, cos_2xi) = (2.0 * xi).sin_cos();
    let (sinh_2eta, cosh_2eta) = sinh_cosh_fast(2.0 * eta);
    let r = 2.0 * cos_2xi * cosh_2eta;
    let i = -2.0 * sin_2xi * sinh_2eta;

    let (mut hr0, mut hi0) = (c[5], 0.0);
    let (mut hr1, mut hi1) = (0.0, 0.0);
    for &coeff in c[..5].iter().rev() {
        let re = coeff + r * hr0 - i * hi0 - hr1;
        let im = i * hr0 + r * hi0 - hi1;
        (hr1, hi1) = (hr0, hi0);
        (hr0, hi0) = (re, im);
    }

    let sin_r = sin_2xi * cosh_2eta;
    let sin_i = cos_2xi * sinh_2eta;
    (hr0 * sin_r - hi0 * sin_i, hr0 * sin_i + hi0 * sin_r)
}

/// Sixth-order Krüger Transverse Mercator (Karney 2011, equations 35–36).
///
/// Nanometre accuracy near the central meridian does not extend to the full
/// computational domain. At a 75° offset on the equator PROJ's sixth-order
/// forward and inverse series disagree by about 7.5 cm on WGS84.
/// For `|η| > 0.75` we refine the inverse against the forward series to
/// improve round trips. This cannot correct forward truncation error.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TransverseMercator {
    /// Central meridian (longitude of natural origin), in radians.
    pub(crate) lon0: f64,
    /// Scale factor on the central meridian (dimensionless).
    pub(crate) k0: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// Rectifying radius `A` (meridian arc per radian of rectifying latitude), in metres.
    pub(crate) rect_a: f64,
    /// Krüger forward series coefficients (conformal → transverse Mercator).
    pub(crate) alpha: [f64; 6],
    /// Krüger inverse series coefficients (transverse Mercator → conformal).
    pub(crate) beta: [f64; 6],
    /// Series coefficients taking conformal latitude back to geodetic latitude.
    pub(crate) delta: [f64; 6],
    /// Projected northing (metres, including `k0`) of the latitude of origin on the central meridian,
    /// subtracted from all northings; `0.0` when the origin is on the equator.
    pub(crate) m0: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl TransverseMercator {
    // Deliberately narrower than PROJ etmerc's |Ce| <= 2.623395162778.
    pub(crate) const MAX_ETA: f64 = 2.07;
    /// Largest `|Δlon|` (radians, ~75.6°) accepted by `forward` below the polar cap.
    pub(crate) const MAX_DLON: f64 = 1.32;
    /// `|lat|` (radians, ~89.38°) above which `forward` accepts every longitude.
    pub(crate) const POLAR_CAP_LAT: f64 = 1.56;

    /// Scale factor on the central meridian.
    #[inline]
    pub fn k0(&self) -> f64 {
        self.k0
    }

    /// Construct a Transverse Mercator projection on `ellip` with latitude of origin `lat0_deg`,
    /// central meridian `lon0_deg` (degrees), scale factor `k0` on the central meridian, and false
    /// easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat0_deg: f64,
        lon0_deg: f64,
        k0: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let n = ellip.f / (2.0 - ellip.f);
        let n2 = n * n;
        let n3 = n2 * n;
        let n4 = n2 * n2;
        let n5 = n4 * n;
        let n6 = n5 * n;

        let rect_a = (ellip.a / (1.0 + n)) * (1.0 + n2 / 4.0 + n4 / 64.0 + n6 / 256.0);
        let alpha = [
            0.5 * n - (2.0 / 3.0) * n2 + (5.0 / 16.0) * n3 + (41.0 / 180.0) * n4
                - (127.0 / 288.0) * n5
                + (7891.0 / 37800.0) * n6,
            (13.0 / 48.0) * n2 - (3.0 / 5.0) * n3 + (557.0 / 1440.0) * n4 + (281.0 / 630.0) * n5
                - (1983433.0 / 1935360.0) * n6,
            (61.0 / 240.0) * n3 - (103.0 / 140.0) * n4
                + (15061.0 / 26880.0) * n5
                + (167603.0 / 181440.0) * n6,
            (49561.0 / 161280.0) * n4 - (179.0 / 168.0) * n5 + (6601661.0 / 7257600.0) * n6,
            (34729.0 / 80640.0) * n5 - (3418889.0 / 1995840.0) * n6,
            (212378941.0 / 319334400.0) * n6,
        ];
        let beta = [
            0.5 * n - (2.0 / 3.0) * n2 + (37.0 / 96.0) * n3
                - (1.0 / 360.0) * n4
                - (81.0 / 512.0) * n5
                + (96199.0 / 604800.0) * n6,
            (1.0 / 48.0) * n2 + (1.0 / 15.0) * n3 - (437.0 / 1440.0) * n4 + (46.0 / 105.0) * n5
                - (1118711.0 / 3870720.0) * n6,
            (17.0 / 480.0) * n3 - (37.0 / 840.0) * n4 - (209.0 / 4480.0) * n5
                + (5569.0 / 90720.0) * n6,
            (4397.0 / 161280.0) * n4 - (11.0 / 504.0) * n5 - (830251.0 / 7257600.0) * n6,
            (4583.0 / 161280.0) * n5 - (108847.0 / 3991680.0) * n6,
            (20648693.0 / 638668800.0) * n6,
        ];
        // Conformal to geodetic latitude (PROJ etmerc cgb).
        let delta = [
            2.0 * n - (2.0 / 3.0) * n2 - 2.0 * n3 + (116.0 / 45.0) * n4 + (26.0 / 45.0) * n5
                - (2854.0 / 675.0) * n6,
            (7.0 / 3.0) * n2 - (8.0 / 5.0) * n3 - (227.0 / 45.0) * n4
                + (2704.0 / 315.0) * n5
                + (2323.0 / 945.0) * n6,
            (56.0 / 15.0) * n3 - (136.0 / 35.0) * n4 - (1262.0 / 105.0) * n5
                + (73814.0 / 2835.0) * n6,
            (4279.0 / 630.0) * n4 - (332.0 / 35.0) * n5 - (399572.0 / 14175.0) * n6,
            (4174.0 / 315.0) * n5 - (144838.0 / 6237.0) * n6,
            (601676.0 / 22275.0) * n6,
        ];

        let mut tm = Self {
            lon0: lon0_deg.to_radians(),
            k0,
            false_easting,
            false_northing,
            e: ellip.e,
            rect_a,
            alpha,
            beta,
            delta,
            m0: 0.0,
            unit: 1.0,
        };
        if lat0_deg != 0.0 {
            let (_, n0) = tm.forward_series(0.0, lat0_deg.to_radians());
            tm.m0 = n0;
        }
        tm
    }

    /// Construct a UTM projection for `zone` (1-60) in the northern or southern (`south`)
    /// hemisphere: `k0 = 0.9996`, false easting 500 000 m, false northing 10 000 000 m in the south.
    pub fn utm(ellip: Ellipsoid, zone: u8, south: bool) -> Self {
        let lon0_deg = (zone as f64) * 6.0 - 183.0;
        let fn_m = if south { 10_000_000.0 } else { 0.0 };
        Self::new(ellip, 0.0, lon0_deg, 0.9996, 500_000.0, fn_m)
    }

    #[inline(always)]
    fn forward_raw(&self, lon: f64, lat: f64) -> (f64, f64) {
        let dlon = wrap_dlon(lon - self.lon0);
        let abs_lat = lat.abs();
        // The longitude cutoff stands in for distance from the central meridian, which it
        // stops measuring where the meridians converge: inside the polar cap every longitude
        // is within 70 km of the central meridian, and the series is regular at the pole.
        let lon_ok = dlon.abs() <= Self::MAX_DLON || abs_lat > Self::POLAR_CAP_LAT;
        // Written positively so a NaN latitude or longitude fails it.
        let in_domain = dlon.is_finite() && lon_ok && abs_lat <= std::f64::consts::FRAC_PI_2;
        if !in_domain {
            return (f64::NAN, f64::NAN);
        }
        self.forward_series(dlon, lat)
    }

    /// Krüger forward series for finite `dlon` (relative to `lon0`) and `|lat| <= π/2`.
    #[inline(always)]
    fn forward_series(&self, dlon: f64, lat: f64) -> (f64, f64) {
        let kr = self.k0 * self.rect_a;
        if lat.abs() >= std::f64::consts::FRAC_PI_2 {
            // Both poles lie on the central meridian for every longitude: `ξ' = ±π/2`, `η' = 0`.
            // (`cos(π/2)` is 6e-17 in `f64`, which would leak `dlon` into the easting.)
            let xi_p = std::f64::consts::FRAC_PI_2.copysign(lat);
            let (d_xi, _) = clenshaw_sin2_complex(xi_p, 0.0, &self.alpha);
            return (0.0, kr * (xi_p + d_xi));
        }
        let (sin_lat, cos_lat) = lat.sin_cos();
        let u = self.e * (self.e * sin_lat).atanh();
        let sinh_u = u.sinh();
        let cosh_u = (1.0 + sinh_u * sinh_u).sqrt();
        let t = (sin_lat * cosh_u - sinh_u) / cos_lat;
        let (sin_dlon, cos_dlon) = dlon.sin_cos();
        let xi_p = t.atan2(cos_dlon);
        let eta_p = (sin_dlon / (t * t + cos_dlon * cos_dlon).sqrt()).asinh();
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi_p, eta_p, &self.alpha);
        let eta = eta_p + d_eta;
        if eta.abs() > Self::MAX_ETA {
            return (f64::NAN, f64::NAN);
        }
        (kr * eta, kr * (xi_p + d_xi))
    }

    /// Forward Krüger sixth-order Transverse Mercator projection: geodetic `(lon, lat)` in
    /// **radians** -> `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs, `|lat| > π/2`, normalized easting
    /// `|η| > 2.07`, or `|Δlon| > 1.32 rad` (~75.6° from the central meridian) at
    /// `|lat| <= 1.56 rad` (~89.38°).
    ///
    /// Inside the polar caps (`|lat| > 1.56 rad`) every longitude is accepted, including the
    /// far side of the pole (`|Δlon| > 90°`), where the northing continues past the pole's. At
    /// `lat = ±π/2` the result is the pole's `(false_easting, northing)` for every longitude.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        let (x, y) = self.forward_raw(lon_rad, lat_rad);
        (
            self.false_easting + x / self.unit,
            self.false_northing + (y - self.m0) / self.unit,
        )
    }

    /// Krüger sixth-order inverse projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Non-finite inputs produce non-finite outputs. Returns `(NaN, NaN)` when the normalized
    /// easting `|η| = |(x − false_easting) × unit / (k0 × A)|` exceeds 2.07.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        let inv_kr = 1.0 / (self.k0 * self.rect_a);
        let xi = ((northing - self.false_northing) * self.unit + self.m0) * inv_kr;
        let eta = (easting - self.false_easting) * self.unit * inv_kr;
        self.inverse_normalized(eta, xi)
    }

    #[inline]
    pub(crate) fn inverse_normalized(&self, eta: f64, xi: f64) -> (f64, f64) {
        if eta.abs() > Self::MAX_ETA {
            return (f64::NAN, f64::NAN);
        }
        let (d_xi, d_eta) = clenshaw_sin2_complex(xi, eta, &self.beta);
        let mut xi_p = xi - d_xi;
        let mut eta_p = eta - d_eta;
        // Far from the central meridian the truncated beta series no longer
        // inverts alpha to rounding precision. Solve z' = z - alpha(z')
        // by fixed-point iteration only outside the ordinary UTM fast path.
        if eta.abs() > 0.75 {
            for _ in 0..8 {
                let (dx, de) = clenshaw_sin2_complex(xi_p, eta_p, &self.alpha);
                let next = (xi - dx, eta - de);
                if next == (xi_p, eta_p) {
                    break;
                }
                (xi_p, eta_p) = next;
            }
        }
        let (sin_xi_p, cos_xi_p) = xi_p.sin_cos();
        let (sinh_eta_p, cosh_eta_p) = sinh_cosh_fast(eta_p);
        let sin_chi = sin_xi_p / cosh_eta_p;
        let cos_chi = (cos_xi_p * cos_xi_p + sinh_eta_p * sinh_eta_p).sqrt() / cosh_eta_p;
        let chi = sin_chi.atan2(cos_chi);
        let lat = eval_sin2_series_from_sc(
            chi,
            2.0 * sin_chi * cos_chi,
            1.0 - 2.0 * sin_chi * sin_chi,
            &self.delta,
        );
        let lon = self.lon0 + sinh_eta_p.atan2(cos_xi_p);
        (lon, lat)
    }
}

/// Ellipsoidal Lambert Conformal Conic (1SP and 2SP, e.g. EPSG:2154 Lambert-93).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LambertConformalConic {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// Central meridian (longitude of false origin), in radians.
    pub(crate) lon0: f64,
    /// Cone constant `n` (Snyder 15-8), dimensionless.
    pub(crate) n: f64,
    /// Snyder's constant `F` (Snyder 15-10), dimensionless; includes `k0` for 1SP variants.
    pub(crate) f_const: f64,
    /// Radius of the latitude of origin on the projected cone, in metres.
    pub(crate) rho0: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl LambertConformalConic {
    #[inline]
    fn at_pole(lat: f64) -> bool {
        (lat.abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-10
    }

    // Use identical arithmetic for the origin and projected point. Near
    // the opposite pole even tiny relative errors survive subtraction.
    #[inline]
    fn radius(a: f64, e: f64, f_const: f64, n: f64, lat: f64) -> f64 {
        let (sin_lat, cos_lat) = lat.sin_cos();
        let psi = (sin_lat / cos_lat).asinh() - e * (e * sin_lat).atanh();
        a * f_const * (-n * psi).exp()
    }

    /// Two standard parallels `lat1_deg`/`lat2_deg`, latitude of false origin `lat0_deg` and
    /// central meridian `lon0_deg` (all in degrees), with false easting/northing in CRS linear units
    /// (EPSG method 9802, GeoTIFF `CT_LambertConfConic_2SP`; `unit` defaults to metres).
    pub fn new_2sp(
        ellip: Ellipsoid,
        lat1_deg: f64,
        lat2_deg: f64,
        lat0_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let lat1 = lat1_deg.to_radians();
        let lat2 = lat2_deg.to_radians();
        let lat0 = lat0_deg.to_radians();
        let lon0 = lon0_deg.to_radians();

        let m1 = conformal_m(ellip.e2, lat1);
        let m2 = conformal_m(ellip.e2, lat2);
        let t1 = isometric_t(ellip.e, lat1);
        let t2 = isometric_t(ellip.e, lat2);

        let n_raw = if (lat1 - lat2).abs() < 1e-10 {
            lat1.sin()
        } else {
            (m1.ln() - m2.ln()) / (t1.ln() - t2.ln())
        };
        let n = if n_raw.is_finite() && n_raw.abs() >= 1e-12 {
            n_raw
        } else {
            1e-12
        };
        let f_const = m1 / (n * t1.powf(n));
        // Use the same apex limit as forward. At the south pole tan(π/2)
        // is finite in f64, so t0^n can leave a substantial residual radius.
        let rho0 = if Self::at_pole(lat0) {
            0.0
        } else {
            Self::radius(ellip.a, ellip.e, f_const, n, lat0)
        };

        Self {
            a: ellip.a,
            e: ellip.e,
            lon0,
            n,
            f_const,
            rho0,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// One standard parallel at the latitude of origin, with scale factor `k0`
    /// there (EPSG method 9801, GeoTIFF `CT_LambertConfConic_1SP`).
    pub fn new_1sp(
        ellip: Ellipsoid,
        lat0_deg: f64,
        lon0_deg: f64,
        k0: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let mut lcc = Self::new_2sp(
            ellip,
            lat0_deg,
            lat0_deg,
            lat0_deg,
            lon0_deg,
            false_easting,
            false_northing,
        );
        lcc.f_const *= k0;
        lcc.rho0 *= k0;
        lcc
    }

    /// Forward Lambert Conformal Conic projection: geodetic `(lon, lat)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the opposite pole singularity or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite()
            || !lat_rad.is_finite()
            || lat_rad.abs() > std::f64::consts::FRAC_PI_2
        {
            return (f64::NAN, f64::NAN);
        }
        let rho = if Self::at_pole(lat_rad) {
            if self.n * lat_rad <= 0.0 {
                return (f64::NAN, f64::NAN); // Opposite pole singularity.
            }
            0.0
        } else {
            Self::radius(self.a, self.e, self.f_const, self.n, lat_rad)
        };
        let theta = self.n * wrap_dlon(lon_rad - self.lon0);
        let (st, ct) = theta.sin_cos();
        (
            self.false_easting + rho * st / self.unit,
            self.false_northing + (self.rho0 - rho * ct) / self.unit,
        )
    }

    /// Inverse Lambert Conformal Conic projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the cone's angular domain or for non-finite inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dx = (easting - self.false_easting) * self.unit;
        let dy = self.rho0 - (northing - self.false_northing) * self.unit;
        let sign = if self.n >= 0.0 { 1.0 } else { -1.0 };
        let rho_abs = dx.hypot(dy);
        if !rho_abs.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        // Within 1 µm of the cone apex, `atan2(dx, dy)` is numerically indeterminate (a 1-ULP
        // rounding past `rho0` flips `theta` to ±π and makes `|theta / n| > π` for `|n| < 1`).
        if rho_abs <= 1e-6 {
            return (self.lon0, sign * std::f64::consts::FRAC_PI_2);
        }
        let rho = sign * rho_abs;
        let theta = (sign * dx).atan2(sign * dy);
        let dlon = theta / self.n;
        if !dlon.is_finite() || dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let lon = self.lon0 + dlon;
        let t = (rho / (self.a * self.f_const))
            .max(1e-15)
            .powf(1.0 / self.n);
        (lon, lat_from_isometric_t(self.e, t))
    }
}

/// Ellipsoidal Polar Stereographic (e.g. EPSG:3413 Arctic, EPSG:3031 Antarctic).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolarStereographic {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// Straight vertical longitude (central meridian), in radians.
    pub(crate) lon0: f64,
    /// `true` for the south polar aspect, `false` for the north polar aspect.
    pub(crate) south: bool,
    /// Radial scale `rho / t`, in metres: projected distance from the pole is
    /// `scale_factor * t(lat)`. Folds in `a` and the scale at the pole / latitude of true scale.
    pub(crate) scale_factor: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl PolarStereographic {
    /// Latitude of true scale `lat_ts_deg` (its sign selects the north/south aspect; `±90` means
    /// unit scale at the pole) and straight vertical longitude `lon0_deg` (degrees), with false
    /// easting/northing in CRS linear units (EPSG method 9829, "variant B"; `unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat_ts_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let south = lat_ts_deg < 0.0;
        if lat_ts_deg.abs() == 90.0 {
            return Self::new_pole_scale(
                ellip,
                south,
                1.0,
                lon0_deg,
                false_easting,
                false_northing,
            );
        }
        let lat_ts = lat_ts_deg.abs().to_radians();
        let scale_factor = ellip.a * conformal_m(ellip.e2, lat_ts) / isometric_t(ellip.e, lat_ts);

        Self {
            a: ellip.a,
            e: ellip.e,
            lon0: lon0_deg.to_radians(),
            south,
            scale_factor,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Scale factor `k0` given at the pole instead of a latitude of true scale
    /// (EPSG method 9810, "variant A", as used by UPS).
    pub fn new_pole_scale(
        ellip: Ellipsoid,
        south: bool,
        k0: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let e = ellip.e;
        let scale_factor =
            2.0 * ellip.a * k0 / ((1.0 + e).powf(1.0 + e) * (1.0 - e).powf(1.0 - e)).sqrt();
        Self {
            a: ellip.a,
            e,
            lon0: lon0_deg.to_radians(),
            south,
            scale_factor,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Polar Stereographic projection: geodetic `(lon, lat)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the opposite pole singularity or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let sign = if self.south { -1.0 } else { 1.0 };
        let phi = sign * lat_rad;
        // Reject the opposite pole where tan(pi/4 - phi/2) overflows to ~1e16 in f64 instead of inf.
        if phi <= -std::f64::consts::FRAC_PI_2 + 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let rho = self.scale_factor * isometric_t(self.e, phi);
        let dlon = lon_rad - self.lon0;
        let (s, c) = dlon.sin_cos();
        let x = self.false_easting + rho * s / self.unit;
        let y = self.false_northing + if self.south { rho * c } else { -rho * c } / self.unit;
        (x, y)
    }

    /// Inverse Polar Stereographic projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dx = (easting - self.false_easting) * self.unit;
        let dy = (northing - self.false_northing) * self.unit;
        let rho = (dx * dx + dy * dy).sqrt();
        let phi = lat_from_isometric_t(self.e, rho / self.scale_factor);
        let lon = self.lon0
            + if self.south {
                dx.atan2(dy)
            } else {
                dx.atan2(-dy)
            };
        let lat = if self.south { -phi } else { phi };
        (lon, lat)
    }
}

/// Ellipsoidal / Spherical Mercator 1SP & 2SP projection (PROJ `+proj=merc`, GeoTIFF `CT_Mercator = 7`).
///
/// Covers `EPSG:3395`, `EPSG:3832` (PDC Mercator), `EPSG:3994` (Mercator 41), and user-defined Mercator CRSes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mercator {
    /// First eccentricity.
    pub(crate) e: f64,
    /// Central meridian, in radians.
    pub(crate) lon0: f64,
    /// `a * k0` (metres)
    pub(crate) ak: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl Mercator {
    /// Precomputed WGS84 World Mercator (`EPSG:3395`: `lon0 = 0`, `k0 = 1`, zero false origins).
    pub(crate) const WORLD_MERCATOR: Self = Self {
        e: Ellipsoid::WGS84.e,
        lon0: 0.0,
        ak: Ellipsoid::WGS84.a,
        false_easting: 0.0,
        false_northing: 0.0,
        unit: 1.0,
    };

    /// Mercator with scale factor `k0` on the equator and central meridian `lon0_deg` (degrees), with
    /// false easting/northing in CRS linear units (EPSG method 9804; `unit` defaults to metres).
    pub fn new_1sp(
        ellip: Ellipsoid,
        lon0_deg: f64,
        k0: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        Self {
            e: ellip.e,
            lon0: lon0_deg.to_radians(),
            ak: ellip.a * k0,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Mercator with latitude of true scale `lat_ts_deg` and central meridian `lon0_deg` (degrees),
    /// with false easting/northing in CRS linear units (EPSG method 9805; `unit` defaults to metres).
    pub fn new_2sp(
        ellip: Ellipsoid,
        lat_ts_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let k = conformal_m(ellip.e2, lat_ts_deg.to_radians());
        Self::new_1sp(ellip, lon0_deg, k, false_easting, false_northing)
    }

    /// Forward Mercator easting from longitude `lon_rad` in **radians** -> CRS linear units.
    #[inline(always)]
    pub fn forward_x(&self, lon_rad: f64) -> f64 {
        (self.ak * wrap_dlon(lon_rad - self.lon0)) / self.unit + self.false_easting
    }

    /// Forward Mercator northing from latitude `lat_rad` in **radians** -> CRS linear units.
    ///
    /// Returns `f64::NAN` at or beyond the poles (`|lat_rad| >= π/2 - 1e-9`).
    #[inline(always)]
    pub fn forward_y(&self, lat_rad: f64) -> f64 {
        if lat_rad.abs() >= std::f64::consts::FRAC_PI_2 - 1e-9 {
            return f64::NAN;
        }
        let psi = lat_rad.tan().asinh() - self.e * (self.e * lat_rad.sin()).atanh();
        (self.ak * psi) / self.unit + self.false_northing
    }

    /// Forward ellipsoidal Mercator projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(x, y)` in CRS linear units.
    ///
    /// Returns non-finite coordinates at the poles or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        (self.forward_x(lon_rad), self.forward_y(lat_rad))
    }

    /// Inverse ellipsoidal Mercator projection: `(x, y)` in CRS linear units -> geodetic
    /// `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside `|Δlon| <= π`, for non-finite `x`, or for `NaN` `y`;
    /// infinite `y` with finite `x` clamps latitude to `±π/2` via `inverse_isometric_lat`.
    #[inline(always)]
    pub fn inverse(&self, x: f64, y: f64) -> (f64, f64) {
        if !x.is_finite() || y.is_nan() {
            return (f64::NAN, f64::NAN);
        }
        let dlon = (x - self.false_easting) * self.unit / self.ak;
        if dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let psi = (y - self.false_northing) * self.unit / self.ak;
        let lat = inverse_isometric_lat(psi, self.e);
        (self.lon0 + dlon, lat)
    }
}
