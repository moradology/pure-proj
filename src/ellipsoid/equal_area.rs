use super::{
    Ellipsoid, authalic_q, authalic_qp_minus_q, conformal_m, lat_from_authalic_colat,
    lat_from_authalic_q, wrap_dlon,
};

/// Ellipsoidal Albers Equal-Area Conic projection (e.g. EPSG:5070 CONUS Albers).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlbersEqualArea {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Central meridian (longitude of false origin), in radians.
    pub(crate) lon0: f64,
    /// Cone constant `n` (Snyder 14-14), dimensionless.
    pub(crate) n: f64,
    /// Snyder's constant `C = m1^2 + n * q1` (Snyder 14-13), dimensionless.
    pub(crate) c: f64,
    /// Radius of the latitude of origin on the projected cone, in metres.
    pub(crate) rho0: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl AlbersEqualArea {
    /// Construct an Albers Equal-Area Conic projection on `ellip` with standard parallels
    /// `lat1_deg`/`lat2_deg`, latitude of origin `lat0_deg` and central meridian `lon0_deg` (all in
    /// degrees), and false easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(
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
        let q1 = authalic_q(ellip.e, ellip.e2, lat1.sin());
        let q2 = authalic_q(ellip.e, ellip.e2, lat2.sin());
        let q0 = authalic_q(ellip.e, ellip.e2, lat0.sin());

        let raw_n = if (lat1 - lat2).abs() < 1e-10 {
            lat1.sin()
        } else {
            (m1 * m1 - m2 * m2) / (q2 - q1)
        };
        let n = if raw_n.abs() < 1e-10 { 1e-10 } else { raw_n };
        let c = m1 * m1 + n * q1;
        let rho0 = ellip.a * (c - n * q0).max(0.0).sqrt() / n;

        Self {
            a: ellip.a,
            e: ellip.e,
            e2: ellip.e2,
            lon0,
            n,
            c,
            rho0,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Albers Equal-Area Conic projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` for non-finite inputs or points outside the cone's real
    /// domain.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let q = authalic_q(self.e, self.e2, lat_rad.sin());
        let rho = self.a * (self.c - self.n * q).max(0.0).sqrt() / self.n;
        let theta = self.n * wrap_dlon(lon_rad - self.lon0);
        let (st, ct) = theta.sin_cos();
        (
            self.false_easting + rho * st / self.unit,
            self.false_northing + (self.rho0 - rho * ct) / self.unit,
        )
    }

    /// Inverse Albers Equal-Area Conic projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the projection's valid domain or for non-finite
    /// inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        let dx = (easting - self.false_easting) * self.unit;
        let dy = self.rho0 - (northing - self.false_northing) * self.unit;
        let sign = if self.n >= 0.0 { 1.0 } else { -1.0 };
        let rho = (dx * dx + dy * dy).sqrt();
        let theta = (sign * dx).atan2(sign * dy);
        let dlon = theta / self.n;
        if !dlon.is_finite() || dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let lon = self.lon0 + dlon;
        let q = (self.c - (rho * self.n / self.a).powi(2)) / self.n;
        let qp = authalic_q(self.e, self.e2, 1.0);
        if !q.is_finite() || q.abs() > qp + 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let lat = lat_from_authalic_q(self.e, self.e2, q, qp);
        (lon, lat)
    }
}

/// Lambert Azimuthal Equal-Area, ellipsoidal or spherical, in its oblique,
/// equatorial and polar aspects (EPSG method 9820; e.g. EPSG:3035 for Europe,
/// EASE-Grid 2.0 at the poles).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LambertAzimuthalEqualArea {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Longitude of natural origin (centre), in radians.
    pub(crate) lon0: f64,
    /// Latitude of natural origin (centre), in radians.
    pub(crate) lat0: f64,
    /// +1 north polar, -1 south polar, 0 oblique or equatorial.
    pub(crate) pole: i8,
    /// Authalic `q` at the pole (`2` on a sphere).
    pub(crate) qp: f64,
    /// Authalic sphere radius as a fraction of `a`: `sqrt(qp / 2)` (dimensionless).
    pub(crate) rq: f64,
    /// Sine of the authalic latitude of the origin.
    pub(crate) sin_b1: f64,
    /// Cosine of the authalic latitude of the origin.
    pub(crate) cos_b1: f64,
    /// Snyder's oblique-aspect scaling constant `D` (Snyder 24-20; `1.0` in the polar aspects).
    pub(crate) d: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl LambertAzimuthalEqualArea {
    /// Construct a Lambert Azimuthal Equal-Area projection on `ellip` with latitude/longitude of
    /// origin `lat0_deg`/`lon0_deg` (degrees) and false easting/northing in CRS linear units (`unit`
    /// defaults to metres). A `lat0_deg` within `1e-9` of `±90` selects the polar aspect.
    pub fn new(
        ellip: Ellipsoid,
        lat0_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let lat0 = lat0_deg.to_radians();
        let pole = if lat0_deg >= 90.0 - 1e-9 {
            1
        } else if lat0_deg <= -90.0 + 1e-9 {
            -1
        } else {
            0
        };
        let qp = authalic_q(ellip.e, ellip.e2, 1.0);
        let rq = (0.5 * qp).sqrt();
        let (sin0, cos0) = lat0.sin_cos();
        let sin_b1 = authalic_q(ellip.e, ellip.e2, sin0) / qp;
        let cos_b1 = (1.0 - sin_b1 * sin_b1).max(0.0).sqrt();
        let d = if pole != 0 {
            1.0
        } else {
            cos0 / ((1.0 - ellip.e2 * sin0 * sin0).sqrt() * rq * cos_b1)
        };
        Self {
            a: ellip.a,
            e: ellip.e,
            e2: ellip.e2,
            lon0: lon0_deg.to_radians(),
            lat0,
            pole,
            qp,
            rq,
            sin_b1,
            cos_b1,
            d,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Lambert Azimuthal Equal-Area projection: geodetic `(lon_rad, lat_rad)` in
    /// **radians** -> `(easting, northing)` in CRS linear units.
    ///
    /// Returns `(f64::NAN, f64::NAN)` at the antipodal point or for non-finite inputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let dlon = wrap_dlon(lon_rad - self.lon0);
        let (sin_l, cos_l) = dlon.sin_cos();
        let (x, y) = match self.pole {
            1 if lat_rad == -std::f64::consts::FRAC_PI_2 => return (f64::NAN, f64::NAN),
            -1 if lat_rad == std::f64::consts::FRAC_PI_2 => return (f64::NAN, f64::NAN),
            1 => {
                let qp_diff = if lat_rad >= 0.0 {
                    authalic_qp_minus_q(self.e, self.e2, lat_rad)
                } else {
                    self.qp - authalic_q(self.e, self.e2, lat_rad.sin())
                };
                let rho = self.a * qp_diff.max(0.0).sqrt();
                (rho * sin_l, -rho * cos_l)
            }
            -1 => {
                let qp_diff = if lat_rad <= 0.0 {
                    authalic_qp_minus_q(self.e, self.e2, -lat_rad)
                } else {
                    self.qp + authalic_q(self.e, self.e2, lat_rad.sin())
                };
                let rho = self.a * qp_diff.max(0.0).sqrt();
                (rho * sin_l, rho * cos_l)
            }
            _ => {
                let q = authalic_q(self.e, self.e2, lat_rad.sin());
                let sin_b = (q / self.qp).clamp(-1.0, 1.0);
                let cos_b = (1.0 - sin_b * sin_b).sqrt();
                let denom = 1.0 + self.sin_b1 * sin_b + self.cos_b1 * cos_b * cos_l;
                // The antipode of the projection centre has no image.
                if denom < 1e-12 {
                    return (f64::NAN, f64::NAN);
                }
                let b = self.a * self.rq * (2.0 / denom).sqrt();
                (
                    b * self.d * cos_b * sin_l,
                    (b / self.d) * (self.cos_b1 * sin_b - self.sin_b1 * cos_b * cos_l),
                )
            }
        };
        (
            self.false_easting + x / self.unit,
            self.false_northing + y / self.unit,
        )
    }

    /// Inverse Lambert Azimuthal Equal-Area projection: `(easting, northing)` in CRS linear units
    /// -> geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside the projected disk (`rho > 2 * rq`) or for
    /// non-finite inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let x = (easting - self.false_easting) * self.unit / self.a;
        let y = (northing - self.false_northing) * self.unit / self.a;
        if self.pole != 0 {
            let rho = x.hypot(y);
            let half = 0.5 * rho / self.rq;
            // Beyond the opposite pole there is nothing to invert.
            if !half.is_finite() || half > 1.0 + 1e-12 {
                return (f64::NAN, f64::NAN);
            }
            let colat = 2.0 * half.min(1.0).asin();
            let lat = (self.pole as f64) * lat_from_authalic_colat(self.e, self.e2, colat, self.qp);
            let lon = if self.pole == 1 {
                x.atan2(-y)
            } else {
                x.atan2(y)
            };
            return (self.lon0 + lon, lat);
        }
        let xd = x / self.d;
        let yd = y * self.d;
        let rho = xd.hypot(yd);
        if rho < 1e-15 {
            return (self.lon0, self.lat0);
        }
        let half = 0.5 * rho / self.rq;
        if !half.is_finite() || half > 1.0 + 1e-12 {
            return (f64::NAN, f64::NAN);
        }
        let ce = 2.0 * half.min(1.0).asin();
        let (sin_ce, cos_ce) = ce.sin_cos();
        let sin_b = cos_ce * self.sin_b1 + yd * sin_ce * self.cos_b1 / rho;
        let lon = (xd * sin_ce).atan2(rho * self.cos_b1 * cos_ce - yd * self.sin_b1 * sin_ce);
        let lat = lat_from_authalic_q(self.e, self.e2, self.qp * sin_b, self.qp);
        (self.lon0 + lon, lat)
    }
}

/// Lambert Cylindrical Equal Area (EPSG method 9835 ellipsoidal / 9834 spherical).
///
/// Used by NSIDC EASE-Grid 2.0 Global (`EPSG:6933`, WGS84, `lat_ts = 30°`) and legacy
/// NSIDC EASE-Grid Global (`EPSG:3410`, sphere `R = 6,371,228 m`, `lat_ts = 30°`).
/// Completely separable in `(lon, lat)`: `x = f(lon)`, `y = g(lat)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CylindricalEqualArea {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity.
    pub(crate) e: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Central meridian, in radians.
    pub(crate) lon0: f64,
    /// `k0 = cos(lat_ts) / sqrt(1 - e^2 sin^2(lat_ts))`
    pub(crate) k0: f64,
    /// Authalic `q` at the pole (`2.0` on a sphere).
    pub(crate) qp: f64,
    /// False easting, in CRS linear units.
    pub(crate) false_easting: f64,
    /// False northing, in CRS linear units.
    pub(crate) false_northing: f64,
    /// Metres per CRS linear unit (1.0 for metres). False origins are in CRS units.
    pub(crate) unit: f64,
}

impl CylindricalEqualArea {
    /// Construct a Cylindrical Equal-Area projection on `ellip` with latitude of true scale
    /// `lat_ts_deg` and central meridian `lon0_deg` (degrees), and false easting/northing in CRS linear
    /// units (`unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat_ts_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let k0 = conformal_m(ellip.e2, lat_ts_deg.to_radians());
        let qp = authalic_q(ellip.e, ellip.e2, 1.0);
        Self {
            a: ellip.a,
            e: ellip.e,
            e2: ellip.e2,
            lon0: lon0_deg.to_radians(),
            k0,
            qp,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    /// Forward Cylindrical Equal-Area easting from longitude `lon_rad` in **radians** -> CRS linear units.
    #[inline(always)]
    pub fn forward_x(&self, lon_rad: f64) -> f64 {
        let dlon = wrap_dlon(lon_rad - self.lon0);
        self.false_easting + (self.a * self.k0 * dlon) / self.unit
    }

    /// Forward Cylindrical Equal-Area northing from latitude `lat_rad` in **radians** -> CRS linear units.
    #[inline(always)]
    pub fn forward_y(&self, lat_rad: f64) -> f64 {
        let q = authalic_q(self.e, self.e2, lat_rad.sin());
        self.false_northing + (self.a * q / (2.0 * self.k0)) / self.unit
    }

    /// Forward Cylindrical Equal-Area projection: geodetic `(lon_rad, lat_rad)` in **radians** ->
    /// `(easting, northing)` in CRS linear units.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        (self.forward_x(lon_rad), self.forward_y(lat_rad))
    }

    /// Inverse Cylindrical Equal-Area projection: `(easting, northing)` in CRS linear units ->
    /// geodetic `(lon, lat)` in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside `|Δlon| <= π` or `|sin β| <= 1`, or for non-finite
    /// inputs.
    #[inline]
    pub fn inverse(&self, easting: f64, northing: f64) -> (f64, f64) {
        if !easting.is_finite() || !northing.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let x = (easting - self.false_easting) * self.unit;
        let y = (northing - self.false_northing) * self.unit;
        let dlon = x / (self.a * self.k0);
        if dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let q = 2.0 * y * self.k0 / self.a;
        if q.abs() > self.qp * (1.0 + 1e-9) {
            return (f64::NAN, f64::NAN);
        }
        let lat = lat_from_authalic_q(self.e, self.e2, q.clamp(-self.qp, self.qp), self.qp);
        (self.lon0 + dlon, lat)
    }
}
