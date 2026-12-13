use super::{Ellipsoid, conformal_m, eval_sin2_series, meridional_arc_series, wrap_dlon};

/// Equirectangular / Equidistant Cylindrical projection (PROJ `+proj=eqc`, EPSG method 1028,
/// GeoTIFF `CT_Equirectangular = 17`).
///
/// Covers `EPSG:32662` (Plate Carrée), `EPSG:32663`, `EPSG:4087` (World Equidistant Cylindrical),
/// and user-defined Equirectangular CRSes. Uses the ellipsoidal equations (meridional arc length
/// for northing and parallel radius `nu(lat_ts) * cos(lat_ts)` for easting) when `e^2 > 0`, and
/// reduces to the spherical equations when `e^2 == 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Equirectangular {
    /// Semi-major axis, in metres.
    pub(crate) a: f64,
    /// First eccentricity squared.
    pub(crate) e2: f64,
    /// Central meridian (longitude of natural origin), in radians.
    pub(crate) lon0: f64,
    /// Latitude of origin, in radians.
    pub(crate) lat0: f64,
    /// Cosine of the latitude of true scale `lat_ts`.
    pub(crate) cos_lat_ts: f64,
    /// Radius of the parallel at `lat_ts`: `a * cos(lat_ts) / sqrt(1 - e^2 * sin^2(lat_ts))` (m).
    pub(crate) r_parallel: f64,
    /// Rectifying radius: meridian distance from equator is `rect_a * mu` (m).
    pub(crate) rect_a: f64,
    /// Meridional arc distance at `lat0` (m).
    pub(crate) m0: f64,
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

impl Equirectangular {
    /// Construct an Equirectangular projection on `ellip` with latitude of true scale `lat_ts_deg`,
    /// latitude of origin `lat0_deg` and central meridian `lon0_deg` (all in degrees), and false
    /// easting/northing in CRS linear units (`unit` defaults to metres).
    pub fn new(
        ellip: Ellipsoid,
        lat_ts_deg: f64,
        lat0_deg: f64,
        lon0_deg: f64,
        false_easting: f64,
        false_northing: f64,
    ) -> Self {
        let lat_ts = lat_ts_deg.to_radians();
        let cos_ts = lat_ts.cos();
        let r_parallel = ellip.a * conformal_m(ellip.e2, lat_ts);
        let lat0 = lat0_deg.to_radians();
        let (rect_a, to_mu, from_mu) = meridional_arc_series(ellip);
        let m0 = if ellip.e2 == 0.0 {
            ellip.a * lat0
        } else {
            rect_a * eval_sin2_series(lat0, &to_mu)
        };
        Self {
            a: ellip.a,
            e2: ellip.e2,
            lon0: lon0_deg.to_radians(),
            lat0,
            cos_lat_ts: cos_ts,
            r_parallel,
            rect_a,
            m0,
            to_mu,
            from_mu,
            false_easting,
            false_northing,
            unit: 1.0,
        }
    }

    #[inline(always)]
    fn meridional_arc(&self, lat: f64) -> f64 {
        self.rect_a * eval_sin2_series(lat, &self.to_mu)
    }

    /// Forward Equirectangular easting from longitude `lon_rad` in **radians** -> CRS linear units.
    #[inline(always)]
    pub fn forward_x(&self, lon_rad: f64) -> f64 {
        (self.r_parallel * wrap_dlon(lon_rad - self.lon0)) / self.unit + self.false_easting
    }

    /// Forward Equirectangular northing from latitude `lat_rad` in **radians** -> CRS linear units.
    #[inline(always)]
    pub fn forward_y(&self, lat_rad: f64) -> f64 {
        let dy = if self.e2 == 0.0 {
            self.a * (lat_rad - self.lat0)
        } else {
            self.meridional_arc(lat_rad) - self.m0
        };
        dy / self.unit + self.false_northing
    }

    /// Forward Equirectangular (Plate Carrée) projection: geodetic `(lon_rad, lat_rad)` in
    /// **radians** -> `(x, y)` in CRS linear units.
    ///
    /// Non-finite inputs produce non-finite outputs.
    #[inline(always)]
    pub fn forward(&self, lon_rad: f64, lat_rad: f64) -> (f64, f64) {
        if !lon_rad.is_finite() || !lat_rad.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        (self.forward_x(lon_rad), self.forward_y(lat_rad))
    }

    /// Inverse Equirectangular projection: `(x, y)` in CRS linear units -> geodetic `(lon, lat)`
    /// in **radians**.
    ///
    /// Returns `(f64::NAN, f64::NAN)` outside `|lat| <= π/2` or for non-finite inputs.
    #[inline(always)]
    pub fn inverse(&self, x: f64, y: f64) -> (f64, f64) {
        let dlon = (x - self.false_easting) * self.unit / self.r_parallel;
        if !dlon.is_finite() || dlon.abs() > std::f64::consts::PI + 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        let lat = if self.e2 == 0.0 {
            let lat = self.lat0 + (y - self.false_northing) * self.unit / self.a;
            if !lat.is_finite() || lat.abs() > std::f64::consts::FRAC_PI_2 + 1e-9 {
                return (f64::NAN, f64::NAN);
            }
            lat
        } else {
            let mu = (self.m0 + (y - self.false_northing) * self.unit) / self.rect_a;
            if !mu.is_finite() || mu.abs() > std::f64::consts::FRAC_PI_2 + 1e-9 {
                return (f64::NAN, f64::NAN);
            }
            eval_sin2_series(mu, &self.from_mu)
        };
        (
            self.lon0 + dlon,
            lat.clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2),
        )
    }
}
