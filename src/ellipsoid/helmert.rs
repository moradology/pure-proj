use super::Ellipsoid;

/// 7-parameter Position Vector Helmert datum shift between a local ellipsoid datum and WGS84
/// (EPSG method 9606).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HelmertTransform {
    /// Ellipsoid of the local (source) datum.
    pub(crate) local_ellip: Ellipsoid,
    /// X-axis translation, in metres (local → WGS84).
    pub(crate) dx: f64,
    /// Y-axis translation, in metres (local → WGS84).
    pub(crate) dy: f64,
    /// Z-axis translation, in metres (local → WGS84).
    pub(crate) dz: f64,
    /// Rotation angles in radians (Position Vector convention, local → WGS84).
    pub(crate) rx: f64,
    /// Rotation about the Y axis, in radians (Position Vector convention, local → WGS84).
    pub(crate) ry: f64,
    /// Rotation about the Z axis, in radians (Position Vector convention, local → WGS84).
    pub(crate) rz: f64,
    /// Scale factor `1 + ds_ppm * 1e-6`.
    pub(crate) scale: f64,
}

impl HelmertTransform {
    /// Ellipsoid of the local (source) datum.
    #[inline]
    pub const fn local_ellipsoid(&self) -> Ellipsoid {
        self.local_ellip
    }

    /// Construct a 7-parameter Helmert datum shift using the Position Vector convention
    /// (`translation_m = [dx, dy, dz]` in metres, `rotation_arcsec = [rx, ry, rz]` in arc-seconds,
    /// `ds_ppm` in parts per million).
    pub const fn position_vector(
        local_ellip: Ellipsoid,
        translation_m: [f64; 3],
        rotation_arcsec: [f64; 3],
        ds_ppm: f64,
    ) -> Self {
        const ARCSEC_TO_RAD: f64 = std::f64::consts::PI / (180.0 * 3600.0);
        Self {
            local_ellip,
            dx: translation_m[0],
            dy: translation_m[1],
            dz: translation_m[2],
            rx: rotation_arcsec[0] * ARCSEC_TO_RAD,
            ry: rotation_arcsec[1] * ARCSEC_TO_RAD,
            rz: rotation_arcsec[2] * ARCSEC_TO_RAD,
            scale: 1.0 + ds_ppm * 1e-6,
        }
    }

    /// Checked constructor for a 7-parameter Position Vector Helmert datum shift.
    ///
    /// Returns `None` when the local ellipsoid is invalid, any parameter is non-finite, or the
    /// resulting scale factor `1 + ds_ppm * 1e-6` is non-finite, non-positive (e.g. singular
    /// `ds_ppm = -1_000_000`, where `scale == 0.0`), or non-invertible.
    pub fn try_position_vector(
        local_ellip: Ellipsoid,
        translation_m: [f64; 3],
        rotation_arcsec: [f64; 3],
        ds_ppm: f64,
    ) -> Option<Self> {
        if !local_ellip.a.is_finite()
            || local_ellip.a <= 0.0
            || !local_ellip.f.is_finite()
            || local_ellip.f < 0.0
            || local_ellip.f >= 1.0
        {
            return None;
        }
        if !translation_m.iter().all(|v| v.is_finite())
            || !rotation_arcsec.iter().all(|v| v.is_finite())
            || !ds_ppm.is_finite()
        {
            return None;
        }
        let h = Self::position_vector(local_ellip, translation_m, rotation_arcsec, ds_ppm);
        if !h.scale.is_finite() || h.scale <= 0.0 || !(1.0 / h.scale).is_finite() {
            return None;
        }
        Some(h)
    }

    /// OSGB36 (Airy 1830) → WGS84 (EPSG:1314, British National Grid `EPSG:27700`).
    pub const OSGB36_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::AIRY_1830,
        [446.448, -125.157, 542.060],
        [0.1502, 0.2470, 0.8421],
        -20.4894,
    );

    /// Amersfoort (Bessel 1841) → WGS84 (EPSG:15934, Dutch RD New `EPSG:28992`).
    pub const AMERSFOORT_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::BESSEL_1841,
        [565.4171, 50.3319, 465.5524],
        [-0.398957, 0.343988, -1.87740],
        4.0725,
    );

    /// CH1903 / CH1903+ (Bessel 1841) → WGS84 (EPSG:1676, Swiss LV95 `EPSG:2056` & LV03 `EPSG:21781`).
    pub const CH1903_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::BESSEL_1841,
        [674.374, 15.056, 405.346],
        [0.0, 0.0, 0.0],
        0.0,
    );

    /// NAD27 CONUS (Clarke 1866) → WGS84 (EPSG:1173, `EPSG:4267` & NAD27 UTM `EPSG:26701..=26722`).
    pub const NAD27_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::CLARKE_1866,
        [-8.0, 160.0, 176.0],
        [0.0, 0.0, 0.0],
        0.0,
    );

    /// S-JTSK (Bessel 1841) → WGS84 (EPSG:1244 `S-JTSK to WGS 84 (3)`, `EPSG:5514`/`5513`/`2065`/`5221`).
    pub const SJTSK_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::BESSEL_1841,
        [589.0, 76.0, 480.0],
        [0.0, 0.0, 0.0],
        0.0,
    );

    /// Kertau (RSO) (Everest 1830 RSO 1969) → WGS84 (EPSG:8659 / EPSG:1158, `EPSG:3168`).
    pub const KERTAU_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::EVEREST_1830_RSO,
        [-11.0, 851.0, 5.0],
        [0.0, 0.0, 0.0],
        0.0,
    );

    /// Tananarive 1925 (International 1924) → WGS84 (EPSG:1857 `Tananarive to WGS 84 (2)`, `EPSG:29702`).
    pub const TANANARIVE_TO_WGS84: Self = Self::position_vector(
        Ellipsoid::INTL_1924,
        [-198.383, -240.517, -107.909],
        [0.0, 0.0, 0.0],
        0.0,
    );

    #[inline(always)]
    fn geodetic_to_ecef(ellip: Ellipsoid, lon: f64, lat: f64) -> (f64, f64, f64) {
        let [x, y, z] = ellip.geodetic_rad_to_ecef(lon, lat, 0.0);
        (x, y, z)
    }

    #[inline(always)]
    fn ecef_to_geodetic(ellip: Ellipsoid, x: f64, y: f64, z: f64) -> (f64, f64) {
        let lon = y.atan2(x);
        let p = x.hypot(y);
        if p < 1e-12 {
            let lat = if z >= 0.0 {
                std::f64::consts::FRAC_PI_2
            } else {
                -std::f64::consts::FRAC_PI_2
            };
            return (lon, lat);
        }
        // Bowring's 1-step algebraic formula: exact to < 5e-16 rad (~3 nm) for all Earth
        // ellipsoids near the surface, avoiding the 5-iteration trig loop.
        let r2 = p * p + z * z;
        if ellip.e2 < 0.05
            && r2.is_finite()
            && r2 > 0.25 * ellip.a * ellip.a
            && p < 1e100
            && z.abs() < 1e100
        {
            let b = ellip.a * (1.0 - ellip.f);
            let za = z * ellip.a;
            let pb = p * b;
            let r_aux = (za * za + pb * pb).sqrt();
            if r_aux > 0.0 && r_aux.is_finite() {
                let inv_r = 1.0 / r_aux;
                let st = za * inv_r;
                let ct = pb * inv_r;
                let ep2 = ellip.e2 / (1.0 - ellip.e2);
                let lat = (z + ep2 * b * st * st * st).atan2(p - ellip.e2 * ellip.a * ct * ct * ct);
                if lat.is_finite() {
                    return (lon, lat);
                }
            }
        }
        let mut lat = (z / (p * (1.0 - ellip.e2))).atan();
        let mut last = f64::INFINITY;
        for _ in 0..5 {
            let sin_lat = lat.sin();
            let nu = ellip.a / (1.0 - ellip.e2 * sin_lat * sin_lat).sqrt();
            let next = ((z + ellip.e2 * nu * sin_lat) / p).atan();
            last = (next - lat).abs();
            lat = next;
            if last < 1e-13 {
                break;
            }
        }
        if last.is_nan() || last >= 1e-9 {
            return (f64::NAN, f64::NAN);
        }
        (lon, lat)
    }

    /// Transform `(lon_deg, lat_deg)` from local datum to WGS84.
    #[inline(always)]
    pub fn datum_to_wgs84_deg(&self, lon_deg: f64, lat_deg: f64) -> (f64, f64) {
        if !lon_deg.is_finite()
            || !lat_deg.is_finite()
            || !self.scale.is_finite()
            || self.scale <= 0.0
        {
            return (f64::NAN, f64::NAN);
        }
        let (x, y, z) =
            Self::geodetic_to_ecef(self.local_ellip, lon_deg.to_radians(), lat_deg.to_radians());
        let xw = self.dx + self.scale * (x - self.rz * y + self.ry * z);
        let yw = self.dy + self.scale * (self.rz * x + y - self.rx * z);
        let zw = self.dz + self.scale * (-self.ry * x + self.rx * y + z);
        let (lon, lat) = Self::ecef_to_geodetic(Ellipsoid::WGS84, xw, yw, zw);
        (lon.to_degrees(), lat.to_degrees())
    }

    /// Transform `(lon_deg, lat_deg)` from WGS84 to local datum (exact algebraic inverse of `datum_to_wgs84_deg`).
    #[inline(always)]
    pub fn wgs84_to_datum_deg(&self, lon_deg: f64, lat_deg: f64) -> (f64, f64) {
        if !lon_deg.is_finite()
            || !lat_deg.is_finite()
            || !self.scale.is_finite()
            || self.scale <= 0.0
        {
            return (f64::NAN, f64::NAN);
        }
        let (xw, yw, zw) =
            Self::geodetic_to_ecef(Ellipsoid::WGS84, lon_deg.to_radians(), lat_deg.to_radians());
        let vx = (xw - self.dx) / self.scale;
        let vy = (yw - self.dy) / self.scale;
        let vz = (zw - self.dz) / self.scale;
        // Exact inverse of R = [[1, -rz, ry], [rz, 1, -rx], [-ry, rx, 1]]
        // det(R) = 1 + rx^2 + ry^2 + rz^2
        let (rx, ry, rz) = (self.rx, self.ry, self.rz);
        let inv_det = 1.0 / (1.0 + rx * rx + ry * ry + rz * rz);
        let x = ((1.0 + rx * rx) * vx + (rx * ry + rz) * vy + (rx * rz - ry) * vz) * inv_det;
        let y = ((rx * ry - rz) * vx + (1.0 + ry * ry) * vy + (ry * rz + rx) * vz) * inv_det;
        let z = ((rx * rz + ry) * vx + (ry * rz - rx) * vy + (1.0 + rz * rz) * vz) * inv_det;
        let (lon, lat) = Self::ecef_to_geodetic(self.local_ellip, x, y, z);
        (lon.to_degrees(), lat.to_degrees())
    }
}
