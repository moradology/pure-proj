//! Pure-Rust RPC00B rational polynomial camera model (`#![forbid(unsafe_code)]`)
//! with analytic 2×2 Jacobian, damped Gauss-Newton inverse, and DEM elevation sampling hook.

mod bounds;

use crate::{Affine2D, CrsError};

/// RPC00B rational polynomial camera model coefficients (GeoTIFF Tag 50844 / GDAL `RPC` domain / `.RPB`).
///
/// Maps WGS84 geodetic coordinates `(lon_deg, lat_deg, height_m)` (EPSG:4979) to full-resolution
/// image coordinates `(samp, line)` where `(0.0, 0.0)` is the center of the top-left pixel
/// `(0, 0)` unless `pixel_is_area` is `true` (GDAL `RPC_PIXEL_IS_AREA=YES`).
#[derive(Debug, Clone, PartialEq)]
pub struct RpcCoeffs {
    /// Expected bias error in metres (`ERR_BIAS`).
    pub err_bias: f64,
    /// Expected random error in metres (`ERR_RAND`).
    pub err_rand: f64,
    /// Line (row) offset in pixels (`LINE_OFF`).
    pub line_off: f64,
    /// Sample (column) offset in pixels (`SAMP_OFF`).
    pub samp_off: f64,
    /// Latitude offset in degrees (`LAT_OFF`).
    pub lat_off: f64,
    /// Longitude offset in degrees (`LONG_OFF`).
    pub long_off: f64,
    /// Height offset in metres above the WGS84 ellipsoid (`HEIGHT_OFF`).
    pub height_off: f64,
    /// Line scale in pixels (`LINE_SCALE`).
    pub line_scale: f64,
    /// Sample scale in pixels (`SAMP_SCALE`).
    pub samp_scale: f64,
    /// Latitude scale in degrees (`LAT_SCALE`).
    pub lat_scale: f64,
    /// Longitude scale in degrees (`LONG_SCALE`).
    pub long_scale: f64,
    /// Height scale in metres (`HEIGHT_SCALE`).
    pub height_scale: f64,
    /// Line numerator polynomial coefficients (`LINE_NUM_COEFF`, RPC00B term order).
    pub line_num_coeff: [f64; 20],
    /// Line denominator polynomial coefficients (`LINE_DEN_COEFF`, RPC00B term order).
    pub line_den_coeff: [f64; 20],
    /// Sample numerator polynomial coefficients (`SAMP_NUM_COEFF`, RPC00B term order).
    pub samp_num_coeff: [f64; 20],
    /// Sample denominator polynomial coefficients (`SAMP_DEN_COEFF`, RPC00B term order).
    pub samp_den_coeff: [f64; 20],
    /// When `true`, `(0.0, 0.0)` is the top-left corner of pixel `(0, 0)` instead of its center.
    pub pixel_is_area: bool,
}

impl RpcCoeffs {
    /// Validate that all coefficients and offsets are finite, all five scales are non-zero,
    /// neither denominator polynomial is identically zero, and the nominal tangent affine is invertible.
    pub fn is_valid(&self) -> bool {
        self.validate().is_ok()
    }

    /// Validate all RPC00B parameters, returning a diagnostic [`CrsError::InvalidRpc`] on failure.
    pub(crate) fn validate(&self) -> Result<(), CrsError> {
        let scalars = [
            self.err_bias,
            self.err_rand,
            self.line_off,
            self.samp_off,
            self.lat_off,
            self.long_off,
            self.height_off,
            self.line_scale,
            self.samp_scale,
            self.lat_scale,
            self.long_scale,
            self.height_scale,
        ];
        if !scalars.iter().all(|v| v.is_finite()) {
            return Err(CrsError::InvalidRpc {
                reason: "RPC offset, error, or scale parameter is non-finite",
            });
        }
        if self.line_scale == 0.0
            || self.samp_scale == 0.0
            || self.lat_scale == 0.0
            || self.long_scale == 0.0
            || self.height_scale == 0.0
        {
            return Err(CrsError::InvalidRpc {
                reason: "RPC scale parameters must be non-zero",
            });
        }
        if !self.line_num_coeff.iter().all(|v| v.is_finite())
            || !self.line_den_coeff.iter().all(|v| v.is_finite())
            || !self.samp_num_coeff.iter().all(|v| v.is_finite())
            || !self.samp_den_coeff.iter().all(|v| v.is_finite())
        {
            return Err(CrsError::InvalidRpc {
                reason: "RPC polynomial coefficient is non-finite",
            });
        }
        let line_den_nz = self.line_den_coeff.iter().any(|&v| v != 0.0);
        let samp_den_nz = self.samp_den_coeff.iter().any(|&v| v != 0.0);
        if !line_den_nz || !samp_den_nz {
            return Err(CrsError::InvalidRpc {
                reason: "RPC denominator polynomial is identically zero",
            });
        }
        if self.nominal_tangent_affine().is_none() {
            return Err(CrsError::InvalidRpc {
                reason: "RPC nominal tangent affine is singular or non-finite",
            });
        }
        Ok(())
    }

    /// Compute a 1st-order tangent [`Affine2D`] mapping full-resolution pixel-corner `(col, row)` -> `(lon, lat)`
    /// around `(LONG_OFF, LAT_OFF, HEIGHT_OFF)` for ground sample distance estimation.
    pub fn nominal_tangent_affine(&self) -> Option<Affine2D> {
        let dl0 = self.line_den_coeff[0];
        let ds0 = self.samp_den_coeff[0];
        if !dl0.is_finite() || !ds0.is_finite() || dl0.abs() < 1e-12 || ds0.abs() < 1e-12 {
            return None;
        }
        let nl0 = self.line_num_coeff[0];
        let ns0 = self.samp_num_coeff[0];

        let dcn_dl = (self.samp_num_coeff[1] * ds0 - ns0 * self.samp_den_coeff[1]) / (ds0 * ds0);
        let dcn_dp = (self.samp_num_coeff[2] * ds0 - ns0 * self.samp_den_coeff[2]) / (ds0 * ds0);
        let drn_dl = (self.line_num_coeff[1] * dl0 - nl0 * self.line_den_coeff[1]) / (dl0 * dl0);
        let drn_dp = (self.line_num_coeff[2] * dl0 - nl0 * self.line_den_coeff[2]) / (dl0 * dl0);

        let ds_dlon = dcn_dl * (self.samp_scale / self.long_scale);
        let ds_dlat = dcn_dp * (self.samp_scale / self.lat_scale);
        let dl_dlon = drn_dl * (self.line_scale / self.long_scale);
        let dl_dlat = drn_dp * (self.line_scale / self.lat_scale);

        let det = ds_dlon * dl_dlat - ds_dlat * dl_dlon;
        if !det.is_finite() || det.abs() < 1e-18 {
            return None;
        }

        let a = dl_dlat / det;
        let b = -ds_dlat / det;
        let d = -dl_dlon / det;
        let e = ds_dlon / det;

        let samp0 = self.samp_off + self.samp_scale * (ns0 / ds0);
        let line0 = self.line_off + self.line_scale * (nl0 / dl0);
        let off_shift = if self.pixel_is_area { 0.0 } else { 0.5 };
        let col0 = samp0 + off_shift;
        let row0 = line0 + off_shift;
        let c = self.long_off - a * col0 - b * row0;
        let f = self.lat_off - d * col0 - e * row0;
        let aff = Affine2D { a, b, c, d, e, f };
        if [a, b, c, d, e, f].iter().all(|v| v.is_finite()) && aff.invert().is_some() {
            Some(aff)
        } else {
            None
        }
    }

    /// Nominal full-resolution ground sample distance `(rx_deg, ry_deg)` in degrees/pixel.
    pub fn nominal_deg_per_px(&self) -> Option<(f64, f64)> {
        let aff = self.nominal_tangent_affine()?;
        Some((aff.a.hypot(aff.d), aff.b.hypot(aff.e)))
    }
}

/// Terrain elevation lookup interface for live DEM-assisted orthorectification.
pub trait ElevationSampler {
    /// Sample terrain height in metres at WGS84 `(lon_deg, lat_deg)`.
    /// Returns `None` if outside the DEM domain or nodata (caller falls back to default height).
    fn sample_lonlat(&self, lon_deg: f64, lat_deg: f64) -> Option<f64>;

    /// Optional hint that the DEM has fine spatial detail inside a single coarse grid cell
    /// (e.g. a 16×16 pixel tile cell spanning > 1 DEM pixel), used to tighten steep-relief checks.
    fn may_have_subcell_relief(&self) -> bool {
        false
    }
}

/// Blanket implementation for `Option<T>` or `&dyn ElevationSampler` usage convenience.
impl<T: ElevationSampler + ?Sized> ElevationSampler for &T {
    #[inline]
    fn sample_lonlat(&self, lon_deg: f64, lat_deg: f64) -> Option<f64> {
        (*self).sample_lonlat(lon_deg, lat_deg)
    }

    #[inline]
    fn may_have_subcell_relief(&self) -> bool {
        (*self).may_have_subcell_relief()
    }
}

/// Evaluate the 20-term RPC00B cubic monomial basis at normalized `(l, p, h)`:
/// `[1, L, P, H, LP, LH, PH, L², P², H², PLH, L³, LP², LH², L²P, P³, PH², L²H, P²H, H³]`.
#[inline(always)]
fn eval_rpc00b_basis(l: f64, p: f64, h: f64) -> [f64; 20] {
    let l2 = l * l;
    let p2 = p * p;
    let h2 = h * h;
    [
        1.0,
        l,
        p,
        h,
        l * p,
        l * h,
        p * h,
        l2,
        p2,
        h2,
        p * l * h,
        l2 * l,
        l * p2,
        l * h2,
        l2 * p,
        p2 * p,
        p * h2,
        l2 * h,
        p2 * h,
        h2 * h,
    ]
}

#[inline(always)]
fn eval_rpc00b_with_derivs(l: f64, p: f64, h: f64) -> ([f64; 20], [f64; 20], [f64; 20]) {
    let l2 = l * l;
    let p2 = p * p;
    let h2 = h * h;
    let lp = l * p;
    let lh = l * h;
    let ph = p * h;
    let basis = [
        1.0,
        l,
        p,
        h,
        lp,
        lh,
        ph,
        l2,
        p2,
        h2,
        p * lh,
        l2 * l,
        l * p2,
        l * h2,
        l2 * p,
        p2 * p,
        p * h2,
        l2 * h,
        p2 * h,
        h2 * h,
    ];
    let dl = [
        0.0,
        1.0,
        0.0,
        0.0,
        p,
        h,
        0.0,
        2.0 * l,
        0.0,
        0.0,
        ph,
        3.0 * l2,
        p2,
        h2,
        2.0 * lp,
        0.0,
        0.0,
        2.0 * lh,
        0.0,
        0.0,
    ];
    let dp = [
        0.0,
        0.0,
        1.0,
        0.0,
        l,
        0.0,
        h,
        0.0,
        2.0 * p,
        0.0,
        lh,
        0.0,
        2.0 * lp,
        0.0,
        l2,
        3.0 * p2,
        h2,
        0.0,
        2.0 * ph,
        0.0,
    ];
    (basis, dl, dp)
}

#[inline(always)]
fn dot20(c: &[f64; 20], b: &[f64; 20]) -> f64 {
    let mut s0 = 0.0f64;
    let mut s1 = 0.0f64;
    let mut s2 = 0.0f64;
    let mut s3 = 0.0f64;
    for i in (0..20).step_by(4) {
        s0 += c[i] * b[i];
        s1 += c[i + 1] * b[i + 1];
        s2 += c[i + 2] * b[i + 2];
        s3 += c[i + 3] * b[i + 3];
    }
    (s0 + s1) + (s2 + s3)
}

const INVERSE_ITERS: usize = 32;
const MAX_STEP: f64 = 0.5;
const INVERSE_PIXEL_TOL: f64 = 0.01;

/// Pure-Rust RPC00B sensor model wrapping [`RpcCoeffs`].
///
/// # Examples
///
/// ```
/// use pure_proj::sensor::{RpcCoeffs, RpcModel};
///
/// let mut samp_num = [0.0; 20];
/// let mut line_num = [0.0; 20];
/// let mut den = [0.0; 20];
/// samp_num[1] = 1.0; // samp = lon
/// line_num[2] = 1.0; // line = lat
/// den[0] = 1.0;
/// let model = RpcModel::new(RpcCoeffs {
///     err_bias: 0.0, err_rand: 0.0,
///     line_off: 0.0, samp_off: 0.0, lat_off: 0.0, long_off: 0.0, height_off: 0.0,
///     line_scale: 1.0, samp_scale: 1.0, lat_scale: 1.0, long_scale: 1.0, height_scale: 1.0,
///     line_num_coeff: line_num, line_den_coeff: den,
///     samp_num_coeff: samp_num, samp_den_coeff: den,
///     pixel_is_area: false,
/// })?;
/// assert_eq!(model.forward_lonlat_h(0.25, -0.5, 0.0), (0.25, -0.5));
/// # Ok::<(), pure_proj::CrsError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct RpcModel {
    coeffs: RpcCoeffs,
}

impl RpcModel {
    /// Construct a validated `RpcModel` from `RpcCoeffs`.
    ///
    /// # Errors
    ///
    /// [`CrsError::InvalidRpc`] when any parameter is non-finite, a scale is zero, a
    /// denominator polynomial is identically zero, or the nominal tangent affine is singular.
    pub fn new(coeffs: RpcCoeffs) -> Result<Self, CrsError> {
        coeffs.validate()?;
        Ok(Self { coeffs })
    }

    /// The validated RPC00B coefficients backing this model.
    #[inline(always)]
    pub fn coeffs(&self) -> &RpcCoeffs {
        &self.coeffs
    }

    /// Default ellipsoidal height in metres (`HEIGHT_OFF`) used when no DEM height is supplied.
    #[inline(always)]
    pub fn default_height(&self) -> f64 {
        self.coeffs.height_off
    }

    /// Whether image coordinates use the pixel-is-area convention (GDAL `RPC_PIXEL_IS_AREA=YES`).
    #[inline(always)]
    pub fn pixel_is_area(&self) -> bool {
        self.coeffs.pixel_is_area
    }

    /// Normalized sample and line, together with their denominators for the Jacobian.
    #[inline]
    fn ratios(&self, basis: &[f64; 20]) -> Option<[(f64, f64); 2]> {
        let ratio = |num, den: &[f64; 20]| {
            let d = dot20(den, basis);
            // Bound cancellation relative to the terms of the polynomial. A small,
            // resolved denominator can still give a perfectly ordinary quotient.
            let magnitude: f64 = den.iter().zip(basis).map(|(c, b)| (c * b).abs()).sum();
            if d.abs() <= 20.0 * f64::EPSILON * magnitude {
                return None;
            }
            let q = dot20(num, basis) / d;
            (d.is_finite() && q.is_finite()).then_some((q, d))
        };
        Some([
            ratio(&self.coeffs.samp_num_coeff, &self.coeffs.samp_den_coeff)?,
            ratio(&self.coeffs.line_num_coeff, &self.coeffs.line_den_coeff)?,
        ])
    }

    #[inline]
    fn forward_norm(&self, l: f64, p: f64, h: f64) -> Option<(f64, f64)> {
        let [(c, _), (r, _)] = self.ratios(&eval_rpc00b_basis(l, p, h))?;
        Some((c, r))
    }

    fn value_and_jacobian(&self, l: f64, p: f64, h: f64) -> Option<([f64; 2], [f64; 4])> {
        let (t, dl, dp) = eval_rpc00b_with_derivs(l, p, h);
        let [(c, sd), (r, ld)] = self.ratios(&t)?;
        let deriv = |num, den, q: f64, d: f64, dt| (dot20(num, dt) - q * dot20(den, dt)) / d;
        let sc = |dt| {
            deriv(
                &self.coeffs.samp_num_coeff,
                &self.coeffs.samp_den_coeff,
                c,
                sd,
                dt,
            )
        };
        let ln = |dt| {
            deriv(
                &self.coeffs.line_num_coeff,
                &self.coeffs.line_den_coeff,
                r,
                ld,
                dt,
            )
        };
        Some(([c, r], [sc(&dl), sc(&dp), ln(&dl), ln(&dp)]))
    }

    /// Forward RPC00B projection: WGS84 `(lon_deg, lat_deg, height_m) -> (samp, line)` in
    /// full-resolution RPC pixel coordinates (pixel center `(0, 0)` unless `pixel_is_area` is set).
    #[inline]
    pub fn forward_lonlat_h(&self, lon_deg: f64, lat_deg: f64, height_m: f64) -> (f64, f64) {
        if !lon_deg.is_finite() || !lat_deg.is_finite() || !height_m.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let l = crate::wrap_degrees(lon_deg - self.coeffs.long_off) / self.coeffs.long_scale;
        let p = (lat_deg - self.coeffs.lat_off) / self.coeffs.lat_scale;
        let h = (height_m - self.coeffs.height_off) / self.coeffs.height_scale;
        let Some((cn, rn)) = self.forward_norm(l, p, h) else {
            return (f64::NAN, f64::NAN);
        };
        let samp = cn * self.coeffs.samp_scale + self.coeffs.samp_off;
        let line = rn * self.coeffs.line_scale + self.coeffs.line_off;
        (samp, line)
    }

    /// Forward RPC00B projection converted directly to overview pixel-center `(u, v)` coordinates
    /// (`(0.0, 0.0)` = center of overview pixel `(0, 0)`), applying exact `0.5 * (1 - 1/scale)`
    /// overview half-pixel alignment.
    #[inline]
    pub fn forward_to_ifd_uv(
        &self,
        lon_deg: f64,
        lat_deg: f64,
        height_m: f64,
        scale_x: f64,
        scale_y: f64,
    ) -> (f64, f64) {
        let (samp, line) = self.forward_lonlat_h(lon_deg, lat_deg, height_m);
        if !samp.is_finite() || !line.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let (u0, v0) = if self.coeffs.pixel_is_area {
            (samp - 0.5, line - 0.5)
        } else {
            (samp, line)
        };
        if scale_x == 1.0 && scale_y == 1.0 {
            (u0, v0)
        } else {
            ((u0 + 0.5) / scale_x - 0.5, (v0 + 0.5) / scale_y - 0.5)
        }
    }

    /// Forward RPC00B projection converted to overview pixel-corner `(col_f, row_f)` coordinates
    /// (`u = col_f - 0.5`, `v = row_f - 0.5`).
    #[inline]
    pub fn forward_to_ifd_corner(
        &self,
        lon_deg: f64,
        lat_deg: f64,
        height_m: f64,
        scale_x: f64,
        scale_y: f64,
    ) -> (f64, f64) {
        let (u, v) = self.forward_to_ifd_uv(lon_deg, lat_deg, height_m, scale_x, scale_y);
        (u + 0.5, v + 0.5)
    }

    /// Convert pixel-corner coordinates `(col_corner, row_corner)` in `[0..width, 0..height]`
    /// to RPC `(samp, line)` coordinates.
    #[inline]
    pub fn corner_to_rpc_samp_line(&self, col_corner: f64, row_corner: f64) -> (f64, f64) {
        if self.coeffs.pixel_is_area {
            (col_corner, row_corner)
        } else {
            (col_corner - 0.5, row_corner - 0.5)
        }
    }

    /// Inverse RPC00B projection via analytic-Jacobian damped Gauss-Newton:
    /// `(samp, line, height_m) -> (lon_deg, lat_deg)` in WGS84.
    pub fn inverse_pixel_h(&self, samp: f64, line: f64, height_m: f64) -> (f64, f64) {
        if !samp.is_finite() || !line.is_finite() || !height_m.is_finite() {
            return (f64::NAN, f64::NAN);
        }
        let c_target = (samp - self.coeffs.samp_off) / self.coeffs.samp_scale;
        let r_target = (line - self.coeffs.line_off) / self.coeffs.line_scale;
        let h = (height_m - self.coeffs.height_off) / self.coeffs.height_scale;

        let mut l = 0.0f64;
        let mut p = 0.0f64;

        for iter in 0..INVERSE_ITERS {
            let Some(([cn, rn], [j00, j01, j10, j11])) = self.value_and_jacobian(l, p, h) else {
                return (f64::NAN, f64::NAN);
            };
            let ec = cn - c_target;
            let er = rn - r_target;
            let err2 = ec * ec + er * er;
            if (ec * self.coeffs.samp_scale).abs() < 1e-9
                && (er * self.coeffs.line_scale).abs() < 1e-9
            {
                break;
            }

            let det = j00 * j11 - j01 * j10;
            let (mut step_l, mut step_p) = if det.is_finite() && det.abs() >= 1e-18 {
                (-(j11 * ec - j01 * er) / det, (j10 * ec - j00 * er) / det)
            } else if iter == 0 {
                // A height-dependent singularity can affect just the initial guess.
                // Take the first step toward the validated HEIGHT_OFF affine seed.
                let Some(affine) = self.coeffs.nominal_tangent_affine() else {
                    return (f64::NAN, f64::NAN);
                };
                let shift = if self.pixel_is_area() { 0.0 } else { 0.5 };
                let (lon, lat) = affine.forward(samp + shift, line + shift);
                (
                    (lon - self.coeffs.long_off) / self.coeffs.long_scale,
                    (lat - self.coeffs.lat_off) / self.coeffs.lat_scale,
                )
            } else {
                return (f64::NAN, f64::NAN);
            };
            if !step_l.is_finite() || !step_p.is_finite() {
                return (f64::NAN, f64::NAN);
            }
            // Limit each step in normalized ground coordinates.
            let max_step = step_l.abs().max(step_p.abs());
            if max_step > MAX_STEP {
                let s = MAX_STEP / max_step;
                step_l *= s;
                step_p *= s;
            }

            let mut accepted = false;
            let mut alpha = 1.0f64;
            for _ in 0..8 {
                let nl = l + alpha * step_l;
                let np = p + alpha * step_p;
                if let Some((ncn, nrn)) = self.forward_norm(nl, np, h) {
                    let nec = ncn - c_target;
                    let ner = nrn - r_target;
                    if nec * nec + ner * ner <= err2 + 1e-24 {
                        l = nl;
                        p = np;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                // No backtracked step reduced the residual: the iteration is stuck.
                return (f64::NAN, f64::NAN);
            }
            let dl_deg = (alpha * step_l * self.coeffs.long_scale).abs();
            let dp_deg = (alpha * step_p * self.coeffs.lat_scale).abs();
            if dl_deg < 1e-10 && dp_deg < 1e-10 {
                break;
            }
        }

        let lon = crate::wrap_degrees(l * self.coeffs.long_scale + self.coeffs.long_off);
        let lat = p * self.coeffs.lat_scale + self.coeffs.lat_off;
        let (fc, fr) = self.forward_lonlat_h(lon, lat, height_m);
        let px_err = (fc - samp).hypot(fr - line);
        if !px_err.is_finite() || px_err > INVERSE_PIXEL_TOL || lat.abs() > 90.0 {
            return (f64::NAN, f64::NAN);
        }
        (lon, lat)
    }

    /// Ground sample distance `(rx_deg, ry_deg)` in degrees/pixel at the image origin for the
    /// given ellipsoidal height (metres), from the RPC Jacobian. `None` if the Jacobian is degenerate.
    pub fn deg_per_px_at_height(&self, height_m: f64) -> Option<(f64, f64)> {
        let c = &self.coeffs;
        let h = (height_m - c.height_off) / c.height_scale;
        let (_, [a, b, d, e]) = self.value_and_jacobian(0.0, 0.0, h)?;
        let det = a * e - b * d;
        let rx = (e * c.long_scale).hypot(d * c.lat_scale) / (det * c.samp_scale).abs();
        let ry = (b * c.long_scale).hypot(a * c.lat_scale) / (det * c.line_scale).abs();
        (rx.is_finite() && ry.is_finite()).then_some((rx, ry))
    }

    /// Nominal full-resolution ground sample distance `(rx_deg, ry_deg)` in degrees/pixel.
    pub fn nominal_deg_per_px(&self) -> (f64, f64) {
        self.coeffs.nominal_deg_per_px().unwrap_or((1e-5, 1e-5))
    }
}

#[cfg(test)]
mod tests;
