use crate::{RpcError, math::hypot};
use pure_proj_core::{Affine2D, InversionPolicy};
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

/// Evaluate `(q(0), dq/dl(0), dq/dp(0))` for a rational RPC polynomial pair `(num, den)`
/// after normalizing both by the largest denominator coefficient magnitude so uniform
/// scaling of `(num, den)` preserves exact scaling invariance.
fn normalized_origin_jet(num: &[f64; 20], den: &[f64; 20]) -> Option<(f64, f64, f64)> {
    let mut den_scale = 0.0f64;
    for &c in den {
        if !c.is_finite() {
            return None;
        }
        den_scale = den_scale.max(c.abs());
    }
    if den_scale == 0.0 || !den_scale.is_finite() {
        return None;
    }
    let d0 = den[0] / den_scale;
    if !d0.is_finite() || d0.abs() < 1e-12 {
        return None;
    }
    let d1 = den[1] / den_scale;
    let d2 = den[2] / den_scale;
    let n0 = num[0] / den_scale;
    let n1 = num[1] / den_scale;
    let n2 = num[2] / den_scale;
    let q0 = n0 / d0;
    let dq_dl = (n1 - q0 * d1) / d0;
    let dq_dp = (n2 - q0 * d2) / d0;
    (q0.is_finite() && dq_dl.is_finite() && dq_dp.is_finite()).then_some((q0, dq_dl, dq_dp))
}

impl RpcCoeffs {
    /// Validate that all coefficients and offsets are finite, all five scales are non-zero,
    /// neither denominator polynomial is identically zero, and the nominal tangent affine is invertible.
    pub fn is_valid(&self) -> bool {
        self.validate_and_tangent().is_ok()
    }

    /// Validate all RPC00B parameters, returning a diagnostic [`RpcError`] on failure.
    /// The tangent affine is checked with [`InversionPolicy::Absolute`].
    pub fn validate_and_tangent(&self) -> Result<Affine2D, RpcError> {
        self.validate_and_tangent_with(InversionPolicy::Absolute)
    }

    /// [`RpcCoeffs::validate_and_tangent`] with an explicit tangent [`InversionPolicy`].
    pub fn validate_and_tangent_with(&self, policy: InversionPolicy) -> Result<Affine2D, RpcError> {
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
            return Err(RpcError::NonFiniteParameter);
        }
        if self.line_scale == 0.0
            || self.samp_scale == 0.0
            || self.lat_scale == 0.0
            || self.long_scale == 0.0
            || self.height_scale == 0.0
        {
            return Err(RpcError::ZeroScale);
        }
        if !self.line_num_coeff.iter().all(|v| v.is_finite())
            || !self.line_den_coeff.iter().all(|v| v.is_finite())
            || !self.samp_num_coeff.iter().all(|v| v.is_finite())
            || !self.samp_den_coeff.iter().all(|v| v.is_finite())
        {
            return Err(RpcError::NonFiniteCoefficient);
        }
        let line_den_nz = self.line_den_coeff.iter().any(|&v| v != 0.0);
        let samp_den_nz = self.samp_den_coeff.iter().any(|&v| v != 0.0);
        if !line_den_nz || !samp_den_nz {
            return Err(RpcError::ZeroDenominator);
        }
        self.nominal_tangent_affine_with(policy)
            .ok_or(RpcError::SingularTangent)
    }

    /// Compute a 1st-order tangent [`Affine2D`] mapping full-resolution pixel-corner `(col, row)` -> `(lon, lat)`
    /// around `(LONG_OFF, LAT_OFF, HEIGHT_OFF)` for ground sample distance estimation.
    /// Invertibility is checked with [`InversionPolicy::Absolute`].
    pub fn nominal_tangent_affine(&self) -> Option<Affine2D> {
        self.nominal_tangent_affine_with(InversionPolicy::Absolute)
    }

    /// [`RpcCoeffs::nominal_tangent_affine`] with an explicit [`InversionPolicy`].
    pub fn nominal_tangent_affine_with(&self, policy: InversionPolicy) -> Option<Affine2D> {
        let (samp_q0, dcn_dl, dcn_dp) =
            normalized_origin_jet(&self.samp_num_coeff, &self.samp_den_coeff)?;
        let (line_q0, drn_dl, drn_dp) =
            normalized_origin_jet(&self.line_num_coeff, &self.line_den_coeff)?;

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

        let samp0 = self.samp_off + self.samp_scale * samp_q0;
        let line0 = self.line_off + self.line_scale * line_q0;
        let off_shift = if self.pixel_is_area { 0.0 } else { 0.5 };
        let col0 = samp0 + off_shift;
        let row0 = line0 + off_shift;
        let c = self.long_off - a * col0 - b * row0;
        let f = self.lat_off - d * col0 - e * row0;
        let aff = Affine2D { a, b, c, d, e, f };
        if [a, b, c, d, e, f].iter().all(|v| v.is_finite()) && aff.invert_with(policy).is_some() {
            Some(aff)
        } else {
            None
        }
    }

    /// Nominal full-resolution ground sample distance `(rx_deg, ry_deg)` in degrees/pixel.
    pub fn nominal_deg_per_px(&self) -> Option<(f64, f64)> {
        let aff = self.nominal_tangent_affine()?;
        Some((hypot(aff.a, aff.d), hypot(aff.b, aff.e)))
    }
}
