//! Static lookup for datum-shifted projected and geographic EPSG CRSs.
//!
//! Backed by static Rust tables generated offline from PROJ's `proj.db` by
//! `scripts/gen_epsg_table.py` (zero runtime SQLite or C dependencies).
//!
//! The ~135 KB extended tables (`crate::epsg_extended_table`) are compiled only with the
//! default-on `epsg-extended` Cargo feature. Without it every lookup returns `None` / `false`.

use crate::crs::{CrsModel, Projection, build_projected_model_in_crs_units};
use crate::ellipsoid::{Ellipsoid, HelmertTransform};
use crate::epsg::unit_metres;
#[cfg(feature = "epsg-extended")]
use crate::epsg_extended_table::{
    EXTENDED_ELLIPSOIDS, EXTENDED_GCS_TABLE, EXTENDED_HELMERTS, EXTENDED_PARAM_POOL,
    EXTENDED_PROJ_TABLE,
};

/// Empty stand-ins used when the `epsg-extended` feature is disabled, so lookups compile to
/// trivially-`None` searches without pulling in the generated tables.
#[cfg(not(feature = "epsg-extended"))]
mod disabled {
    use super::{ExtendedGcsDef, ExtendedProjDef, HelmertEntry};
    pub(super) static EXTENDED_ELLIPSOIDS: &[(f64, f64)] = &[];
    pub(super) static EXTENDED_PARAM_POOL: &[f64] = &[];
    pub(super) static EXTENDED_HELMERTS: &[HelmertEntry] = &[];
    pub(super) static EXTENDED_GCS_TABLE: &[ExtendedGcsDef] = &[];
    pub(super) static EXTENDED_PROJ_TABLE: &[ExtendedProjDef] = &[];
}
#[cfg(not(feature = "epsg-extended"))]
use disabled::{
    EXTENDED_ELLIPSOIDS, EXTENDED_GCS_TABLE, EXTENDED_HELMERTS, EXTENDED_PARAM_POOL,
    EXTENDED_PROJ_TABLE,
};

/// Sentinel `shift_idx` indicating no Helmert datum shift (WGS84-equivalent datum).
pub(crate) const SHIFT_NONE: u16 = u16::MAX;

/// Projection method tag for [`ExtendedProjDef`] (unified with [`crate::epsg_def::Method`]).
pub(crate) type ExtMethod = crate::epsg_def::Method;

/// Deduplicated 7-parameter Position-Vector Helmert shift (`local -> WGS84`).
#[derive(Debug, Clone, Copy)]
#[repr(C)]
pub(crate) struct HelmertEntry {
    /// EPSG coordinate operation code the parameters were taken from.
    pub(crate) epsg_op: u32,
    /// Indices into `EXTENDED_PARAM_POOL`: `[dx_m, dy_m, dz_m, rx_arcsec, ry_arcsec, rz_arcsec, ds_ppm]`.
    pub(crate) coeff: [u16; 7],
}

/// Compact static entry for a datum-shifted geographic 2D EPSG CRS (8 bytes).
#[derive(Debug, Clone, Copy)]
#[repr(C)]
pub(crate) struct ExtendedGcsDef {
    /// EPSG code of the geographic 2D CRS.
    pub(crate) code: u16,
    /// EPSG code of its geodetic datum (`0` if unknown).
    pub(crate) datum_epsg: u16,
    /// Index into `EXTENDED_ELLIPSOIDS`.
    pub(crate) ell_idx: u16,
    /// Index into `EXTENDED_HELMERTS`, or [`SHIFT_NONE`].
    pub(crate) shift_idx: u16,
}

/// Compact static entry for an extended projected EPSG CRS (24 bytes).
#[derive(Debug, Clone, Copy)]
#[repr(C)]
pub(crate) struct ExtendedProjDef {
    /// EPSG code of the projected CRS.
    pub(crate) code: u16,
    /// EPSG code of its geodetic datum (`0` if unknown).
    pub(crate) datum_epsg: u16,
    /// Index into `EXTENDED_ELLIPSOIDS`.
    pub(crate) ell_idx: u16,
    /// Index into `EXTENDED_HELMERTS`, or [`SHIFT_NONE`] for a WGS84-equivalent datum.
    pub(crate) shift_idx: u16,
    /// Indices into `EXTENDED_PARAM_POOL` for the method's projection parameters
    /// (same slot layout as [`crate::epsg::EpsgDef`]).
    pub(crate) p: [u16; 7],
    /// Projection method.
    pub(crate) method: ExtMethod,
    /// 0 metres, 1 international feet, 2 US survey feet.
    pub(crate) unit: u8,
}

fn expand_helmert(ellip: Ellipsoid, shift_idx: u16) -> HelmertTransform {
    let entry = EXTENDED_HELMERTS[shift_idx as usize];
    let c = entry.coeff;
    HelmertTransform::position_vector(
        ellip,
        [
            EXTENDED_PARAM_POOL[c[0] as usize],
            EXTENDED_PARAM_POOL[c[1] as usize],
            EXTENDED_PARAM_POOL[c[2] as usize],
        ],
        [
            EXTENDED_PARAM_POOL[c[3] as usize],
            EXTENDED_PARAM_POOL[c[4] as usize],
            EXTENDED_PARAM_POOL[c[5] as usize],
        ],
        EXTENDED_PARAM_POOL[c[6] as usize],
    )
}

fn build_projected(def: ExtendedProjDef) -> CrsModel {
    let (a, rf) = EXTENDED_ELLIPSOIDS[def.ell_idx as usize];
    let ellip = Ellipsoid::new(a, rf);
    let unit = unit_metres(def.unit);
    let p: [f64; 7] = std::array::from_fn(|i| EXTENDED_PARAM_POOL[def.p[i] as usize]);

    let inner = CrsModel::new(build_projected_model_in_crs_units(
        def.method, ellip, unit, &p,
    ));

    if def.shift_idx == SHIFT_NONE {
        inner
    } else {
        inner.with_helmert(expand_helmert(ellip, def.shift_idx))
    }
}

/// Look up an extended projected EPSG code, returning `(CrsModel, unit_id)`.
pub(crate) fn lookup_projected(code: u16) -> Option<(CrsModel, u8)> {
    let idx = EXTENDED_PROJ_TABLE
        .binary_search_by_key(&code, |d| d.code)
        .ok()?;
    let def = EXTENDED_PROJ_TABLE[idx];
    Some((build_projected(def), def.unit))
}

fn build_geographic(def: ExtendedGcsDef) -> CrsModel {
    let (a, rf) = EXTENDED_ELLIPSOIDS[def.ell_idx as usize];
    let ellip = Ellipsoid::new(a, rf);
    CrsModel::WGS84.with_helmert(expand_helmert(ellip, def.shift_idx))
}

/// Look up an extended datum-shifted geographic 2D EPSG code.
pub(crate) fn lookup_geographic(code: u16) -> Option<CrsModel> {
    let idx = EXTENDED_GCS_TABLE
        .binary_search_by_key(&code, |d| d.code)
        .ok()?;
    Some(build_geographic(EXTENDED_GCS_TABLE[idx]))
}

/// Every extended projected and geographic EPSG code.
pub(crate) fn codes() -> impl Iterator<Item = u16> {
    EXTENDED_PROJ_TABLE
        .iter()
        .map(|d| d.code)
        .chain(EXTENDED_GCS_TABLE.iter().map(|d| d.code))
}

/// Returns `true` if `code` is an admitted extended geographic 2D EPSG CRS.
#[inline]
#[cfg(all(test, feature = "epsg-extended"))]
pub(crate) fn is_extended_geographic(code: u16) -> bool {
    EXTENDED_GCS_TABLE
        .binary_search_by_key(&code, |d| d.code)
        .is_ok()
}

/// Look up the EPSG geodetic datum code for an extended projected or geographic EPSG code.
pub(crate) fn lookup_datum_epsg(code: u16) -> Option<u16> {
    if let Ok(i) = EXTENDED_PROJ_TABLE.binary_search_by_key(&code, |d| d.code) {
        let d = EXTENDED_PROJ_TABLE[i].datum_epsg;
        return (d != 0).then_some(d);
    }
    if let Ok(i) = EXTENDED_GCS_TABLE.binary_search_by_key(&code, |d| d.code) {
        let d = EXTENDED_GCS_TABLE[i].datum_epsg;
        return (d != 0).then_some(d);
    }
    None
}

/// Look up decoded projection metadata `(method, a, rf, params, unit)` for an extended projected
/// EPSG code, used by WKT parameter validation.
pub(crate) fn lookup_proj_params(code: u16) -> Option<(ExtMethod, f64, f64, [f64; 7], u8)> {
    let idx = EXTENDED_PROJ_TABLE
        .binary_search_by_key(&code, |d| d.code)
        .ok()?;
    let def = EXTENDED_PROJ_TABLE[idx];
    let (a, rf) = EXTENDED_ELLIPSOIDS[def.ell_idx as usize];
    let p = std::array::from_fn(|i| EXTENDED_PARAM_POOL[def.p[i] as usize]);
    Some((def.method, a, rf, p, def.unit))
}

/// Reverse lookup from a [`CrsModel`] to its lowest matching extended EPSG code, if any.
#[cfg(all(test, feature = "epsg-extended"))]
pub(crate) fn reverse_lookup(model: &CrsModel) -> Option<u16> {
    reverse_lookup_parts(model.projection(), model.helmert())
}

/// Reverse lookup from `(projection, helmert)` to its lowest matching extended EPSG code, if any.
pub(crate) fn reverse_lookup_parts(
    proj: &Projection,
    helmert: Option<&HelmertTransform>,
) -> Option<u16> {
    if matches!(proj, Projection::Geographic) {
        let target = helmert?;
        for &def in EXTENDED_GCS_TABLE {
            let (a, rf) = EXTENDED_ELLIPSOIDS[def.ell_idx as usize];
            if &expand_helmert(Ellipsoid::new(a, rf), def.shift_idx) == target {
                return Some(def.code);
            }
        }
        return None;
    }
    let has_shift = helmert.is_some();
    let model_unit = proj.linear_unit().metres();
    for &def in EXTENDED_PROJ_TABLE {
        if has_shift != (def.shift_idx != SHIFT_NONE) {
            continue;
        }
        if !proj_matches_method(proj, def.method) {
            continue;
        }
        if (unit_metres(def.unit) - model_unit).abs() > 1e-12 {
            continue;
        }
        let cand = build_projected(def);
        if cand.projection() == proj && cand.helmert() == helmert {
            return Some(def.code);
        }
    }
    None
}

#[inline]
fn proj_matches_method(proj: &Projection, method: ExtMethod) -> bool {
    matches!(
        (proj, method),
        (Projection::TransverseMercator(_), ExtMethod::Tm)
            | (
                Projection::LambertConformalConic(_),
                ExtMethod::Lcc2sp | ExtMethod::Lcc1sp
            )
            | (Projection::Albers(_), ExtMethod::Albers)
            | (
                Projection::PolarStereographic(_),
                ExtMethod::PolarTs | ExtMethod::PolarK
            )
            | (Projection::Laea(_), ExtMethod::Laea)
            | (Projection::Sinusoidal(_), ExtMethod::Sinusoidal)
            | (Projection::CylindricalEqualArea(_), ExtMethod::Cea)
            | (Projection::EqualEarth(_), ExtMethod::EqualEarth)
            | (
                Projection::HotineObliqueMercator(_),
                ExtMethod::OmercA | ExtMethod::OmercB
            )
            | (
                Projection::Mercator(_),
                ExtMethod::Merc1sp | ExtMethod::Merc2sp
            )
            | (Projection::Equirectangular(_), ExtMethod::Eqc)
            | (Projection::ObliqueStereographic(_), ExtMethod::ObliqueStere)
            | (Projection::SwissObliqueMercator(_), ExtMethod::Somerc)
    )
}

#[cfg(all(test, feature = "epsg-extended"))]
mod tests;
