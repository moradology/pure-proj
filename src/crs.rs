//! [`CrsModel`] (a flat [`Projection`] plus a [`DatumBridge`] to WGS84), EPSG resolution,
//! raster footprint helpers, [`LonDomain`], and [`GeoBounds`].

use std::sync::Arc;

use crate::edge_bounds::{EdgeBoundsAcc, GeoBoundsAcc, PolylineBoundsAcc};
use crate::ellipsoid::{
    AlbersEqualArea, BitEq, CylindricalEqualArea, Ellipsoid, EqualEarth, Equirectangular,
    Geostationary, HelmertTransform, HotineObliqueMercator, HotineObliqueMercatorParams,
    InverseFailure, Krovak, LambertAzimuthalEqualArea, LambertConformalConic, Mercator, Mollweide,
    ObliqueStereographic, PolarStereographic, RotatedPole, Sinusoidal, SwissObliqueMercator,
    TransverseMercator,
};
use crate::epsg_def::{EpsgDef, Method, unit_metres};
use crate::gcp::GcpPoly;
use crate::grids::{DatumCode, ShiftGrid};
use crate::tiles::{
    lonlat_deg_to_mercator, lonlat_deg_to_mercator_checked, mercator_to_lonlat_deg,
    mercator_to_lonlat_rad,
};
use crate::{Affine2D, CrsError, LinearUnit, LonSpan, TransformError, Transformer};

/// Canonical longitude wrapping for a geographic or rotated-pole raster extent.
///
/// Unifies `0..360` wrapping, west-antimeridian negative `[-360..0]` wrapping, and the
/// half-cell antimeridian clamp for pixel-centred global grids (e.g. 0.25° GFS
/// `[-180.125, 179.875]`), so tile, bbox, preview, point, and statistics pipelines share one
/// source of truth. Build one with [`LonDomain::from_bounds`] or [`CrsModel::lon_domain`].
#[derive(Debug, Clone, Copy, Default, PartialEq)]
#[non_exhaustive]
pub enum LonDomain {
    /// No wrapping: non-geographic CRS, degenerate transform, or a regional `[-180, 180]` grid.
    #[default]
    Unwrapped,
    /// A regional `0..360`-style grid: longitudes below `lo` are wrapped by `+360°`.
    #[non_exhaustive]
    WrapBelow {
        /// Western edge of the raster, degrees.
        lo: f64,
    },
    /// A regional west-antimeridian grid (e.g. `[-190, -170]`): longitudes above `hi` are
    /// wrapped by `-360°`.
    #[non_exhaustive]
    WrapAbove {
        /// Eastern edge of the raster, degrees.
        hi: f64,
    },
    /// The raster spans the full globe (within half a pixel): longitudes wrap relative to the
    /// western edge, and pixel-centred antimeridian grids clamp the half-cell overhang.
    #[non_exhaustive]
    Global {
        /// Western edge of the raster, degrees.
        west: f64,
        /// Eastern edge of the raster, degrees.
        east: f64,
        /// Pixel width, degrees.
        px: f64,
    },
}

impl LonDomain {
    /// Derive the domain from a raster's outer longitude bounds `[lo, hi]` (either order) and
    /// pixel `width`.
    pub fn from_bounds(lo: f64, hi: f64, width: u32) -> Self {
        let (lo, hi) = if lo <= hi { (lo, hi) } else { (hi, lo) };
        if !lo.is_finite() || !hi.is_finite() {
            return Self::Unwrapped;
        }
        let px = ((hi - lo) / f64::from(width.max(1))).max(1e-6);
        if hi - lo >= 360.0 - 0.5 * px {
            Self::Global {
                west: lo,
                east: hi,
                px,
            }
        } else if hi > 180.0 + 1e-6 {
            // A regional grid can cross Greenwich as well as the antimeridian.
            // Its eastern edge alone tells us whether negative longitudes need +360.
            Self::WrapBelow { lo }
        } else if lo < -180.0 - 1e-6 {
            Self::WrapAbove { hi }
        } else {
            Self::Unwrapped
        }
    }

    /// Wrap (and, for global grids, half-cell-clamp) `lon` into this raster's longitude domain.
    /// Non-finite inputs are returned unchanged.
    #[inline(always)]
    pub fn wrap(&self, mut lon: f64) -> f64 {
        if !lon.is_finite() {
            return lon;
        }
        match *self {
            Self::Global { west, east, px } => {
                // Clamp only the half-cell between a pixel-centred edge and ±180°.
                // Longitudes beyond the antimeridian belong to the next world copy.
                if lon > east && lon <= 180.0 && 180.0 - east <= 0.5 * px {
                    return east - 1e-9;
                }
                if lon < west && lon >= -180.0 && west + 180.0 <= 0.5 * px {
                    return west + 1e-9;
                }
                if lon < west || lon >= east {
                    lon = (west + (lon - west).rem_euclid(360.0)).min(east - 1e-9);
                }
            }
            Self::WrapBelow { lo } if lon < lo => lon += 360.0,
            Self::WrapAbove { hi } if lon > hi => lon -= 360.0,
            _ => {}
        }
        lon
    }

    /// The western edge below which longitudes wrap by `+360°`, for `0..360`-style rasters
    /// (regional or global).
    #[inline]
    pub fn wrap_below(&self) -> Option<f64> {
        match *self {
            Self::WrapBelow { lo } => Some(lo),
            Self::Global { west, east, px } if west >= -px && east > 180.0 + 1e-6 => Some(west),
            _ => None,
        }
    }

    /// The eastern edge above which longitudes wrap by `-360°`, for `[-360..0]`-style rasters
    /// (regional or global).
    #[inline]
    pub fn wrap_above(&self) -> Option<f64> {
        match *self {
            Self::WrapAbove { hi } => Some(hi),
            Self::Global { west, east, px } if west < -180.0 - 1e-6 && east <= px => Some(east),
            _ => None,
        }
    }

    /// `(west, east, pixel_width)` of a full-globe raster.
    #[inline]
    pub fn global_extent(&self) -> Option<(f64, f64, f64)> {
        match *self {
            Self::Global { west, east, px } => Some((west, east, px)),
            _ => None,
        }
    }

    /// Whether the raster uses `0..360` longitudes (including pixel-centred NOAA GFS / ECMWF
    /// ERA5 grids with a `-dx/2` western overhang).
    #[inline]
    pub fn is_0_360(&self) -> bool {
        self.wrap_below().is_some()
    }

    /// Whether the raster spans the full globe.
    #[inline]
    pub fn is_global(&self) -> bool {
        matches!(self, Self::Global { .. })
    }
}

/// A WGS84 geographic footprint: an eastward longitude arc plus a latitude range, in degrees.
///
/// Because the longitude part is a [`LonSpan`] (west edge plus width), an antimeridian-crossing
/// footprint can never come out inverted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeoBounds {
    /// Longitude extent.
    pub lon: LonSpan,
    /// Southern latitude, degrees.
    pub south: f64,
    /// Northern latitude, degrees.
    pub north: f64,
}

impl GeoBounds {
    /// The whole Web Mercator world: all longitudes, `±85.05112878°`.
    pub const WEB_MERCATOR_WORLD: Self = Self {
        lon: LonSpan::GLOBE,
        south: -85.051_128_78,
        north: 85.051_128_78,
    };
    /// The whole globe.
    pub const WORLD: Self = Self {
        lon: LonSpan::GLOBE,
        south: -90.0,
        north: 90.0,
    };

    /// Build from west/east longitudes (see [`LonSpan::from_west_east`]) and a latitude range.
    /// `None` if any value is non-finite.
    pub fn from_west_east(west: f64, south: f64, east: f64, north: f64) -> Option<Self> {
        let lon = LonSpan::from_west_east(west, east)?;
        (south.is_finite() && north.is_finite()).then_some(Self {
            lon,
            south: south.min(north),
            north: north.max(south),
        })
    }

    /// Western edge in `[-180, 180)`.
    #[inline]
    pub fn west(&self) -> f64 {
        self.lon.west()
    }

    /// Eastern edge in `[-180, 180]`; less than [`Self::west`] when crossing the antimeridian.
    #[inline]
    pub fn east(&self) -> f64 {
        self.lon.east()
    }

    /// Whether the longitude arc crosses the `±180°` seam.
    #[inline]
    pub fn crosses_antimeridian(&self) -> bool {
        self.lon.parts().nth(1).is_some()
    }

    /// Planar [`Bounds`](crate::Bounds) `[west, south, west + width, north]`; `max_x` may exceed `180°` when the
    /// footprint crosses the antimeridian, but `min_x <= max_x` always holds.
    #[inline]
    pub fn to_unwrapped_bounds(&self) -> crate::Bounds {
        let west = self.lon.west();
        crate::Bounds::new(west, self.south, west + self.lon.width(), self.north)
    }

    fn from_acc(acc: &EdgeBoundsAcc) -> Option<Self> {
        Self::from_west_east(acc.min_x, acc.min_y, acc.max_x, acc.max_y)
    }
}

/// The map projection of a [`CrsModel`], on its own datum. Never nests.
///
/// Projected coordinates are in the CRS's linear unit; geographic and rotated-pole
/// coordinates are in degrees.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Projection {
    /// Geographic longitude/latitude in degrees.
    Geographic,
    /// Spherical Web Mercator (`EPSG:3857`), in metres.
    WebMercator,
    /// WGS84 ellipsoidal World Mercator (`EPSG:3395`), in metres.
    WorldMercator,
    /// Transverse Mercator (including UTM).
    TransverseMercator(TransverseMercator),
    /// Albers Equal Area Conic.
    Albers(AlbersEqualArea),
    /// Lambert Conformal Conic (1SP or 2SP).
    LambertConformalConic(LambertConformalConic),
    /// Polar Stereographic (variant A or B).
    PolarStereographic(PolarStereographic),
    /// Lambert Azimuthal Equal Area.
    Laea(LambertAzimuthalEqualArea),
    /// Sinusoidal.
    Sinusoidal(Sinusoidal),
    /// Lambert Cylindrical Equal Area.
    CylindricalEqualArea(CylindricalEqualArea),
    /// Equal Earth.
    EqualEarth(EqualEarth),
    /// Mollweide.
    Mollweide(Mollweide),
    /// Equidistant Cylindrical / Plate Carrée.
    Equirectangular(Equirectangular),
    /// Ellipsoidal Mercator (variant A or B).
    Mercator(Mercator),
    /// Oblique Stereographic (EPSG method 9809).
    ObliqueStereographic(ObliqueStereographic),
    /// Swiss Oblique Mercator (EPSG method 9815).
    SwissObliqueMercator(SwissObliqueMercator),
    /// Geostationary satellite view.
    Geostationary(Geostationary),
    /// Hotine Oblique Mercator (variant A or B).
    HotineObliqueMercator(HotineObliqueMercator),
    /// Rotated-pole geographic grid (e.g. CF `rotated_latitude_longitude`), in degrees.
    RotatedPole(RotatedPole),
    /// Krovak (EPSG method 9819), e.g. S-JTSK.
    Krovak(Krovak),
}

/// Match every radian-kernel [`Projection`] variant with one arm, plus explicit arms for the
/// rest.
macro_rules! match_proj_rad {
    ($self:expr, $p:ident => $rad_arm:expr, { $($non_rad:tt)* }) => {
        match $self {
            $($non_rad)*
            Projection::TransverseMercator($p) => $rad_arm,
            Projection::Albers($p) => $rad_arm,
            Projection::LambertConformalConic($p) => $rad_arm,
            Projection::PolarStereographic($p) => $rad_arm,
            Projection::Laea($p) => $rad_arm,
            Projection::Sinusoidal($p) => $rad_arm,
            Projection::CylindricalEqualArea($p) => $rad_arm,
            Projection::EqualEarth($p) => $rad_arm,
            Projection::Mollweide($p) => $rad_arm,
            Projection::Equirectangular($p) => $rad_arm,
            Projection::Mercator($p) => $rad_arm,
            Projection::ObliqueStereographic($p) => $rad_arm,
            Projection::SwissObliqueMercator($p) => $rad_arm,
            Projection::Geostationary($p) => $rad_arm,
            Projection::HotineObliqueMercator($p) => $rad_arm,
            Projection::RotatedPole($p) => $rad_arm,
            Projection::Krovak($p) => $rad_arm,
        }
    };
}

/// Apply `$body` to every projection struct that carries a linear unit and false origin.
macro_rules! match_proj_linear {
    ($self:expr, $p:ident => $body:expr, { $($other:tt)* }) => {
        match $self {
            $($other)*
            Projection::TransverseMercator($p) => $body,
            Projection::Albers($p) => $body,
            Projection::LambertConformalConic($p) => $body,
            Projection::PolarStereographic($p) => $body,
            Projection::Laea($p) => $body,
            Projection::Sinusoidal($p) => $body,
            Projection::CylindricalEqualArea($p) => $body,
            Projection::EqualEarth($p) => $body,
            Projection::Mollweide($p) => $body,
            Projection::Equirectangular($p) => $body,
            Projection::Mercator($p) => $body,
            Projection::ObliqueStereographic($p) => $body,
            Projection::SwissObliqueMercator($p) => $body,
            Projection::Geostationary($p) => $body,
            Projection::HotineObliqueMercator($p) => $body,
            Projection::Krovak($p) => $body,
        }
    };
}

impl Projection {
    /// Projected pole (x, y) and central meridian (radians) for circular polar parallels.
    pub(crate) fn polar_origin(&self) -> Option<(f64, f64, f64)> {
        match self {
            Self::PolarStereographic(p) => Some((p.false_easting(), p.false_northing(), p.lon0)),
            Self::Laea(p) if p.pole != 0 => Some((p.false_easting(), p.false_northing(), p.lon0)),
            _ => None,
        }
    }

    /// Whether coordinates are geographic longitude/latitude degrees.
    #[inline]
    pub fn is_geographic(&self) -> bool {
        matches!(self, Self::Geographic)
    }

    /// Metres per projected coordinate unit ([`LinearUnit::METRE`] for geographic and
    /// rotated-pole projections).
    #[inline]
    pub fn linear_unit(&self) -> LinearUnit {
        match_proj_linear!(self, p => LinearUnit::new(p.unit).unwrap_or(LinearUnit::METRE), {
            Self::Geographic | Self::WebMercator | Self::WorldMercator | Self::RotatedPole(_) => {
                LinearUnit::METRE
            }
        })
    }

    /// Rescale to `unit`, converting false easting/northing proportionally.
    fn with_linear_unit(self, unit: LinearUnit) -> Self {
        let new_unit = unit.metres();
        let scale = |fe: &mut f64, fn_: &mut f64, old_unit: &mut f64| {
            let ratio = *old_unit / new_unit;
            *fe *= ratio;
            *fn_ *= ratio;
            *old_unit = new_unit;
        };
        let metre = new_unit == LinearUnit::METRE.metres();
        match self {
            Self::WebMercator if !metre => {
                let mut m = Mercator::new_1sp(Ellipsoid::sphere(6_378_137.0), 0.0, 1.0, 0.0, 0.0);
                m.unit = new_unit;
                Self::Mercator(m)
            }
            Self::WorldMercator if !metre => {
                let mut m = Mercator::new_1sp(Ellipsoid::WGS84, 0.0, 1.0, 0.0, 0.0);
                m.unit = new_unit;
                Self::Mercator(m)
            }
            Self::Geographic | Self::WebMercator | Self::WorldMercator | Self::RotatedPole(_) => {
                self
            }
            mut other => {
                match_proj_linear!(&mut other, p => scale(&mut p.false_easting, &mut p.false_northing, &mut p.unit), {
                    Self::Geographic | Self::WebMercator | Self::WorldMercator | Self::RotatedPole(_) => {}
                });
                other
            }
        }
    }

    /// WGS84-or-local-datum `(lon_deg, lat_deg)` to projected `(x, y)`. Web Mercator clamps
    /// latitude to the tile-matrix limit; other projections return NaN outside their domain.
    #[inline(always)]
    pub(crate) fn forward_deg(&self, lon_deg: f64, lat_deg: f64) -> (f64, f64) {
        match self {
            Self::WebMercator => lonlat_deg_to_mercator(lon_deg, lat_deg),
            Self::WorldMercator => world_mercator_forward(lon_deg, lat_deg),
            Self::Geographic => (lon_deg, lat_deg),
            _ => self.forward_deg_rad_kernel(lon_deg, lat_deg),
        }
    }

    #[cfg_attr(target_arch = "wasm32", inline(never))]
    #[cfg_attr(not(target_arch = "wasm32"), inline(always))]
    fn forward_deg_rad_kernel(&self, lon_deg: f64, lat_deg: f64) -> (f64, f64) {
        match_proj_rad!(self, p => p.forward(lon_deg.to_radians(), lat_deg.to_radians()), {
            Self::WebMercator | Self::WorldMercator | Self::Geographic => {
                unreachable!("handled by forward_deg")
            }
        })
    }

    /// Web Mercator metres to projected `(x, y)` on a WGS84-datum projection.
    #[inline(always)]
    pub(crate) fn forward_from_3857(&self, mx: f64, my: f64) -> (f64, f64) {
        match self {
            Self::WebMercator => (mx, my),
            Self::WorldMercator => {
                let (lon, lat) = mercator_to_lonlat_deg(mx, my);
                world_mercator_forward(lon, lat)
            }
            Self::Geographic => mercator_to_lonlat_deg(mx, my),
            _ => self.forward_from_3857_kernel(mx, my),
        }
    }

    #[cfg_attr(target_arch = "wasm32", inline(never))]
    #[cfg_attr(not(target_arch = "wasm32"), inline(always))]
    fn forward_from_3857_kernel(&self, mx: f64, my: f64) -> (f64, f64) {
        match_proj_rad!(self, p => {
            let (lon, lat) = mercator_to_lonlat_rad(mx, my);
            p.forward(lon, lat)
        }, {
            Self::WebMercator | Self::WorldMercator | Self::Geographic => {
                unreachable!("handled by forward_from_3857")
            }
        })
    }

    /// Projected `(x, y)` to datum `(lon_deg, lat_deg)`, without longitude normalisation.
    #[inline]
    pub(crate) fn inverse_deg(&self, x: f64, y: f64) -> (f64, f64) {
        match_proj_rad!(self, p => {
            let (lon, lat) = p.inverse(x, y);
            (lon.to_degrees(), lat.to_degrees())
        }, {
            Self::WebMercator => mercator_to_lonlat_deg(x, y),
            Self::WorldMercator => world_mercator_inverse(x, y).unwrap_or((f64::NAN, f64::NAN)),
            Self::Geographic => (x, y),
        })
    }

    /// Checked [`Self::inverse_deg`] that distinguishes non-convergence from domain failures.
    #[inline]
    pub(crate) fn try_inverse_deg(&self, x: f64, y: f64) -> Result<(f64, f64), TransformError> {
        let failure = |e: InverseFailure| match e {
            InverseFailure::NotConverged => TransformError::NotConverged,
            InverseFailure::Domain => TransformError::InverseNotFinite,
        };
        let (lon, lat) = match self {
            Self::WorldMercator => world_mercator_inverse(x, y).map_err(failure)?,
            Self::EqualEarth(p) => {
                let (lon, lat) = p.try_inverse(x, y).map_err(failure)?;
                (lon.to_degrees(), lat.to_degrees())
            }
            other => other.inverse_deg(x, y),
        };
        if lon.is_finite() && lat.is_finite() {
            Ok((lon, lat))
        } else {
            Err(TransformError::InverseNotFinite)
        }
    }

    /// Checked forward projection. Web Mercator evaluates the unclamped spherical formula on
    /// `(-90°, +90°)`, rejecting the poles; World Mercator is likewise unclamped.
    #[inline]
    pub(crate) fn forward_deg_checked(&self, lon_deg: f64, lat_deg: f64) -> Option<(f64, f64)> {
        if !lon_deg.is_finite() || !lat_deg.is_finite() || !(-90.0..=90.0).contains(&lat_deg) {
            return None;
        }
        let (x, y) = match self {
            Self::WebMercator => return lonlat_deg_to_mercator_checked(lon_deg, lat_deg),
            Self::WorldMercator => {
                Mercator::WORLD_MERCATOR.forward(lon_deg.to_radians(), lat_deg.to_radians())
            }
            other => other.forward_deg(lon_deg, lat_deg),
        };
        (x.is_finite() && y.is_finite()).then_some((x, y))
    }
}

impl BitEq for Projection {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        match self {
            Self::Geographic => matches!(other, Self::Geographic),
            Self::WebMercator => matches!(other, Self::WebMercator),
            Self::WorldMercator => matches!(other, Self::WorldMercator),
            Self::TransverseMercator(a) => {
                matches!(other, Self::TransverseMercator(b) if a.bit_eq(b))
            }
            Self::Albers(a) => matches!(other, Self::Albers(b) if a.bit_eq(b)),
            Self::LambertConformalConic(a) => {
                matches!(other, Self::LambertConformalConic(b) if a.bit_eq(b))
            }
            Self::PolarStereographic(a) => {
                matches!(other, Self::PolarStereographic(b) if a.bit_eq(b))
            }
            Self::Laea(a) => matches!(other, Self::Laea(b) if a.bit_eq(b)),
            Self::Sinusoidal(a) => matches!(other, Self::Sinusoidal(b) if a.bit_eq(b)),
            Self::CylindricalEqualArea(a) => {
                matches!(other, Self::CylindricalEqualArea(b) if a.bit_eq(b))
            }
            Self::EqualEarth(a) => matches!(other, Self::EqualEarth(b) if a.bit_eq(b)),
            Self::Mollweide(a) => matches!(other, Self::Mollweide(b) if a.bit_eq(b)),
            Self::Equirectangular(a) => matches!(other, Self::Equirectangular(b) if a.bit_eq(b)),
            Self::Mercator(a) => matches!(other, Self::Mercator(b) if a.bit_eq(b)),
            Self::ObliqueStereographic(a) => {
                matches!(other, Self::ObliqueStereographic(b) if a.bit_eq(b))
            }
            Self::SwissObliqueMercator(a) => {
                matches!(other, Self::SwissObliqueMercator(b) if a.bit_eq(b))
            }
            Self::Geostationary(a) => matches!(other, Self::Geostationary(b) if a.bit_eq(b)),
            Self::HotineObliqueMercator(a) => {
                matches!(other, Self::HotineObliqueMercator(b) if a.bit_eq(b))
            }
            Self::RotatedPole(a) => matches!(other, Self::RotatedPole(b) if a.bit_eq(b)),
            Self::Krovak(a) => matches!(other, Self::Krovak(b) if a.bit_eq(b)),
        }
    }
}

/// How a [`CrsModel`]'s datum is bridged to WGS84.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DatumBridge {
    /// The datum is WGS84 or agrees with it to about two metres; no shift is applied.
    Wgs84,
    /// A 7-parameter Helmert shift from the source datum to WGS84.
    Helmert(HelmertTransform),
    /// A horizontal shift grid from the source datum to WGS84, with a policy for points the
    /// grid does not cover.
    Grid {
        /// The shift grid.
        grid: Arc<ShiftGrid>,
        /// What to do outside the grid (or in its holes).
        outside: GridFallback,
    },
}

/// What a [`DatumBridge::Grid`] does for points its grid does not cover.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum GridFallback {
    /// No position: raw transforms return NaN and checked transforms
    /// [`TransformError::OutsideShiftGrid`].
    Fail,
    /// Apply no shift (treat the datum as WGS84 there).
    Identity,
    /// Apply this Helmert shift instead.
    Helmert(HelmertTransform),
}

impl DatumBridge {
    /// Whether no datum shift is applied.
    #[inline]
    pub fn is_wgs84(&self) -> bool {
        matches!(self, Self::Wgs84)
    }

    /// The Helmert shift in effect: the bridge itself or a grid's Helmert fallback.
    #[inline]
    pub fn helmert(&self) -> Option<&HelmertTransform> {
        match self {
            Self::Helmert(h)
            | Self::Grid {
                outside: GridFallback::Helmert(h),
                ..
            } => Some(h),
            _ => None,
        }
    }

    /// The attached shift grid, if any.
    #[inline]
    pub fn shift_grid(&self) -> Option<&Arc<ShiftGrid>> {
        match self {
            Self::Grid { grid, .. } => Some(grid),
            _ => None,
        }
    }

    #[inline]
    fn to_wgs84(&self, lon: f64, lat: f64) -> (f64, f64) {
        self.try_to_wgs84(lon, lat).unwrap_or((f64::NAN, f64::NAN))
    }

    #[inline]
    fn wgs84_to_local(&self, lon: f64, lat: f64) -> (f64, f64) {
        self.try_wgs84_to_local(lon, lat)
            .unwrap_or((f64::NAN, f64::NAN))
    }

    #[inline]
    pub(crate) fn try_to_wgs84(&self, lon: f64, lat: f64) -> Result<(f64, f64), TransformError> {
        match self {
            Self::Wgs84 => Ok((lon, lat)),
            Self::Helmert(h) => helmert_checked(h.datum_to_wgs84_deg(lon, lat), lon, lat),
            Self::Grid { grid, outside } => match grid.forward(lon, lat) {
                Some(p) => Ok(p),
                None => match outside {
                    GridFallback::Fail => Err(TransformError::OutsideShiftGrid),
                    GridFallback::Identity => Ok((lon, lat)),
                    GridFallback::Helmert(h) => {
                        helmert_checked(h.datum_to_wgs84_deg(lon, lat), lon, lat)
                    }
                },
            },
        }
    }

    #[inline]
    pub(crate) fn try_wgs84_to_local(
        &self,
        lon: f64,
        lat: f64,
    ) -> Result<(f64, f64), TransformError> {
        match self {
            Self::Wgs84 => Ok((lon, lat)),
            Self::Helmert(h) => helmert_checked(h.wgs84_to_datum_deg(lon, lat), lon, lat),
            Self::Grid { grid, outside } => match grid.inverse(lon, lat) {
                Some(p) => Ok(p),
                None => match outside {
                    GridFallback::Fail => Err(TransformError::OutsideShiftGrid),
                    GridFallback::Identity => Ok((lon, lat)),
                    GridFallback::Helmert(h) => {
                        helmert_checked(h.wgs84_to_datum_deg(lon, lat), lon, lat)
                    }
                },
            },
        }
    }
}

impl BitEq for GridFallback {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        match self {
            Self::Fail => matches!(other, Self::Fail),
            Self::Identity => matches!(other, Self::Identity),
            Self::Helmert(a) => matches!(other, Self::Helmert(b) if a.bit_eq(b)),
        }
    }
}

impl BitEq for DatumBridge {
    #[inline]
    fn bit_eq(&self, other: &Self) -> bool {
        match self {
            Self::Wgs84 => matches!(other, Self::Wgs84),
            Self::Helmert(a) => matches!(other, Self::Helmert(b) if a.bit_eq(b)),
            Self::Grid { grid, outside } => matches!(
                other,
                Self::Grid {
                    grid: o_grid,
                    outside: o_outside,
                } if Arc::ptr_eq(grid, o_grid) && outside.bit_eq(o_outside)
            ),
        }
    }
}

/// A Helmert shift of finite input is NaN only when its geodetic iteration did not converge.
#[inline]
fn helmert_checked(out: (f64, f64), lon: f64, lat: f64) -> Result<(f64, f64), TransformError> {
    if out.0.is_finite() && out.1.is_finite() {
        Ok(out)
    } else if lon.is_finite() && lat.is_finite() {
        Err(TransformError::NotConverged)
    } else {
        Err(TransformError::NonFiniteInput)
    }
}

/// A closed-form coordinate reference system: a flat [`Projection`] on its own datum, plus a
/// [`DatumBridge`] to WGS84.
///
/// All public coordinates are `(x, y)` / `(lon, lat)` order, with angles in degrees.
#[derive(Debug, Clone, PartialEq)]
pub struct CrsModel {
    proj: Projection,
    datum: DatumBridge,
    /// Source EPSG code for non-WGS84 geographic CRSs in `WGS84_LIKE_GCS` (e.g. NAD83 `4269`,
    /// GDA94 `4283`, GDA2020 `7844`) so their datum identity survives the zero-shift WGS84
    /// approximation fast path. `None` for WGS84 (`4326`/`4979`) and all other CRSs.
    source_gcs: Option<u16>,
}

#[inline]
fn shifted(proj: Projection, helmert: HelmertTransform) -> CrsModel {
    CrsModel::new(proj).with_helmert(helmert)
}

/// Normalise a finite longitude into `[-180, 180]`.
#[inline]
pub(crate) fn normalize_lon(lon: f64) -> f64 {
    if lon.is_finite() && !(-180.0..=180.0).contains(&lon) {
        // Reduce first: adding 180° can round away entirely for large longitudes.
        let wrapped = lon.rem_euclid(360.0);
        if wrapped >= 180.0 {
            wrapped - 360.0
        } else {
            wrapped
        }
    } else {
        lon
    }
}

/// Geographic poles contained in a raster footprint.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Poles {
    /// The raster contains the North Pole.
    pub north: bool,
    /// The raster contains the South Pole.
    pub south: bool,
}

impl CrsModel {
    /// WGS84 geographic longitude/latitude in degrees (`EPSG:4326`).
    pub const WGS84: Self = Self::new(Projection::Geographic);
    /// Spherical Web Mercator (`EPSG:3857`), in metres.
    pub const WEB_MERCATOR: Self = Self::new(Projection::WebMercator);
    /// WGS84 ellipsoidal World Mercator (`EPSG:3395`), in metres.
    pub const WORLD_MERCATOR: Self = Self::new(Projection::WorldMercator);

    /// A CRS on WGS84 (or a datum within about two metres of it) using `proj`.
    #[inline]
    pub const fn new(proj: Projection) -> Self {
        Self {
            proj,
            datum: DatumBridge::Wgs84,
            source_gcs: None,
        }
    }

    /// Geographic CRS in `WGS84_LIKE_GCS` using the zero-shift WGS84 approximation while
    /// retaining its source EPSG/datum identity for [`Self::epsg`], [`Self::datum_code`], and
    /// [`Self::with_shift_grid`].
    #[inline]
    pub(crate) const fn wgs84_like_geographic(code: u16) -> Self {
        Self {
            proj: Projection::Geographic,
            datum: DatumBridge::Wgs84,
            source_gcs: if matches!(code, 4326 | 4979) {
                None
            } else {
                Some(code)
            },
        }
    }

    /// Whether two CRS models share the same datum bridge (so transforming between them skips the
    /// 2D WGS84 pivot).
    #[inline]
    pub(crate) fn same_datum_as(&self, other: &Self) -> bool {
        self.datum == other.datum
    }

    /// Whether two CRS models perform the exact same coordinate transform (ignoring distinct
    /// source geographic EPSG tags when both use the zero-shift WGS84 approximation).
    #[inline]
    pub(crate) fn same_transform_as(&self, other: &Self) -> bool {
        self.proj == other.proj && self.datum == other.datum
    }

    /// Structural bit-exact equality between two CRS models.
    ///
    /// Unlike [`PartialEq`], this compares every numeric parameter via [`f64::to_bits`]
    /// (distinguishing `-0.0` from `+0.0`), rejects `NaN` (returning `false` if any parameter is
    /// `NaN`), and compares attached shift grids by [`Arc::ptr_eq`] rather than scanning grid
    /// payloads.
    #[inline]
    #[must_use]
    pub fn bit_eq(&self, other: &Self) -> bool {
        let Self {
            proj,
            datum,
            source_gcs,
        } = self;
        let Self {
            proj: o_proj,
            datum: o_datum,
            source_gcs: o_source_gcs,
        } = other;
        proj.bit_eq(o_proj) && datum.bit_eq(o_datum) && source_gcs == o_source_gcs
    }

    /// Bridge this CRS's datum to WGS84 with a Helmert shift, replacing any existing bridge.
    #[must_use]
    pub fn with_helmert(self, helmert: HelmertTransform) -> Self {
        Self {
            proj: self.proj,
            datum: DatumBridge::Helmert(helmert),
            source_gcs: None,
        }
    }

    /// The projection on the source datum.
    #[inline]
    pub fn projection(&self) -> &Projection {
        &self.proj
    }

    /// How the source datum is bridged to WGS84.
    #[inline]
    pub fn datum_bridge(&self) -> &DatumBridge {
        &self.datum
    }

    /// The Helmert shift in effect, if any (see [`DatumBridge::helmert`]).
    #[inline]
    pub fn helmert(&self) -> Option<&HelmertTransform> {
        self.datum.helmert()
    }

    /// The attached horizontal shift grid, if any.
    #[inline]
    pub fn shift_grid(&self) -> Option<&Arc<ShiftGrid>> {
        self.datum.shift_grid()
    }

    /// Whether coordinates are geographic degrees, on any datum (including NAD27 `EPSG:4267`,
    /// OSGB36 `EPSG:4277`, and other shifted geographic CRSs).
    #[inline]
    pub fn is_geographic(&self) -> bool {
        self.proj.is_geographic()
    }

    /// Whether the Y axis is a latitude in degrees (geographic or rotated-pole).
    #[inline]
    pub(crate) fn has_latitude_axis(&self) -> bool {
        self.is_geographic() || matches!(self.proj, Projection::RotatedPole(_))
    }

    /// Whether coordinates are WGS84 degrees needing no datum shift.
    #[inline]
    pub fn is_wgs84_degrees(&self) -> bool {
        self.proj.is_geographic() && self.datum.is_wgs84()
    }

    /// Whether the projection is Web Mercator (`EPSG:3857`), on any datum bridge.
    #[inline]
    pub fn is_web_mercator(&self) -> bool {
        matches!(self.proj, Projection::WebMercator)
    }

    /// Canonical World Mollweide (`ESRI:54009`) on the WGS84 semi-major axis.
    #[inline]
    pub fn world_mollweide() -> Self {
        Self::new(Projection::Mollweide(Mollweide::new(
            Ellipsoid::WGS84,
            0.0,
            0.0,
            0.0,
        )))
    }

    /// The canonical EPSG code of this CRS, if it matches a known definition.
    ///
    /// This can differ from the declared code. Use [Self::from_wkt_with_authority]
    /// or [Self::from_user_str_with_authority] to retain the parser’s authority code.
    ///
    /// Fast-paths `4326`, `3857`, `3395`, and the 120 WGS84 UTM zones, then checks the special
    /// datum-shifted codes and the built-in projected tables. `None` for custom projections.
    pub fn epsg(&self) -> Option<u32> {
        if let Some(code) = self.source_gcs {
            return Some(u32::from(code));
        }
        let helmert = self.datum.helmert();
        let code = match (&self.proj, helmert) {
            (Projection::Geographic, None) => Some(4326),
            (Projection::WebMercator, None) => Some(3857),
            (Projection::WorldMercator, None) => Some(3395),
            (Projection::TransverseMercator(tm), None) => {
                utm_wgs84_epsg(tm).or_else(|| lookup_epsg_table(&self.proj))
            }
            (
                Projection::LambertConformalConic(_)
                | Projection::Albers(_)
                | Projection::PolarStereographic(_)
                | Projection::Laea(_)
                | Projection::Sinusoidal(_)
                | Projection::CylindricalEqualArea(_)
                | Projection::EqualEarth(_)
                | Projection::HotineObliqueMercator(_),
                None,
            ) => lookup_epsg_table(&self.proj),
            (Projection::Equirectangular(_) | Projection::Mercator(_), None) | (_, Some(_)) => {
                lookup_special_epsg(&self.proj, helmert)
                    .or_else(|| crate::epsg_extended::reverse_lookup_parts(&self.proj, helmert))
            }
            (Projection::ObliqueStereographic(_) | Projection::SwissObliqueMercator(_), None) => {
                crate::epsg_extended::reverse_lookup_parts(&self.proj, None)
            }
            _ => None,
        };
        code.map(u32::from)
    }

    /// The EPSG geodetic datum of this CRS, when it can be identified from its EPSG code.
    pub fn datum_code(&self) -> Option<DatumCode> {
        self.epsg().and_then(DatumCode::of_crs_epsg)
    }

    /// Bridge this CRS's datum to WGS84 through `grid`, using `outside` where the grid has no
    /// coverage. Replaces any Helmert shift or previously attached grid; to keep a Helmert shift
    /// as the fallback pass [`GridFallback::Helmert`] (see [`Self::helmert`]).
    ///
    /// # Errors
    ///
    /// [`CrsError::DatumMismatch`] when the CRS's datum is known and differs from the grid's
    /// source datum.
    pub fn with_shift_grid(
        self,
        grid: Arc<ShiftGrid>,
        outside: GridFallback,
    ) -> Result<Self, CrsError> {
        let crs = self.datum_code();
        if let Some(crs_datum) = crs
            && crs_datum != grid.source_datum()
        {
            return Err(CrsError::DatumMismatch {
                grid: grid.source_datum(),
                crs,
            });
        }
        Ok(Self {
            proj: self.proj,
            datum: DatumBridge::Grid { grid, outside },
            source_gcs: self.source_gcs,
        })
    }

    /// This CRS with any shift grid removed: its Helmert fallback becomes the bridge, otherwise
    /// the datum is treated as WGS84.
    #[must_use]
    pub fn without_shift_grid(self) -> Self {
        let datum = match self.datum {
            DatumBridge::Grid {
                outside: GridFallback::Helmert(h),
                ..
            } => DatumBridge::Helmert(h),
            DatumBridge::Grid { .. } => DatumBridge::Wgs84,
            other => other,
        };
        Self {
            proj: self.proj,
            datum,
            source_gcs: self.source_gcs,
        }
    }

    /// Resolve an EPSG code: `4326`, `4979`, `3857`, 270+ WGS84-compatible geographic codes,
    /// 3,240+ projected codes, the special datum-shifted codes (OSGB36, RD New, LV95/LV03,
    /// NAD27, S-JTSK, ...), and (with `epsg-extended`) the Helmert-shifted tables.
    ///
    /// # Errors
    ///
    /// [`CrsError::UnsupportedEpsg`] if the code is not supported.
    pub fn from_epsg(code: u32) -> Result<Self, CrsError> {
        let unsupported = CrsError::UnsupportedEpsg { code };
        if code == 900_913 {
            return Ok(Self::WEB_MERCATOR);
        }
        let Ok(code16) = u16::try_from(code) else {
            return Err(unsupported);
        };
        if matches!(code16, 4326 | 4979) {
            return Ok(Self::WGS84);
        }
        if crate::geotiff::WGS84_LIKE_GCS
            .binary_search(&code16)
            .is_ok()
        {
            return Ok(Self::wgs84_like_geographic(code16));
        }
        if matches!(code16, 3857 | 3785) {
            return Ok(Self::WEB_MERCATOR);
        }
        if code16 == 3395 {
            return Ok(Self::WORLD_MERCATOR);
        }
        if let Some(model) = well_known_special_projected_epsg(code16)
            .or_else(|| well_known_special_geographic_epsg(code16))
        {
            return Ok(model);
        }
        if let Some(def) = crate::epsg::lookup(code16) {
            return Ok(def.to_model());
        }
        if let Some((model, _unit)) = crate::epsg_extended::lookup_projected(code16) {
            return Ok(model);
        }
        if let Some(model) = crate::epsg_extended::lookup_geographic(code16) {
            return Ok(model);
        }
        Err(unsupported)
    }

    /// Metres per projected coordinate unit ([`LinearUnit::METRE`] for geographic CRSs).
    #[inline]
    pub fn linear_unit(&self) -> LinearUnit {
        self.proj.linear_unit()
    }

    /// This CRS rescaled to `unit`, converting false easting/northing proportionally.
    /// Geographic and rotated-pole CRSs are returned unchanged.
    #[must_use]
    pub fn with_linear_unit(self, unit: LinearUnit) -> Self {
        Self {
            proj: self.proj.with_linear_unit(unit),
            datum: self.datum,
            source_gcs: self.source_gcs,
        }
    }

    /// Approximate metadata reconciliation for two declarations of the same dataset's CRS (for
    /// example WKT vs. PROJJSON).
    ///
    /// `true` when equal, or when both are WGS84-datum Geostationary / Mollweide models whose
    /// physical parameters agree within metadata rounding tolerances (1 m on axes, height and
    /// offsets, `1e-3°` on the central meridian, `1e-6` relative on the unit, same sweep axis).
    pub fn compatible_for_metadata(&self, other: &Self) -> bool {
        if self == other {
            return true;
        }
        if !self.datum.is_wgs84() || !other.datum.is_wgs84() {
            return false;
        }
        let ang_close = |r1: f64, r2: f64| {
            let mut d = (r1.to_degrees() - r2.to_degrees()) % 360.0;
            if d > 180.0 {
                d -= 360.0;
            } else if d < -180.0 {
                d += 360.0;
            }
            d.abs() <= 1e-3
        };
        match (&self.proj, &other.proj) {
            (Projection::Geostationary(ga), Projection::Geostationary(gb)) => {
                ga.sweep == gb.sweep
                    && (ga.h - gb.h).abs() <= 1.0
                    && (ga.a - gb.a).abs() <= 1.0
                    && (ga.b - gb.b).abs() <= 1.0
                    && ang_close(ga.lon0, gb.lon0)
                    && (ga.false_easting * ga.unit - gb.false_easting * gb.unit).abs() <= 1.0
                    && (ga.false_northing * ga.unit - gb.false_northing * gb.unit).abs() <= 1.0
                    && (ga.unit - gb.unit).abs() / ga.unit.max(gb.unit) <= 1e-6
            }
            (Projection::Mollweide(ma), Projection::Mollweide(mb)) => {
                (ma.a - mb.a).abs() <= 1.0
                    && ang_close(ma.lon0, mb.lon0)
                    && (ma.false_easting * ma.unit - mb.false_easting * mb.unit).abs() <= 1.0
                    && (ma.false_northing * ma.unit - mb.false_northing * mb.unit).abs() <= 1.0
                    && (ma.unit - mb.unit).abs() / ma.unit.max(mb.unit) <= 1e-6
            }
            _ => false,
        }
    }

    /// A [`Transformer`] from this CRS into `dst`.
    #[inline]
    pub fn transformer_to<'a>(
        &'a self,
        dst: &'a CrsModel,
    ) -> Transformer<&'a CrsModel, &'a CrsModel> {
        Transformer::new(self, dst)
    }

    /// Raw forward map from WGS84 `(lon_deg, lat_deg)` into this CRS's `(x, y)`.
    ///
    /// Hot-path API: failures come back as NaN.
    ///
    /// **Web Mercator clamping:** for `EPSG:3857`, this method silently clamps latitude to
    /// `±WEB_MERCATOR_MAX_LAT` (`±85.05112878°`) for tile-matrix use. By contrast,
    /// [`Self::transformer_to`] / [`Transformer::point`] does **not** clamp and projects the full
    /// open interval `(-90°, +90°)` (returning [`TransformError::OutsideDestinationDomain`] at
    /// `±90°`).
    // On wasm32 every caller shares one out-of-line copy, which keeps binaries small; the
    // projection kernels are already out of line there. Native inlining is unchanged.
    #[cfg_attr(not(target_arch = "wasm32"), inline(always))]
    pub fn from_lonlat_deg_raw(&self, lon_deg: f64, lat_deg: f64) -> (f64, f64) {
        match &self.datum {
            DatumBridge::Wgs84 => self.proj.forward_deg(lon_deg, lat_deg),
            bridge => {
                let (dlon, dlat) = bridge.wgs84_to_local(lon_deg, lat_deg);
                self.proj.forward_deg(dlon, dlat)
            }
        }
    }

    /// Raw inverse map from this CRS's `(x, y)` to WGS84 `(lon_deg, lat_deg)`, with longitude
    /// normalised into `[-180, 180]`. Failures come back as NaN.
    // Not `#[inline]` on wasm32: each calling crate would get its own copy of the whole
    // inverse projection dispatch. Native inlining is unchanged.
    #[cfg_attr(not(target_arch = "wasm32"), inline)]
    pub fn to_lonlat_deg_raw(&self, x: f64, y: f64) -> (f64, f64) {
        let (lon, lat) = self.proj.inverse_deg(x, y);
        let (lon, lat) = match &self.datum {
            DatumBridge::Wgs84 => (lon, lat),
            bridge => bridge.to_wgs84(normalize_lon(lon), lat),
        };
        (normalize_lon(lon), lat)
    }

    /// Web Mercator metres to this CRS (raw, NaN on failure).
    #[inline(always)]
    pub(crate) fn project_from_3857(&self, mx: f64, my: f64) -> (f64, f64) {
        match &self.datum {
            DatumBridge::Wgs84 => self.proj.forward_from_3857(mx, my),
            _ => {
                let (lon, lat) = mercator_to_lonlat_deg(mx, my);
                self.from_lonlat_deg_raw(lon, lat)
            }
        }
    }

    /// Checked inverse to local-datum degrees (skipping the datum bridge to WGS84).
    #[inline]
    pub(crate) fn to_local_lonlat_deg_checked(
        &self,
        x: f64,
        y: f64,
    ) -> Result<(f64, f64), TransformError> {
        let (lon, lat) = self.proj.try_inverse_deg(x, y)?;
        if lon.is_finite() && lat.is_finite() {
            Ok((normalize_lon(lon), lat))
        } else {
            Err(TransformError::InverseNotFinite)
        }
    }

    /// Checked forward from local-datum degrees (skipping the datum bridge from WGS84).
    #[inline]
    pub(crate) fn local_lonlat_deg_to_crs_checked(
        &self,
        lon_deg: f64,
        lat_deg: f64,
    ) -> Result<(f64, f64), TransformError> {
        if !lon_deg.is_finite() || !lat_deg.is_finite() || !(-90.0..=90.0).contains(&lat_deg) {
            return Err(TransformError::OutsideDestinationDomain);
        }
        self.proj
            .forward_deg_checked(lon_deg, lat_deg)
            .ok_or(TransformError::OutsideDestinationDomain)
    }

    /// Checked inverse to WGS84 degrees.
    #[inline]
    pub(crate) fn to_lonlat_deg_checked(
        &self,
        x: f64,
        y: f64,
    ) -> Result<(f64, f64), TransformError> {
        let (lon, lat) = self.proj.try_inverse_deg(x, y)?;
        let (lon, lat) = self.datum.try_to_wgs84(normalize_lon(lon), lat)?;
        if lon.is_finite() && lat.is_finite() {
            Ok((normalize_lon(lon), lat))
        } else {
            Err(TransformError::InverseNotFinite)
        }
    }

    /// Checked forward from WGS84 degrees.
    #[inline]
    pub(crate) fn lonlat_deg_to_crs_checked(
        &self,
        lon_deg: f64,
        lat_deg: f64,
    ) -> Result<(f64, f64), TransformError> {
        if !lon_deg.is_finite() || !lat_deg.is_finite() || !(-90.0..=90.0).contains(&lat_deg) {
            return Err(TransformError::OutsideDestinationDomain);
        }
        let (lon, lat) = self.datum.try_wgs84_to_local(lon_deg, lat_deg)?;
        self.proj
            .forward_deg_checked(lon, lat)
            .ok_or(TransformError::OutsideDestinationDomain)
    }

    /// Metres per pixel as the shorter WGS84 geodesic from a sample to its one-pixel neighbours
    /// along each grid axis (all three points in this CRS), or `None` if any point fails to
    /// project to valid WGS84 coordinates.
    pub fn ground_resolution_m(
        &self,
        (sx0, sy0): (f64, f64),
        (sxx, syx): (f64, f64),
        (sxy, syy): (f64, f64),
    ) -> Option<f64> {
        let (lo0, la0) = self.to_lonlat_deg_raw(sx0, sy0);
        let (lox, lax) = self.to_lonlat_deg_raw(sxx, syx);
        let (loy, lay) = self.to_lonlat_deg_raw(sxy, syy);
        if ![lo0, la0, lox, lax, loy, lay].iter().all(|v| v.is_finite()) {
            return None;
        }
        let dx_m = crate::geodesic::inverse(lo0, la0, lox, lax).distance_m;
        let dy_m = crate::geodesic::inverse(lo0, la0, loy, lay).distance_m;
        if !dx_m.is_finite() || !dy_m.is_finite() {
            return None;
        }
        Some(dx_m.min(dy_m).max(0.0))
    }

    /// Longitude domain derived from a `pixel_to_crs` affine and raster `width`;
    /// [`LonDomain::Unwrapped`] for non-geographic, non-rotated-pole CRSs.
    #[inline]
    pub fn lon_domain(&self, pixel_to_crs: &Affine2D, width: u32) -> LonDomain {
        if !self.is_geographic() && !matches!(self.proj, Projection::RotatedPole(_)) {
            return LonDomain::Unwrapped;
        }
        let (x0, _) = pixel_to_crs.forward(0.0, 0.0);
        let (x1, _) = pixel_to_crs.forward(f64::from(width), 0.0);
        LonDomain::from_bounds(x0.min(x1), x0.max(x1), width)
    }

    /// [`Self::lon_domain`] from a `crs_to_pixel` affine, without inverting axis-aligned ones.
    #[inline]
    pub fn lon_domain_from_crs_to_pixel(&self, crs_to_pixel: &Affine2D, width: u32) -> LonDomain {
        if !self.is_geographic() && !matches!(self.proj, Projection::RotatedPole(_)) {
            return LonDomain::Unwrapped;
        }
        if crs_to_pixel.is_axis_aligned() {
            if crs_to_pixel.a.abs() <= 1e-18 {
                return LonDomain::Unwrapped;
            }
            let x0 = -crs_to_pixel.c / crs_to_pixel.a;
            let x1 = (f64::from(width) - crs_to_pixel.c) / crs_to_pixel.a;
            LonDomain::from_bounds(x0.min(x1), x0.max(x1), width)
        } else if let Some(pixel_to_crs) = crs_to_pixel.invert() {
            self.lon_domain(&pixel_to_crs, width)
        } else {
            LonDomain::Unwrapped
        }
    }

    /// WGS84 footprint of a `width`×`height` raster, using the nonlinear `gcp_poly` when present
    /// and the affine fast path otherwise.
    pub fn wgs84_bounds(
        &self,
        pixel_to_crs: &Affine2D,
        gcp_poly: Option<&GcpPoly>,
        width: u32,
        height: u32,
    ) -> GeoBounds {
        let Some(poly) = gcp_poly else {
            return self.wgs84_bounds_affine(pixel_to_crs, width, height);
        };
        let mut acc = GeoBoundsAcc::new();
        acc.walk_edges(f64::from(width), f64::from(height), 16, |col, row| {
            let (sx, sy) = poly.pixel_to_crs(col, row);
            Some(self.to_lonlat_deg_raw(sx, sy))
        });
        match acc.finish() {
            Some(b) => b,
            None => self.wgs84_bounds_affine(pixel_to_crs, width, height),
        }
    }

    /// Affine-only fast path of [`Self::wgs84_bounds`] (edge samples plus a pole check).
    ///
    /// Falls back to [`GeoBounds::WORLD`] (`[-180, -90, 180, 90]`, matching
    /// [`crate::sensor::RpcModel::wgs84_bounds`]) if no sampled point projects to finite
    /// WGS84 coordinates.
    #[cfg_attr(target_arch = "wasm32", inline(never))]
    #[cfg_attr(not(target_arch = "wasm32"), inline(always))]
    pub fn wgs84_bounds_affine(
        &self,
        pixel_to_crs: &Affine2D,
        width: u32,
        height: u32,
    ) -> GeoBounds {
        let w = f64::from(width);
        let h = f64::from(height);
        if self.is_wgs84_degrees() {
            let mut acc = EdgeBoundsAcc::new(f64::INFINITY);
            for (col, row) in [(0.0, 0.0), (w, 0.0), (0.0, h), (w, h)] {
                acc.push_point(Some(pixel_to_crs.forward(col, row)));
            }
            let Some(mut out) = GeoBounds::from_acc(&acc) else {
                return GeoBounds::WORLD;
            };
            // Full-period grids publish the whole globe so footprint culling agrees with the
            // wrapped column lookup.
            let domain = self.lon_domain(pixel_to_crs, width);
            if domain.is_global() && acc.max_x - acc.min_x >= 359.0 {
                out.lon = LonSpan::GLOBE;
            }
            return out;
        }
        if pixel_to_crs.is_axis_aligned()
            && matches!(
                self.proj,
                Projection::Geostationary(_) | Projection::Sinusoidal(_) | Projection::Mollweide(_)
            )
        {
            let (x0, y0) = pixel_to_crs.forward(0.0, 0.0);
            let (x1, y1) = pixel_to_crs.forward(w, h);
            return self
                .transformer_to(&Self::WGS84)
                .bounds(crate::Bounds::new(x0, y0, x1, y1))
                .ok()
                .and_then(|b| GeoBounds::from_west_east(b.min_x, b.min_y, b.max_x, b.max_y))
                .unwrap_or(GeoBounds::WORLD);
        }
        let steps = if matches!(self.proj, Projection::Geostationary(_)) {
            32
        } else {
            24
        };

        let domain = self.lon_domain(pixel_to_crs, width);
        let sample_pt = |col: f64, row: f64| -> Option<(f64, f64)> {
            let (sx, sy) = pixel_to_crs.forward(col, row);
            Some(self.to_lonlat_deg_raw(sx, sy))
        };

        let mut acc = GeoBoundsAcc::new();
        acc.walk_edges(w, h, steps, sample_pt);

        if let Some((px, py, _)) = self.proj.polar_origin() {
            // Latitude is monotonic in distance from the projected pole. Its nearest
            // point on a rotated or sheared edge can fall between regular samples.
            let a = pixel_to_crs.forward(0.0, 0.0);
            let b = pixel_to_crs.forward(w, 0.0);
            let c = pixel_to_crs.forward(w, h);
            let d = pixel_to_crs.forward(0.0, h);
            for ((x, y), (x1, y1)) in [(a, b), (b, c), (c, d), (d, a)] {
                let (dx, dy) = (x1 - x, y1 - y);
                let len_sq = dx * dx + dy * dy;
                if len_sq > 0.0 {
                    let t = (((px - x) * dx + (py - y) * dy) / len_sq).clamp(0.0, 1.0);
                    acc.include_lat(self.to_lonlat_deg_raw(x + t * dx, y + t * dy).1);
                }
            }
        }

        // For rotated/sheared lobe-bounded projections, intersect the 4-corner CRS bbox and
        // symmetry axes with the projection footprint and filter samples back to the raster.
        if matches!(
            self.proj,
            Projection::Geostationary(_) | Projection::Sinusoidal(_) | Projection::Mollweide(_)
        ) && let Some(crs_to_pixel) = pixel_to_crs.invert()
        {
            let corners = [
                pixel_to_crs.forward(0.0, 0.0),
                pixel_to_crs.forward(w, 0.0),
                pixel_to_crs.forward(0.0, h),
                pixel_to_crs.forward(w, h),
            ];
            let bx0 = corners.iter().map(|c| c.0).fold(f64::INFINITY, f64::min);
            let bx1 = corners
                .iter()
                .map(|c| c.0)
                .fold(f64::NEG_INFINITY, f64::max);
            let by0 = corners.iter().map(|c| c.1).fold(f64::INFINITY, f64::min);
            let by1 = corners
                .iter()
                .map(|c| c.1)
                .fold(f64::NEG_INFINITY, f64::max);
            self.sample_lobe_bounds(&mut acc, [bx0, by0, bx1, by1], |sx, sy| {
                let (col, row) = crs_to_pixel.forward(sx, sy);
                (col >= -1e-6 && col <= w + 1e-6 && row >= -1e-6 && row <= h + 1e-6)
                    .then(|| self.to_lonlat_deg_raw(sx, sy))
            });
        }

        // A raster enclosing a pole spans all longitudes for polar/azimuthal projections; for
        // cylindrical/pseudocylindrical ones the pole is a line, so only latitude extends.
        let Poles {
            north: north_pole,
            south: south_pole,
        } = self.poles_inside_raster(pixel_to_crs, w, h, true);
        if north_pole || south_pole {
            if !self.has_line_poles() {
                acc.force_globe_lon();
            }
            if north_pole {
                acc.include_lat(90.0);
            }
            if south_pole {
                acc.include_lat(-90.0);
            }
        }

        // Fallback if all border samples fell outside a lobe-bounded projection.
        if !acc.is_valid() {
            for iy in 1..=3 {
                for ix in 1..=3 {
                    acc.push_point(sample_pt(w * f64::from(ix) / 4.0, h * f64::from(iy) / 4.0));
                }
            }
        }
        let Some(mut out) = acc.finish() else {
            return GeoBounds::WORLD;
        };
        if self.is_geographic() && domain.is_global() && out.lon.width() >= 359.0 {
            out.lon = LonSpan::GLOBE;
        }
        out
    }

    /// Whether this projection maps the poles to lines rather than points.
    pub(crate) fn has_line_poles(&self) -> bool {
        matches!(
            self.proj,
            Projection::CylindricalEqualArea(_)
                | Projection::EqualEarth(_)
                | Projection::Equirectangular(_)
        )
    }

    /// For line-pole projections (`CylindricalEqualArea`, `EqualEarth`, `Equirectangular`),
    /// returns `(x_min, x_max, y_pole)` of the horizontal line segment representing the pole at
    /// `pole_lat` (`+90.0` or `-90.0`) in this CRS's native coordinates.
    pub(crate) fn line_pole_segment(&self, pole_lat: f64) -> Option<(f64, f64, f64)> {
        let pole_rad = pole_lat.to_radians();
        let (x_mid, y_pole, x_quarter) = match &self.proj {
            Projection::CylindricalEqualArea(p) => {
                let (xm, yp) = p.forward(p.lon0, pole_rad);
                let (xq, _) = p.forward(p.lon0 + std::f64::consts::FRAC_PI_2, pole_rad);
                (xm, yp, xq)
            }
            Projection::EqualEarth(p) => {
                let (xm, yp) = p.forward(p.lon0, pole_rad);
                let (xq, _) = p.forward(p.lon0 + std::f64::consts::FRAC_PI_2, pole_rad);
                (xm, yp, xq)
            }
            Projection::Equirectangular(p) => {
                let (xm, yp) = p.forward(p.lon0, pole_rad);
                let (xq, _) = p.forward(p.lon0 + std::f64::consts::FRAC_PI_2, pole_rad);
                (xm, yp, xq)
            }
            _ => return None,
        };
        if !x_mid.is_finite() || !y_pole.is_finite() || !x_quarter.is_finite() {
            return None;
        }
        let half_w = 2.0 * (x_quarter - x_mid).abs();
        Some((x_mid - half_w, x_mid + half_w, y_pole))
    }

    /// Whether the North and/or South Pole lies inside the `[0..w] × [0..h]` raster.
    pub fn poles_inside_raster(
        &self,
        pixel_to_crs: &Affine2D,
        w: f64,
        h: f64,
        include_line_poles: bool,
    ) -> Poles {
        let skip = matches!(
            self.proj,
            Projection::WebMercator
                | Projection::Geographic
                | Projection::WorldMercator
                | Projection::Mercator(_)
        ) || (!include_line_poles && self.has_line_poles());
        if skip {
            return Poles::default();
        }
        let Some(crs_to_pixel) = pixel_to_crs.invert() else {
            return Poles::default();
        };
        let contains_pole = |pole_lat: f64| -> bool {
            if let Some((seg_x0, seg_x1, py_crs)) = self.line_pole_segment(pole_lat) {
                let a = crs_to_pixel.forward(seg_x0, py_crs);
                let b = crs_to_pixel.forward(seg_x1, py_crs);
                return a.0.is_finite()
                    && a.1.is_finite()
                    && b.0.is_finite()
                    && b.1.is_finite()
                    && segment_intersects_rect(a, b, w, h);
            }
            let (px_crs, py_crs) = self.from_lonlat_deg_raw(0.0, pole_lat);
            if px_crs.is_finite() && py_crs.is_finite() {
                let (col, row) = crs_to_pixel.forward(px_crs, py_crs);
                col >= 0.0 && col <= w && row >= 0.0 && row <= h
            } else {
                false
            }
        };
        Poles {
            north: contains_pole(90.0),
            south: contains_pole(-90.0),
        }
    }

    /// Clip horizontal and vertical sections of a symmetric projection footprint to the box.
    pub(crate) fn sample_lobe_bounds(
        &self,
        acc: &mut impl PolylineBoundsAcc,
        bounds: [f64; 4],
        project: impl Fn(f64, f64) -> Option<(f64, f64)>,
    ) {
        match &self.proj {
            Projection::Geostationary(g) => sample_lobe_sections(
                acc,
                bounds,
                (g.false_easting, g.false_northing),
                |dy| g.limb_half_span(dy, g.ab2, 1.0),
                |dx| g.limb_half_span(dx, 1.0, g.ab2),
                project,
            ),
            Projection::Sinusoidal(s) => {
                let r = s.a * std::f64::consts::PI / s.unit;
                sample_lobe_sections(
                    acc,
                    bounds,
                    (s.false_easting, s.false_northing),
                    |dy| {
                        let (_, lat) = s.inverse(s.false_easting, s.false_northing + dy);
                        r * lat.cos() / (1.0 - s.e2 * lat.sin().powi(2)).sqrt()
                    },
                    |dx| {
                        // Solve x²/r² = cos²(phi)/(1-e² sin²(phi)) on the cut.
                        let q = (dx / r).powi(2);
                        let lat = ((1.0 - q) / (1.0 - s.e2 * q)).sqrt().asin();
                        s.forward(s.lon0, lat).1 - s.false_northing
                    },
                    project,
                );
            }
            Projection::Mollweide(m) => {
                let ry = m.a * std::f64::consts::SQRT_2 / m.unit;
                let rx = 2.0 * ry;
                sample_lobe_sections(
                    acc,
                    bounds,
                    (m.false_easting, m.false_northing),
                    |dy| rx * (1.0 - (dy / ry).powi(2)).sqrt(),
                    |dx| ry * (1.0 - (dx / rx).powi(2)).sqrt(),
                    project,
                );
            }
            _ => {}
        }
    }
}

/// Well-known projected EPSG codes outside the WGS84-like table:
/// Equirectangular, Mercator variants, Oblique Stereographic (Dutch RD New),
/// Swiss Oblique Mercator (LV95/LV03), British National Grid (OSGB36), and NAD27 UTM.
pub(crate) fn well_known_special_projected_epsg(code: u16) -> Option<CrsModel> {
    match code {
        // OSGB36 / British National Grid (Airy 1830 TM + EPSG:1314 Helmert)
        27700 => Some(shifted(
            Projection::TransverseMercator(TransverseMercator::new(
                Ellipsoid::AIRY_1830,
                49.0,
                -2.0,
                0.999_601_271_7,
                400_000.0,
                -100_000.0,
            )),
            HelmertTransform::OSGB36_TO_WGS84,
        )),
        // Amersfoort / RD New (Dutch Oblique Stereographic + EPSG:15934 Helmert)
        28992 => Some(shifted(
            Projection::ObliqueStereographic(ObliqueStereographic::new(
                Ellipsoid::BESSEL_1841,
                52.156_160_555_555_55,
                5.387_638_888_888_89,
                0.999_907_9,
                155_000.0,
                463_000.0,
            )),
            HelmertTransform::AMERSFOORT_TO_WGS84,
        )),
        // CH1903+ / LV95 (Swiss Oblique Mercator + EPSG:1676 Helmert)
        2056 => Some(shifted(
            Projection::SwissObliqueMercator(SwissObliqueMercator::new(
                Ellipsoid::BESSEL_1841,
                46.952_405_555_555_56,
                7.439_583_333_333_333,
                2_600_000.0,
                1_200_000.0,
            )),
            HelmertTransform::CH1903_TO_WGS84,
        )),
        // CH1903 / LV03 (Swiss Oblique Mercator + EPSG:1676 Helmert)
        21781 => Some(shifted(
            Projection::SwissObliqueMercator(SwissObliqueMercator::new(
                Ellipsoid::BESSEL_1841,
                46.952_405_555_555_56,
                7.439_583_333_333_333,
                600_000.0,
                200_000.0,
            )),
            HelmertTransform::CH1903_TO_WGS84,
        )),
        // NAD27 / UTM zones 1N–22N
        26701..=26722 => {
            let zone = (code - 26700) as u8;
            Some(shifted(
                Projection::TransverseMercator(TransverseMercator::utm(
                    Ellipsoid::CLARKE_1866,
                    zone,
                    false,
                )),
                HelmertTransform::NAD27_TO_WGS84,
            ))
        }
        // S-JTSK / Krovak East North (Greenwich & Ferro)
        5514 | 5221 => Some(shifted(
            Projection::Krovak(Krovak::sjtsk(true)),
            HelmertTransform::SJTSK_TO_WGS84,
        )),
        // S-JTSK / Krovak South-West (Greenwich & Ferro)
        5513 | 2065 => Some(shifted(
            Projection::Krovak(Krovak::sjtsk(false)),
            HelmertTransform::SJTSK_TO_WGS84,
        )),
        // Kertau (RSO) / RSO Malaya (m) (Everest 1830 RSO 1969 + Kertau Helmert)
        3168 => Some(shifted(
            Projection::HotineObliqueMercator(HotineObliqueMercator::new(
                HotineObliqueMercatorParams {
                    ellip: Ellipsoid::EVEREST_1830_RSO,
                    lat0_deg: 4.0,
                    lonc_deg: 102.25,
                    alpha_deg: 323.025_790_5,
                    gamma_deg: 323.130_102_361_111_1,
                    k0: 0.999_84,
                    false_easting: 804_670.24,
                    false_northing: 0.0,
                    no_uoff: true,
                },
            )),
            HelmertTransform::KERTAU_TO_WGS84,
        )),
        // Tananarive (Paris) / Laborde Grid approximation (Intl 1924 + Paris PM + Tananarive Helmert)
        29702 => Some(shifted(
            Projection::HotineObliqueMercator(HotineObliqueMercator::new(
                HotineObliqueMercatorParams {
                    ellip: Ellipsoid::INTL_1924,
                    lat0_deg: -18.9,
                    lonc_deg: 44.1 + (2.0 + 20.0 / 60.0 + 14.025 / 3600.0),
                    alpha_deg: 18.9,
                    gamma_deg: 18.9,
                    k0: 0.9995,
                    false_easting: 400_000.0,
                    false_northing: 800_000.0,
                    no_uoff: false,
                },
            )),
            HelmertTransform::TANANARIVE_TO_WGS84,
        )),
        _ => None,
    }
}

/// Well-known geographic (degree-based) EPSG codes on non-WGS84 datums supported via Helmert shifts.
pub(crate) fn well_known_special_geographic_epsg(code: u16) -> Option<CrsModel> {
    match code {
        // OSGB36 Geographic
        4277 => Some(shifted(
            Projection::Geographic,
            HelmertTransform::OSGB36_TO_WGS84,
        )),
        // Amersfoort Geographic
        4289 => Some(shifted(
            Projection::Geographic,
            HelmertTransform::AMERSFOORT_TO_WGS84,
        )),
        // CH1903 / CH1903+ Geographic
        4149 | 4150 => Some(shifted(
            Projection::Geographic,
            HelmertTransform::CH1903_TO_WGS84,
        )),
        // NAD27 Geographic (Clarke 1866 + EPSG:1173 CONUS Helmert)
        4267 => Some(shifted(
            Projection::Geographic,
            HelmertTransform::NAD27_TO_WGS84,
        )),
        _ => None,
    }
}

/// Construct a projected [`Projection`] from a canonical [`crate::epsg_extended::ExtMethod`] tag,
/// ellipsoid, linear unit (`metres per CRS unit`), and 7-slot parameter vector whose false
/// easting/northing offsets are already expressed in CRS units.
pub(crate) fn build_projected_model_in_crs_units(
    method: crate::epsg_extended::ExtMethod,
    ellip: Ellipsoid,
    unit: f64,
    p: &[f64; 7],
) -> Projection {
    use crate::epsg_extended::ExtMethod as M;
    use crate::projection_spec::{ProjectionMethod as PM, ProjectionSpec};

    let (pm, false_easting, false_northing) = match method {
        M::Tm => (
            PM::TransverseMercator {
                lat0_deg: p[0],
                lon0_deg: p[1],
                k0: p[2],
            },
            p[3],
            p[4],
        ),
        M::Lcc2sp => (
            PM::Lcc2sp {
                lat1_deg: p[0],
                lat2_deg: p[1],
                lat0_deg: p[2],
                lon0_deg: p[3],
            },
            p[4],
            p[5],
        ),
        M::Lcc1sp => (
            PM::Lcc1sp {
                lat0_deg: p[0],
                lon0_deg: p[1],
                k0: p[2],
            },
            p[3],
            p[4],
        ),
        M::Albers => (
            PM::Albers {
                lat1_deg: p[0],
                lat2_deg: p[1],
                lat0_deg: p[2],
                lon0_deg: p[3],
            },
            p[4],
            p[5],
        ),
        M::PolarTs => (
            PM::PolarStandardParallel {
                lat_ts_deg: p[0],
                lon0_deg: p[1],
            },
            p[2],
            p[3],
        ),
        M::PolarK => (
            PM::PolarPoleScale {
                south: p[0] < 0.0,
                k0: p[1],
                lon0_deg: p[2],
            },
            p[3],
            p[4],
        ),
        M::Laea => (
            PM::LambertAzimuthalEqualArea {
                lat0_deg: p[0],
                lon0_deg: p[1],
            },
            p[2],
            p[3],
        ),
        M::Sinusoidal => (PM::Sinusoidal { lon0_deg: p[0] }, p[1], p[2]),
        M::Cea => (
            PM::CylindricalEqualArea {
                lat_ts_deg: p[0],
                lon0_deg: p[1],
            },
            p[2],
            p[3],
        ),
        M::EqualEarth => (PM::EqualEarth { lon0_deg: p[0] }, p[1], p[2]),
        M::OmercA | M::OmercB => (
            PM::HotineObliqueMercator {
                lat0_deg: p[0],
                lonc_deg: p[1],
                alpha_deg: p[2],
                gamma_deg: p[3],
                k0: p[4],
                no_uoff: matches!(method, M::OmercA),
            },
            p[5],
            p[6],
        ),
        M::Merc1sp => (
            PM::Mercator1sp {
                lon0_deg: p[0],
                k0: p[1],
            },
            p[2],
            p[3],
        ),
        M::Merc2sp => (
            PM::Mercator2sp {
                lat_ts_deg: p[0],
                lon0_deg: p[1],
            },
            p[2],
            p[3],
        ),
        M::Eqc => (
            PM::Equirectangular {
                lat_ts_deg: p[0],
                lat0_deg: p[1],
                lon0_deg: p[2],
            },
            p[3],
            p[4],
        ),
        M::ObliqueStere => (
            PM::ObliqueStereographic {
                lat0_deg: p[0],
                lon0_deg: p[1],
                k0: p[2],
            },
            p[3],
            p[4],
        ),
        M::Somerc => (
            PM::SwissObliqueMercator {
                lat0_deg: p[0],
                lon0_deg: p[1],
            },
            p[2],
            p[3],
        ),
    };

    ProjectionSpec {
        method: pm,
        ellipsoid: ellip,
        unit: LinearUnit::new(unit).unwrap_or(LinearUnit::METRE),
        false_easting,
        false_northing,
    }
    .build_base()
}

/// Construct a Mollweide [`CrsModel`] from metre-denominated false easting/northing offsets,
/// returning `(model, Some(54009))` for World Mollweide and `(model, None)` otherwise.
pub(crate) fn build_mollweide_from_metres(
    ellip: Ellipsoid,
    lon0_deg: f64,
    fe_m: f64,
    fn_m: f64,
    unit_m: f64,
) -> (CrsModel, Option<u32>) {
    use crate::projection_spec::{ProjectionMethod, ProjectionSpec};

    let model = CrsModel::new(
        ProjectionSpec {
            method: ProjectionMethod::Mollweide { lon0_deg },
            ellipsoid: ellip,
            unit: LinearUnit::new(unit_m).unwrap_or(LinearUnit::METRE),
            false_easting: fe_m / unit_m,
            false_northing: fn_m / unit_m,
        }
        .build_base(),
    );
    let is_world_mollweide = (ellip.a - Ellipsoid::WGS84.a).abs() <= 1.0
        && lon0_deg.abs() <= 1e-9
        && fe_m.abs() <= 1e-6
        && fn_m.abs() <= 1e-6
        && (unit_m - 1.0).abs() <= 1e-9;
    (model, is_world_mollweide.then_some(54009))
}

/// Construct a Geostationary [`CrsModel`] from metre-denominated height and false
/// easting/northing offsets.
pub(crate) fn build_geostationary_from_metres(
    ellip: Ellipsoid,
    h_m: f64,
    lon0_deg: f64,
    sweep: crate::ellipsoid::SweepAxis,
    fe_m: f64,
    fn_m: f64,
    unit_m: f64,
) -> (CrsModel, Option<u32>) {
    use crate::projection_spec::{ProjectionMethod, ProjectionSpec};

    let model = CrsModel::new(
        ProjectionSpec {
            method: ProjectionMethod::Geostationary {
                height_m: h_m,
                lon0_deg,
                sweep,
            },
            ellipsoid: ellip,
            unit: LinearUnit::new(unit_m).unwrap_or(LinearUnit::METRE),
            false_easting: fe_m / unit_m,
            false_northing: fn_m / unit_m,
        }
        .build_base(),
    );
    (model, None)
}

impl EpsgDef {
    /// Build the closed-form [`CrsModel`] for this table entry (outputs in the CRS's own units).
    pub(crate) fn to_model(self) -> CrsModel {
        CrsModel::new(build_projected_model_in_crs_units(
            self.method,
            Ellipsoid::new(self.a, self.rf),
            unit_metres(self.unit),
            &self.p,
        ))
    }
}

fn sample_lobe_sections(
    acc: &mut impl PolylineBoundsAcc,
    [x0, y0, x1, y1]: [f64; 4],
    (cx, cy): (f64, f64),
    half_width: impl Fn(f64) -> f64,
    half_height: impl Fn(f64) -> f64,
    project: impl Fn(f64, f64) -> Option<(f64, f64)>,
) {
    let clip = |lo: f64, hi: f64, centre: f64, radius: f64| {
        let start = lo.max(centre - radius);
        let end = hi.min(centre + radius);
        (radius.is_finite() && start <= end).then(|| {
            let middle = centre.clamp(start, end);
            // Split each half so a wrapped 180° longitude interval registers a seam jump.
            [
                start,
                start.midpoint(middle),
                middle,
                middle.midpoint(end),
                end,
            ]
        })
    };
    for y in [y0, cy.clamp(y0, y1), y1] {
        if let Some(xs) = clip(x0, x1, cx, half_width(y - cy)) {
            acc.walk_polyline_with(xs.map(|x| (x, y)), &project);
        }
    }
    for x in [x0, cx.clamp(x0, x1), x1] {
        if let Some(ys) = clip(y0, y1, cy, half_height(x - cx)) {
            acc.walk_polyline_with(ys.map(|y| (x, y)), &project);
        }
    }
}

/// WGS84 ellipsoidal World Mercator (`EPSG:3395`) forward `(lon_deg, lat_deg) -> (x, y)`.
#[inline]
fn world_mercator_forward(lon_deg: f64, lat_deg: f64) -> (f64, f64) {
    const A: f64 = 6_378_137.0;
    const E: f64 = 0.081_819_190_842_621_49;
    let lat = lat_deg
        .clamp(-85.084_059_050_110_45, 85.084_059_050_110_45)
        .to_radians();
    let lon = lon_deg.to_radians();
    let x = A * lon;
    let con = E * lat.sin();
    let ts =
        (std::f64::consts::FRAC_PI_4 + 0.5 * lat).tan() * ((1.0 - con) / (1.0 + con)).powf(0.5 * E);
    let y = A * ts.ln();
    (x, y)
}

/// WGS84 ellipsoidal World Mercator (`EPSG:3395`) inverse `(x, y) -> (lon_deg, lat_deg)`.
#[inline]
fn world_mercator_inverse(x: f64, y: f64) -> Result<(f64, f64), InverseFailure> {
    const A: f64 = 6_378_137.0;
    const E: f64 = 0.081_819_190_842_621_49;
    let lon_deg = (x / A).to_degrees();
    let ts = (-y / A).exp();
    let mut phi = std::f64::consts::FRAC_PI_2 - 2.0 * ts.atan();
    let mut last = f64::INFINITY;
    for _ in 0..8 {
        let con = E * phi.sin();
        let next = std::f64::consts::FRAC_PI_2
            - 2.0 * (ts * ((1.0 - con) / (1.0 + con)).powf(0.5 * E)).atan();
        last = (next - phi).abs();
        phi = next;
        if last < 1e-13 {
            break;
        }
    }
    if !x.is_finite() || !y.is_finite() || last.is_nan() {
        return Err(InverseFailure::Domain);
    }
    if last >= 1e-9 {
        return Err(InverseFailure::NotConverged);
    }
    Ok((lon_deg, phi.to_degrees()))
}

/// Fast-path recognition of WGS84 UTM zones (`EPSG:32601..=32660` North, `32701..=32760` South).
fn utm_wgs84_epsg(tm: &TransverseMercator) -> Option<u16> {
    if (tm.unit - 1.0).abs() > 1e-12
        || (tm.k0 - 0.9996).abs() > 1e-12
        || tm.m0.abs() > 1e-9
        || (tm.false_easting - 500_000.0).abs() > 1e-6
    {
        return None;
    }
    let is_south = if tm.false_northing.abs() < 1e-6 {
        false
    } else if (tm.false_northing - 10_000_000.0).abs() < 1e-6 {
        true
    } else {
        return None;
    };
    let n = Ellipsoid::WGS84.f / (2.0 - Ellipsoid::WGS84.f);
    let n2 = n * n;
    let wgs84_rect_a = (Ellipsoid::WGS84.a / (1.0 + n)) * (1.0 + n2 / 4.0 + (n2 * n2) / 64.0);
    if (tm.e - Ellipsoid::WGS84.e).abs() > 1e-12 || (tm.rect_a - wgs84_rect_a).abs() > 1e-4 {
        return None;
    }
    let lon0_deg = tm.lon0.to_degrees();
    let zone_f = (lon0_deg + 183.0) / 6.0;
    let zone = zone_f.round();
    if (zone_f - zone).abs() < 1e-9 && (1.0..=60.0).contains(&zone) {
        let z = zone as u16;
        Some(if is_south { 32700 + z } else { 32600 + z })
    } else {
        None
    }
}

/// `(false_easting, false_northing)` in CRS units for the projection kinds the table covers.
fn false_origin(proj: &Projection) -> Option<(f64, f64)> {
    Some(match proj {
        Projection::TransverseMercator(p) => (p.false_easting(), p.false_northing()),
        Projection::LambertConformalConic(p) => (p.false_easting(), p.false_northing()),
        Projection::Albers(p) => (p.false_easting(), p.false_northing()),
        Projection::PolarStereographic(p) => (p.false_easting(), p.false_northing()),
        Projection::Laea(p) => (p.false_easting(), p.false_northing()),
        Projection::Sinusoidal(p) => (p.false_easting(), p.false_northing()),
        Projection::CylindricalEqualArea(p) => (p.false_easting(), p.false_northing()),
        Projection::EqualEarth(p) => (p.false_easting(), p.false_northing()),
        Projection::HotineObliqueMercator(p) => (p.false_easting(), p.false_northing()),
        _ => return None,
    })
}

/// Positions of `(x0, y0)` within a compact entry's parameter indices, per method layout.
const fn false_origin_indices(method: Method) -> (usize, usize) {
    match method {
        Method::Tm | Method::Lcc1sp | Method::PolarK => (3, 4),
        Method::Lcc2sp | Method::Albers => (4, 5),
        Method::PolarTs | Method::Laea | Method::Cea => (2, 3),
        Method::Sinusoidal | Method::EqualEarth => (1, 2),
        Method::OmercA | Method::OmercB => (5, 6),
        // Not reachable via `lookup_epsg_table`'s method filter.
        _ => (0, 0),
    }
}

/// Reverse-lookup a WGS84-datum projected [`Projection`] in the built-in EPSG table.
fn lookup_epsg_table(proj: &Projection) -> Option<u16> {
    use crate::epsg_table::{EPSG_TABLE, expand_entry};
    let model_unit = proj.linear_unit().metres();
    let (fe, fnorth) = false_origin(proj)?;
    for &entry in EPSG_TABLE {
        let method_matches = matches!(
            (proj, entry.method()),
            (Projection::TransverseMercator(_), Method::Tm)
                | (
                    Projection::LambertConformalConic(_),
                    Method::Lcc2sp | Method::Lcc1sp
                )
                | (Projection::Albers(_), Method::Albers)
                | (
                    Projection::PolarStereographic(_),
                    Method::PolarTs | Method::PolarK
                )
                | (Projection::Laea(_), Method::Laea)
                | (Projection::Sinusoidal(_), Method::Sinusoidal)
                | (Projection::CylindricalEqualArea(_), Method::Cea)
                | (Projection::EqualEarth(_), Method::EqualEarth)
                | (
                    Projection::HotineObliqueMercator(_),
                    Method::OmercA | Method::OmercB
                )
        );
        if !method_matches {
            continue;
        }
        if (unit_metres(entry.unit()) - model_unit).abs() > 1e-12 {
            continue;
        }
        // Cheap reject on the false origin (two pool reads) before building a candidate model.
        let (xi, yi) = false_origin_indices(entry.method());
        let pool = |i: usize| crate::epsg_table::PARAM_POOL[entry.p[i] as usize];
        if (pool(xi) - fe).abs() > 1e-6 || (pool(yi) - fnorth).abs() > 1e-6 {
            continue;
        }
        let cand = expand_entry(entry).to_model();
        if cand.projection() == proj && cand.helmert().is_none() {
            return Some(entry.code);
        }
    }
    None
}

/// Special projected EPSG codes outside the generated tables (plus NAD27 UTM `26701..=26722`).
const SPECIAL_PROJECTED: &[u16] = &[
    27700, 28992, 2056, 21781, 5514, 5221, 5513, 2065, 3168, 29702,
];
/// Special datum-shifted geographic EPSG codes.
const SPECIAL_GEOGRAPHIC: &[u16] = &[4277, 4289, 4149, 4150, 4267];
/// Every special EPSG code resolved by `well_known_special_*_epsg`, except NAD27 UTM.
pub(crate) const SPECIAL_EPSG_CODES: &[u16] = &[
    27700, 28992, 2056, 21781, 5514, 5221, 5513, 2065, 3168, 29702, 4277, 4289, 4149, 4150, 4267,
];

/// Reverse-lookup well-known special projected and datum-shifted EPSG codes.
fn lookup_special_epsg(proj: &Projection, helmert: Option<&HelmertTransform>) -> Option<u16> {
    let matches = |cand: &CrsModel| cand.projection() == proj && cand.helmert() == helmert;
    if matches!(proj, Projection::Geographic) {
        return SPECIAL_GEOGRAPHIC
            .iter()
            .copied()
            .filter(|&c| c != 4149)
            .find(|&code| well_known_special_geographic_epsg(code).is_some_and(|m| matches(&m)));
    }
    for &code in SPECIAL_PROJECTED {
        if well_known_special_projected_epsg(code).is_some_and(|m| matches(&m)) {
            return Some(code);
        }
    }
    (26701..=26722)
        .find(|&code| well_known_special_projected_epsg(code).is_some_and(|m| matches(&m)))
}

/// Whether the 2D line segment from `a` to `b` intersects `[0, w] × [0, h]` (Liang-Barsky).
fn segment_intersects_rect((x0, y0): (f64, f64), (x1, y1): (f64, f64), w: f64, h: f64) -> bool {
    let dx = x1 - x0;
    let dy = y1 - y0;
    let mut t0 = 0.0_f64;
    let mut t1 = 1.0_f64;
    for (p, q) in [(-dx, x0), (dx, w - x0), (-dy, y0), (dy, h - y0)] {
        if p == 0.0 {
            if q < 0.0 {
                return false;
            }
        } else {
            let r = q / p;
            if p < 0.0 {
                if r > t1 {
                    return false;
                }
                t0 = t0.max(r);
            } else {
                if r < t0 {
                    return false;
                }
                t1 = t1.min(r);
            }
        }
    }
    t0 <= t1
}

#[cfg(test)]
mod tests;
