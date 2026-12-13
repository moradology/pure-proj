//! Exhaustive non-finite input and domain-contract oracle across all 17 `pure_proj::projections`
//! forward and inverse kernels plus high-level `CrsModel` transforms.
//!
//! Contract invariant (matching PROJ 9.8.1 and `pure_proj` docstrings):
//! Whenever either input coordinate to `forward(lon, lat)` or `inverse(x, y)` is non-finite
//! (`NaN`, `+Inf`, `-Inf`), the projection MUST NOT return finite or half-finite coordinates —
//! both output coordinates must be `NaN` (except `Mercator::inverse` with finite `x` and
//! infinite `y`, which is explicitly documented and tested to clamp latitude to `±π/2`).
//!
//! Replay:
//! ```text
//! cargo test --test projection_nonfinite_and_domain_oracle
//! ```

use pure_proj::projections::{
    AlbersEqualArea, CylindricalEqualArea, EqualEarth, Equirectangular, Geostationary,
    HotineObliqueMercator, HotineObliqueMercatorParams, Krovak, LambertAzimuthalEqualArea,
    LambertConformalConic, Mercator, Mollweide, ObliqueStereographic, PolarStereographic,
    RotatedPole, Sinusoidal, SweepAxis, SwissObliqueMercator, TransverseMercator,
};
use pure_proj::{CrsModel, Ellipsoid};

#[test]
fn all_projections_reject_non_finite_inputs_with_nan_pair() {
    let wgs84 = Ellipsoid::WGS84;

    let tm = TransverseMercator::utm(wgs84, 32, false);
    let lcc_n = LambertConformalConic::new_2sp(wgs84, 33.0, 45.0, 39.0, -96.0, 0.0, 0.0);
    let lcc_s = LambertConformalConic::new_2sp(wgs84, -18.0, -36.0, -27.0, 134.0, 0.0, 0.0);
    let ps_n = PolarStereographic::new(wgs84, 70.0, -45.0, 0.0, 0.0);
    let ps_s = PolarStereographic::new(wgs84, -71.0, 0.0, 0.0, 0.0);
    let merc = Mercator::new_1sp(wgs84, 0.0, 1.0, 0.0, 0.0);
    let aea = AlbersEqualArea::new(wgs84, 29.5, 45.5, 23.0, -96.0, 0.0, 0.0);
    let laea_obl = LambertAzimuthalEqualArea::new(wgs84, 52.0, 10.0, 4_321_000.0, 3_210_000.0);
    let laea_pol_n = LambertAzimuthalEqualArea::new(wgs84, 90.0, 0.0, 0.0, 0.0);
    let laea_pol_s = LambertAzimuthalEqualArea::new(wgs84, -90.0, 0.0, 0.0, 0.0);
    let cea = CylindricalEqualArea::new(wgs84, 30.0, 0.0, 0.0, 0.0);
    let eqc = Equirectangular::new(wgs84, 0.0, 0.0, 0.0, 0.0, 0.0);
    let sinu = Sinusoidal::new(wgs84, 0.0, 0.0, 0.0);
    let ee = EqualEarth::new(wgs84, 0.0, 0.0, 0.0);
    let moll = Mollweide::new(wgs84, 0.0, 0.0, 0.0);
    let sterea = ObliqueStereographic::new(
        wgs84,
        52.156_160_555_6,
        5.387_638_888_9,
        0.999_907_9,
        155_000.0,
        463_000.0,
    );
    let som = SwissObliqueMercator::new(
        wgs84,
        46.952_405_555_6,
        7.439_583_333_3,
        2_600_000.0,
        1_200_000.0,
    );
    let hom = HotineObliqueMercator::new(HotineObliqueMercatorParams {
        ellip: wgs84,
        lat0_deg: 45.0,
        lonc_deg: 10.0,
        alpha_deg: 30.0,
        gamma_deg: 30.0,
        k0: 0.9996,
        false_easting: 0.0,
        false_northing: 0.0,
        no_uoff: false,
    });
    let rpole = RotatedPole::new(39.25, -162.0, 0.0);
    let krovak = Krovak::sjtsk(true);
    let geos = Geostationary::new(wgs84, 35_786_023.0, -75.0, SweepAxis::X, 0.0, 0.0);

    // Pole northing for Sinusoidal (triggers `c.abs() < 1e-12` branch in `Sinusoidal::inverse`).
    let (_, sinu_pole_y) = sinu.forward(0.0, std::f64::consts::FRAC_PI_2);

    let bad_fwd: [(f64, f64); 7] = [
        (f64::NAN, 0.0),
        (0.0, f64::NAN),
        (f64::NAN, f64::NAN),
        (f64::INFINITY, 0.0),
        (f64::NEG_INFINITY, 0.0),
        (0.0, f64::INFINITY),
        (0.0, f64::NEG_INFINITY),
    ];

    let bad_inv: [(f64, f64); 8] = [
        (f64::NAN, 0.0),
        (0.0, f64::NAN),
        (f64::NAN, f64::NAN),
        (f64::INFINITY, 0.0),
        (f64::NEG_INFINITY, 0.0),
        (0.0, f64::INFINITY),
        (0.0, f64::NEG_INFINITY),
        (f64::NAN, sinu_pole_y),
    ];

    let mut failures = Vec::new();
    let mut total = 0usize;

    macro_rules! check_proj {
        ($name:expr, $p:expr, skip_inv_inf_y: $skip_inf_y:expr) => {{
            for &(lon, lat) in &bad_fwd {
                total += 1;
                let (x, y) = $p.forward(lon, lat);
                if !x.is_nan() || !y.is_nan() {
                    failures.push(format!(
                        "{}::forward({lon}, {lat}) -> ({x}, {y}), expected (NaN, NaN)",
                        $name
                    ));
                }
            }
            for &(x, y) in &bad_inv {
                if $skip_inf_y && x.is_finite() && y.is_infinite() {
                    continue;
                }
                total += 1;
                let (lon, lat) = $p.inverse(x, y);
                if !lon.is_nan() || !lat.is_nan() {
                    failures.push(format!(
                        "{}::inverse({x}, {y}) -> ({lon}, {lat}), expected (NaN, NaN)",
                        $name
                    ));
                }
            }
        }};
    }

    check_proj!("TransverseMercator", tm, skip_inv_inf_y: false);
    check_proj!("LambertConformalConic(N)", lcc_n, skip_inv_inf_y: false);
    check_proj!("LambertConformalConic(S)", lcc_s, skip_inv_inf_y: false);
    check_proj!("PolarStereographic(N)", ps_n, skip_inv_inf_y: false);
    check_proj!("PolarStereographic(S)", ps_s, skip_inv_inf_y: false);
    check_proj!("Mercator", merc, skip_inv_inf_y: true);
    check_proj!("AlbersEqualArea", aea, skip_inv_inf_y: false);
    check_proj!(
        "LambertAzimuthalEqualArea(oblique)",
        laea_obl,
        skip_inv_inf_y: false
    );
    check_proj!(
        "LambertAzimuthalEqualArea(polar N)",
        laea_pol_n,
        skip_inv_inf_y: false
    );
    check_proj!(
        "LambertAzimuthalEqualArea(polar S)",
        laea_pol_s,
        skip_inv_inf_y: false
    );
    check_proj!("CylindricalEqualArea", cea, skip_inv_inf_y: false);
    check_proj!("Equirectangular", eqc, skip_inv_inf_y: false);
    check_proj!("Sinusoidal", sinu, skip_inv_inf_y: false);
    check_proj!("EqualEarth", ee, skip_inv_inf_y: false);
    check_proj!("Mollweide", moll, skip_inv_inf_y: false);
    check_proj!("ObliqueStereographic", sterea, skip_inv_inf_y: false);
    check_proj!("SwissObliqueMercator", som, skip_inv_inf_y: false);
    check_proj!("HotineObliqueMercator", hom, skip_inv_inf_y: false);
    check_proj!("RotatedPole", rpole, skip_inv_inf_y: false);
    check_proj!("Krovak", krovak, skip_inv_inf_y: false);
    check_proj!("Geostationary", geos, skip_inv_inf_y: false);

    // Documented Mercator::inverse behavior: finite x with ±Inf y clamps lat to ±π/2.
    total += 2;
    let (mlon_p, mlat_p) = merc.inverse(0.0, f64::INFINITY);
    if (mlon_p - 0.0).abs() > 1e-12 || (mlat_p - std::f64::consts::FRAC_PI_2).abs() > 1e-12 {
        failures.push(format!(
            "Mercator::inverse(0, inf) -> ({mlon_p}, {mlat_p}), expected (0, +pi/2)"
        ));
    }
    let (mlon_n, mlat_n) = merc.inverse(0.0, f64::NEG_INFINITY);
    if (mlon_n - 0.0).abs() > 1e-12 || (mlat_n + std::f64::consts::FRAC_PI_2).abs() > 1e-12 {
        failures.push(format!(
            "Mercator::inverse(0, -inf) -> ({mlon_n}, {mlat_n}), expected (0, -pi/2)"
        ));
    }

    assert!(
        failures.is_empty(),
        "Non-finite projection oracle failed {}/{total} checks:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn crs_model_rejects_non_finite_inputs() {
    let epsgs = [3413u32, 3031, 5070, 2154, 6933, 28992, 2056, 3571];
    let bad = [
        (f64::NAN, 0.0),
        (0.0, f64::NAN),
        (f64::INFINITY, 0.0),
        (f64::NEG_INFINITY, 0.0),
        (0.0, f64::INFINITY),
        (0.0, f64::NEG_INFINITY),
    ];

    let mut failures = Vec::new();
    let mut total = 0usize;

    for epsg in epsgs {
        let crs = CrsModel::from_epsg(epsg).expect("supported EPSG");
        for &(a, b) in &bad {
            total += 1;
            let (x, y) = crs.from_lonlat_deg(a, b);
            if !x.is_nan() || !y.is_nan() {
                failures.push(format!(
                    "EPSG:{epsg} from_lonlat_deg({a}, {b}) -> ({x}, {y}), expected (NaN, NaN)"
                ));
            }
            total += 1;
            let (lon, lat) = crs.to_lonlat_deg(a, b);
            if !lon.is_nan() || !lat.is_nan() {
                failures.push(format!(
                    "EPSG:{epsg} to_lonlat_deg({a}, {b}) -> ({lon}, {lat}), expected (NaN, NaN)"
                ));
            }
        }
    }

    assert!(
        failures.is_empty(),
        "CrsModel non-finite oracle failed {}/{total} checks:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
