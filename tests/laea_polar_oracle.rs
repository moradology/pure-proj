//! Analytical and round-trip differential oracle for Polar Lambert Azimuthal Equal-Area
//! (`LambertAzimuthalEqualArea`, EPSG:6931 / EPSG:6932 / polar `+proj=laea`) near both poles.
//!
//! Reference values were cross-checked against 60-digit exact WGS84 authalic integration and
//! PROJ 9.8.1 (`pyproj 3.8.0`).
//!
//! Selection seed: `202612122252`.

use pure_proj::projections::{LambertAzimuthalEqualArea, ProjectionMethod, ProjectionSpec};
use pure_proj::{CrsModel, Ellipsoid, LinearUnit};

/// 60-digit exact WGS84 polar LAEA radius `rho(90° - d_deg)` in metres (computed independently
/// with Python `decimal.Decimal` at 60 digits of precision on WGS84 `a = 6378137`,
/// `1/f = 298.257223563`).
const EXACT_WGS84_POLAR_RHO_M: &[(f64, f64)] = &[
    (0.0, 0.0),
    (1e-8, 0.001_116_939_796),
    (1e-7, 0.011_169_397_956),
    (1e-6, 0.111_693_979_558),
    (1e-5, 1.116_939_795_579),
    (1e-4, 11.169_397_955_788),
    (1e-3, 111.693_979_557_765),
    (1e-2, 1_116.939_794_059_161),
    (1e-1, 11_169.396_423_597_492),
    (1.0, 111_692.447_258_972_12),
    (45.0, 4_889_334.802_954_874),
    (90.0, 9_009_964.761_231_285),
];

#[test]
fn polar_laea_forward_matches_exact_authalic_radius_at_both_poles() {
    let mut total_checks = 0usize;
    let mut failures = Vec::new();

    for &(lat0_deg, sign, label) in &[(90.0, 1.0, "north"), (-90.0, -1.0, "south")] {
        let laea = LambertAzimuthalEqualArea::new(Ellipsoid::WGS84, lat0_deg, 0.0, 0.0, 0.0);
        for &(d_deg, expected_rho) in EXACT_WGS84_POLAR_RHO_M {
            let lat_rad = (sign * (90.0 - d_deg)).to_radians();
            for &lon_deg in &[0.0_f64, 37.0, -123.5, 180.0] {
                let (x, y) = laea.forward(lon_deg.to_radians(), lat_rad);
                let rho = x.hypot(y);
                let err = (rho - expected_rho).abs();
                total_checks += 1;
                // Sub-micrometre agreement across the entire hemisphere, and bit-exact zero at the pole.
                let tol = if d_deg == 0.0 { 0.0 } else { 1e-6 };
                if err > tol || !rho.is_finite() {
                    failures.push(format!(
                        "{label} d_deg={d_deg:e} lon={lon_deg}: rho={rho:.12}m expected={expected_rho:.12}m err={err:.3e}m"
                    ));
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "polar LAEA forward oracle failed {}/{total_checks} checks; first 10:\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn polar_laea_inverse_and_roundtrip_near_poles() {
    let mut total_checks = 0usize;
    let mut failures = Vec::new();

    let radii_m: &[f64] = &[
        0.0,
        1e-5,
        1e-3,
        1e-2,
        0.1,
        1.0,
        10.0,
        100.0,
        10_000.0,
        5_000_000.0,
    ];
    for &(lat0_deg, sign, label) in &[(90.0, 1.0, "north"), (-90.0, -1.0, "south")] {
        for &(ellip, ename) in &[
            (Ellipsoid::WGS84, "wgs84"),
            (Ellipsoid::sphere(6_371_000.0), "sphere"),
        ] {
            let crs = ProjectionSpec {
                method: ProjectionMethod::LambertAzimuthalEqualArea {
                    lat0_deg,
                    lon0_deg: 0.0,
                },
                ellipsoid: ellip,
                unit: LinearUnit::METRE,
                false_easting: 0.0,
                false_northing: 0.0,
            }
            .build(None);

            for &r in radii_m {
                for &az_deg in &[0.0_f64, 37.0, 125.0, -140.0] {
                    let az = az_deg.to_radians();
                    let x = r * az.sin();
                    let y = if sign > 0.0 {
                        -r * az.cos()
                    } else {
                        r * az.cos()
                    };
                    let (lon, lat) = crs.to_lonlat_deg_raw(x, y);
                    let (rx, ry) = crs.from_lonlat_deg_raw(lon, lat);
                    let err = (rx - x).hypot(ry - y);
                    total_checks += 1;
                    if err > 1e-5 || !lat.is_finite() || !lon.is_finite() {
                        failures.push(format!(
                            "{label}/{ename} r={r:e}m az={az_deg}: inv=({lon:.9}, {lat:.9}) rt=({rx:.9}, {ry:.9}) err={err:.3e}m"
                        ));
                    }
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "polar LAEA inverse roundtrip oracle failed {}/{total_checks} checks; first 10:\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

#[test]
fn epsg_6932_south_pole_projects_to_exact_origin() {
    let ease_south = CrsModel::from_epsg(6932).unwrap();
    let (x, y) = ease_south.from_lonlat_deg_raw(37.0, -90.0);
    assert_eq!((x, y), (0.0, 0.0));
}
