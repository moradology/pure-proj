//! Differential oracle against `pyproj 3.8.0 / PROJ 9.8.1` for polar and cone-apex behavior in
//! `LambertConformalConic` and `ObliqueStereographic`.
//!
//! Covers:
//! 1. `LambertConformalConic::inverse` at PROJ 9.8.1's exact pole outputs and under sub-micrometer
//!    (1-ULP to `1e-7` m) perturbations around the cone apex across 1SP/2SP, Northern/Southern
//!    hemispheres, and non-metre units (US survey feet `EPSG:2227`), plus negative controls
//!    confirming genuine cut-wedge points far from the apex still return `NaN`.
//! 2. `ObliqueStereographic::forward` and `inverse` at both poles (`±90°`) and near-poles
//!    (`±89.999999°`) across Northern (Dutch RD New Bessel 1841), Southern (WGS84), and
//!    Equatorial (WGS84) origins, verified against `pyproj 3.8.0 / PROJ 9.8.1` and round-trip
//!    invariance.
//!
//! Reference pin: `pyproj 3.8.0`, `PROJ 9.8.1`.
//! Seed: `202612130432` (SplitMix64).
//!
//! Replay:
//! ```text
//! cargo test --test lcc_and_sterea_poles_oracle
//! ```
#![allow(clippy::excessive_precision, clippy::type_complexity)]

use pure_proj::projections::{LambertConformalConic, ObliqueStereographic};
use pure_proj::{Ellipsoid, Transformer};

const SEED: u64 = 2026_1213_0432;

struct SplitMix64(u64);

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn unit_signed(&mut self) -> f64 {
        let u = ((self.next() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
        2.0 * u - 1.0
    }
}

#[test]
fn lcc_inverse_handles_cone_apex_and_submicrometer_perturbations() {
    let mut rng = SplitMix64(SEED);
    let mut failures = Vec::new();
    let mut total = 0usize;

    // Pinned PROJ 9.8.1 forward(0, ±90°) apex outputs.
    let cases: [(&str, LambertConformalConic, f64, f64, f64, f64); 4] = [
        (
            "lcc_2sp_north",
            LambertConformalConic::new_2sp(Ellipsoid::WGS84, 33.0, 45.0, 39.0, -96.0, 0.0, 0.0),
            -96.0,
            90.0,
            0.0,
            7_829_121.011_781_491_3,
        ),
        (
            "lcc_2sp_south",
            LambertConformalConic::new_2sp(
                Ellipsoid::WGS84,
                -33.0,
                -45.0,
                -39.0,
                140.0,
                500_000.0,
                1_000_000.0,
            ),
            140.0,
            -90.0,
            500_000.0,
            -6_829_121.011_781_491_3,
        ),
        (
            "lcc_1sp_north",
            LambertConformalConic::new_1sp(Ellipsoid::WGS84, 45.0, 10.0, 0.999, 500_000.0, 0.0),
            10.0,
            90.0,
            500_000.0,
            6_382_449.451_831_029_7,
        ),
        (
            "lcc_1sp_south",
            LambertConformalConic::new_1sp(
                Ellipsoid::WGS84,
                -35.0,
                145.0,
                0.9996,
                0.0,
                2_000_000.0,
            ),
            145.0,
            -90.0,
            0.0,
            -7_115_323.325_912_190_6,
        ),
    ];

    for (name, lcc, lon0_deg, pole_lat_deg, proj_x, proj_y) in cases {
        // 1. Exact PROJ 9.8.1 apex coordinate must invert to the pole.
        total += 1;
        let (lon, lat) = lcc.inverse(proj_x, proj_y);
        if !lat.is_finite() || (lat.to_degrees() - pole_lat_deg).abs() > 1e-6 || !lon.is_finite() {
            failures.push(format!(
                "{name} proj_apex ({proj_x}, {proj_y}): got ({:?}, {:?}), want ({lon0_deg}, {pole_lat_deg})",
                lon.to_degrees(),
                lat.to_degrees()
            ));
        }

        // 2. Round-trip forward(lon, pole) -> inverse() and sub-micrometer perturbations around
        //    the apex (including the far side where `sign * dy < 0`).
        let (ax, ay) = lcc.forward(lon0_deg.to_radians(), pole_lat_deg.to_radians());
        let fixed_offsets = [
            (0.0, 0.0),
            (0.0, 1e-9),
            (0.0, -1e-9),
            (1e-9, 0.0),
            (-1e-9, 0.0),
            (0.0, 1e-7),
            (0.0, -1e-7),
            (5e-8, -5e-8),
        ];
        for (dx, dy) in fixed_offsets {
            total += 1;
            let (lon, lat) = lcc.inverse(ax + dx, ay + dy);
            if !lat.is_finite()
                || (lat.to_degrees() - pole_lat_deg).abs() > 1e-6
                || !lon.is_finite()
            {
                failures.push(format!(
                    "{name} fixed offset ({dx:e},{dy:e}): got ({:?}, {:?})",
                    lon.to_degrees(),
                    lat.to_degrees()
                ));
            }
        }
        for trial in 0..32 {
            let dx = rng.unit_signed() * 5e-8;
            let dy = rng.unit_signed() * 5e-8;
            total += 1;
            let (lon, lat) = lcc.inverse(ax + dx, ay + dy);
            if !lat.is_finite()
                || (lat.to_degrees() - pole_lat_deg).abs() > 1e-6
                || !lon.is_finite()
            {
                failures.push(format!(
                    "{name} seeded trial {trial} ({dx:e},{dy:e}): got ({:?}, {:?})",
                    lon.to_degrees(),
                    lat.to_degrees()
                ));
            }
        }

        // 3. Negative control: 100 km behind the cone apex is genuinely outside the cone sector
        //    (`|dlon| > pi`) and must still return NaN.
        let behind_y = if pole_lat_deg > 0.0 {
            ay + 100_000.0
        } else {
            ay - 100_000.0
        };
        total += 1;
        let (lon, lat) = lcc.inverse(ax, behind_y);
        if !lon.is_nan() || !lat.is_nan() {
            failures.push(format!(
                "{name} behind-apex negative control: expected (NaN, NaN), got ({lon:?}, {lat:?})"
            ));
        }
    }

    // 4. Non-metre unit LCC (EPSG:2227 California Zone 3 US survey feet): PROJ 9.8.1 apex and
    //    self-roundtrip at North Pole.
    let fwd_2227 = Transformer::from_epsg(4269, 2227).expect("EPSG:4269 -> 2227 must resolve");
    let inv_2227 = fwd_2227.inverse();
    let (self_x, self_y) = fwd_2227.point(-120.5, 90.0).expect("forward pole");
    for (label, x, y) in [
        (
            "epsg_2227_proj_apex",
            6_561_666.667_000_000_4,
            29_152_747.378_196_262,
        ),
        ("epsg_2227_self_fwd", self_x, self_y),
    ] {
        total += 1;
        match inv_2227.point(x, y) {
            Ok((lon, lat)) if lat.is_finite() && (lat - 90.0).abs() <= 1e-5 && lon.is_finite() => {}
            other => {
                failures.push(format!(
                    "{label} ({x}, {y}): got {other:?}, want Ok((_, 90.0))"
                ));
            }
        }
    }

    assert!(
        failures.is_empty(),
        "LCC apex oracle failed {}/{total} checks; first 10:\n{}",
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
fn oblique_stereographic_handles_both_poles_matching_proj_9_8() {
    let mut failures = Vec::new();
    let mut total = 0usize;

    let cases: [(&str, ObliqueStereographic, [(f64, f64, f64); 4]); 3] = [
        (
            "rd_new",
            ObliqueStereographic::new(
                Ellipsoid::BESSEL_1841,
                52.156_160_555_555_6,
                5.387_638_888_888_89,
                0.999_907_9,
                155_000.0,
                463_000.0,
            ),
            [
                (90.0, 155_000.0, 4_842_954.188_317_805_5),
                (-90.0, 155_000.0, -36_734_327.960_018_098),
                (89.999_999, 154_999.988_373_298_61, 4_842_954.065_095_259_8),
                (-89.999_999, 154_999.900_510_627_66, -36_734_326.905_606_061),
            ],
        ),
        (
            "south_wgs84",
            ObliqueStereographic::new(
                Ellipsoid::WGS84,
                -35.0,
                140.0,
                0.9996,
                500_000.0,
                1_000_000.0,
            ),
            [
                (90.0, 500_000.0, 25_434_915.352_931_861),
                (-90.0, 500_000.0, -5_638_765.107_317_078_9),
                (89.999_999, 499_999.673_619_276_44, 25_434_915.744_836_55),
                (
                    -89.999_999,
                    499_999.911_602_272_48,
                    -5_638_765.213_461_476_4,
                ),
            ],
        ),
        (
            "eq_wgs84",
            ObliqueStereographic::new(Ellipsoid::WGS84, 0.0, 0.0, 1.0, 0.0, 0.0),
            [
                (90.0, 0.0, 12_713_504.628_490_359),
                (-90.0, 0.0, -12_713_504.628_490_359),
                (89.999_999, 0.0, 12_713_504.418_618_325),
                (-89.999_999, 0.0, -12_713_504.418_618_321),
            ],
        ),
    ];

    for (name, proj, refs) in cases {
        for (lat_deg, exp_x, exp_y) in refs {
            // Check forward at multiple longitudes for exact poles (all longitudes must map to
            // the same point at ±90°), and at lon=0 for near-poles.
            let lons: &[f64] = if lat_deg.abs() == 90.0 {
                &[-180.0, -90.0, 0.0, 45.0, 180.0]
            } else {
                &[0.0]
            };
            for &lon_deg in lons {
                total += 1;
                let (gx, gy) = proj.forward(lon_deg.to_radians(), lat_deg.to_radians());
                let err = (gx - exp_x).hypot(gy - exp_y);
                if !err.is_finite() || err > 1e-4 {
                    failures.push(format!(
                        "{name} forward({lon_deg}, {lat_deg}): got ({gx:?}, {gy:?}) exp ({exp_x}, {exp_y}) err={err:e}"
                    ));
                    continue;
                }
                total += 1;
                let (rlon, rlat) = proj.inverse(gx, gy);
                if !rlon.is_finite()
                    || !rlat.is_finite()
                    || (rlat.to_degrees() - lat_deg).abs() > 1e-5
                {
                    failures.push(format!(
                        "{name} inverse({gx}, {gy}) for lat={lat_deg}: got ({:?}, {:?})",
                        rlon.to_degrees(),
                        rlat.to_degrees()
                    ));
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "ObliqueStereographic polar oracle failed {}/{total} checks; first 10:\n{}",
        failures.len(),
        failures
            .iter()
            .take(10)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
