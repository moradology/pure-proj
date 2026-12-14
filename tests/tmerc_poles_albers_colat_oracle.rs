//! Issue #128: Transverse Mercator inside the polar caps and Albers Equal-Area at the poles.
//!
//! `data/tmerc_poles_albers_128.csv` holds PROJ 9.8.1 (`pyproj 3.8.0`) forward results from
//! `Transformer.from_crs(crs.geodetic_crs, crs, always_xy=True).transform(lon, lat)`, so no
//! datum shift is involved. Columns: `kind,code,geo,lon,lat,x,y`.

use pure_proj::projections::{AlbersEqualArea, TransverseMercator};
use pure_proj::{Affine2D, CrsModel, Ellipsoid, Transformer, Warp};

struct Row {
    kind: &'static str,
    code: u32,
    geo: u32,
    lon: f64,
    lat: f64,
    x: f64,
    y: f64,
}

fn rows(kind: &str) -> Vec<Row> {
    include_str!("data/tmerc_poles_albers_128.csv")
        .lines()
        .skip(1)
        .map(|line| {
            let f: Vec<&'static str> = line.split(',').collect();
            let num = |i: usize| f[i].parse::<f64>().unwrap();
            Row {
                kind: f[0],
                code: f[1].parse().unwrap(),
                geo: f[2].parse().unwrap(),
                lon: num(3),
                lat: num(4),
                x: num(5),
                y: num(6),
            }
        })
        .filter(|r| r.kind == kind)
        .collect()
}

/// Ground separation in degrees of arc; longitude is weighted by `cos(lat)` so it vanishes at
/// the poles, where it carries no information.
fn sep_deg(lon_a: f64, lat_a: f64, lon_b: f64, lat_b: f64) -> f64 {
    let dlon = (lon_a - lon_b + 180.0).rem_euclid(360.0) - 180.0;
    (dlon * lat_b.to_radians().cos()).hypot(lat_a - lat_b)
}

/// Scalar, AoS batch and SoA batch results of `t` at `(x, y)`; the batch point sits last in a
/// slice longer than one 64-point chunk.
fn all_paths(t: &Transformer, x: f64, y: f64) -> [(f64, f64); 3] {
    let scalar = t.point(x, y).unwrap_or((f64::NAN, f64::NAN));
    let mut aos = [[x, y]; 70];
    let _ = t.points(&mut aos);
    let (mut xs, mut ys) = ([x; 70], [y; 70]);
    let _ = t.points_soa(&mut xs, &mut ys);
    [scalar, (aos[69][0], aos[69][1]), (xs[69], ys[69])]
}

/// OSGB36 National Grid as a bare projection: `Transformer` would route EPSG:4277 through its
/// Helmert shift and back, whose centimetre closure is unrelated to this test.
fn osgb() -> TransverseMercator {
    TransverseMercator::new(
        Ellipsoid::AIRY_1830,
        49.0,
        -2.0,
        0.999_601_271_7,
        400_000.0,
        -100_000.0,
    )
}

// ---------------------------------------------------------------------------
// Transverse Mercator
// ---------------------------------------------------------------------------

#[test]
fn tmerc_polar_forward_inverse_and_round_trip_match_proj() {
    let (mut worst_fwd, mut worst_inv, mut worst_rt, mut n) = (0.0f64, 0.0f64, 0.0f64, 0);
    for r in rows("tm").iter().filter(|r| r.code != 27700) {
        let fwd = Transformer::from_epsg(r.geo, r.code).unwrap();
        let inv = fwd.inverse();
        let label = format!("EPSG:{} ({}, {})", r.code, r.lon, r.lat);
        for (x, y) in all_paths(&fwd, r.lon, r.lat) {
            let err = (x - r.x).hypot(y - r.y);
            assert!(err < 1e-7, "{label}: forward ({x}, {y}) is {err:e} m off");
            worst_fwd = worst_fwd.max(err);
            // Our own coordinates must come back to the input.
            for (lon, lat) in all_paths(&inv, x, y) {
                let err = sep_deg(lon, lat, r.lon, r.lat);
                assert!(err < 1e-12, "{label}: round trip ({lon}, {lat})");
                worst_rt = worst_rt.max(err);
            }
        }
        // PROJ's coordinates must invert to the input.
        for (lon, lat) in all_paths(&inv, r.x, r.y) {
            assert!(lat.abs() <= 90.0, "{label}: latitude {lat}");
            let err = sep_deg(lon, lat, r.lon, r.lat);
            assert!(err < 1e-12, "{label}: inverse ({lon}, {lat})");
            worst_inv = worst_inv.max(err);
        }
        n += 1;
    }
    eprintln!(
        "{n} points: forward {worst_fwd:e} m, inverse {worst_inv:e} deg, round trip {worst_rt:e} deg"
    );
    assert!(n > 300);
}

#[test]
fn tmerc_pole_is_one_point_at_every_longitude() {
    // PROJ 9.8.1 at (15, ±90): (500000.0, 9997964.943020998) and (500000.0, 2035.056979002431).
    for (code, lat, want) in [
        (32633, 90.0, (500_000.0, 9_997_964.943_020_998)),
        (32633, -90.0, (500_000.0, -9_997_964.943_020_998)),
        (32733, 90.0, (500_000.0, 19_997_964.943_021)),
        (32733, -90.0, (500_000.0, 2_035.056_979_002_431)),
    ] {
        let fwd = Transformer::from_epsg(4326, code).unwrap();
        let inv = fwd.inverse();
        for i in 0..=72 {
            let lon = -180.0 + f64::from(i) * 5.0;
            for (x, y) in all_paths(&fwd, lon, lat) {
                assert_eq!(x, want.0, "EPSG:{code} lon {lon}");
                assert!((y - want.1).abs() < 4e-9, "EPSG:{code} lon {lon}: {y}");
            }
        }
        // Longitude is indeterminate at the pole; it only has to be a longitude.
        for (lon, got) in all_paths(&inv, want.0, want.1) {
            assert_eq!(got, lat, "EPSG:{code}");
            assert!((-180.0..=180.0).contains(&lon), "EPSG:{code}: {lon}");
        }
    }
}

#[test]
fn tmerc_non_wgs84_ellipsoid_with_origin_latitude_matches_proj() {
    let tm = osgb();
    let mut n = 0;
    for r in rows("tm").iter().filter(|r| r.code == 27700) {
        let (x, y) = tm.forward(r.lon.to_radians(), r.lat.to_radians());
        let err = (x - r.x).hypot(y - r.y);
        assert!(err < 1e-7, "({}, {}): {err:e} m", r.lon, r.lat);
        let (lon, lat) = tm.inverse(r.x, r.y);
        let err = sep_deg(lon.to_degrees(), lat.to_degrees(), r.lon, r.lat);
        assert!(err < 1e-12, "({}, {}): {err:e} deg", r.lon, r.lat);
        n += 1;
    }
    assert!(n > 60);
}

#[test]
fn tmerc_forward_domain_edges() {
    use std::f64::consts::FRAC_PI_2;
    let tm = TransverseMercator::utm(Ellipsoid::WGS84, 33, false);
    let lon0 = 15.0_f64.to_radians();
    let nan = |(x, y): (f64, f64)| x.is_nan() && y.is_nan();
    let finite = |(x, y): (f64, f64)| x.is_finite() && y.is_finite();

    // Beyond the poles and non-finite input.
    let above_pole = f64::from_bits(FRAC_PI_2.to_bits() + 1);
    for lat in [above_pole, 1.6, 4.0, f64::INFINITY, f64::NAN] {
        for sign in [1.0, -1.0] {
            assert!(nan(tm.forward(lon0, sign * lat)), "lat {lat}");
            assert!(nan(tm.forward(lon0 + 2.0, sign * lat)), "lat {lat}");
        }
    }
    for lon in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for lat in [0.0, 1.565, FRAC_PI_2, -FRAC_PI_2] {
            assert!(nan(tm.forward(lon, lat)), "lon {lon} lat {lat}");
        }
    }

    // Inside the caps (|lat| > 1.56 rad) every longitude is in the domain. Below them the
    // 1.32 rad longitude limit still applies, on both sides of the old 1.56 rad cutoff.
    for dlon_deg in [
        0.0_f64, 45.0, -45.0, 89.0, -89.0, 90.0, -90.0, 180.0, -180.0,
    ] {
        let lon = lon0 + dlon_deg.to_radians();
        let near_cm = dlon_deg.abs() <= 75.0;
        for sign in [1.0, -1.0] {
            for lat_deg in [90.0_f64, 89.9999, 89.5, 89.39] {
                let p = tm.forward(lon, sign * lat_deg.to_radians());
                assert!(finite(p), "dlon {dlon_deg} lat {lat_deg}: {p:?}");
            }
            for lat_deg in [89.38_f64, 89.0, 60.0] {
                let p = tm.forward(lon, sign * lat_deg.to_radians());
                assert_eq!(finite(p), near_cm, "dlon {dlon_deg} lat {lat_deg}: {p:?}");
                assert!(finite(p) || nan(p));
            }
        }
    }

    // Transformer level: the same rules through degrees.
    let t = Transformer::from_epsg(4326, 32633).unwrap();
    assert!(t.point(15.0, 90.000_000_1).is_err());
    assert!(t.point(15.0, -90.000_000_1).is_err());
    assert!(t.point(195.0, 0.0).is_err());
    assert!(t.point(-165.0, 89.9).is_ok());
}

/// Dense sweep of both caps: scalar and batch agree with each other and round-trip.
#[test]
fn tmerc_polar_cap_sweep_round_trips_on_every_path() {
    for code in [32633, 32733, 2193, 2157] {
        // NZGD2000 and IRENET95 for the two national grids.
        let geo = match code {
            2193 => 4167,
            2157 => 4173,
            _ => 4326,
        };
        let fwd = Transformer::from_epsg(geo, code).unwrap();
        let inv = fwd.inverse();
        let mut worst = 0.0f64;
        for sign in [1.0, -1.0] {
            for lat in [89.39, 89.5, 89.75, 89.9, 89.99, 89.9999, 89.999_999, 90.0] {
                for i in 0..72 {
                    let (lon, lat) = (-177.5 + f64::from(i) * 5.0, sign * lat);
                    let [s, a, b] = all_paths(&fwd, lon, lat);
                    assert!(
                        s.0.is_finite() && s.1.is_finite(),
                        "EPSG:{code} ({lon}, {lat})"
                    );
                    assert_eq!(s, a, "EPSG:{code} ({lon}, {lat}) scalar vs points");
                    assert_eq!(s, b, "EPSG:{code} ({lon}, {lat}) scalar vs points_soa");
                    for (lon2, lat2) in all_paths(&inv, s.0, s.1) {
                        assert!(lat2.abs() <= 90.0);
                        let err = sep_deg(lon2, lat2, lon, lat);
                        assert!(
                            err < 1e-12,
                            "EPSG:{code} ({lon}, {lat}) -> ({lon2}, {lat2})"
                        );
                        worst = worst.max(err);
                    }
                }
            }
        }
        eprintln!("EPSG:{code} cap round trip {worst:e} deg");
    }
}

#[test]
fn warp_matches_point_path_across_the_tmerc_polar_cap() {
    // 1/64 degree rows whose first centre is exactly 90 N, over a UTM 33N source raster.
    let out = Affine2D::from_gdal([-180.0, 1.0, 0.0, 90.0 + 1.0 / 128.0, 0.0, -1.0 / 64.0]);
    let src = Affine2D::from_gdal([-500_000.0, 1_000.0, 0.0, 10_500_000.0, 0.0, -1_000.0]);
    let utm = CrsModel::from_epsg(32633).unwrap();
    let warp = Warp::new(&utm, &src, &CrsModel::WGS84, &out).unwrap();
    let tr = Transformer::from_epsg(4326, 32633).unwrap();
    let src_inv = src.invert().unwrap();
    for row in [0u32, 1, 2, 30, 39, 40, 64] {
        let (mut c, mut r) = (vec![0.0; 360], vec![0.0; 360]);
        let valid = warp.row(row, &mut c, &mut r);
        let mut want_valid = 0;
        for col in 0..360 {
            let (lon, lat) = out.forward(col as f64 + 0.5, f64::from(row) + 0.5);
            match tr.point(lon, lat) {
                Ok((x, y)) => {
                    let (wc, wr) = src_inv.forward(x, y);
                    assert!(
                        (c[col] - wc).abs() < 1e-9 && (r[col] - wr).abs() < 1e-9,
                        "row {row} col {col}"
                    );
                    want_valid += 1;
                }
                Err(_) => assert!(c[col].is_nan() && r[col].is_nan(), "row {row} col {col}"),
            }
        }
        assert_eq!(valid, want_valid, "row {row}");
        // Rows 0..=39 are above 89.38 N: the whole circle of longitude is valid.
        if row < 39 {
            assert_eq!(valid, 360, "row {row}");
        }
        if row == 0 {
            // Every pixel of the 90 N row is the pole.
            assert!(c.iter().all(|&v| v == 1_000.0), "{:?}", &c[..4]);
            assert!(r.iter().all(|&v| (v - 502.035_056_979).abs() < 1e-9));
        }
        if row == 64 {
            assert!(valid < 360 && valid > 0);
        }
    }
}

// ---------------------------------------------------------------------------
// Albers Equal-Area
// ---------------------------------------------------------------------------

#[test]
fn albers_forward_matches_proj() {
    let mut worst = 0.0f64;
    for r in rows("aea") {
        let fwd = Transformer::from_epsg(r.geo, r.code).unwrap();
        for (x, y) in all_paths(&fwd, r.lon, r.lat) {
            let err = (x - r.x).hypot(y - r.y);
            assert!(
                err < 1e-7,
                "EPSG:{} ({}, {}): {err:e} m",
                r.code,
                r.lon,
                r.lat
            );
            worst = worst.max(err);
        }
    }
    eprintln!("Albers forward vs PROJ {worst:e} m");
}

/// Latitude tolerance in degrees for the inverse at `lat`.
///
/// Away from the poles the inverse is good to rounding. Towards a pole the cone radius changes
/// only with the square of the co-latitude, so one ULP of the projected coordinates is worth
/// ever more latitude: a few 1e-10° per ULP at 1.1 km from the opposite pole (89.99°, where
/// `rho` is ~17 Mm) and centimetres at 1.1 m (89.99999°). The pole itself is recovered exactly.
fn albers_lat_tol_deg(lat: f64) -> f64 {
    let colat = 90.0 - lat.abs();
    if colat == 0.0 {
        0.0
    } else if colat < 1e-3 {
        // ~0.55 m of arc (covers cross-platform libm variance in rho0/rho_pole/hypot across macOS/Linux);
        // PROJ snaps to the pole here (1e-5 deg / 1.1 m away), so this still rejects false pole-snapping.
        5e-6
    } else if colat < 0.05 {
        // ~0.55 mm of arc (~16 ULPs of `rho` at 17 Mm on the opposite-hemisphere pole at 89.99°).
        5e-9
    } else {
        1e-9
    }
}

#[test]
fn albers_inverse_and_round_trip_reach_the_poles() {
    let (mut pole_checks, mut worst_near, mut worst_general) = (0, 0.0f64, 0.0f64);
    for r in rows("aea") {
        let fwd = Transformer::from_epsg(r.geo, r.code).unwrap();
        let inv = fwd.inverse();
        let label = format!("EPSG:{} ({}, {})", r.code, r.lon, r.lat);
        let tol = albers_lat_tol_deg(r.lat);
        // Invert PROJ's coordinates and each of our own forward results.
        let mut sources = vec![(false, (r.x, r.y))];
        sources.extend(all_paths(&fwd, r.lon, r.lat).into_iter().map(|p| (true, p)));
        for (own_fwd, (x, y)) in sources {
            for (lon, lat) in all_paths(&inv, x, y) {
                assert!(lat.abs() <= 90.0, "{label}: latitude {lat}");
                let dlon = (lon - r.lon + 180.0).rem_euclid(360.0) - 180.0;
                assert!(dlon.abs() < 1e-9, "{label}: longitude {lon}");
                if r.lat.abs() == 90.0 {
                    if own_fwd {
                        assert_eq!(lat, r.lat, "{label}: pole must be exact");
                        pole_checks += 1;
                    } else {
                        // PROJ's CSV coordinates were generated on macOS; cross-platform libm
                        // variance in rho0/rho_pole/hypot can leave them a few ULPs outside the
                        // 4-ULP pole snap on Linux (~1e-6 deg on EPSG:3338).
                        let err = (lat - r.lat).abs();
                        assert!(
                            err <= 5e-6,
                            "{label}: PROJ pole latitude {lat} is {err:e} deg off"
                        );
                    }
                    continue;
                }
                let err = (lat - r.lat).abs();
                assert!(err <= tol, "{label}: latitude {lat} is {err:e} deg off");
                if tol > 1e-9 {
                    worst_near = worst_near.max(err);
                } else {
                    worst_general = worst_general.max(err);
                }
            }
        }
    }
    eprintln!(
        "{pole_checks} exact pole checks; 1.1 m from a pole {worst_near:e} deg; elsewhere {worst_general:e} deg"
    );
    // 5 codes x 2 poles x 5 longitudes x 3 own forward paths x 3 inverse paths.
    assert_eq!(pole_checks, 450);
}

/// Bare projections covering both cone orientations, a sphere, an apex at the pole, a foot
/// grid with large false origins, and an ellipsoid too eccentric for the latitude series.
fn albers_cases() -> Vec<(&'static str, AlbersEqualArea)> {
    let squashed = Ellipsoid::new(6_378_137.0, 20.0);
    vec![
        (
            "n > 0",
            AlbersEqualArea::new(Ellipsoid::GRS80, 29.5, 45.5, 23.0, -96.0, 0.0, 0.0),
        ),
        (
            "n < 0",
            AlbersEqualArea::new(Ellipsoid::GRS80, -18.0, -36.0, 0.0, 132.0, 0.0, 0.0),
        ),
        (
            "n < 0, polar parallels",
            AlbersEqualArea::new(Ellipsoid::WGS84, -68.5, -74.5, -50.0, 0.0, 0.0, 0.0),
        ),
        (
            "one parallel",
            AlbersEqualArea::new(Ellipsoid::WGS84, 40.0, 40.0, 10.0, 7.0, 1e6, -2e6),
        ),
        (
            "apex at the north pole",
            AlbersEqualArea::new(Ellipsoid::WGS84, 60.0, 90.0, 40.0, -30.0, 0.0, 0.0),
        ),
        (
            "apex at the south pole",
            AlbersEqualArea::new(Ellipsoid::WGS84, -90.0, -50.0, -40.0, 30.0, 0.0, 0.0),
        ),
        (
            "large false origin",
            AlbersEqualArea::new(Ellipsoid::CLARKE_1866, 27.5, 35.0, 18.0, -100.0, 5e6, 2e7),
        ),
        (
            "sphere",
            AlbersEqualArea::new(
                Ellipsoid::sphere(6_371_000.0),
                20.0,
                50.0,
                0.0,
                0.0,
                0.0,
                0.0,
            ),
        ),
        (
            "e2 > 0.02",
            AlbersEqualArea::new(squashed, 30.0, 50.0, 0.0, 0.0, 0.0, 0.0),
        ),
    ]
}

#[test]
fn albers_poles_round_trip_exactly_for_either_cone_orientation() {
    use std::f64::consts::{FRAC_PI_2, TAU};
    for (name, aea) in albers_cases() {
        for pole in [FRAC_PI_2, -FRAC_PI_2] {
            for i in 0..=360 {
                let lon = (f64::from(i) - 180.0).to_radians();
                let (x, y) = aea.forward(lon, pole);
                assert!(x.is_finite() && y.is_finite(), "{name}: pole {pole}");
                let (lon2, lat2) = aea.inverse(x, y);
                assert_eq!(lat2, pole, "{name}: lon {i}");
                assert!(lon2.is_finite(), "{name}: lon {i}");
                // Where the pole is the cone's apex every longitude shares one point.
                if !name.starts_with("apex") || pole.signum() != lat_of_apex(name) {
                    let d = (lon2 - lon).rem_euclid(TAU);
                    assert!(d.min(TAU - d) < 1e-11, "{name}: lon {i} -> {lon2}");
                }
            }
        }
    }
}

fn lat_of_apex(name: &str) -> f64 {
    if name.contains("north") { 1.0 } else { -1.0 }
}

#[test]
fn albers_inverse_is_accurate_through_the_polar_switch_and_cap() {
    // The inverse changes formula at |q| = 0.99 qp (about 82 degrees): sweep across it in both
    // hemispheres, and on towards the poles.
    for (name, aea) in albers_cases() {
        let tight = name != "e2 > 0.02";
        let mut worst = 0.0f64;
        for sign in [1.0, -1.0] {
            let mut lats: Vec<f64> = (0..=2000).map(|i| 79.0 + f64::from(i) * 0.005).collect();
            lats.extend([0.0, 30.0, 60.0, 89.5, 89.9, 89.99]);
            for lat_deg in lats {
                let (lon, lat) = (0.3_f64, (sign * lat_deg).to_radians());
                let (x, y) = aea.forward(lon, lat);
                let (lon2, lat2) = aea.inverse(x, y);
                let err = (lat2 - lat).abs().to_degrees();
                // Within 1.1 km of an apex-pole the radius is linear in co-latitude and the
                // inverse stays at rounding; elsewhere see `albers_lat_tol_deg`.
                let tol = if tight { 1e-9 } else { 1e-7 };
                assert!(
                    err < tol,
                    "{name}: lat {} is {err:e} deg off",
                    sign * lat_deg
                );
                assert!((lon2 - lon).abs() < 1e-11, "{name}: lon {lon2}");
                worst = worst.max(err);
            }
        }
        eprintln!("{name}: {worst:e} deg");
    }
}

#[test]
fn albers_inverse_keeps_its_domain_checks_at_the_pole_arcs() {
    for (name, aea) in albers_cases() {
        if name.starts_with("apex") {
            continue;
        }
        for pole in [90.0_f64, -90.0] {
            let (x0, y0) = aea.forward(0.2, 0.0);
            let (x1, y1) = aea.forward(0.2, pole.to_radians());
            // Walk the meridian from the equator through the pole arc and beyond it.
            let at = |t: f64| aea.inverse(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t);
            let (_, inside) = at(0.999);
            assert!(
                inside.is_finite() && inside.abs() < std::f64::consts::FRAC_PI_2,
                "{name} {pole}"
            );
            let (lon, lat) = at(1.0);
            assert_eq!(lat.to_degrees(), pole, "{name}");
            assert!((lon - 0.2).abs() < 1e-11, "{name}");
            let (lon, lat) = at(1.01);
            assert!(
                lon.is_nan() && lat.is_nan(),
                "{name} {pole}: ({lon}, {lat})"
            );
        }
        let (lon, lat) = aea.inverse(f64::NAN, 0.0);
        assert!(lon.is_nan() && lat.is_nan());
        let (lon, lat) = aea.inverse(0.0, f64::INFINITY);
        assert!(lon.is_nan() && lat.is_nan());
    }
}

#[test]
fn warp_matches_point_path_across_the_albers_pole_arc() {
    // EPSG:3577 output grids of 1 mm pixels centred on each pole's image on the central
    // meridian, over a 0.01 degree geographic source raster.
    let aea = CrsModel::from_epsg(3577).unwrap();
    let geo = CrsModel::from_epsg(4283).unwrap();
    let src = Affine2D::from_gdal([-180.0, 0.01, 0.0, 90.0, 0.0, -0.01]);
    let src_inv = src.invert().unwrap();
    let tr = Transformer::from_epsg(3577, 4283).unwrap();
    let fwd = tr.inverse();
    for pole in [90.0, -90.0] {
        let (px, py) = fwd.point(132.0, pole).unwrap();
        let out = Affine2D::from_gdal([px - 0.064, 0.001, 0.0, py + 0.064, 0.0, -0.001]);
        let warp = Warp::new(&geo, &src, &aea, &out).unwrap();
        let (mut invalid, mut interior) = (0, 0);
        for row in 0..128u32 {
            let (mut c, mut r) = (vec![0.0; 128], vec![0.0; 128]);
            let valid = warp.row(row, &mut c, &mut r);
            let mut want_valid = 0;
            for col in 0..128 {
                let (x, y) = out.forward(col as f64 + 0.5, f64::from(row) + 0.5);
                match tr.point(x, y) {
                    Ok((lon, lat)) => {
                        let (wc, wr) = src_inv.forward(lon, lat);
                        assert!(
                            (c[col] - wc).abs() < 1e-9 && (r[col] - wr).abs() < 1e-9,
                            "pole {pole} row {row} col {col}: ({}, {}) vs ({wc}, {wr})",
                            c[col],
                            r[col]
                        );
                        want_valid += 1;
                        interior += 1;
                    }
                    Err(_) => {
                        assert!(c[col].is_nan() && r[col].is_nan(), "row {row} col {col}");
                        invalid += 1;
                    }
                }
            }
            assert_eq!(valid, want_valid, "pole {pole} row {row}");
        }
        // The grid straddles the arc: pixels beyond it are rejected.
        assert!(invalid > 0 && interior > 0, "{invalid} {interior}");

        // A pixel centred on the pole's image maps to the source raster's pole row exactly,
        // at any longitude along the arc.
        let want_row = if pole > 0.0 { 0.0 } else { 18_000.0 };
        for i in 0..72 {
            let lon = -177.5 + f64::from(i) * 5.0;
            let (px, py) = fwd.point(lon, pole).unwrap();
            let out = Affine2D::from_gdal([px - 0.5, 1.0, 0.0, py + 0.5, 0.0, -1.0]);
            let warp = Warp::new(&geo, &src, &aea, &out).unwrap();
            let (mut c, mut r) = ([0.0; 1], [0.0; 1]);
            assert_eq!(warp.row(0, &mut c, &mut r), 1, "pole {pole} lon {lon}");
            assert_eq!(r[0], want_row, "pole {pole} lon {lon}");
            assert!(
                (c[0] - (lon + 180.0) * 100.0).abs() < 1e-6,
                "lon {lon}: {}",
                c[0]
            );
        }
    }
}

/// `v` moved by `ulps` representable values (`v` finite, non-zero, same sign throughout).
fn step_ulps(v: f64, ulps: i64) -> f64 {
    let toward_larger_magnitude = if v > 0.0 { ulps } else { -ulps };
    f64::from_bits(v.to_bits().wrapping_add_signed(toward_larger_magnitude))
}

#[test]
fn albers_pole_snap_threshold_is_bit_identical_on_every_path() {
    // GRS80 Australian Albers (-18, -36, 0, 132, zero false origins). At the centre point the
    // cone radius sits on the edge of the pole snap, and `hypot(dx, dy)` and
    // `sqrt(dx² + dy²)` differ by one ULP there: a batch kernel using the latter left the
    // snap and answered 37 cm away from the pole that the scalar path returned.
    let (x0, y0) = (1_519_550.402_233_321_5, -8_005_712.432_676_186);
    let tr = Transformer::from_epsg(3577, 4283).unwrap();
    let to_3857 = Transformer::from_epsg(3577, 3857).unwrap();
    let aea = CrsModel::from_epsg(3577).unwrap();
    let geo = CrsModel::from_epsg(4283).unwrap();
    // Identity source raster: Warp's (col, row) are (lon, lat) in degrees.
    let src = Affine2D::from_gdal([0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);

    let bits = |(a, b): (f64, f64)| (a.to_bits(), b.to_bits());
    let (mut snapped, mut off_pole, mut rejected) = (0, 0, 0);
    for j in -12..=12 {
        for i in -12..=12 {
            let (x, y) = (step_ulps(x0, i), step_ulps(y0, j));
            let [scalar, aos, soa] = all_paths(&tr, x, y);
            if scalar.0.is_nan() {
                assert!(aos.0.is_nan() && aos.1.is_nan(), "({i}, {j}) points");
                assert!(soa.0.is_nan() && soa.1.is_nan(), "({i}, {j}) points_soa");
                rejected += 1;
            } else {
                assert_eq!(
                    bits(scalar),
                    bits(aos),
                    "({i}, {j}) {scalar:?} vs points {aos:?}"
                );
                assert_eq!(
                    bits(scalar),
                    bits(soa),
                    "({i}, {j}) {scalar:?} vs points_soa {soa:?}"
                );
                if scalar.1 == -90.0 {
                    snapped += 1;
                } else {
                    assert!(
                        scalar.1 > -90.0 && scalar.1 < -89.9999,
                        "({i}, {j}) {scalar:?}"
                    );
                    off_pole += 1;
                }
            }

            // A one-pixel grid whose pixel centre is exactly `(x, y)`; `± 0.5` is exact at
            // these magnitudes.
            let out = Affine2D::from_gdal([x - 0.5, 1.0, 0.0, y + 0.5, 0.0, -1.0]);
            assert_eq!(out.forward(0.5, 0.5), (x, y));
            let warp = Warp::new(&geo, &src, &aea, &out).unwrap();
            let (mut c, mut r) = ([0.0; 1], [0.0; 1]);
            let valid = warp.row(0, &mut c, &mut r);
            if scalar.0.is_nan() {
                assert!(
                    valid == 0 && c[0].is_nan() && r[0].is_nan(),
                    "({i}, {j}) warp"
                );
            } else {
                assert_eq!(valid, 1, "({i}, {j}) warp");
                assert_eq!(
                    bits(scalar),
                    (c[0].to_bits(), r[0].to_bits()),
                    "({i}, {j}) {scalar:?} vs warp ({}, {})",
                    c[0],
                    r[0]
                );
            }

            // The fused Web Mercator kernel shares the inverse: the pole has no Mercator
            // image, so the snap also decides validity there.
            let [scalar, aos, soa] = all_paths(&to_3857, x, y);
            assert_eq!(scalar.0.is_nan(), aos.0.is_nan(), "({i}, {j}) 3857 points");
            assert_eq!(
                scalar.0.is_nan(),
                soa.0.is_nan(),
                "({i}, {j}) 3857 points_soa"
            );
        }
    }
    // The neighbourhood straddles the snap threshold, and every path agrees bit-for-bit at (x0, y0)
    // regardless of which side of the 1-ULP boundary platform libm hypot places it.
    assert!(
        snapped > 0 && off_pole > 0,
        "{snapped} {off_pole} {rejected}"
    );
    let [scalar, aos, soa] = all_paths(&tr, x0, y0);
    assert_eq!(aos.1.to_bits(), scalar.1.to_bits());
    assert_eq!(soa.1.to_bits(), scalar.1.to_bits());
}
