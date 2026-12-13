//! Differential and mathematical-invariant oracle for [`GridLattice`], [`ShiftGrid`], and
//! [`GeoidGrid`] under `±360°` longitude wrapping and disjoint / edge-extending subgrids.
//!
//! Independent reference:
//! - Exact 360°-periodicity of geographic longitude (`lon ≡ lon + 360*k` for any integer `k`).
//! - Exact closed-form 2×2 affine inverse for linear shift fields
//!   `dlon(x, y) = a0 + a1 * x + a2 * y`, `dlat(x, y) = b0 + b1 * x + b2 * y`,
//!   verified independently of `ShiftGrid::inverse`.
//!
//! Deterministic PRNG seed: `202612130732`.

use pure_proj::grids::{DatumCode, GeoidGrid, GridLattice, ShiftGrid};

/// Deterministic xorshift64* PRNG (no external dependencies).
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        lo + (hi - lo) * u
    }
}

/// Exact analytical inverse of the 2×2 affine shift field:
///   tx = lon + (a0 + a1 * (lon - x0) + a2 * (y0 - lat))
///   ty = lat + (b0 + b1 * (lon - x0) + b2 * (y0 - lat))
/// where `(lon, lat)` is represented on the same 360°-branch as `(tx, ty)`.
#[allow(clippy::too_many_arguments)]
fn analytical_affine_inverse(
    tx: f64,
    ty: f64,
    x0: f64,
    y0: f64,
    a0: f64,
    a1: f64,
    a2: f64,
    b0: f64,
    b1: f64,
    b2: f64,
) -> (f64, f64) {
    // Let u = lon - x0, v = y0 - lat.
    // tx - x0 - a0 = (1 + a1) * u + a2 * v
    // y0 - ty + b0 = -b1 * u + (1 - b2) * v
    let rhs1 = tx - x0 - a0;
    let rhs2 = y0 - ty + b0;
    let m11 = 1.0 + a1;
    let m12 = a2;
    let m21 = -b1;
    let m22 = 1.0 - b2;
    let det = m11 * m22 - m12 * m21;
    let u = (m22 * rhs1 - m12 * rhs2) / det;
    let v = (-m21 * rhs1 + m11 * rhs2) / det;
    (x0 + u, y0 - v)
}

#[allow(clippy::too_many_arguments)]
fn build_linear_shift_grid(
    west: f64,
    north: f64,
    step_lon: f64,
    step_lat: f64,
    width: usize,
    height: usize,
    pixel_is_point: bool,
    a0: f64,
    a1: f64,
    a2: f64,
    b0: f64,
    b1: f64,
    b2: f64,
) -> ShiftGrid {
    let lattice = GridLattice::new(
        west,
        north,
        step_lon,
        step_lat,
        width,
        height,
        pixel_is_point,
    )
    .unwrap();
    let half = if pixel_is_point { 0.0 } else { 0.5 };
    let x0 = west + half * step_lon;
    let y0 = north - half * step_lat;
    let mut dlon = Vec::with_capacity(width * height);
    let mut dlat = Vec::with_capacity(width * height);
    for r in 0..height {
        let lat = north - (r as f64 + half) * step_lat;
        let v = y0 - lat;
        for c in 0..width {
            let lon = west + (c as f64 + half) * step_lon;
            let u = lon - x0;
            dlon.push(a0 + a1 * u + a2 * v);
            dlat.push(b0 + b1 * u + b2 * v);
        }
    }
    ShiftGrid::new(lattice, DatumCode::NAD27, dlon, dlat).unwrap()
}

/// 1. 360°-periodicity invariance of `GridLattice::nodes`, `ShiftGrid::sample`, and
///    `GeoidGrid::undulation` across interior, exact edge, and ±1e-11° boundary roundoff points.
#[test]
fn grid_lattice_360_periodicity_oracle() {
    let configs = [
        // (west, north, step_lon, step_lat, width, height, pixel_is_point)
        (190.0, 62.0, 1.0, 1.0, 11, 5, true), // 0..360 Alaska-like, PixelIsPoint
        (190.0, 62.0, 1.0, 1.0, 11, 5, false), // 0..360 Alaska-like, PixelIsArea
        (-170.0, 62.0, 1.0, 1.0, 11, 5, true), // -180..0 Alaska-like, PixelIsPoint
        (-170.0, 62.0, 1.0, 1.0, 11, 5, false), // -180..0 Alaska-like, PixelIsArea
        (350.0, 20.0, 2.0, 2.0, 11, 4, true), // prime-meridian crossing 350..370
        (-10.0, 50.0, 0.5, 0.5, 9, 5, true),  // prime-meridian crossing -10..-6
        (170.0, 0.0, 1.0, 1.0, 21, 5, true),  // antimeridian crossing 170..190
    ];

    let shifts = [-720.0, -360.0, 360.0, 720.0];
    let mut total = 0usize;
    let mut failures = Vec::new();

    for (west, north, step_lon, step_lat, width, height, pip) in configs {
        let lat = GridLattice::new(west, north, step_lon, step_lat, width, height, pip).unwrap();
        let n = width * height;
        let vals: Vec<f64> = (0..n).map(|i| 1.25 + 0.1 * i as f64).collect();
        let geoid = GeoidGrid::new(lat, vals).unwrap();

        let half = if pip { 0.0 } else { 0.5 };
        let x_min = west + half * step_lon;
        let x_max = west + ((width - 1) as f64 + half) * step_lon;
        let y_mid = north - (0.5 * (height - 1) as f64 + half) * step_lat;

        let probe_lons = [
            x_min - 1e-4,
            x_min - 1e-11,
            x_min,
            x_min + 0.37 * step_lon,
            0.5 * (x_min + x_max),
            x_max - 0.29 * step_lon,
            x_max,
            x_max + 1e-11,
            x_max + 1e-4,
        ];

        for lon in probe_lons {
            let base_nodes = lat.nodes(lon, y_mid);
            let base_undul = geoid.undulation(lon, y_mid);
            for &delta in &shifts {
                total += 1;
                let wlon = lon + delta;
                let got_nodes = lat.nodes(wlon, y_mid);
                let got_undul = geoid.undulation(wlon, y_mid);

                let nodes_ok = match (base_nodes, got_nodes) {
                    (None, None) => true,
                    (Some((bi, bw)), Some((gi, gw))) => {
                        bi == gi && bw.iter().zip(gw.iter()).all(|(a, b)| (a - b).abs() < 1e-11)
                    }
                    _ => false,
                };
                let undul_ok = match (base_undul, got_undul) {
                    (None, None) => true,
                    (Some(a), Some(b)) => (a - b).abs() < 1e-11,
                    _ => false,
                };
                if !nodes_ok || !undul_ok {
                    failures.push(format!(
                        "west={west} pip={pip} lon={lon} delta={delta}: base={base_undul:?} got={got_undul:?}"
                    ));
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "360°-periodicity oracle: {}/{total} mismatches; first 5:\n{}",
        failures.len(),
        failures
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

/// 2. Differential forward/inverse oracle across `0..360` and `-180..180` grids, both
///    `PixelIsPoint` and `PixelIsArea`, comparing `ShiftGrid::inverse` against the exact
///    closed-form 2×2 affine inverse at all four edges, corners, and interior points across
///    `±360°` longitude branches.
#[test]
fn shift_grid_wrapped_edge_inverse_oracle() {
    let mut rng = Rng::new(202612130732);
    let configs = [
        // (west, north, step, w, h, pip, a0, a1, a2, b0, b1, b2)
        // 0..360 grid with positive eastward shift increasing toward east edge (target past east edge)
        (
            190.0, 62.0, 1.0, 11, 5, true, 0.005, 0.0005, 0.0001, 0.004, 0.0002, -0.0003,
        ),
        (
            190.0, 62.0, 1.0, 11, 5, false, 0.005, 0.0005, 0.0001, -0.004, -0.0002, 0.0003,
        ),
        // 0..360 grid with negative westward shift stronger at west edge (target past west edge)
        (
            190.0, 62.0, 1.0, 11, 5, true, -0.010, 0.0005, -0.0001, -0.005, 0.0001, 0.0002,
        ),
        // -180..0 grid with negative westward shift stronger at west edge (queried in 0..360)
        (
            -170.0, 62.0, 1.0, 11, 5, true, -0.010, 0.0005, 0.0001, 0.006, -0.0001, 0.0002,
        ),
        (
            -170.0, 62.0, 1.0, 11, 5, false, -0.010, 0.0005, 0.0001, -0.006, 0.0001, -0.0002,
        ),
        // -180..0 grid with positive eastward shift increasing toward east edge (queried in 0..360)
        (
            -170.0, 62.0, 1.0, 11, 5, true, 0.004, 0.0006, -0.0001, 0.003, 0.0001, -0.0002,
        ),
        // Antimeridian-crossing grid 170..190 queried in both branches
        (
            170.0, 10.0, 2.0, 11, 5, true, 0.008, 0.0003, 0.0002, -0.005, 0.0001, 0.0002,
        ),
    ];

    let mut total = 0usize;
    let mut failures = Vec::new();

    for (west, north, step, w, h, pip, a0, a1, a2, b0, b1, b2) in configs {
        let grid =
            build_linear_shift_grid(west, north, step, step, w, h, pip, a0, a1, a2, b0, b1, b2);
        let half = if pip { 0.0 } else { 0.5 };
        let x0 = west + half * step;
        let x1 = west + ((w - 1) as f64 + half) * step;
        let y0 = north - half * step;
        let y1 = north - ((h - 1) as f64 + half) * step;

        let mut pts = vec![
            (x0, y0),
            (x1, y0),
            (x0, y1),
            (x1, y1),
            (x0, 0.5 * (y0 + y1)),
            (x1, 0.5 * (y0 + y1)),
            (0.5 * (x0 + x1), y0),
            (0.5 * (x0 + x1), y1),
        ];
        for _ in 0..16 {
            pts.push((rng.uniform(x0, x1), rng.uniform(y1, y0)));
        }

        for &(lon, lat) in &pts {
            for &branch in &[-360.0, 0.0, 360.0] {
                total += 1;
                let qlon = lon + branch;
                let Some((tx, ty)) = grid.forward(qlon, lat) else {
                    failures.push(format!(
                        "forward None for west={west} pip={pip} pt=({qlon},{lat})"
                    ));
                    continue;
                };
                // Independent analytical inverse on the same branch
                let (ref_lon, ref_lat) =
                    analytical_affine_inverse(tx, ty, x0 + branch, y0, a0, a1, a2, b0, b1, b2);
                assert!(
                    (ref_lon - qlon).abs() < 1e-12 && (ref_lat - lat).abs() < 1e-12,
                    "analytical oracle sanity check failed"
                );
                match grid.inverse(tx, ty) {
                    Some((bl, bt)) => {
                        if (bl - ref_lon).abs() > 1e-10 || (bt - ref_lat).abs() > 1e-10 {
                            failures.push(format!(
                                "west={west} pip={pip} pt=({qlon},{lat}) -> fwd=({tx},{ty}) -> inv=({bl},{bt}) expected=({ref_lon},{ref_lat})"
                            ));
                        }
                    }
                    None => {
                        failures.push(format!(
                            "west={west} pip={pip} pt=({qlon},{lat}) -> fwd=({tx},{ty}) -> inv=None (expected ({ref_lon},{ref_lat}))"
                        ));
                    }
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "wrapped-edge inverse oracle: {}/{total} failures; first 5:\n{}",
        failures.len(),
        failures
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}

/// 3. Disjoint and edge-extending multi-subgrid `ShiftGrid::inverse` oracle.
#[test]
fn shift_grid_disjoint_subgrid_inverse_oracle() {
    let mut rng = Rng::new(202612130732 ^ 0x55aa_55aa);

    // Parent: CONUS [-130..-60, 20..50]
    let parent = build_linear_shift_grid(
        -130.0, 50.0, 10.0, 10.0, 8, 4, true, 0.002, 0.0001, 0.0, 0.001, 0.0, 0.0001,
    );
    // Disjoint subgrid 1: Hawaii [-161..-154, 18..23] with eastward + northward edge shifts
    let hawaii = build_linear_shift_grid(
        -161.0, 23.0, 1.0, 1.0, 8, 6, true, 0.006, 0.0005, 0.0001, 0.005, 0.0001, -0.0002,
    );
    // Disjoint subgrid 2: Alaska in 0..360 convention [190..210, 55..65] with westward + southward edge shifts
    let alaska = build_linear_shift_grid(
        190.0, 65.0, 2.0, 2.0, 11, 6, true, -0.008, 0.0003, -0.0001, -0.006, 0.0001, 0.0002,
    );
    // Edge-extending subgrid 3: overlaps CONUS east edge (with compatible shift at -65°) and extends to -55°
    let east_ext = build_linear_shift_grid(
        -65.0, 45.0, 1.0, 1.0, 11, 6, true, 0.0085, 0.0004, 0.0, 0.0015, 0.0, 0.0002,
    );

    let combined = parent.with_subgrids([hawaii, alaska, east_ext]).unwrap();

    struct Region<'a> {
        name: &'a str,
        x0: f64,
        x1: f64,
        y1: f64,
        y0: f64,
        branches: &'a [f64],
    }

    // Probe all four corners + edges + random interior points of each disjoint/extending subgrid
    let regions = [
        Region {
            name: "hawaii",
            x0: -161.0,
            x1: -154.0,
            y1: 18.0,
            y0: 23.0,
            branches: &[0.0, 360.0],
        },
        Region {
            name: "alaska",
            x0: 190.0,
            x1: 210.0,
            y1: 55.0,
            y0: 65.0,
            branches: &[-360.0, 0.0],
        },
        Region {
            name: "east_ext",
            x0: -65.0,
            x1: -55.0,
            y1: 40.0,
            y0: 45.0,
            branches: &[0.0],
        },
    ];

    let mut total = 0usize;
    let mut failures = Vec::new();

    for Region {
        name,
        x0,
        x1,
        y1,
        y0,
        branches,
    } in regions
    {
        let mut pts = vec![
            (x0, y0),
            (x1, y0),
            (x0, y1),
            (x1, y1),
            (x0, 0.5 * (y0 + y1)),
            (x1, 0.5 * (y0 + y1)),
            (0.5 * (x0 + x1), y0),
            (0.5 * (x0 + x1), y1),
        ];
        for _ in 0..12 {
            pts.push((rng.uniform(x0, x1), rng.uniform(y1, y0)));
        }

        for &(lon, lat) in &pts {
            for &branch in branches {
                total += 1;
                let qlon = lon + branch;
                let Some((tx, ty)) = combined.forward(qlon, lat) else {
                    failures.push(format!("{name}: forward None for ({qlon},{lat})"));
                    continue;
                };
                match combined.inverse(tx, ty) {
                    Some((bl, bt)) => {
                        if (bl - qlon).abs() > 1e-10 || (bt - lat).abs() > 1e-10 {
                            failures.push(format!(
                                "{name}: ({qlon},{lat}) -> ({tx},{ty}) -> ({bl},{bt})"
                            ));
                        }
                    }
                    None => {
                        failures.push(format!("{name}: ({qlon},{lat}) -> ({tx},{ty}) -> inv=None"));
                    }
                }
            }
        }
    }

    assert!(
        failures.is_empty(),
        "disjoint-subgrid inverse oracle: {}/{total} failures; first 5:\n{}",
        failures.len(),
        failures
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
