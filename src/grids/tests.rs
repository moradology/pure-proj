use super::{DatumCode, GeoidGrid, GridLattice, ShiftGrid, VerticalDatum, metres_to_degrees};
use crate::crs::Projection;
use crate::{CrsError, CrsModel, GridFallback};
use std::sync::Arc;

/// Source datum of the synthetic test grids.
const TEST_DATUM: DatumCode = DatumCode::NAD27;

fn lattice(
    west: f64,
    north: f64,
    step_lon: f64,
    step_lat: f64,
    width: usize,
    height: usize,
    pixel_is_point: bool,
) -> GridLattice {
    GridLattice::new(
        west,
        north,
        step_lon,
        step_lat,
        width,
        height,
        pixel_is_point,
    )
    .unwrap()
}

#[allow(clippy::too_many_arguments)]
fn shift_grid(
    west: f64,
    north: f64,
    step_lon: f64,
    step_lat: f64,
    width: usize,
    height: usize,
    pixel_is_point: bool,
    dlon: Vec<f64>,
    dlat: Vec<f64>,
) -> Result<ShiftGrid, CrsError> {
    ShiftGrid::new(
        lattice(
            west,
            north,
            step_lon,
            step_lat,
            width,
            height,
            pixel_is_point,
        ),
        TEST_DATUM,
        dlon,
        dlat,
    )
}

/// `model` bridged through `grid` (re-tagged to the model's datum), falling back to the
/// model's own Helmert shift (or none) outside the grid.
fn with_lax_grid(model: &CrsModel, grid: &ShiftGrid) -> CrsModel {
    let fallback = model
        .helmert()
        .map_or(GridFallback::Identity, |h| GridFallback::Helmert(*h));
    model
        .clone()
        .with_shift_grid(Arc::new(retag(grid, model)), fallback)
        .unwrap()
}

/// A copy of `grid` whose source datum is `model`'s.
fn retag(grid: &ShiftGrid, model: &CrsModel) -> ShiftGrid {
    let datum = model.datum_code().unwrap_or(TEST_DATUM);
    let l = *grid.lattice();
    let n = l.width() * l.height();
    let (mut dlon, mut dlat) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for r in 0..l.height() {
        for c in 0..l.width() {
            let half = if l.pixel_is_point() { 0.0 } else { 0.5 };
            let lon = l.west_deg() + (c as f64 + half) * l.step_lon_deg();
            let lat = l.north_deg() - (r as f64 + half) * l.step_lat_deg();
            let (a, b) = grid.sample(lon, lat).unwrap_or((f64::NAN, f64::NAN));
            dlon.push(a);
            dlat.push(b);
        }
    }
    ShiftGrid::new(l, datum, dlon, dlat).unwrap()
}

/// 4×4 grid whose offsets are linear in (col, row), so bilinear sampling is exact.
fn grid(west: f64, north: f64, step: f64, pixel_is_point: bool) -> ShiftGrid {
    let (mut dlon, mut dlat) = (Vec::new(), Vec::new());
    for r in 0..4 {
        for c in 0..4 {
            dlon.push(1e-4 * (c as f64 + 2.0 * r as f64));
            dlat.push(3e-5 * c as f64 - 2e-5 * r as f64);
        }
    }
    shift_grid(west, north, step, step, 4, 4, pixel_is_point, dlon, dlat).unwrap()
}

fn close(a: (f64, f64), b: (f64, f64)) -> bool {
    (a.0 - b.0).abs() < 1e-15 && (a.1 - b.1).abs() < 1e-15
}

#[test]
fn bilinear_interior_edges_and_nan() {
    let g = grid(140.0, -30.0, 1.0, true);
    // col 1.5, row 1.25
    assert!(close(
        g.sample(141.5, -31.25).unwrap(),
        (1e-4 * 4.0, 3e-5 * 1.5 - 2e-5 * 1.25)
    ));
    // Exact far corner is inside; a hair beyond is not.
    assert!(close(
        g.sample(143.0, -33.0).unwrap(),
        (1e-4 * 9.0, 3e-5 * 3.0 - 2e-5 * 3.0)
    ));
    assert!(g.sample(143.01, -32.0).is_none());
    assert!(g.sample(141.0, -29.99).is_none());

    let mut dlon = vec![0.0; 16];
    dlon[5] = f64::NAN; // (col 1, row 1)
    let holed = shift_grid(140.0, -30.0, 1.0, 1.0, 4, 4, true, dlon, vec![0.0; 16]).unwrap();
    assert!(holed.sample(141.5, -31.5).is_none());
    assert_eq!(holed.sample(142.5, -32.5), Some((0.0, 0.0)));
    assert!(shift_grid(0.0, 0.0, 1.0, 1.0, 4, 4, true, vec![0.0; 15], vec![0.0; 16]).is_err());
}

#[test]
fn pixel_is_area_offsets_half_cell() {
    let point = grid(140.0, -30.0, 1.0, true);
    let area = grid(140.0, -30.0, 1.0, false);
    // The area grid's pixel (1, 2) centre sits half a cell inside the tiepoint corner.
    assert_eq!(area.sample(141.5, -32.5), point.sample(141.0, -32.0));
    assert!(area.sample(140.25, -31.0).is_none());
    assert!(point.sample(140.25, -31.0).is_some());
    assert_ne!(point, area);
}

#[test]
fn wraps_longitude_into_grid_domain() {
    let global = grid(0.0, 60.0, 120.0, true); // centres at 0, 120, 240, 360
    assert_eq!(global.sample(-60.0, 0.0), global.sample(300.0, 0.0));
    assert!(global.sample(-60.0, 0.0).is_some());
    let west = grid(-10.0, 50.0, 1.0, true); // centres at -10..-7
    assert_eq!(west.sample(352.0, 48.0), west.sample(-8.0, 48.0));
    assert!(west.sample(352.0, 48.0).is_some());
}

#[test]
fn forward_inverse_round_trip() {
    let g = grid(140.0, -30.0, 1.0, true);
    for (lon, lat) in [(140.3, -30.2), (141.7, -32.9), (142.95, -31.1)] {
        let (x, y) = g.forward(lon, lat).unwrap();
        assert!((x - lon).abs() > 1e-5);
        let (bl, bt) = g.inverse(x, y).unwrap();
        assert!(
            (bl - lon).abs() < 1e-12 && (bt - lat).abs() < 1e-12,
            "{lon},{lat}"
        );
    }
}

#[test]
fn inverse_rejects_non_convergence() {
    // dlon = col (1°/°): the fixed-point map flips 2 → 0 → 2 forever around the root at 1.
    let dlon: Vec<f64> = (0..16).map(|i| f64::from(i % 4)).collect();
    let g = shift_grid(0.0, 3.0, 1.0, 1.0, 4, 4, true, dlon, vec![0.0; 16]).unwrap();
    assert_eq!(g.forward(1.0, 1.0), Some((2.0, 1.0)));
    assert_eq!(g.inverse(2.0, 1.0), g.uncached_inverse(2.0, 1.0));
    assert!(g.inverse(2.0, 1.0).is_none());
}

#[test]
fn inverse_seeds_edge_targets_inside_grid() {
    let g = grid(0.0, 3.0, 1.0, true); // centres 0..=3 in both axes
    for (lon, lat) in [(3.0, 1.0), (3.0, 0.0), (0.0, 0.0)] {
        let (x, y) = g.forward(lon, lat).unwrap();
        assert!(
            g.sample(x, y).is_none(),
            "target {x},{y} should fall outside the grid"
        );
        let (bl, bt) = g.inverse(x, y).unwrap();
        assert!(
            (bl - lon).abs() < 1e-10 && (bt - lat).abs() < 1e-10,
            "{lon},{lat} -> {bl},{bt}"
        );
        let (fx, fy) = g.forward(bl, bt).unwrap();
        assert!((fx - x).abs() < 1e-10 && (fy - y).abs() < 1e-10);
    }
}

#[test]
fn periodic_grid_interpolates_across_seam() {
    // Centres at 0, 90, 180, 270 with no duplicated 360° column.
    let dlon: Vec<f64> = (0..8).map(|i| [1.0, 2.0, 3.0, 4.0][i % 4]).collect();
    let g = shift_grid(0.0, 10.0, 90.0, 10.0, 4, 2, true, dlon, vec![0.0; 8]).unwrap();
    assert_eq!(g.sample(315.0, 5.0), Some((2.5, 0.0)));
    assert_eq!(g.sample(-45.0, 5.0), Some((2.5, 0.0)));
    assert_eq!(g.sample(-0.0, 5.0), Some((1.0, 0.0)));
    assert_eq!(g.sample(45.0, 5.0), Some((1.5, 0.0)));
}

#[test]
fn crs_model_with_grid() {
    let g = grid(140.0, -30.0, 1.0, true);
    for code in [4283, 7844, 4267] {
        let base = CrsModel::from_epsg(code).unwrap();
        assert!(
            base.shift_grid().is_none(),
            "{code}: no grid unless attached"
        );
        let shifted = with_lax_grid(&base, &g);
        assert_eq!(shifted.epsg(), base.epsg());
        assert_eq!(shifted.clone().without_shift_grid(), base);
        assert!(shifted.is_geographic());
    }

    let gda94 = CrsModel::from_epsg(4283).unwrap();
    let shifted = with_lax_grid(&gda94, &g);
    let (lon, lat) = shifted.to_lonlat_deg_raw(141.5, -31.25);
    assert!(close((lon, lat), g.forward(141.5, -31.25).unwrap()));
    let (x, y) = shifted.from_lonlat_deg_raw(lon, lat);
    assert!((x - 141.5).abs() < 1e-12 && (y + 31.25).abs() < 1e-12);
    // Outside the grid: no shift (Helmert-free base) instead of failing.
    assert_eq!(
        shifted.to_lonlat_deg_raw(10.0, 10.0),
        gda94.to_lonlat_deg_raw(10.0, 10.0)
    );

    // NAD27 keeps its Helmert fallback outside the grid.
    let nad27 = CrsModel::from_epsg(4267).unwrap();
    let nad27_g = with_lax_grid(&nad27, &g);
    assert_eq!(
        nad27_g.to_lonlat_deg_raw(-100.0, 40.0),
        nad27.to_lonlat_deg_raw(-100.0, 40.0)
    );

    // A grid-shifted UTM still unwraps to its Transverse Mercator and keeps its unit.
    let utm_g = with_lax_grid(&CrsModel::from_epsg(32633).unwrap(), &g);
    assert!(matches!(
        utm_g.projection(),
        Projection::TransverseMercator(_)
    ));
    assert_eq!(utm_g.linear_unit().metres(), 1.0);
}

/// Constant-offset point grid of `w`×`h` nodes.
fn flat(west: f64, north: f64, step: f64, w: usize, h: usize, d: (f64, f64)) -> ShiftGrid {
    shift_grid(
        west,
        north,
        step,
        step,
        w,
        h,
        true,
        vec![d.0; w * h],
        vec![d.1; w * h],
    )
    .unwrap()
}

#[test]
fn finest_covering_subgrid_wins_then_parent() {
    let parent = flat(0.0, 10.0, 1.0, 11, 11, (1e-4, 1e-4));
    let child = flat(2.0, 8.0, 0.25, 9, 9, (2e-4, 2e-4));
    let mut grandchild_vals = vec![3e-4; 25];
    grandchild_vals[12] = f64::NAN; // centre node
    let grandchild = shift_grid(
        3.0,
        7.0,
        0.125,
        0.125,
        5,
        5,
        true,
        grandchild_vals.clone(),
        grandchild_vals,
    )
    .unwrap();
    let g = parent
        .clone()
        .with_subgrids([child.with_subgrids([grandchild]).unwrap()])
        .unwrap();
    assert_eq!(g.subgrid_count(), 2);
    assert_ne!(g, parent);
    assert_eq!(g.sample(3.05, 6.95), Some((3e-4, 3e-4))); // grandchild
    assert_eq!(g.sample(3.25, 6.75), Some((2e-4, 2e-4))); // grandchild hole -> child
    assert_eq!(g.sample(2.5, 6.5), Some((2e-4, 2e-4))); // child only
    assert_eq!(g.sample(9.0, 1.0), Some((1e-4, 1e-4))); // parent only
    assert!(g.sample(11.0, 1.0).is_none());
    // Round trip through every level to 1e-12 rad.
    for (lon, lat) in [(3.05, 6.95), (2.5, 6.5), (9.0, 1.0)] {
        let (x, y) = g.forward(lon, lat).unwrap();
        let (bl, bt) = g.inverse(x, y).unwrap();
        assert!((bl - lon).to_radians().abs() < 1e-12 && (bt - lat).to_radians().abs() < 1e-12);
    }
}

#[test]
fn disjoint_sibling_grids_invert_in_their_own_domain() {
    let a = flat(0.0, 10.0, 1.0, 4, 4, (1e-3, 0.0));
    let b = flat(50.0, 10.0, 0.5, 4, 4, (-1e-3, 2e-3));
    let g = a.with_subgrids([b]).unwrap();
    let (x, y) = g.forward(51.0, 9.0).unwrap();
    assert_eq!((x, y), (51.0 - 1e-3, 9.0 + 2e-3));
    let (bl, bt) = g.inverse(x, y).unwrap();
    assert!((bl - 51.0).abs() < 1e-12 && (bt - 9.0).abs() < 1e-12);
}

#[test]
fn metre_offsets_follow_grs80_radii() {
    // 1 m east / north at 45° on GRS80, from closed-form radii.
    let (a, e2) = (6_378_137.0f64, 0.006_694_380_022_900_787f64);
    let s2 = 45f64.to_radians().sin().powi(2);
    let n = a / (1.0 - e2 * s2).sqrt();
    let m = a * (1.0 - e2) / (1.0 - e2 * s2).powf(1.5);
    let (dlon, dlat) = metres_to_degrees(45.0, 1.0, 1.0);
    assert!((dlon - (1.0 / (n * 45f64.to_radians().cos())).to_degrees()).abs() < 1e-18);
    assert!((dlat - (1.0 / m).to_degrees()).abs() < 1e-18);
    // A metre grid shifts the point by the converted offsets (< 0.1 mm error).
    let g = ShiftGrid::from_metres(
        lattice(44.0, 46.0, 1.0, 1.0, 3, 3, true),
        TEST_DATUM,
        vec![10.0; 9],
        vec![-20.0; 9],
    )
    .unwrap();
    let (lon, lat) = g.forward(45.0, 45.0).unwrap();
    let back_e = (lon - 45.0).to_radians() * n * 45f64.to_radians().cos();
    let back_n = (lat - 45.0).to_radians() * m;
    assert!(
        (back_e - 10.0).abs() < 1e-4 && (back_n + 20.0).abs() < 1e-4,
        "{back_e} {back_n}"
    );
}

#[test]
fn geoid_grid_wraps_0_360_and_interpolates() {
    // Nodes every 90° from 0 to 270 (periodic), N = lon/10 + lat.
    let vals: Vec<f64> = (0..3)
        .flat_map(|r| (0..4).map(move |c| f64::from(c * 9) + f64::from(10 - 10 * r)))
        .collect();
    let g = GeoidGrid::new(lattice(0.0, 10.0, 90.0, 10.0, 4, 3, true), vals).unwrap();
    assert!((g.undulation(45.0, 5.0).unwrap() - (4.5 + 5.0)).abs() < 1e-12);
    assert_eq!(g.undulation(-90.0, 0.0), g.undulation(270.0, 0.0));
    // Across the seam: halfway between 270 (27) and 360 = 0 (0).
    assert!((g.undulation(-45.0, 0.0).unwrap() - 13.5).abs() < 1e-12);
    assert!(g.undulation(0.0, 30.0).is_none());
    let fine = GeoidGrid::new(lattice(10.0, 5.0, 1.0, 1.0, 2, 2, true), vec![100.0; 4]).unwrap();
    assert_eq!(g.with_subgrids([fine]).undulation(10.5, 4.5), Some(100.0));
}

#[test]
fn vertical_datum_names() {
    for name in VerticalDatum::NAMES {
        assert_eq!(VerticalDatum::parse(name).unwrap().as_str(), name);
    }
    assert_eq!(
        VerticalDatum::parse("EGM2008"),
        Some(VerticalDatum::Egm2008)
    );
    assert!(VerticalDatum::parse("egm84").is_none());
    assert_eq!(
        VerticalDatum::from_vertical_epsg(3855),
        Some(VerticalDatum::Egm2008)
    );
    assert!(VerticalDatum::Ellipsoid.grid_name().is_none());
}

#[test]
fn inverse_crosses_from_child_into_parent() {
    // Same constant shift in parent and child: a parent point just west of the child maps
    // inside the child, and the inverse must step back out into the parent.
    let parent = flat(0.0, 10.0, 1.0, 11, 11, (1e-3, 0.0));
    let child = flat(2.0, 8.0, 0.25, 9, 9, (1e-3, 0.0));
    let g = parent.with_subgrids([child]).unwrap();
    let (x, y) = g.forward(1.9995, 7.0).unwrap();
    assert!((x - 2.0005).abs() < 1e-12);
    let (bl, bt) = g.inverse(x, y).unwrap();
    assert!(
        (bl - 1.9995).abs() < 1e-12 && (bt - 7.0).abs() < 1e-12,
        "{bl},{bt}"
    );
}

#[test]
fn strict_grid_model_has_no_fallback() {
    let g = Arc::new(flat(0.0, 10.0, 1.0, 11, 11, (1e-3, 0.0)));
    let nad27 = CrsModel::from_epsg(4267).unwrap();
    let lax = with_lax_grid(&nad27, &g);
    let strict = nad27
        .clone()
        .with_shift_grid(g, GridFallback::Fail)
        .unwrap();
    assert_eq!(
        strict.to_lonlat_deg_raw(5.0, 5.0),
        lax.to_lonlat_deg_raw(5.0, 5.0)
    );
    assert_eq!(
        lax.to_lonlat_deg_raw(-100.0, 40.0),
        nad27.to_lonlat_deg_raw(-100.0, 40.0)
    );
    let (lon, lat) = strict.to_lonlat_deg_raw(-100.0, 40.0);
    assert!(lon.is_nan() && lat.is_nan());
    assert!(strict.from_lonlat_deg_raw(-100.0, 40.0).0.is_nan());
}

#[test]
fn datum_codes_from_epsg_definitions() {
    let d = |code| DatumCode::of_crs_epsg(code).map(DatumCode::epsg);
    assert_eq!(d(26722), Some(6267)); // NAD27 UTM 22N
    assert_eq!(d(26723), None); // EPSG:26723 does not exist in the EPSG registry
    assert_eq!(d(32118), None); // NAD83 New York Long Island: never NAD27
    assert_eq!(d(28355), Some(6283));
    assert_eq!(d(21781), Some(6149));
    assert_eq!(d(2056), Some(6150)); // CH1903+, not CH1903
    assert_eq!(DatumCode::NAD27.to_string(), "EPSG:6267");
}

#[test]
fn incremental_with_subgrids_matches_batched() {
    let g = flat(0.0, 10.0, 1.0, 4, 4, (1e-3, 0.0));
    let a = flat(1.0, 9.0, 0.5, 4, 4, (2e-3, 0.0));
    let b = flat(5.0, 9.0, 0.25, 4, 4, (3e-3, 0.0));
    let inc = g
        .clone()
        .with_subgrids([a.clone()])
        .unwrap()
        .with_subgrids([b.clone()])
        .unwrap();
    let batch = g.clone().with_subgrids([a, b]).unwrap();
    assert_eq!(inc, batch);
    assert_eq!(inc.id(), batch.id());
    assert_ne!(inc, g);
}

#[test]
fn grids_are_bound_to_their_source_datum() {
    let g = Arc::new(flat(0.0, 10.0, 1.0, 4, 4, (1e-3, 0.0)));
    assert_eq!(g.source_datum(), DatumCode::NAD27);
    // A NAD27 grid cannot be attached to a GDA94 CRS.
    let gda94 = CrsModel::from_epsg(4283).unwrap();
    assert!(matches!(
        gda94.with_shift_grid(Arc::clone(&g), GridFallback::Identity),
        Err(CrsError::DatumMismatch {
            grid: DatumCode::NAD27,
            crs: Some(_)
        })
    ));
    // Nor can subgrids on another datum be nested.
    let other = ShiftGrid::new(
        lattice(1.0, 9.0, 0.5, 0.5, 4, 4, true),
        DatumCode::NAD83,
        vec![0.0; 16],
        vec![0.0; 16],
    )
    .unwrap();
    assert!(
        flat(0.0, 10.0, 1.0, 4, 4, (0.0, 0.0))
            .with_subgrids([other])
            .is_err()
    );
    // An invalid lattice is rejected up front with a diagnostic error.
    assert!(matches!(
        GridLattice::new(0.0, 0.0, 0.0, 1.0, 4, 4, true),
        Err(CrsError::InvalidGrid { .. })
    ));
    assert!(matches!(
        GridLattice::new(0.0, 0.0, 1.0, 1.0, usize::MAX, 2, true),
        Err(CrsError::InvalidGrid { .. })
    ));
    assert!(matches!(
        GridLattice::new(0.0, 0.0, 1.0, 1.0, 1, 4, true),
        Err(CrsError::InvalidGrid { .. })
    ));

    // Standard traits on DatumCode & VerticalDatum
    let code = DatumCode::from(6326u32);
    assert_eq!(u32::from(code), 6326);
    assert_eq!(
        "egm2008".parse::<VerticalDatum>().unwrap(),
        VerticalDatum::Egm2008
    );
    assert_eq!(VerticalDatum::Egm2008.as_ref(), "egm2008");
    assert!("invalid".parse::<VerticalDatum>().is_err());
}

#[test]
fn wgs84_like_geographic_crs_preserves_datum_for_shift_grids() {
    let make_grid = |datum: DatumCode, dlon: f64, dlat: f64| {
        Arc::new(
            ShiftGrid::new(
                lattice(140.0, -30.0, 1.0, 1.0, 4, 4, true),
                datum,
                vec![dlon; 16],
                vec![dlat; 16],
            )
            .unwrap(),
        )
    };

    // Source datum identity is preserved for NAD83, GDA94, and GDA2020.
    let cases = [
        (4269u32, DatumCode::NAD83),
        (4283u32, DatumCode::new(6283)),
        (7844u32, DatumCode::new(1168)),
    ];
    for (epsg, expected_datum) in cases {
        let model = CrsModel::from_epsg(epsg).unwrap();
        assert_eq!(model.epsg(), Some(epsg), "EPSG:{epsg}");
        assert_eq!(model.datum_code(), Some(expected_datum), "EPSG:{epsg}");
        assert!(model.is_wgs84_degrees(), "EPSG:{epsg}");

        // Without a grid, transforming to WGS84 uses the zero-shift identity fast path,
        // while metadata compatibility distinguishes distinct geographic datums.
        assert!(model.same_transform_as(&CrsModel::WGS84), "EPSG:{epsg}");
        assert_eq!(
            model
                .transformer_to(&CrsModel::WGS84)
                .point(141.5, -31.5)
                .unwrap(),
            (141.5, -31.5)
        );
        assert!(
            !model.compatible_for_metadata(&CrsModel::WGS84),
            "EPSG:{epsg}"
        );

        // Independently tagged grid on the matching datum attaches without retagging.
        let matching_grid = make_grid(expected_datum, 1e-4, -2e-4);
        let shifted = model
            .clone()
            .with_shift_grid(Arc::clone(&matching_grid), GridFallback::Identity)
            .unwrap();
        assert!(!shifted.is_wgs84_degrees());
        assert_eq!(shifted.epsg(), Some(epsg));
        assert_eq!(shifted.datum_code(), Some(expected_datum));
        assert!(!shifted.same_transform_as(&CrsModel::WGS84), "EPSG:{epsg}");
        let (x, y) = shifted
            .transformer_to(&CrsModel::WGS84)
            .point(141.5, -31.5)
            .unwrap();
        assert!((x - (141.5 + 1e-4)).abs() < 1e-12);
        assert!((y - (-31.5 - 2e-4)).abs() < 1e-12);

        // Removing the grid preserves source datum identity.
        let detached = shifted.without_shift_grid();
        assert_eq!(detached.datum_code(), Some(expected_datum));
        assert_eq!(detached.epsg(), Some(epsg));

        // Attaching and detaching with a Helmert fallback keeps epsg() and datum_code() consistent.
        let with_helmert_fb = model
            .clone()
            .with_shift_grid(
                matching_grid,
                GridFallback::Helmert(crate::HelmertTransform::NAD27_TO_WGS84),
            )
            .unwrap();
        assert_eq!(with_helmert_fb.epsg(), Some(epsg));
        assert_eq!(with_helmert_fb.datum_code(), Some(expected_datum));
        let detached_fb = with_helmert_fb.without_shift_grid();
        assert_eq!(detached_fb.epsg(), Some(epsg));
        assert_eq!(detached_fb.datum_code(), Some(expected_datum));

        // A WGS84-tagged grid must NOT attach to NAD83/GDA94/GDA2020.
        let wgs_grid = make_grid(DatumCode::WGS84, 1e-4, 0.0);
        let err = model
            .with_shift_grid(wgs_grid, GridFallback::Identity)
            .unwrap_err();
        assert!(
            matches!(
                err,
                CrsError::DatumMismatch {
                    grid: DatumCode::WGS84,
                    crs: Some(d)
                } if d == expected_datum
            ),
            "EPSG:{epsg} rejected WGS84 grid with unexpected error: {err:?}"
        );
    }

    // WGS84 (4326 and 4979) still canonicalize to CrsModel::WGS84 with DatumCode::WGS84.
    for epsg in [4326u32, 4979] {
        let model = CrsModel::from_epsg(epsg).unwrap();
        assert_eq!(model, CrsModel::WGS84);
        assert_eq!(model.datum_code(), Some(DatumCode::WGS84));
    }
}

#[test]
fn inverse_and_nodes_respect_360_wrap_at_edges() {
    // 0..360° grid covering [190°, 200°] (= [-170°, -160°]) with eastward shift increasing toward
    // the eastern edge: forward(-160°, 61°) lands at -159.99° just past the eastern boundary.
    let lat = lattice(190.0, 62.0, 1.0, 1.0, 11, 3, true);
    assert!(lat.nodes(200.0 + 1e-11, 61.0).is_some());
    assert!(lat.nodes(-160.0 + 1e-11, 61.0).is_some());

    let dlon: Vec<f64> = (0..33).map(|i| 0.005 + 0.0005 * (i % 11) as f64).collect();
    let g = ShiftGrid::new(lat, TEST_DATUM, dlon, vec![0.0; 33]).unwrap();

    let (tx, ty) = g.forward(-160.0, 61.0).unwrap();
    let (bl, bt) = g.inverse(tx, ty).unwrap();
    assert!((bl - (-160.0)).abs() < 1e-10 && (bt - 61.0).abs() < 1e-10);
}

#[test]
fn inverse_seeds_disjoint_subgrid_edge_targets() {
    // Disjoint regional subgrid attached to a separate parent grid (e.g. Hawaii + CONUS).
    let parent = flat(-130.0, 50.0, 10.0, 8, 4, (0.001, 0.0));
    let sub = flat(-161.0, 23.0, 1.0, 8, 6, (0.01, 0.0));
    let combined = parent.with_subgrids([sub]).unwrap();

    let (tx, ty) = combined.forward(-154.0, 20.0).unwrap();
    assert!(combined.sample(tx, ty).is_none());
    assert_eq!(combined.inverse(tx, ty), combined.uncached_inverse(tx, ty));
    let (bl, bt) = combined.inverse(tx, ty).unwrap();
    assert!((bl - (-154.0)).abs() < 1e-10 && (bt - 20.0).abs() < 1e-10);
}

thread_local! {
    pub(super) static SAMPLE_CALLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// Original fixed-point loop and seed selection, independent of sample reuse.
impl ShiftGrid {
    fn uncached_from_seed(
        &self,
        lon_deg: f64,
        lat_deg: f64,
        mut lon: f64,
        mut lat: f64,
    ) -> Option<(f64, f64)> {
        for _ in 0..Self::MAX_INVERSE_ITERS {
            let ([dlon, dlat], lattice) = self.grid.sample(lon, lat)?;
            // A candidate some grid covers is kept as is, so iterates can cross from a child
            // into its parent; only uncovered candidates are pulled back into the last grid.
            let (clon, clat) = (lon_deg - dlon, lat_deg - dlat);
            let (nlon, nlat) = if self.grid.sample(clon, clat).is_some() {
                (clon, clat)
            } else {
                lattice.clamp(clon, clat)
            };
            let done = (nlon - lon).abs() <= Self::INVERSE_TOL_DEG
                && (nlat - lat).abs() <= Self::INVERSE_TOL_DEG;
            (lon, lat) = (nlon, nlat);
            if done {
                let (fl, ft) = self.forward(lon, lat)?;
                let ok = (fl - lon_deg).abs() <= Self::INVERSE_CHECK_DEG
                    && (ft - lat_deg).abs() <= Self::INVERSE_CHECK_DEG;
                return ok.then_some((lon, lat));
            }
        }
        None
    }

    fn uncached_inverse(&self, lon_deg: f64, lat_deg: f64) -> Option<(f64, f64)> {
        if !lon_deg.is_finite() || !lat_deg.is_finite() {
            return None;
        }
        if self.grid.sample(lon_deg, lat_deg).is_some()
            && let Some(res) = self.uncached_from_seed(lon_deg, lat_deg, lon_deg, lat_deg)
        {
            return Some(res);
        }
        let mut seeds: Vec<(f64, (f64, f64))> = self
            .grid
            .subgrids
            .iter()
            .chain(std::iter::once(&self.grid))
            .filter_map(|g| {
                let (clon, clat) = g.lat.clamp(lon_deg, lat_deg);
                g.sample_own(clon, clat)?;
                let dl = clon - lon_deg;
                let dt = clat - lat_deg;
                Some((dl * dl + dt * dt, (clon, clat)))
            })
            .collect();
        seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, (slon, slat)) in seeds {
            if let Some(res) = self.uncached_from_seed(lon_deg, lat_deg, slon, slat) {
                return Some(res);
            }
        }
        None
    }
}

#[test]
fn inverse_samples_once_per_candidate() {
    // The step shrinks from 1e-5 to 1e-10 to roughly 1e-15 degrees.
    let g = shift_grid(
        0.0,
        1.0,
        1.0,
        1.0,
        2,
        2,
        true,
        vec![0.0, 1e-5, 0.0, 1e-5],
        vec![0.0; 4],
    )
    .unwrap();
    SAMPLE_CALLS.set(0);
    let expected = g.uncached_inverse(1.0, 0.5).unwrap();
    assert_eq!(SAMPLE_CALLS.replace(0), 8);
    assert_eq!(g.inverse(1.0, 0.5), Some(expected));
    assert_eq!(SAMPLE_CALLS.get(), 4); // seed plus three candidates
}

#[test]
fn inverse_matches_uncached_bit_for_bit() {
    let check = |g: &ShiftGrid, lon, lat| {
        let bits = |(x, y): (f64, f64)| (x.to_bits(), y.to_bits());
        assert_eq!(
            g.inverse(lon, lat).map(bits),
            g.uncached_inverse(lon, lat).map(bits),
            "{g:?} target ({lon}, {lat})"
        );
    };
    let fine = flat(1.5, 2.0, 0.125, 5, 5, (0.002, -0.001));
    let child = flat(1.0, 2.5, 0.25, 7, 7, (0.001, 0.0))
        .with_subgrids([fine])
        .unwrap();
    let nested = grid(0.0, 3.0, 1.0, true).with_subgrids([child]).unwrap();
    // At x = 2.0005 the first step can enter a hole that clamping cannot fix.
    let mut offsets = vec![0.001; 16];
    offsets[5] = f64::NAN;
    let holed = shift_grid(0.0, 3.0, 1.0, 1.0, 4, 4, true, offsets, vec![0.0; 16]).unwrap();
    for g in [
        holed,
        grid(0.0, 3.0, 1.0, true),
        grid(-0.5, 3.5, 1.0, false),
        nested,
    ] {
        // Probe both sides of each edge, including targets shifted beyond coverage.
        for wrap in [-360.0, 0.0, 360.0] {
            for i in 0..=6 {
                for j in 0..=6 {
                    for delta in [-0.0005, 0.0, 0.0005] {
                        let lon = wrap + 0.5 * f64::from(i) + delta;
                        let lat = 0.5 * f64::from(j) - delta;
                        check(&g, lon, lat);
                        if let Some((x, y)) = g.forward(lon, lat) {
                            check(&g, x, y);
                        }
                    }
                }
            }
        }
        check(&g, 90.0, -40.0);
        check(&g, f64::NAN, 0.0);
    }
    let periodic = shift_grid(
        0.0,
        1.0,
        90.0,
        1.0,
        4,
        2,
        true,
        [0.01, 0.02, 0.03, 0.04].repeat(2),
        vec![0.0; 8],
    )
    .unwrap();
    for lon in [-360.0, -0.001, 0.0, 360.0, 720.001] {
        check(&periodic, lon, 0.5);
    }
}

#[test]
fn inverse_across_nodata_edges() {
    for (w, h, dx, dy, source) in [
        (3, 2, 0.001, 0.0, (0.9995, 0.5)),
        (3, 2, -0.001, 0.0, (1.0005, 0.5)),
        (2, 3, 0.0, 0.001, (0.5, 0.9995)),
        (2, 3, 0.0, -0.001, (0.5, 1.0005)),
        (3, 3, 0.001, 0.001, (0.9995, 0.9995)),
    ] {
        let mut lon = vec![dx; w * h];
        let mut lat = vec![dy; w * h];
        for i in 0..w * h {
            if (dx > 0.0 && i % w == 2) || (dx < 0.0 && i % w == 0) {
                lon[i] = f64::NAN;
            }
            if (dy > 0.0 && i / w == 0) || (dy < 0.0 && i / w == 2) {
                lat[i] = f64::NAN;
            }
        }
        let g = shift_grid(0.0, (h - 1) as f64, 1.0, 1.0, w, h, true, lon, lat).unwrap();
        let (x, y) = g.forward(source.0, source.1).unwrap();
        assert!(g.sample(x, y).is_none());
        let (a, b) = g.inverse(x, y).unwrap();
        assert!(close((a, b), source));
        assert!(close(g.forward(a, b).unwrap(), (x, y)));
        assert_eq!(g.inverse(x + 100.0 * dx, y + 100.0 * dy), None);
    }
}

#[test]
fn inverse_nodata_seed_requires_forward_agreement() {
    // A varying shift across the valid cell requires more than one correction.
    let g = shift_grid(
        0.0,
        1.0,
        1.0,
        1.0,
        3,
        2,
        true,
        [0.002, 0.001, f64::NAN].repeat(2),
        vec![0.0; 6],
    )
    .unwrap();
    let (x, y) = g.forward(0.9999, 0.5).unwrap();
    let (lon, lat) = g.inverse(x, y).unwrap();
    assert!((lon - 0.9999).abs() < 1e-12);
    assert!(close(g.forward(lon, lat).unwrap(), (x, y)));
    // Clamping pins the iteration at the north edge, but the forward latitude
    // cannot reach this target.
    assert_eq!(g.inverse(x, 1.0001), None);
}
