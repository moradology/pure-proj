//! Backfilled oracle repros for open `pure-proj` issues
//! (#62, #63, #64, #65, #66, #68, #70, #77, #78, #79, #80, #81, #83, #84, #85, #86).
//!
//! Each test is `#[ignore = "tracks #<N>: ..."]` so default `cargo test` passes while
//! `cargo test --test issue_backfill_oracle --all-features -- --ignored` proves each bug
//! reproduces on `main`.

use pure_proj::grids::{DatumCode, GridLattice, ShiftGrid};
use pure_proj::projections::{Geostationary, LambertAzimuthalEqualArea, RotatedPole, SweepAxis};
use pure_proj::sensor::fit_gcps;
use pure_proj::tiles::{ORIGIN_SHIFT, TileCoord, tile_bounds_3857};
use pure_proj::wkt::{CfDatumDeclaration, DeclaredCrs, ValidateOptions, resolve_cf_datum};
use pure_proj::{
    Affine2D, Bounds, CrsModel, Ellipsoid, LinearUnit, LonSpan, Projection, Transformer,
};

#[test]
#[ignore = "tracks #62: overflowing ANGLEUNIT -> NaN passes validate_expected"]
fn issue_62_overflowing_angleunit_must_not_silently_pass_validation() {
    let wkt = r#"GEOGCS["WGS 84",
        DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
        PRIMEM["Greenwich",0],
        UNIT["huge",1e308],
        AUTHORITY["EPSG","4326"]]"#;
    let res = CrsModel::from_wkt(wkt);
    assert!(
        res.is_err(),
        "overflowing UNIT[\"huge\",1e308] must not silently pass EPSG:4326 validation, got {res:?}"
    );
}

#[test]
#[ignore = "tracks #63: geographic angular units (e.g. radians) are silently dropped and accepted as degrees"]
fn issue_63_geogcs_radian_unit_must_not_be_accepted_as_degrees() {
    let wkt = r#"GEOGCS["WGS 84",
        DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
        PRIMEM["Greenwich",0],
        UNIT["radian",1],
        AUTHORITY["EPSG","4326"]]"#;
    let res = CrsModel::from_wkt(wkt);
    assert!(
        res.is_err(),
        "GEOGCS with radian UNIT claiming degree-based EPSG:4326 must be rejected, got {res:?}"
    );
}

#[cfg(feature = "epsg-extended")]
#[test]
#[ignore = "tracks #64: non-Greenwich EPSG exceptions (2065/5221/29702) disable prime-meridian validation entirely"]
fn issue_64_epsg_2065_must_reject_tampered_prime_meridian() {
    let tampered = r#"PROJCS["S-JTSK (Ferro) / Krovak",
        GEOGCS["S-JTSK (Ferro)",
            DATUM["System_Jednotne_Trigonometricke_Site_Katastralni_Ferro",
                SPHEROID["Bessel 1841",6377397.155,299.1528128]],
            PRIMEM["Ferro",90],
            UNIT["degree",0.0174532925199433]],
        PROJECTION["Krovak"],
        UNIT["metre",1],
        AUTHORITY["EPSG","2065"]]"#;
    let res = CrsModel::from_wkt(tampered);
    assert!(
        res.is_err(),
        "EPSG:2065 with tampered PRIMEM[\"Ferro\",90] must be rejected, got {res:?}"
    );
}

#[test]
#[ignore = "tracks #65: near-polar LAEA origins produce Inf/NaN"]
fn issue_65_laea_near_polar_origin_must_produce_finite_forward() {
    let p = LambertAzimuthalEqualArea::new(Ellipsoid::WGS84, 89.9999999, 0.0, 0.0, 0.0);
    let (x, y) = p.forward(0.0, 0.0);
    assert!(
        x.is_finite() && y.is_finite(),
        "near-polar LAEA (lat0=89.9999999) forward(0,0) must be finite, got ({x}, {y})"
    );
}

#[test]
#[ignore = "tracks #65: LAEA rejects valid points ~5m from antipode"]
fn issue_65_laea_near_antipode_must_produce_finite_forward() {
    let p = LambertAzimuthalEqualArea::new(Ellipsoid::WGS84, 0.0, 0.0, 0.0, 0.0);
    let (x, y) = p.forward(179.99995_f64.to_radians(), 0.0);
    assert!(
        x.is_finite() && y.is_finite(),
        "LAEA point ~5.57m from antipode must be finite, got ({x}, {y})"
    );
}

#[test]
#[ignore = "tracks #66: fixed step h >= 1.0 breaks radian-unit Geostationary local_frame"]
fn issue_66_local_frame_must_succeed_for_radian_geostationary() {
    let h = 35_786_023.0;
    let geos = Geostationary::new(Ellipsoid::WGS84, h, -75.0, SweepAxis::X, 0.0, 0.0);
    let crs = CrsModel::new(Projection::Geostationary(geos))
        .with_linear_unit(LinearUnit::new(h).unwrap());
    let frame = crs.local_frame(0.0, 0.0);
    assert!(
        frame.is_some(),
        "radian-unit GOES-R Geostationary local_frame(0, 0) must not shoot off Earth and return None"
    );
}

#[cfg(feature = "projjson")]
#[test]
#[ignore = "tracks #68: PROJJSON ScaleUnit conversion factors are ignored"]
fn issue_68_projjson_scale_unit_conversion_factor_must_be_applied() {
    let pj: serde_json::Value = serde_json::json!({
        "type": "ProjectedCRS",
        "name": "WGS 84 / UTM zone 32N",
        "base_crs": {
            "type": "GeographicCRS",
            "name": "WGS 84",
            "datum": {
                "type": "GeodeticReferenceFrame",
                "name": "World Geodetic System 1984",
                "ellipsoid": {
                    "name": "WGS 84",
                    "semi_major_axis": 6378137.0,
                    "inverse_flattening": 298.257223563
                }
            }
        },
        "conversion": {
            "name": "UTM zone 32N",
            "method": {"name": "Transverse Mercator"},
            "parameters": [
                {"name": "Latitude of natural origin", "value": 0.0, "unit": "degree"},
                {"name": "Longitude of natural origin", "value": 9.0, "unit": "degree"},
                {
                    "name": "Scale factor at natural origin",
                    "value": 999600.0,
                    "unit": {
                        "type": "ScaleUnit",
                        "name": "parts per million",
                        "conversion_factor": 1e-6
                    }
                },
                {"name": "False easting", "value": 500000.0, "unit": "metre"},
                {"name": "False northing", "value": 0.0, "unit": "metre"}
            ]
        },
        "id": {"authority": "EPSG", "code": 32632}
    });
    let decl = DeclaredCrs::from_projjson(&pj).expect("parse PROJJSON");
    let model = CrsModel::from_epsg(32632).unwrap();
    let res = decl.validate_against(&model);
    assert!(
        res.is_ok(),
        "999600 ppm ScaleUnit equals k0=0.9996 and should validate against EPSG:32632, got {res:?}"
    );
}

#[cfg(feature = "projjson")]
#[test]
#[ignore = "tracks #68: PROJJSON malformed inverse_flattening silently defaults to sphere"]
fn issue_68_projjson_malformed_inverse_flattening_must_not_default_to_sphere() {
    let pj: serde_json::Value = serde_json::json!({
        "type": "GeographicCRS",
        "name": "Bad Ellipsoid",
        "datum": {
            "type": "GeodeticReferenceFrame",
            "name": "Bad",
            "ellipsoid": {
                "name": "Bad",
                "semi_major_axis": 6378137.0,
                "inverse_flattening": "not_a_number"
            }
        },
        "id": {"authority": "EPSG", "code": 4326}
    });
    let decl = DeclaredCrs::from_projjson(&pj);
    assert!(
        decl.is_err(),
        "non-numeric inverse_flattening must fail parsing rather than silently defaulting to sphere, got {decl:?}"
    );
}

#[test]
#[ignore = "tracks #70: wgs84_bounds ignores antimeridian crossings on gcp_poly path"]
fn issue_70_wgs84_bounds_gcp_poly_must_handle_antimeridian_crossing() {
    // 6 slightly curved GCPs so fit_gcps selects a degree-2 polynomial spanning 170°E..170°W.
    let gcps = [
        0.0, 0.0, 0.0, 170.0, 10.0, 0.0, //
        5.0, 0.0, 0.0, 180.0, 10.5, 0.0, //
        10.0, 0.0, 0.0, 190.0, 10.0, 0.0, //
        0.0, 10.0, 0.0, 170.0, 0.0, 0.0, //
        5.0, 10.0, 0.0, 180.0, -0.5, 0.0, //
        10.0, 10.0, 0.0, 190.0, 0.0, 0.0, //
    ];
    let fit = fit_gcps(&gcps, false).unwrap();
    let poly = fit.poly().expect("expected polynomial GcpFit");
    let dummy_affine = Affine2D::from_gdal([170.0, 2.0, 0.0, 10.0, 0.0, -1.0]);
    let gb = CrsModel::WGS84.wgs84_bounds(&dummy_affine, Some(poly), 10, 10);
    assert!(
        gb.crosses_antimeridian(),
        "GCP raster spanning 170°E..170°W must be marked crossing antimeridian, got {gb:?}"
    );
}

#[test]
#[ignore = "tracks #70: LonSpan::intersects can miss its own shared endpoint"]
fn issue_70_lon_span_intersects_must_include_own_east_endpoint() {
    let a = LonSpan::from_west_east(0.1, 256.2).unwrap();
    let b = LonSpan::from_west_east(256.2, 256.2).unwrap();
    assert!(
        a.intersects(b),
        "LonSpan(0.1..256.2) must intersect its own east endpoint 256.2"
    );
}

#[test]
#[ignore = "tracks #70: Bounds::center overflows on large finite coordinates"]
fn issue_70_bounds_center_must_not_overflow_large_finite_coords() {
    let b = Bounds::new(1e308, 0.0, 1.6e308, 2.0);
    let (cx, cy) = b.center();
    assert!(
        cx.is_finite() && (cx - 1.3e308).abs() < 1e306 && (cy - 1.0).abs() < 1e-12,
        "Bounds::center must not overflow to Inf, got ({cx}, {cy})"
    );
}

#[test]
#[ignore = "tracks #77: LccInversePre::unproject_dx_dy lacks scalar cone-apex guard (rho_abs <= 1e-6)"]
fn issue_77_lcc_batch_inverse_must_match_scalar_near_cone_apex() {
    let tr = Transformer::from_epsg(2154, 4326).unwrap();
    let (apex_x, apex_y) = Transformer::from_epsg(4326, 2154)
        .unwrap()
        .point(3.0, 90.0)
        .unwrap();
    let pt = (apex_x, apex_y + 1e-9);
    let scalar = tr.point(pt.0, pt.1).expect("scalar cone-apex must succeed");
    let mut batch = [[pt.0, pt.1]];
    let ok = tr.points(&mut batch);
    assert_eq!(
        ok, 1,
        "batch LCC inverse near cone apex must match scalar {scalar:?}, got {batch:?}"
    );
    assert!(batch[0][0].is_finite() && batch[0][1].is_finite());
}

#[test]
#[ignore = "tracks #78: ShiftGrid::inverse can return None when nearest lattice fails but shifted subgrid succeeds"]
fn issue_78_shift_grid_inverse_must_fallback_to_shifted_subgrid() {
    let parent_lat = GridLattice::new(1.00075, 1.0, 1.0, 1.0, 3, 2, true).unwrap();
    let parent =
        ShiftGrid::new(parent_lat, DatumCode::new(6269), vec![0.0; 6], vec![0.0; 6]).unwrap();
    let sub_lat = GridLattice::new(0.0, 1.0, 0.5, 0.5, 3, 3, true).unwrap();
    let sub = ShiftGrid::new(sub_lat, DatumCode::new(6269), vec![0.001; 9], vec![0.0; 9]).unwrap();
    let grid = parent.with_subgrids([sub]).unwrap();
    let (tx, ty) = grid.forward(0.999625, 0.5).unwrap();
    let inv = grid.inverse(tx, ty);
    assert!(
        inv.is_some(),
        "ShiftGrid::inverse({tx}, {ty}) must find (0.999625, 0.5) in shifted subgrid instead of returning None"
    );
}

#[test]
#[ignore = "tracks #79: Geostationary::min_limb_angle_rad uses asin(b/H) instead of ellipsoidal tangent atan2(b, sqrt(H^2 - a^2))"]
fn issue_79_geostationary_min_limb_angle_must_match_ellipsoidal_tangent() {
    let h = 35_785_831.0;
    let geos = Geostationary::new(Ellipsoid::WGS84, h, 0.0, SweepAxis::X, 0.0, 0.0);
    let a = Ellipsoid::WGS84.a();
    let b = a * (1.0 - Ellipsoid::WGS84.f());
    let big_h = a + h;
    let expected = b.atan2(((big_h - a) * (big_h + a)).sqrt());
    let got = geos.min_limb_angle_rad();
    assert!(
        (got - expected).abs() < 1e-12,
        "min_limb_angle_rad should match ellipsoidal tangent {expected:.12}, got {got:.12} (diff {:.3e} rad)",
        (got - expected).abs()
    );
}

#[test]
#[ignore = "tracks #80: resolve_cf_datum accepts singular scale == 0.0 Helmert towgs84 (ds = -1_000_000 ppm)"]
fn issue_80_resolve_cf_datum_must_reject_singular_helmert_scale() {
    let towgs84 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1_000_000.0];
    let mut decl = CfDatumDeclaration::default();
    decl.towgs84 = Some(&towgs84);
    let res = resolve_cf_datum(Ellipsoid::WGS84, decl);
    assert!(
        res.is_err(),
        "singular Helmert towgs84 with ds = -1_000_000 ppm (scale == 0.0) must be rejected, got {res:?}"
    );
}

#[test]
#[ignore = "tracks #81: Transformer::bounds misses RotatedPole longitude seam crossings"]
fn issue_81_transformer_bounds_must_detect_rotated_pole_seam_crossing() {
    let rp = CrsModel::new(Projection::RotatedPole(RotatedPole::new(90.0, 0.0, 0.0)));
    let tr = Transformer::new(CrsModel::WGS84, rp);
    let out = tr.bounds(Bounds::new(-1.0, -1.0, 2.0, 1.0)).unwrap();
    assert!(
        out.min_x == -180.0 && out.max_x == 180.0,
        "RotatedPole seam crossing must expand exactly to [-180.0, 180.0], got {out:?}"
    );
}

#[test]
#[ignore = "tracks #81: Transformer::bounds misses Web Mercator pole clamping for boxes past +/-90 deg"]
fn issue_81_transformer_bounds_must_clamp_web_mercator_for_box_past_pole() {
    let tr = Transformer::from_epsg(4326, 3857).unwrap();
    let out = tr.bounds(Bounds::new(-10.0, 0.0, 10.0, 1000.0)).unwrap();
    assert!(
        (out.max_y - ORIGIN_SHIFT).abs() < 1.0,
        "box extending past +90 deg targeting EPSG:3857 must clamp max_y to ORIGIN_SHIFT ({ORIGIN_SHIFT}), got {}",
        out.max_y
    );
}

#[test]
#[ignore = "tracks #83: Hotine Oblique Mercator validation accepts tampered latitude_of_center, scale_factor, azimuth, and rectified_grid_angle"]
fn issue_83_hom_wkt_validation_must_reject_tampered_parameters() {
    let model = CrsModel::from_epsg(3168).unwrap();
    let opts = ValidateOptions::new().with_epsg(3168);
    let tampered = r#"PROJCS["Kertau (RSO) / RSO Malaya (m)",GEOGCS["Kertau (RSO)",DATUM["Kertau_RSO",SPHEROID["Everest 1830 (RSO 1969)",6377295.664,300.8017,AUTHORITY["EPSG","7056"]],AUTHORITY["EPSG","6751"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4751"]],PROJECTION["Hotine_Oblique_Mercator"],PARAMETER["latitude_of_center",40],PARAMETER["longitude_of_center",102.25],PARAMETER["azimuth",90],PARAMETER["rectified_grid_angle",0],PARAMETER["scale_factor",0.5],PARAMETER["false_easting",804670.24],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","3168"]]"#;
    let decl = DeclaredCrs::from_wkt(tampered).unwrap();
    let res = decl.validate_against_with(&model, &opts);
    assert!(
        res.is_err(),
        "tampered HOM parameters on EPSG:3168 must fail validation, got {res:?}"
    );
}

#[test]
#[ignore = "tracks #84: CrsModel::from_user_str unrestricted suffix matching misidentifies malformed CRS strings"]
fn issue_84_from_user_str_must_reject_malformed_crs84_and_esri_suffixes() {
    for bad in [
        "EPSG:3857:CRS84",
        "+proj=utm +zone=10 +datum=OGC:CRS84",
        "garbage:esri::54009",
    ] {
        let res = CrsModel::from_user_str(bad);
        assert!(
            res.is_err(),
            "malformed CRS string {bad:?} must be rejected, got {res:?}"
        );
    }
}

#[test]
#[ignore = "tracks #85: adjacent tile_bounds_3857 tiles can fail Bounds::intersects due to edge rounding gap"]
fn issue_85_adjacent_tile_bounds_3857_must_intersect() {
    let a = tile_bounds_3857(TileCoord::new(3, 3, 3).unwrap());
    let b = tile_bounds_3857(TileCoord::new(3, 4, 3).unwrap());
    assert!(
        a.intersects(b),
        "adjacent tiles (3,3,3) and (3,4,3) must share an exact edge and intersect: a={a:?}, b={b:?}"
    );
}

#[test]
#[ignore = "tracks #86: same_basis/pixel_offset_of/matches_grid fail on large origins despite documented origin-independence"]
fn issue_86_affine_same_basis_must_be_origin_independent_on_large_origins() {
    let a = Affine2D::from_gdal([1e308, 0.5, 0.0, 0.0, 0.0, 1.0]);
    assert!(
        a.same_basis(&a, 0.0),
        "Affine2D::same_basis(&self, 0.0) must hold even on large origin 1e308"
    );
    assert_eq!(a.pixel_offset_of(&a), Some((0.0, 0.0)));
    assert!(a.matches_grid(&a, 0.0));
}
