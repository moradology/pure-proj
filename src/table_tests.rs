//! Generated-table coverage tests (formerly integration tests; the tables are crate-private).

/// Load a PROJ reference CSV from `tests/data/` at runtime.
///
/// The CSVs are excluded from the crates.io package to keep the tarball small, so
/// this returns `None` (and the caller skips) when running from an unpacked crate.
pub(crate) fn reference_csv(name: &str) -> Option<String> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    match std::fs::read_to_string(&path) {
        Ok(csv) => Some(csv),
        Err(err) if err.kind() == std::io::ErrorKind::NotFound => {
            eprintln!("skipping: {} not found", path.display());
            None
        }
        Err(err) => panic!("failed to read {}: {err}", path.display()),
    }
}

/// Every entry of the generated EPSG table checked against PROJ.
///
/// `data/epsg_reference.csv` holds five points inside each code's area of use,
/// projected by PROJ from the CRS's own geographic CRS. Regenerate both the
/// table and the reference with `scripts/gen_epsg_table.py`.
mod epsg_table {
    use std::collections::HashMap;

    use crate::{
        CrsModel,
        epsg::{lookup as lookup_epsg, unit_metres},
        epsg_table::EPSG_TABLE,
        geotiff::{GeoKeys, WGS84_LIKE_GCS},
    };

    const REFERENCE: &str = "epsg_reference.csv";

    /// One millimetre.
    const TOLERANCE_M: f64 = 1e-3;

    #[test]
    fn table_is_sorted_and_unique() {
        assert_eq!(
            std::mem::size_of::<crate::epsg_def::CompactEpsgDef>(),
            18,
            "CompactEpsgDef should stay 18 bytes (#1328)"
        );
        assert!(EPSG_TABLE.windows(2).all(|w| w[0].code < w[1].code));
        assert!(EPSG_TABLE.len() > 3000);
    }

    #[test]
    fn every_entry_matches_proj() {
        let mut points_per_code: HashMap<u16, u32> = HashMap::new();
        let mut worst = (0.0_f64, 0u16);
        let Some(reference) = super::reference_csv(REFERENCE) else {
            return;
        };
        for line in reference.lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            let code: u16 = f[0].parse().unwrap();
            let [lon, lat, x, y]: [f64; 4] = std::array::from_fn(|i| f[i + 1].parse().unwrap());

            let def = lookup_epsg(code)
                .unwrap_or_else(|| panic!("EPSG:{code} has reference points but no entry"));
            // Go through the same door a file would.
            let keys = {
                let mut keys = GeoKeys::default();
                keys.projected_cs_type = Some(code);
                keys
            };
            let crs = CrsModel::from_geokeys(&keys).unwrap_or_else(|e| panic!("EPSG:{code}: {e}"));
            let unit_m = unit_metres(def.unit);

            let (fx, fy) = crs.from_lonlat_deg_raw(lon, lat);
            let err_m = (fx - x).hypot(fy - y) * unit_m;
            assert!(
                err_m < TOLERANCE_M,
                "EPSG:{code}: forward({lon}, {lat}) = ({fx}, {fy}), PROJ says ({x}, {y}); off by {err_m} m"
            );
            if err_m > worst.0 {
                worst = (err_m, code);
            }

            let (ilon, ilat) = crs.to_lonlat_deg_raw(x, y);
            let dlon = (ilon - lon + 540.0).rem_euclid(360.0) - 180.0;
            let ground_m = (dlon * lat.to_radians().cos()).hypot(ilat - lat) * 111_320.0;
            assert!(
                ground_m < TOLERANCE_M,
                "EPSG:{code}: inverse({x}, {y}) = ({ilon}, {ilat}), expected ({lon}, {lat}); off by {ground_m} m"
            );
            *points_per_code.entry(code).or_default() += 1;
        }
        for def in EPSG_TABLE {
            assert!(
                points_per_code.get(&def.code).copied().unwrap_or(0) >= 3,
                "EPSG:{} has fewer than three reference points",
                def.code
            );
        }
        println!(
            "largest forward error: {:.3e} m (EPSG:{})",
            worst.0, worst.1
        );
    }

    #[test]
    fn ballpark_only_non_wgs84_datums_are_refused() {
        // Issue #1189: IG05 Intermediate Datum (EPSG:6984 Israeli Grid 05, EPSG:6983 IG05 Intermediate
        // CRS) and UK Network Rail Intermediate Reference Frames (e.g. EPSG:9300 HS2 Survey Grid,
        // EPSG:9299 HS2-IRF) only have ballpark transformations in PROJ and must not be accepted as
        // WGS84-equivalent.
        for code in [6984_u16, 9300, 9549, 9697] {
            assert!(
                lookup_epsg(code).is_none(),
                "ballpark-only non-WGS84 projected EPSG:{code} must not be in EPSG_TABLE"
            );
            let keys = {
                let mut keys = GeoKeys::default();
                keys.projected_cs_type = Some(code);
                keys
            };
            assert!(
                CrsModel::from_geokeys(&keys).is_err(),
                "EPSG:{code} must be refused by CrsModel::from_geokeys"
            );
        }

        for code in [6983_u16, 9299, 9547, 9696, 4019, 4030] {
            assert!(
                WGS84_LIKE_GCS.binary_search(&code).is_err(),
                "ballpark-only non-WGS84 geographic EPSG:{code} must not be in WGS84_LIKE_GCS"
            );
            assert!(
                !crate::geotiff::is_geographic_epsg(u32::from(code)),
                "ballpark-only non-WGS84 geographic EPSG:{code} must not pass is_geographic_epsg"
            );
            let keys = {
                let mut keys = GeoKeys::default();
                keys.model_type = Some(2);
                keys.geographic_type = Some(code);
                keys
            };
            assert!(
                CrsModel::from_geokeys(&keys).is_err(),
                "geographic EPSG:{code} must be refused by CrsModel::from_geokeys"
            );
        }
    }

    #[test]
    fn wgs84_equivalent_frames_remain_supported() {
        // Modern geocentric frames (CGCS2000, NAD83 realizations, ETRS89, WGS84 UTM) and intentional
        // authalic sphere equal-area projections remain supported even when PROJ lacks a direct
        // non-ballpark transform to EPSG:4326.
        for code in [4547_u16, 6307, 10285, 25832, 32632, 2163, 3408] {
            assert!(
                lookup_epsg(code).is_some(),
                "WGS84-equivalent projected EPSG:{code} should remain in EPSG_TABLE"
            );
            let keys = {
                let mut keys = GeoKeys::default();
                keys.projected_cs_type = Some(code);
                keys
            };
            assert!(
                CrsModel::from_geokeys(&keys).is_ok(),
                "projected EPSG:{code} should resolve via CrsModel::from_geokeys"
            );
        }

        for code in [4326_u16, 4269, 4258, 4490, 6783, 10284] {
            assert!(
                WGS84_LIKE_GCS.binary_search(&code).is_ok(),
                "WGS84-equivalent geographic EPSG:{code} should remain in WGS84_LIKE_GCS"
            );
            let keys = {
                let mut keys = GeoKeys::default();
                keys.model_type = Some(2);
                keys.geographic_type = Some(code);
                keys
            };
            assert!(
                CrsModel::from_geokeys(&keys).is_ok(),
                "geographic EPSG:{code} should resolve via CrsModel::from_geokeys"
            );
        }
    }
}

/// Directional PROJ 9.8.1 verification of every entry in the extended EPSG tables (#1619).
///
/// `data/extended_epsg_reference.csv` holds independent forward (`EPSG:4326 -> CRS`) and
/// inverse (`CRS -> EPSG:4326`) PROJ reference coordinates across a 3x3 grid inside each
/// admitted code's area of use. Regenerate both the table and fixtures with:
/// `.venv/bin/python scripts/gen_epsg_table.py --extended-only --max-accuracy 2.0`
#[cfg(feature = "epsg-extended")]
mod extended_epsg_table {
    use std::collections::{HashMap, HashSet};

    use crate::{
        CrsModel,
        epsg::unit_metres,
        epsg_extended::{ExtendedGcsDef, ExtendedProjDef, HelmertEntry, SHIFT_NONE},
        epsg_extended_table::{
            EXTENDED_ELLIPSOIDS, EXTENDED_GCS_TABLE, EXTENDED_HELMERTS, EXTENDED_PARAM_POOL,
            EXTENDED_PROJ_TABLE,
        },
        epsg_table::EPSG_TABLE,
        geodesic::inverse,
        geotiff::{GeoKeys, WGS84_LIKE_GCS},
    };

    /// One centimetre tolerance against PROJ 9.8.1 in both directions.
    const TOLERANCE_M: f64 = 0.01;

    const REFERENCE: &str = "extended_epsg_reference.csv";

    #[test]
    fn extended_tables_are_compact_sorted_unique_and_disjoint_from_core() {
        assert_eq!(std::mem::size_of::<ExtendedProjDef>(), 24);
        assert_eq!(std::mem::size_of::<ExtendedGcsDef>(), 8);
        assert_eq!(std::mem::size_of::<HelmertEntry>(), 20);

        assert!(
            EXTENDED_PROJ_TABLE
                .windows(2)
                .all(|w| w[0].code < w[1].code)
        );
        assert!(EXTENDED_GCS_TABLE.windows(2).all(|w| w[0].code < w[1].code));
        assert!(EXTENDED_PROJ_TABLE.len() >= 800);
        assert!(EXTENDED_GCS_TABLE.len() >= 70);

        // Keep SHIFTED_GCS in exact lockstep with EXTENDED_GCS_TABLE.
        let gcs_codes: Vec<u16> = EXTENDED_GCS_TABLE.iter().map(|g| g.code).collect();
        assert_eq!(
            gcs_codes.as_slice(),
            crate::geotiff::SHIFTED_GCS,
            "crate::geotiff::SHIFTED_GCS drifted from EXTENDED_GCS_TABLE"
        );

        // Every index into the deduplicated pools must be in bounds, and no code may collide with core.
        for p in EXTENDED_PROJ_TABLE {
            assert!(
                EPSG_TABLE
                    .binary_search_by_key(&p.code, |d| d.code)
                    .is_err(),
                "projected EPSG:{} collides with core EPSG_TABLE",
                p.code
            );
            assert!((p.ell_idx as usize) < EXTENDED_ELLIPSOIDS.len());
            if p.shift_idx != SHIFT_NONE {
                assert!((p.shift_idx as usize) < EXTENDED_HELMERTS.len());
            }
            for &pi in &p.p {
                assert!((pi as usize) < EXTENDED_PARAM_POOL.len());
            }
        }
        for g in EXTENDED_GCS_TABLE {
            assert!(
                WGS84_LIKE_GCS.binary_search(&g.code).is_err(),
                "geographic EPSG:{} collides with core WGS84_LIKE_GCS",
                g.code
            );
            assert!((g.ell_idx as usize) < EXTENDED_ELLIPSOIDS.len());
            assert!((g.shift_idx as usize) < EXTENDED_HELMERTS.len());
        }
        for h in EXTENDED_HELMERTS {
            for &ci in &h.coeff {
                assert!((ci as usize) < EXTENDED_PARAM_POOL.len());
            }
        }
    }

    #[test]
    fn every_extended_entry_matches_proj_directionally() {
        let mut proj_pts: HashMap<u16, u32> = HashMap::new();
        let mut gcs_pts: HashMap<u16, u32> = HashMap::new();
        let mut worst_fwd = (0.0_f64, 0u16);
        let mut worst_inv = (0.0_f64, 0u16);

        let Some(reference) = super::reference_csv(REFERENCE) else {
            return;
        };
        for line in reference.lines().skip(1) {
            let f: Vec<&str> = line.split(',').collect();
            let kind = f[0];
            let code: u16 = f[1].parse().unwrap();
            let [lon, lat, ref_x, ref_y, inv_lon, inv_lat]: [f64; 6] =
                std::array::from_fn(|i| f[i + 2].parse().unwrap());

            let crs_epsg = CrsModel::from_epsg(u32::from(code))
                .unwrap_or_else(|e| panic!("CrsModel::from_epsg({code}) failed: {e}"));

            let crs_gk = match kind {
                "P" => CrsModel::from_geokeys(&{
                    let mut keys = GeoKeys::default();
                    keys.projected_cs_type = Some(code);
                    keys
                })
                .unwrap_or_else(|e| panic!("from_geokeys projected EPSG:{code} failed: {e}")),
                "G" => CrsModel::from_geokeys(&{
                    let mut keys = GeoKeys::default();
                    keys.model_type = Some(2);
                    keys.geographic_type = Some(code);
                    keys
                })
                .unwrap_or_else(|e| panic!("from_geokeys geographic EPSG:{code} failed: {e}")),
                other => panic!("unexpected fixture kind {other:?}"),
            };
            assert_eq!(
                crs_epsg, crs_gk,
                "from_epsg and from_geokeys diverged on EPSG:{code}"
            );

            let (fx, fy) = crs_epsg.from_lonlat_deg_raw(lon, lat);
            let fwd_err_m = match kind {
                "P" => {
                    let unit_m = crs_epsg.linear_unit().metres();
                    (fx - ref_x).hypot(fy - ref_y) * unit_m
                }
                "G" => inverse(fx, fy, ref_x, ref_y).distance_m,
                _ => unreachable!(),
            };
            assert!(
                fwd_err_m < TOLERANCE_M,
                "EPSG:{code} ({kind}): forward({lon}, {lat}) = ({fx}, {fy}), PROJ says ({ref_x}, {ref_y}); off by {fwd_err_m:.4} m"
            );
            if fwd_err_m > worst_fwd.0 {
                worst_fwd = (fwd_err_m, code);
            }

            let (ilon, ilat) = crs_epsg.to_lonlat_deg_raw(ref_x, ref_y);
            let inv_err_m = inverse(ilon, ilat, inv_lon, inv_lat).distance_m;
            assert!(
                inv_err_m < TOLERANCE_M,
                "EPSG:{code} ({kind}): inverse({ref_x}, {ref_y}) = ({ilon}, {ilat}), PROJ says ({inv_lon}, {inv_lat}); off by {inv_err_m:.4} m"
            );
            if inv_err_m > worst_inv.0 {
                worst_inv = (inv_err_m, code);
            }

            match kind {
                "P" => *proj_pts.entry(code).or_default() += 1,
                "G" => *gcs_pts.entry(code).or_default() += 1,
                _ => unreachable!(),
            }
        }

        let proj_table_codes: HashSet<u16> = EXTENDED_PROJ_TABLE.iter().map(|d| d.code).collect();
        let gcs_table_codes: HashSet<u16> = EXTENDED_GCS_TABLE.iter().map(|d| d.code).collect();
        assert_eq!(
            proj_table_codes,
            proj_pts.keys().copied().collect::<HashSet<_>>(),
            "projected fixture codes must match EXTENDED_PROJ_TABLE exactly"
        );
        assert_eq!(
            gcs_table_codes,
            gcs_pts.keys().copied().collect::<HashSet<_>>(),
            "geographic fixture codes must match EXTENDED_GCS_TABLE exactly"
        );
        for (&code, &n) in proj_pts.iter().chain(gcs_pts.iter()) {
            assert!(
                n >= 3,
                "EPSG:{code} has fewer than 3 reference points ({n})"
            );
        }
        println!(
            "verified {} projected + {} geographic extended EPSG codes; worst fwd={:.3e}m (EPSG:{}), worst inv={:.3e}m (EPSG:{})",
            proj_table_codes.len(),
            gcs_table_codes.len(),
            worst_fwd.0,
            worst_fwd.1,
            worst_inv.0,
            worst_inv.1,
        );
    }

    #[test]
    fn extended_geo_keys_reject_conflicting_units_and_keep_ballpark_refused() {
        // Pick the first metre-based extended projected CRS and verify conflicting foot override fails.
        let metre_def = EXTENDED_PROJ_TABLE
            .iter()
            .find(|d| d.unit == 0)
            .expect("at least one metre-based extended projected CRS");
        assert_eq!(unit_metres(metre_def.unit), 1.0);
        let conflict = CrsModel::from_geokeys(&{
            let mut keys = GeoKeys::default();
            keys.projected_cs_type = Some(metre_def.code);
            keys.proj_linear_units = Some(9002); // international feet conflict
            keys
        });
        assert!(
            conflict.is_err(),
            "conflicting linear unit override on extended EPSG:{} must fail",
            metre_def.code
        );

        // Ballpark-only non-WGS84 datums and regional-split CRSs (e.g. EPSG:4214 Beijing 1954 where
        // Tarim vs Ordos Helmerts differ by > 4 m across China, and EPSG:4154 ED50(1977) where South
        // Pars field op 15745 differs by ~20 m from nationwide op 1514) must stay refused.
        for code in [
            6984_u16, 9300, 9549, 9697, 6983, 9299, 9547, 9696, 4214, 4154,
        ] {
            assert!(
                CrsModel::from_epsg(u32::from(code)).is_err(),
                "EPSG:{code} must stay refused"
            );
        }

        // Reverse EPSG lookup preserves admitted extended geographic codes (e.g. RT90 EPSG:4124).
        if EXTENDED_GCS_TABLE
            .binary_search_by_key(&4124, |d| d.code)
            .is_ok()
        {
            let rt90 = CrsModel::from_epsg(4124).expect("EPSG:4124 resolves");
            assert_eq!(rt90.epsg(), Some(4124));
        }

        // Absorbed global projected CRSs resolve through the generated table, and legacy aliases
        // 32662 / 32663 still reverse-map to canonical EPSG:4087.
        for code in [32662_u16, 32663, 4087, 3832, 3994] {
            let model = CrsModel::from_epsg(u32::from(code))
                .unwrap_or_else(|e| panic!("absorbed EPSG:{code} must resolve: {e}"));
            if matches!(code, 32662 | 32663 | 4087) {
                assert_eq!(model.epsg(), Some(4087));
            }
        }

        // WKT validation must accept a canonical non-WGS84 datum on an extended shifted CRS and
        // reject both a contradicting WGS84 datum AND a same-ellipsoid mismatched datum (NZGD49
        // uses International 1924 just like ED50, so only exact datum_epsg catches this!).
        if EXTENDED_PROJ_TABLE
            .binary_search_by_key(&23038, |d| d.code)
            .is_ok()
        {
            let wkt_ok = r#"PROJCS["ED50 / UTM zone 38N",GEOGCS["ED50",DATUM["European_Datum_1950",SPHEROID["International 1924",6378388,297]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",45],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1],AUTHORITY["EPSG","23038"]]"#;
            let (model, epsg) = CrsModel::from_wkt_with_authority(wkt_ok)
                .expect("canonical ED50 WKT must validate");
            assert_eq!(epsg, Some(23038));
            assert!(model.helmert().is_some());

            let wkt_bad_wgs84 = r#"PROJCS["Bogus WGS84",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",45],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1],AUTHORITY["EPSG","23038"]]"#;
            assert!(
                CrsModel::from_wkt(wkt_bad_wgs84).is_err(),
                "contradicting WGS84 datum on ED50 EPSG:23038 must be rejected"
            );

            let wkt_bad_nzgd49 = r#"PROJCS["Bogus NZGD49",GEOGCS["NZGD49",DATUM["New_Zealand_Geodetic_Datum_1949",SPHEROID["International 1924",6378388,297]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",45],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1],AUTHORITY["EPSG","23038"]]"#;
            assert!(
                CrsModel::from_wkt(wkt_bad_nzgd49).is_err(),
                "same-ellipsoid NZGD49 datum on ED50 EPSG:23038 must be rejected"
            );
        }

        // Cuba NAD27 (EPSG:2085) uses a regional NAD27 Helmert yet shares datum EPSG:6267 (NAD27).
        if EXTENDED_PROJ_TABLE
            .binary_search_by_key(&2085, |d| d.code)
            .is_ok()
        {
            let wkt_cuba = r#"PROJCS["NAD27 / Cuba Norte",GEOGCS["NAD27",DATUM["North_American_Datum_1927",SPHEROID["Clarke 1866",6378206.4,294.978698213898]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic_2SP"],PARAMETER["standard_parallel_1",22.35],PARAMETER["standard_parallel_2",22.35],PARAMETER["latitude_of_origin",22.35],PARAMETER["central_meridian",-81],PARAMETER["false_easting",500000],PARAMETER["false_northing",280296.016],UNIT["metre",1],AUTHORITY["EPSG","2085"]]"#;
            let (_, epsg) = CrsModel::from_wkt_with_authority(wkt_cuba)
                .expect("canonical Cuba NAD27 WKT must validate");
            assert_eq!(epsg, Some(2085));
        }

        // Pulkovo 1942(58) (EPSG:2171) must not be misclassified as Pulkovo 1942 (6284).
        if EXTENDED_PROJ_TABLE
            .binary_search_by_key(&2171, |d| d.code)
            .is_ok()
        {
            let wkt_pl = r#"PROJCS["Pulkovo 1942(58) / Poland zone I",GEOGCS["Pulkovo 1942(58)",DATUM["Pulkovo_1942_58",SPHEROID["Krassowsky 1940",6378245,298.3]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Oblique_Stereographic"],PARAMETER["latitude_of_origin",50.625],PARAMETER["central_meridian",21.0833333333333],PARAMETER["scale_factor",0.9998],PARAMETER["false_easting",4637000],PARAMETER["false_northing",5647000],UNIT["metre",1],AUTHORITY["EPSG","2171"]]"#;
            let (_, epsg) = CrsModel::from_wkt_with_authority(wkt_pl)
                .expect("canonical Pulkovo 1942(58) WKT must validate");
            assert_eq!(epsg, Some(2171));
        }

        // Extended LCC2SP (Belge 1972 / Belgian Lambert 72 EPSG:31370) must reject contradictory
        // projection parameters (e.g. central meridian 0° instead of 4.3674867°).
        if EXTENDED_PROJ_TABLE
            .binary_search_by_key(&31370, |d| d.code)
            .is_ok()
        {
            let wkt_bad_cm = r#"PROJCS["Belge 1972 / Belgian Lambert 72",GEOGCS["Belge 1972",DATUM["Reseau_National_Belge_1972",SPHEROID["International 1924",6378388,297]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Lambert_Conformal_Conic_2SP"],PARAMETER["standard_parallel_1",51.1666672333333],PARAMETER["standard_parallel_2",49.8333339],PARAMETER["latitude_of_origin",90],PARAMETER["central_meridian",0],PARAMETER["false_easting",150000.013],PARAMETER["false_northing",5400088.438],UNIT["metre",1],AUTHORITY["EPSG","31370"]]"#;
            assert!(
                CrsModel::from_wkt(wkt_bad_cm).is_err(),
                "contradictory central_meridian=0 on EPSG:31370 must be rejected"
            );
        }
    }
}

/// Guards the EPSG coverage numbers advertised in `README.md` and the crate description so
/// they cannot silently drift from the generated tables.
mod epsg_counts {
    use crate::{CrsModel, epsg_table::EPSG_TABLE, geotiff::WGS84_LIKE_GCS};

    const README: &str = include_str!("../README.md");

    /// Format `n` with a thousands separator (`3247` -> `"3,247"`).
    fn thousands(n: usize) -> String {
        let s = n.to_string();
        let mut out = String::new();
        for (i, c) in s.chars().enumerate() {
            if i > 0 && (s.len() - i).is_multiple_of(3) {
                out.push(',');
            }
            out.push(c);
        }
        out
    }

    #[test]
    fn epsg_codes_lists_exactly_the_resolvable_codes() {
        let listed: Vec<u32> = crate::epsg_codes().collect();
        assert!(listed.windows(2).all(|w| w[0] < w[1]), "not sorted/unique");
        let resolvable: Vec<u32> = (1..=u32::from(u16::MAX))
            .filter(|&c| CrsModel::from_epsg(c).is_ok())
            .collect();
        assert_eq!(listed, resolvable);
    }

    fn resolvable_codes() -> usize {
        (1..=u32::from(u16::MAX))
            .filter(|&c| CrsModel::from_epsg(c).is_ok())
            .count()
    }

    #[test]
    fn readme_core_table_counts_match_generated_tables() {
        let core = format!("{} projected codes", thousands(EPSG_TABLE.len()));
        assert!(README.contains(&core), "README must mention `{core}`");
        let wgs = format!(
            "{} WGS84-like geographic codes",
            thousands(WGS84_LIKE_GCS.len())
        );
        assert!(README.contains(&wgs), "README must mention `{wgs}`");
    }

    #[cfg(feature = "epsg-extended")]
    #[test]
    fn readme_extended_table_counts_match_generated_tables() {
        use crate::{
            epsg_extended_table::{EXTENDED_GCS_TABLE, EXTENDED_PROJ_TABLE},
            geotiff::SHIFTED_GCS,
        };
        let ext = format!(
            "{} extended projected codes",
            thousands(EXTENDED_PROJ_TABLE.len())
        );
        assert!(README.contains(&ext), "README must mention `{ext}`");
        let shifted = format!("{} shifted geographic codes", thousands(SHIFTED_GCS.len()));
        assert!(README.contains(&shifted), "README must mention `{shifted}`");
        assert_eq!(EXTENDED_GCS_TABLE.len(), SHIFTED_GCS.len());
    }

    /// The headline "4,000+ EPSG codes" (README and `Cargo.toml` description) with default features,
    /// and "3,280+" for the core tables alone.
    #[test]
    fn headline_epsg_code_count_holds() {
        let n = resolvable_codes();
        let description = env!("CARGO_PKG_DESCRIPTION");
        if cfg!(feature = "epsg-extended") {
            assert!(
                n >= 4_000,
                "only {n} EPSG codes resolve; update README/description"
            );
            assert!(description.contains("4,000+ EPSG codes"), "{description}");
            assert!(README.contains("4,000+ built-in EPSG codes"));
        } else {
            assert!(n >= 3_280, "only {n} core EPSG codes resolve");
        }
    }

    /// Regression (#54): the test-only reference CSVs and generator scripts stay out of
    /// the crates.io package; oracle tests load them at runtime via `reference_csv`.
    #[test]
    fn cargo_toml_package_include_excludes_test_only_fixtures() {
        const MANIFEST: &str = include_str!("../Cargo.toml");
        for path in ["/tests/data/", "/scripts/"] {
            assert!(
                !MANIFEST.contains(&format!("\"{path}")),
                "Cargo.toml package.include must not list {path}"
            );
        }
    }
}
