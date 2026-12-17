use super::*;
use crate::ellipsoid::TransverseMercator;
#[cfg(feature = "epsg-extended")]
use crate::ellipsoid::{Geostationary, Sinusoidal, SweepAxis};

fn assert_close(actual: Option<f64>, expected: f64, tol: f64) {
    let v = actual.expect("expected Some(f64)");
    assert!(
        (v - expected).abs() <= tol,
        "expected {expected} ± {tol}, got {v}"
    );
}

// -----------------------------------------------------------------------
// 1. WKT1 GEOGCS: WGS84, NAD83, NAD27 + TOWGS84, non-degree UNIT, PRIMEM
// -----------------------------------------------------------------------

#[test]
fn wkt1_geogcs_wgs84_nad83_nad27_extract_and_validate() {
    let wgs84_wkt = r#"
            GEOGCS["WGS 84",
                DATUM["WGS_1984",
                    SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],
                    AUTHORITY["EPSG","6326"]],
                PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],
                UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],
                AUTHORITY["EPSG","4326"]]
        "#;
    let root = parse_wkt_typed(wgs84_wkt).unwrap();
    assert_eq!(root.top_level_epsg_code(), Some(4326));
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_eq!(p.is_geographic(), Some(true));
    assert_eq!(p.datum.name.as_deref(), Some("WGS_1984"));
    assert_eq!(p.datum.epsg, Some(6326));
    assert_eq!(p.datum.ellipsoid_name.as_deref(), Some("WGS 84"));
    assert_eq!(p.datum.ellipsoid, Some((6_378_137.0, 298.257_223_563)));
    assert_close(p.datum.prime_meridian_deg, 0.0, 1e-12);
    assert_eq!(p.datum.towgs84.map(|t| (t[0], t[1], t[2])), None);

    let m4326 = CrsModel::from_epsg(4326).unwrap();
    validate_wkt_against_epsg(wgs84_wkt, 4326, &m4326).unwrap();

    // NAD83 (GRS80 ellipsoid, WGS84-like datum)
    let nad83_wkt = r#"
            GEOGCS["NAD83",
                DATUM["North_American_Datum_1983",
                    SPHEROID["GRS 1980",6378137,298.257222101,AUTHORITY["EPSG","7019"]],
                    AUTHORITY["EPSG","6269"]],
                PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],
                UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],
                AUTHORITY["EPSG","4269"]]
        "#;
    let m4269 = CrsModel::from_epsg(4269).unwrap();
    validate_wkt_against_epsg(nad83_wkt, 4269, &m4269).unwrap();

    // NAD27 with TOWGS84 and Clarke 1866 ellipsoid
    let nad27_wkt = r#"
            GEOGCS["NAD27",
                DATUM["North_American_Datum_1927",
                    SPHEROID["Clarke 1866",6378206.4,294.978698213898,AUTHORITY["EPSG","7008"]],
                    TOWGS84[-8,160,176,0,0,0,0],
                    AUTHORITY["EPSG","6267"]],
                PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],
                UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],
                AUTHORITY["EPSG","4267"]]
        "#;
    let nad27_root = parse_wkt_typed(nad27_wkt).unwrap();
    let nad27_p = DeclaredCrs::from_wkt_node(&nad27_root).unwrap();
    assert_eq!(nad27_p.datum.epsg, Some(6267));
    assert_eq!(
        nad27_p.datum.towgs84.map(|t| (t[0], t[1], t[2])),
        Some((-8.0, 160.0, 176.0))
    );
    assert_eq!(
        nad27_p.datum.ellipsoid,
        Some((6_378_206.4, 294.978_698_213_898))
    );

    let m4267 = CrsModel::from_epsg(4267).unwrap();
    validate_wkt_against_epsg(nad27_wkt, 4267, &m4267).unwrap();

    // NAD27 WKT must be rejected when validated against WGS84 (EPSG:4326)
    let err = validate_wkt_against_epsg(nad27_wkt, 4326, &m4326).unwrap_err();
    assert!(
        err.contains("NAD27") || err.contains("contradicts"),
        "{err}"
    );
}

#[test]
fn wkt1_geogcs_towgs84_large_shift_rejected_on_wgs84_but_small_shift_accepted() {
    let m4326 = CrsModel::from_epsg(4326).unwrap();

    let large_shift = r#"
            GEOGCS["WGS 84",
                DATUM["WGS_1984",
                    SPHEROID["WGS 84",6378137,298.257223563],
                    TOWGS84[50,0,0,0,0,0,0]],
                PRIMEM["Greenwich",0],
                UNIT["degree",0.0174532925199433]]
        "#;
    let err = validate_wkt_against_epsg(large_shift, 4326, &m4326).unwrap_err();
    assert!(err.contains("TOWGS84"), "{err}");

    let small_shift = r#"
            GEOGCS["WGS 84",
                DATUM["WGS_1984",
                    SPHEROID["WGS 84",6378137,298.257223563],
                    TOWGS84[0.5,-0.2,1.0,0,0,0,0]],
                PRIMEM["Greenwich",0],
                UNIT["degree",0.0174532925199433]]
        "#;
    validate_wkt_against_epsg(small_shift, 4326, &m4326).unwrap();
}

#[test]
fn wkt1_geogcs_non_degree_unit_and_prime_meridian() {
    // Grads: 1 grad = pi / 200 rad = 0.9 deg. Paris PM = 2.5969213 grads ≈ 2.33722917 deg.
    let grad_rad = std::f64::consts::PI / 200.0;
    let paris_grad_wkt = format!(
        r#"
            GEOGCS["NTF (Paris)",
                DATUM["Nouvelle_Triangulation_Francaise_Paris",
                    SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627]],
                PRIMEM["Paris",2.5969213],
                UNIT["grad",{grad_rad}]]
            "#
    );
    let root = parse_wkt_typed(&paris_grad_wkt).unwrap();
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_close(p.datum.prime_meridian_deg, 2.596_921_3 * 0.9, 1e-9);

    // Explicit child ANGLEUNIT on PRIMEM overrides the GEOGCS UNIT (radian = 1.0).
    let explicit_pm_unit_wkt = r#"
            GEOGCS["WGS 84",
                DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                PRIMEM["Paris",2.33722917,ANGLEUNIT["degree",0.0174532925199433]],
                UNIT["radian",1.0]]
        "#;
    let root2 = parse_wkt_typed(explicit_pm_unit_wkt).unwrap();
    let p2 = DeclaredCrs::from_wkt_node(&root2).unwrap();
    assert_close(p2.datum.prime_meridian_deg, 2.337_229_17, 1e-6);

    // Non-Greenwich PM rejected on EPSG:4326
    let m4326 = CrsModel::from_epsg(4326).unwrap();
    let err = validate_wkt_against_epsg(explicit_pm_unit_wkt, 4326, &m4326).unwrap_err();
    assert!(err.contains("prime meridian"), "{err}");

    // Non-Greenwich PM allowed on EPSG:2065 (S-JTSK Ferro / Krovak)
    let m2065 = CrsModel::from_epsg(2065).unwrap();
    let krovak_ferro = r#"
            PROJCS["S-JTSK (Ferro) / Krovak",
                GEOGCS["S-JTSK (Ferro)",
                    DATUM["System_Jednotne_Trigonometricke_Site_Katastralni_Ferro",
                        SPHEROID["Bessel 1841",6377397.155,299.1528128]],
                    PRIMEM["Ferro",-17.66666666666667],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Krovak"],
                UNIT["metre",1]]
        "#;
    validate_wkt_against_epsg(krovak_ferro, 2065, &m2065).unwrap();
}

// -----------------------------------------------------------------------
// 2. WKT1 PROJCS: Major projection methods, linear units, authority fallback
// -----------------------------------------------------------------------

#[test]
fn wkt1_projcs_transverse_mercator_utm_and_authority_fallback() {
    let m32632 = CrsModel::from_epsg(32632).unwrap();

    // Explicit full UTM 32N
    let utm32n = r#"
            PROJCS["WGS 84 / UTM zone 32N",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",
                        SPHEROID["WGS 84",6378137,298.257223563],
                        AUTHORITY["EPSG","6326"]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433],
                    AUTHORITY["EPSG","4326"]],
                PROJECTION["Transverse_Mercator"],
                PARAMETER["latitude_of_origin",0],
                PARAMETER["central_meridian",9],
                PARAMETER["scale_factor",0.9996],
                PARAMETER["false_easting",500000],
                PARAMETER["false_northing",0],
                UNIT["metre",1,AUTHORITY["EPSG","9001"]],
                AUTHORITY["EPSG","32632"]]
        "#;
    validate_wkt_against_epsg(utm32n, 32632, &m32632).unwrap();

    // Minimal AUTHORITY-only fallback (no explicit projection/parameters) is accepted
    let minimal = r#"PROJCS["WGS 84 / UTM zone 32N",AUTHORITY["EPSG","32632"]]"#;
    validate_wkt_against_epsg(minimal, 32632, &m32632).unwrap();

    // Contradicting central meridian is rejected even when AUTHORITY says 32632
    let bad_cm = utm32n.replace(
        r#"PARAMETER["central_meridian",9]"#,
        r#"PARAMETER["central_meridian",15]"#,
    );
    let err = validate_wkt_against_epsg(&bad_cm, 32632, &m32632).unwrap_err();
    assert!(err.contains("central meridian"), "{err}");

    // Contradicting scale factor is rejected
    let bad_k0 = utm32n.replace(
        r#"PARAMETER["scale_factor",0.9996]"#,
        r#"PARAMETER["scale_factor",1.0]"#,
    );
    let err = validate_wkt_against_epsg(&bad_k0, 32632, &m32632).unwrap_err();
    assert!(err.contains("scale factor"), "{err}");

    // Contradicting false easting / northing is rejected
    let bad_fe = utm32n.replace(
        r#"PARAMETER["false_easting",500000]"#,
        r#"PARAMETER["false_easting",0]"#,
    );
    let err = validate_wkt_against_epsg(&bad_fe, 32632, &m32632).unwrap_err();
    assert!(err.contains("false easting"), "{err}");

    let bad_fn = utm32n.replace(
        r#"PARAMETER["false_northing",0]"#,
        r#"PARAMETER["false_northing",10000000]"#,
    );
    let err = validate_wkt_against_epsg(&bad_fn, 32632, &m32632).unwrap_err();
    assert!(err.contains("false northing"), "{err}");
}

#[test]
fn wkt1_projcs_web_mercator_and_world_mercator() {
    let m3857 = CrsModel::from_epsg(3857).unwrap();

    // EPSG:3857 allows spherical ellipsoid and both Mercator_1SP / Mercator_Auxiliary_Sphere
    let web_merc_sphere = r#"
            PROJCS["WGS 84 / Pseudo-Mercator",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84 Sphere",6378137,0]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Mercator_Auxiliary_Sphere"],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","3857"]]
        "#;
    validate_wkt_against_epsg(web_merc_sphere, 3857, &m3857).unwrap();

    let web_merc_1sp = web_merc_sphere.replace("Mercator_Auxiliary_Sphere", "Mercator_1SP");
    validate_wkt_against_epsg(&web_merc_1sp, 3857, &m3857).unwrap();

    // World Mercator (EPSG:3395) requires ellipsoidal WGS84 and Mercator (NOT Pseudo-Mercator)
    let m3395 = CrsModel::from_epsg(3395).unwrap();
    let world_merc = r#"
            PROJCS["WGS 84 / World Mercator",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Mercator_1SP"],
                PARAMETER["central_meridian",0],
                PARAMETER["scale_factor",1],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","3395"]]
        "#;
    validate_wkt_against_epsg(world_merc, 3395, &m3395).unwrap();

    // Spherical ellipsoid rejected on EPSG:3395
    let err = validate_wkt_against_epsg(web_merc_sphere, 3395, &m3395).unwrap_err();
    assert!(err.contains("ellipsoid"), "{err}");

    // Pseudo-Mercator method rejected on EPSG:3395
    let pseudo_on_3395 =
        world_merc.replace("Mercator_1SP", "Popular Visualisation Pseudo Mercator");
    let err = validate_wkt_against_epsg(&pseudo_on_3395, 3395, &m3395).unwrap_err();
    assert!(err.contains("projection method"), "{err}");
}

#[test]
fn wkt1_projcs_lcc_1sp_and_2sp_and_standard_parallels() {
    // LCC 2SP: EPSG:2154 (RGF93 / Lambert-93: sp1=49, sp2=44, lat0=46.5, lon0=3, fe=700000, fn=6600000)
    let m2154 = CrsModel::from_epsg(2154).unwrap();
    let lcc2sp = r#"
            PROJCS["RGF93 / Lambert-93",
                GEOGCS["RGF93",
                    DATUM["Reseau_Geodesique_Francais_1993",
                        SPHEROID["GRS 1980",6378137,298.257222101]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Lambert_Conformal_Conic_2SP"],
                PARAMETER["standard_parallel_1",49],
                PARAMETER["standard_parallel_2",44],
                PARAMETER["latitude_of_origin",46.5],
                PARAMETER["central_meridian",3],
                PARAMETER["false_easting",700000],
                PARAMETER["false_northing",6600000],
                UNIT["metre",1],
                AUTHORITY["EPSG","2154"]]
        "#;
    validate_wkt_against_epsg(lcc2sp, 2154, &m2154).unwrap();

    // Swapped standard parallel order (44, 49) is also accepted
    let swapped = lcc2sp
        .replace(
            r#"PARAMETER["standard_parallel_1",49]"#,
            r#"PARAMETER["standard_parallel_1",44]"#,
        )
        .replace(
            r#"PARAMETER["standard_parallel_2",44]"#,
            r#"PARAMETER["standard_parallel_2",49]"#,
        );
    validate_wkt_against_epsg(&swapped, 2154, &m2154).unwrap();

    // Wrong standard parallel is rejected
    let bad_sp = lcc2sp.replace(
        r#"PARAMETER["standard_parallel_2",44]"#,
        r#"PARAMETER["standard_parallel_2",40]"#,
    );
    let err = validate_wkt_against_epsg(&bad_sp, 2154, &m2154).unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");

    // LCC 1SP: EPSG:3448 (JAD2001 / Jamaica Metric Grid)
    let m3448 = CrsModel::from_epsg(3448).unwrap();
    let def3448 = crate::epsg::lookup(3448).unwrap();
    let lcc1sp = format!(
        r#"
            PROJCS["JAD2001 / Jamaica Metric Grid",
                GEOGCS["JAD2001",
                    DATUM["Jamaica_2001",SPHEROID["WGS 84",{},{}]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Lambert_Conformal_Conic_1SP"],
                PARAMETER["latitude_of_origin",{}],
                PARAMETER["central_meridian",{}],
                PARAMETER["scale_factor",{}],
                PARAMETER["false_easting",{}],
                PARAMETER["false_northing",{}],
                UNIT["metre",1],
                AUTHORITY["EPSG","3448"]]
            "#,
        def3448.a, def3448.rf, def3448.p[0], def3448.p[1], def3448.p[2], def3448.p[3], def3448.p[4]
    );
    validate_wkt_against_epsg(&lcc1sp, 3448, &m3448).unwrap();
}

#[test]
#[cfg(feature = "epsg-extended")] // uses datum-shifted extended EPSG codes
fn wkt1_projcs_albers_polar_oblique_laea_eqc_cea_equal_earth_hom_somerc() {
    // Albers Equal Area (EPSG:5070)
    let m5070 = CrsModel::from_epsg(5070).unwrap();
    let albers = r#"
            PROJCS["NAD83 / Conus Albers",
                GEOGCS["NAD83",
                    DATUM["North_American_Datum_1983",SPHEROID["GRS 1980",6378137,298.257222101]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Albers_Conic_Equal_Area"],
                PARAMETER["standard_parallel_1",29.5],
                PARAMETER["standard_parallel_2",45.5],
                PARAMETER["latitude_of_center",23],
                PARAMETER["longitude_of_center",-96],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","5070"]]
        "#;
    validate_wkt_against_epsg(albers, 5070, &m5070).unwrap();

    // Polar Stereographic North (EPSG:3413) — accepts lat_ts=70 in latitude_of_origin
    let m3413 = CrsModel::from_epsg(3413).unwrap();
    let polar_n = r#"
            PROJCS["WGS 84 / NSIDC Sea Ice Polar Stereographic North",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Polar_Stereographic"],
                PARAMETER["latitude_of_origin",70],
                PARAMETER["central_meridian",-45],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","3413"]]
        "#;
    validate_wkt_against_epsg(polar_n, 3413, &m3413).unwrap();

    // Wrong hemisphere on Polar Stereographic South (EPSG:3031) is rejected
    let m3031 = CrsModel::from_epsg(3031).unwrap();
    let polar_wrong_hemi = polar_n
        .replace(
            r#"PARAMETER["central_meridian",-45]"#,
            r#"PARAMETER["central_meridian",0]"#,
        )
        .replace(
            r#"PARAMETER["latitude_of_origin",70]"#,
            r#"PARAMETER["latitude_of_origin",71]"#,
        );
    let err = validate_wkt_against_epsg(&polar_wrong_hemi, 3031, &m3031).unwrap_err();
    assert!(err.contains("hemisphere"), "{err}");

    // Oblique Stereographic (EPSG:28992 Amersfoort / RD New)
    let m28992 = CrsModel::from_epsg(28992).unwrap();
    let rd_new = r#"
            PROJCS["Amersfoort / RD New",
                GEOGCS["Amersfoort",
                    DATUM["Amersfoort",
                        SPHEROID["Bessel 1841",6377397.155,299.1528128],
                        AUTHORITY["EPSG","6289"]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Oblique_Stereographic"],
                PARAMETER["latitude_of_origin",52.1561605555556],
                PARAMETER["central_meridian",5.38763888888889],
                PARAMETER["scale_factor",0.9999079],
                PARAMETER["false_easting",155000],
                PARAMETER["false_northing",463000],
                UNIT["metre",1],
                AUTHORITY["EPSG","28992"]]
        "#;
    validate_wkt_against_epsg(rd_new, 28992, &m28992).unwrap();

    // LAEA (EPSG:3035 ETRS89 / LAEA Europe)
    let m3035 = CrsModel::from_epsg(3035).unwrap();
    let laea = r#"
            PROJCS["ETRS89 / LAEA Europe",
                GEOGCS["ETRS89",
                    DATUM["European_Terrestrial_Reference_System_1989",
                        SPHEROID["GRS 1980",6378137,298.257222101]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Lambert_Azimuthal_Equal_Area"],
                PARAMETER["latitude_of_center",52],
                PARAMETER["longitude_of_center",10],
                PARAMETER["false_easting",4321000],
                PARAMETER["false_northing",3210000],
                UNIT["metre",1],
                AUTHORITY["EPSG","3035"]]
        "#;
    validate_wkt_against_epsg(laea, 3035, &m3035).unwrap();

    // Equirectangular / Plate Carree (EPSG:32662)
    let m32662 = CrsModel::from_epsg(32662).unwrap();
    let eqc = r#"
            PROJCS["WGS 84 / Plate Carree",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Equirectangular"],
                PARAMETER["latitude_of_origin",0],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","32662"]]
        "#;
    validate_wkt_against_epsg(eqc, 32662, &m32662).unwrap();

    // Cylindrical Equal Area (EPSG:6933)
    let m6933 = CrsModel::from_epsg(6933).unwrap();
    let cea = r#"
            PROJCS["WGS 84 / NSIDC EASE-Grid 2.0 Global",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Cylindrical_Equal_Area"],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","6933"]]
        "#;
    validate_wkt_against_epsg(cea, 6933, &m6933).unwrap();

    // Equal Earth (EPSG:8857)
    let m8857 = CrsModel::from_epsg(8857).unwrap();
    let eqearth = r#"
            PROJCS["WGS 84 / Equal Earth Greenwich",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Equal_Earth"],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","8857"]]
        "#;
    validate_wkt_against_epsg(eqearth, 8857, &m8857).unwrap();

    // Hotine Oblique Mercator (EPSG:3375)
    let m3375 = CrsModel::from_epsg(3375).unwrap();
    let def3375 = crate::epsg::lookup(3375).unwrap();
    let hom = format!(
        r#"
            PROJCS["GDM2000 / Peninsula RSO",
                GEOGCS["GDM2000",
                    DATUM["Geodetic_Datum_of_Malaysia_2000",SPHEROID["GRS 1980",{},{}]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Hotine_Oblique_Mercator"],
                PARAMETER["latitude_of_center",{}],
                PARAMETER["longitude_of_center",{}],
                PARAMETER["scale_factor",{}],
                PARAMETER["false_easting",{}],
                PARAMETER["false_northing",{}],
                UNIT["metre",1],
                AUTHORITY["EPSG","3375"]]
            "#,
        def3375.a, def3375.rf, def3375.p[0], def3375.p[1], def3375.p[4], def3375.p[5], def3375.p[6]
    );
    validate_wkt_against_epsg(&hom, 3375, &m3375).unwrap();

    // Swiss Oblique Cylindrical (EPSG:2056)
    let m2056 = CrsModel::from_epsg(2056).unwrap();
    let somerc = r#"
            PROJCS["CH1903+ / LV95",
                GEOGCS["CH1903+",
                    DATUM["CH1903+",SPHEROID["Bessel 1841",6377397.155,299.1528128]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Hotine_Oblique_Mercator_Azimuth_Center"],
                UNIT["metre",1],
                AUTHORITY["EPSG","2056"]]
        "#;
    validate_wkt_against_epsg(somerc, 2056, &m2056).unwrap();

    // Sinusoidal & Geostationary via validate_wkt_against_model
    let sinu_model = CrsModel::new(Projection::Sinusoidal(Sinusoidal::new(
        Ellipsoid::WGS84,
        0.0,
        0.0,
        0.0,
    )));
    let sinu_wkt = r#"
            PROJCS["World Sinusoidal",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Sinusoidal"],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1]]
        "#;
    validate_wkt_against_model(sinu_wkt, &sinu_model).unwrap();

    let geos_model = CrsModel::new(Projection::Geostationary(Geostationary::new(
        Ellipsoid::WGS84,
        -75.0,
        35_786_023.0,
        SweepAxis::X,
        0.0,
        0.0,
    )));
    let geos_wkt = r#"
            PROJCS["GOES-East Geostationary",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Geostationary_Satellite"],
                UNIT["metre",1]]
        "#;
    validate_wkt_against_model(geos_wkt, &geos_model).unwrap();
}

#[test]
fn wkt1_projcs_linear_units_metre_us_ft_intl_ft_and_km() {
    // US Survey Foot: EPSG:2229 (NAD83 / California zone 5 ftUS)
    let m2229 = CrsModel::from_epsg(2229).unwrap();
    let def2229 = crate::epsg::lookup(2229).unwrap();
    let us_ft = unit_metres(def2229.unit);
    assert!((us_ft - 0.304_800_609_601_219_2).abs() < 1e-12);
    let wkt_us_ft = format!(
        r#"
            PROJCS["NAD83 / California zone 5 (ftUS)",
                GEOGCS["NAD83",
                    DATUM["North_American_Datum_1983",SPHEROID["GRS 1980",{},{}]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Lambert_Conformal_Conic_2SP"],
                PARAMETER["standard_parallel_1",{}],
                PARAMETER["standard_parallel_2",{}],
                PARAMETER["latitude_of_origin",{}],
                PARAMETER["central_meridian",{}],
                PARAMETER["false_easting",{}],
                PARAMETER["false_northing",{}],
                UNIT["US survey foot",0.3048006096012192,AUTHORITY["EPSG","9003"]],
                AUTHORITY["EPSG","2229"]]
            "#,
        def2229.a,
        def2229.rf,
        def2229.p[0],
        def2229.p[1],
        def2229.p[2],
        def2229.p[3],
        def2229.p[4],
        def2229.p[5]
    );
    validate_wkt_against_epsg(&wkt_us_ft, 2229, &m2229).unwrap();

    // Substituting international foot (0.3048) fails because 0.3048 differs by ~2e-6 > 1e-6
    let wrong_ft = wkt_us_ft.replace("0.3048006096012192", "0.3048");
    let err = validate_wkt_against_epsg(&wrong_ft, 2229, &m2229).unwrap_err();
    assert!(err.contains("linear unit"), "{err}");

    // International Foot: EPSG:2992 (NAD83 / Oregon GIC Lambert ft)
    let m2992 = CrsModel::from_epsg(2992).unwrap();
    let def2992 = crate::epsg::lookup(2992).unwrap();
    let wkt_intl_ft = format!(
        r#"
            PROJCS["NAD83 / Oregon GIC Lambert (ft)",
                GEOGCS["NAD83",
                    DATUM["North_American_Datum_1983",SPHEROID["GRS 1980",{},{}]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Lambert_Conformal_Conic_2SP"],
                PARAMETER["standard_parallel_1",{}],
                PARAMETER["standard_parallel_2",{}],
                PARAMETER["latitude_of_origin",{}],
                PARAMETER["central_meridian",{}],
                PARAMETER["false_easting",{}],
                PARAMETER["false_northing",{}],
                UNIT["foot",0.3048,AUTHORITY["EPSG","9002"]],
                AUTHORITY["EPSG","2992"]]
            "#,
        def2992.a,
        def2992.rf,
        def2992.p[0],
        def2992.p[1],
        def2992.p[2],
        def2992.p[3],
        def2992.p[4],
        def2992.p[5]
    );
    validate_wkt_against_epsg(&wkt_intl_ft, 2992, &m2992).unwrap();

    // Kilometres (1000.0 m) on a custom TM model
    let mut tm_km = TransverseMercator::new(Ellipsoid::WGS84, 0.0, 9.0, 0.9996, 500.0, 0.0);
    tm_km.unit = 1000.0;
    let model_km = CrsModel::new(Projection::TransverseMercator(tm_km));
    let wkt_km = r#"
            PROJCS["UTM 32N km",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Transverse_Mercator"],
                PARAMETER["central_meridian",9],
                PARAMETER["scale_factor",0.9996],
                PARAMETER["false_easting",500],
                PARAMETER["false_northing",0],
                UNIT["kilometre",1000]]
        "#;
    let root_km = parse_wkt_typed(wkt_km).unwrap();
    let p_km = DeclaredCrs::from_wkt_node(&root_km).unwrap();
    assert_close(p_km.projection().unwrap().linear_unit_m, 1000.0, 1e-9);
    assert_close(p_km.projection().unwrap().false_easting_m, 500_000.0, 1e-6);
    validate_wkt_against_model(wkt_km, &model_km).unwrap();
}

// -----------------------------------------------------------------------
// 3. WKT2: PROJCRS, GEOGCRS, BOUNDCRS, ID, PARAMETER, LENGTHUNIT, ANGLEUNIT
// -----------------------------------------------------------------------

#[test]
fn wkt2_geogcrs_projcrs_and_boundcrs() {
    // WKT2 GEOGCRS with ENSEMBLE, ELLIPSOID + LENGTHUNIT[kilometre], ANGLEUNIT, ID
    let geogcrs = r#"
            GEOGCRS["WGS 84",
                ENSEMBLE["World Geodetic System 1984 ensemble",
                    ELLIPSOID["WGS 84",6378.137,298.257223563,LENGTHUNIT["kilometre",1000]],
                    ID["EPSG",6326]],
                PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],
                CS[ellipsoidal,2],
                AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],
                AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],
                ID["EPSG",4326]]
        "#;
    let root = parse_wkt_typed(geogcrs).unwrap();
    assert_eq!(root.top_level_epsg_code(), Some(4326));
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_eq!(p.is_geographic(), Some(true));
    assert_eq!(p.datum.epsg, Some(6326));
    assert_close(p.datum.ellipsoid.map(|e| e.0), 6_378_137.0, 1e-6);
    assert_close(p.datum.ellipsoid.map(|e| e.1), 298.257_223_563, 1e-9);
    validate_wkt_against_epsg(geogcrs, 4326, &CrsModel::from_epsg(4326).unwrap()).unwrap();

    // WKT2 PROJCRS with BASEGEOGCRS, CONVERSION + METHOD + PARAMETER (with explicit units),
    // and LENGTHUNIT nested inside AXIS (no direct LENGTHUNIT child on PROJCRS)
    let projcrs = r#"
            PROJCRS["WGS 84 / UTM zone 32N",
                BASEGEOGCRS["WGS 84",
                    DATUM["World Geodetic System 1984",
                        ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],
                    PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],
                    ID["EPSG",4326]],
                CONVERSION["UTM zone 32N",
                    METHOD["Transverse Mercator",ID["EPSG",9807]],
                    PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["Longitude of natural origin",9,ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["Scale factor at natural origin",0.9996,SCALEUNIT["unity",1]],
                    PARAMETER["False easting",500,LENGTHUNIT["kilometre",1000]],
                    PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],
                CS[Cartesian,2],
                AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],
                AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],
                USAGE[SCOPE["Navigation and medium accuracy spatial referencing."],
                    AREA["Between 6°E and 12°E, northern hemisphere."],
                    BBOX[0,6,84,12]],
                ID["EPSG",32632]]
        "#;
    let proot = parse_wkt_typed(projcrs).unwrap();
    assert_eq!(proot.top_level_epsg_code(), Some(32632));
    let pp = DeclaredCrs::from_wkt_node(&proot).unwrap();
    assert_eq!(pp.is_geographic(), Some(false));
    assert_eq!(pp.projection().unwrap().base_geog_epsg, Some(4326));
    assert_eq!(
        pp.projection().unwrap().method.as_deref(),
        Some("Transverse Mercator")
    );
    assert_close(pp.projection().unwrap().lon0_deg, 9.0, 1e-9);
    assert_close(pp.projection().unwrap().lat0_deg, 0.0, 1e-9);
    assert_close(pp.projection().unwrap().k0, 0.9996, 1e-12);
    assert_close(pp.projection().unwrap().false_easting_m, 500_000.0, 1e-6);
    assert_close(pp.projection().unwrap().false_northing_m, 0.0, 1e-6);
    assert_close(pp.projection().unwrap().linear_unit_m, 1.0, 1e-12);
    validate_wkt_against_epsg(projcrs, 32632, &CrsModel::from_epsg(32632).unwrap()).unwrap();

    // WKT2 BOUNDCRS parses cleanly and does not trigger false validation errors
    let boundcrs = r#"
            BOUNDCRS[
                SOURCECRS[
                    GEOGCRS["NAD27",
                        DATUM["North American Datum 1927",
                            ELLIPSOID["Clarke 1866",6378206.4,294.978698213898,LENGTHUNIT["metre",1]]],
                        CS[ellipsoidal,2],
                        AXIS["latitude",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],
                        AXIS["longitude",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],
                        ID["EPSG",4267]]],
                TARGETCRS[
                    GEOGCRS["WGS 84",
                        DATUM["World Geodetic System 1984",
                            ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],
                        CS[ellipsoidal,2],
                        AXIS["latitude",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],
                        AXIS["longitude",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],
                        ID["EPSG",4326]]],
                ABRIDGEDTRANSFORMATION["NAD27 to WGS 84",
                    METHOD["Geocentric translations (geog2D domain)",ID["EPSG",9603]],
                    PARAMETER["X-axis translation",-8,LENGTHUNIT["metre",1]],
                    PARAMETER["Y-axis translation",160,LENGTHUNIT["metre",1]],
                    PARAMETER["Z-axis translation",176,LENGTHUNIT["metre",1]]]]
        "#;
    let broot = parse_wkt_typed(boundcrs).unwrap();
    assert_eq!(broot.keyword, "BOUNDCRS");
    assert_eq!(
        DeclaredCrs::from_wkt_node(&broot).unwrap(),
        DeclaredCrs::default()
    );
    validate_wkt_against_epsg(boundcrs, 4267, &CrsModel::from_epsg(4267).unwrap()).unwrap();
}

#[test]
fn wkt2_utm_scale_in_parts_per_million() {
    let wkt = r#"PROJCRS["WGS 84 / UTM zone 31N",BASEGEOGCRS["WGS 84",ID["EPSG",4326]],
            CONVERSION["UTM zone 31N",METHOD["Transverse Mercator"],
            PARAMETER["Scale factor at natural origin",999600,SCALEUNIT["parts per million",1E-6]]],
            CS[Cartesian,2],LENGTHUNIT["metre",1],ID["EPSG",32631]]"#;
    let (utm, code) = CrsModel::from_wkt_with_authority(wkt).unwrap();
    assert_eq!(code, Some(32631));
    let (x, y) = utm.from_lonlat_deg_raw(3.0, 45.0);
    assert!((x - 500_000.0).abs() < 0.001 && (y - 4_982_950.400).abs() < 0.001);
    assert!(CrsModel::from_wkt(&wkt.replace("1E-6", "1E-5")).is_err());
}

#[test]
fn wkt2_angleunit_override_on_conversion_parameter() {
    // 10 grads = 9 degrees
    let grad_rad = std::f64::consts::PI / 200.0;
    let wkt = format!(
        r#"
            PROJECTEDCRS["UTM 32N grad param",
                BASEGEOGCRS["WGS 84",ID["EPSG",4326]],
                CONVERSION["UTM 32N",
                    METHOD["Transverse Mercator"],
                    PARAMETER["Longitude of natural origin",10,ANGLEUNIT["grad",{grad_rad}]]],
                CS[Cartesian,2,LENGTHUNIT["metre",1]]]
            "#
    );
    let root = parse_wkt_typed(&wkt).unwrap();
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_close(p.projection().unwrap().lon0_deg, 9.0, 1e-9);
    assert_close(p.projection().unwrap().linear_unit_m, 1.0, 1e-12);
    validate_wkt_against_epsg(&wkt, 32632, &CrsModel::from_epsg(32632).unwrap()).unwrap();
}

// -----------------------------------------------------------------------
// 4. Edge cases, malformed inputs, case-insensitivity, extra nodes, NaN
// -----------------------------------------------------------------------

#[test]
fn parse_wkt_rejects_empty_whitespace_unbalanced_and_malformed_inputs() {
    for bad in [
        "",
        "   \t\r\n  ",
        "GEOGCS",
        "GEOGCS[",
        r#"GEOGCS["WGS 84""#,
        r#"GEOGCS["WGS 84"]]"#,
        r#"GEOGCS["WGS 84")"#,
        r#"GEOGCS("WGS 84"]"#,
        r#"GEOGCS["unterminated]"#,
        r#"GEOGCS["unterminated escape\"#,
        r#"GEOGCS["WGS 84",]"#,
        r#"GEOGCS["A" "B"]"#,
        r#"GEOGCS["WGS 84"] trailing"#,
        r#"GEOGCS["A"] GEOGCS["B"]"#,
        r#"PROJCS["X", GEOGCS["Y"]"#,
        r#"UNKNOWN_CRS["X"]"#,
        r#"UNIT["metre",1]"#,
        r#"DATUM["WGS_1984"]"#,
        r#"GEOGCS[12.3[4]]"#,
        r#"GEOGCS[foo"bar"]"#,
    ] {
        assert!(
            parse_wkt_typed(bad).is_err(),
            "expected parse_wkt to reject malformed input: {bad:?}"
        );
    }

    // Excessive nesting (> MAX_WKT_DEPTH) is rejected cleanly without overflowing the stack
    let mut deep = String::new();
    for _ in 0..=MAX_WKT_DEPTH + 2 {
        deep.push_str("PROJCS[");
    }
    deep.push_str("\"x\"");
    for _ in 0..=MAX_WKT_DEPTH + 2 {
        deep.push(']');
    }
    assert!(parse_wkt_typed(&deep).is_err());
}

#[test]
fn parse_wkt_handles_case_insensitivity_parens_escapes_and_extra_nodes() {
    // Mixed-case keywords, legacy parentheses syntax, escaped quotes ("" and \"),
    // non-ASCII UTF-8 text, and extra WKT2 REMARK / EXTENSION nodes.
    let wkt = r#"
            projcs ( "WGS 84 ""UTM"" \"32N\" — Zürich" ,
                geogcs ( "WGS 84",
                    datum ( "WGS_1984",
                        spheroid ( "WGS 84", 6378137, 298.257223563 ),
                        authority ( "epsg", "6326" ) ),
                    primem ( "Greenwich", 0 ),
                    unit ( "degree", 0.0174532925199433 ) ),
                projection ( "transverse_mercator" ),
                parameter ( "CENTRAL_MERIDIAN", 9 ),
                parameter ( "Scale_Factor", 0.9996 ),
                parameter ( "False_Easting", 500000 ),
                parameter ( "False_Northing", 0 ),
                unit ( "metre", 1 ),
                remark ( "nested comment / metadata note" ),
                extension ( "custom_tag", 42, nested_extra ( "ignored" ) ),
                id ( "epsg", 32632 ) )
        "#;
    let root = parse_wkt_typed(wkt).unwrap();
    assert_eq!(root.top_level_epsg_code(), Some(32632));
    assert_eq!(root.first_str(), Some("WGS 84 \"UTM\" \"32N\" — Zürich"));
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_eq!(p.is_geographic(), Some(false));
    assert_close(p.projection().unwrap().lon0_deg, 9.0, 1e-12);
    assert_close(p.projection().unwrap().k0, 0.9996, 1e-12);
    assert_close(p.projection().unwrap().false_easting_m, 500_000.0, 1e-9);
    assert_close(p.projection().unwrap().linear_unit_m, 1.0, 1e-12);
    validate_wkt_against_epsg(wkt, 32632, &CrsModel::from_epsg(32632).unwrap()).unwrap();

    // Empty argument list is syntactically valid for a recognized root keyword
    let empty_args = parse_wkt_typed("GEOGCS[]").unwrap();
    assert_eq!(empty_args.first_str(), None);
    assert_eq!(empty_args.top_level_epsg_code(), None);
}

#[test]
fn non_numeric_and_non_finite_parameter_values_are_ignored() {
    let wkt = r#"
            PROJCS["Weird params",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",
                        SPHEROID["WGS 84",NaN,inf],
                        TOWGS84[NaN,0,0,0,0,0,0]],
                    PRIMEM["Greenwich",not_a_number],
                    UNIT["degree"]],
                PROJECTION["Transverse_Mercator"],
                PARAMETER["central_meridian",NaN],
                PARAMETER["latitude_of_origin",Infinity],
                PARAMETER["scale_factor",-inf],
                PARAMETER["standard_parallel_1","quoted_not_atom"],
                PARAMETER["false_easting",abc],
                PARAMETER["false_northing"],
                PARAMETER[123, 456],
                UNIT["metre"]]
        "#;
    // Non-finite *unit* factors are rejected at parse time (#1).
    assert!(parse_wkt_typed(&wkt.replace(r#"UNIT["metre"]"#, r#"UNIT["metre",NaN]"#)).is_err());
    assert!(parse_wkt_typed(&wkt.replace(r#"UNIT["degree"]"#, r#"UNIT["degree",NaN]"#)).is_err());
    let root = parse_wkt_typed(wkt).unwrap();
    let p = DeclaredCrs::from_wkt_node(&root).unwrap();
    assert_eq!(p.datum.ellipsoid, None);
    assert_eq!(p.datum.towgs84.map(|t| (t[0], t[1], t[2])), None);
    assert_eq!(p.datum.prime_meridian_deg, None);
    assert_eq!(p.projection().unwrap().lon0_deg, None);
    assert_eq!(p.projection().unwrap().lat0_deg, None);
    assert_eq!(p.projection().unwrap().k0, None);
    assert_eq!(p.projection().unwrap().std_parallel_1_deg, None);
    assert_eq!(p.projection().unwrap().false_easting_m, None);
    assert_eq!(p.projection().unwrap().false_northing_m, None);
    assert_eq!(p.projection().unwrap().linear_unit_m, None);
}

#[test]
fn unknown_projection_method_and_kind_and_datum_mismatches_are_rejected() {
    let m32632 = CrsModel::from_epsg(32632).unwrap();
    let m4326 = CrsModel::from_epsg(4326).unwrap();

    // Unknown projection method fails validation against a known projected EPSG
    let unknown_proj = r#"
            PROJCS["Custom",
                PROJECTION["Van_der_Grinten_I"],
                UNIT["metre",1]]
        "#;
    let err = validate_wkt_against_epsg(unknown_proj, 32632, &m32632).unwrap_err();
    assert!(err.contains("projection method"), "{err}");

    // Geographic WKT against projected EPSG
    let geo_wkt = r#"GEOGCS["WGS 84"]"#;
    let err = validate_wkt_against_epsg(geo_wkt, 32632, &m32632).unwrap_err();
    assert!(err.contains("geographic CRS"), "{err}");

    // Projected WKT against geographic EPSG
    let proj_wkt = r#"PROJCS["WGS 84 / UTM zone 32N"]"#;
    let err = validate_wkt_against_epsg(proj_wkt, 4326, &m4326).unwrap_err();
    assert!(err.contains("projected CRS"), "{err}");

    // Contradicting base geographic CRS EPSG (ED50 4230 on WGS84 UTM 32632)
    let bad_base = r#"
            PROJCS["UTM 32N",
                GEOGCS["ED50",AUTHORITY["EPSG","4230"]],
                PROJECTION["Transverse_Mercator"],
                UNIT["metre",1]]
        "#;
    let err = validate_wkt_against_epsg(bad_base, 32632, &m32632).unwrap_err();
    assert!(err.contains("ED50") || err.contains("4230"), "{err}");

    // Contradicting datum EPSG on a shifted CRS (OSGB36 datum 6277 on NAD27 4267)
    let m4267 = CrsModel::from_epsg(4267).unwrap();
    let mut declared = DeclaredCrs {
        kind: DeclaredKind::Geographic,
        ..DeclaredCrs::default()
    };
    declared.datum.epsg = Some(6277);
    let err = declared
        .validate_against_with(&m4267, &ValidateOptions::new().with_epsg(4267))
        .unwrap_err();
    assert!(matches!(
        err.kind(),
        MismatchKind::DatumEpsg { code: 6277, .. }
    ));
    assert_eq!(err.target_epsg(), Some(4267));
    let err = err.to_string();
    assert!(err.contains("6277") && err.contains("NAD27"), "{err}");
}

#[test]
fn top_level_epsg_code_filters_inner_components_and_picks_last_valid_epsg() {
    // Inner-only component codes (6326, 7030, 8901, 9001, 9002, 9102, 9122) are ignored
    // by top_level_epsg_code, while epsg_code returns them.
    for inner in [6326_u16, 7030, 8901, 9001, 9002, 9102, 9122] {
        let wkt = format!(r#"GEOGCS["X",AUTHORITY["EPSG","{inner}"]]"#);
        let node = parse_wkt_typed(&wkt).unwrap();
        assert_eq!(node.epsg_code(), Some(inner));
        assert_eq!(node.top_level_epsg_code(), None);
    }

    // EPSG:9003 is both US survey foot (unit) and IGS97 (Geographic 2D CRS): rejected on a
    // bare UNIT fragment, accepted on a top-level CRS node.
    let unit_9003 = r#"UNIT["US survey foot",0.3048006096012192,AUTHORITY["EPSG","9003"]]"#;
    assert!(parse_wkt_typed(unit_9003).is_err());
    assert_eq!(extract_epsg(unit_9003), None);

    let igs97 = parse_wkt_typed(r#"GEOGCS["IGS97",AUTHORITY["EPSG","9003"]]"#).unwrap();
    assert_eq!(igs97.top_level_epsg_code(), Some(9003));

    // S-JTSK/05 (5228, datum 1052) and S-JTSK [JTSK03] (8351, datum 1201) validate against
    // their S-JTSK datum family in WKT1/WKT2.
    #[cfg(feature = "epsg-extended")]
    for (code, datum_name, datum_epsg) in [
        (
            5228_u32,
            "System_of_the_Unified_Trigonometrical_Cadastral_Network_05",
            1052_u32,
        ),
        (
            8351_u32,
            "System_of_the_Unified_Trigonometrical_Cadastral_Network_JTSK03",
            1201_u32,
        ),
    ] {
        let wkt = format!(
            r#"GEOGCS["S-JTSK",DATUM["{datum_name}",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","{datum_epsg}"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","{code}"]]"#
        );
        assert_eq!(extract_epsg(&wkt), Some(code));
        assert_eq!(
            CrsModel::from_wkt_with_authority(&wkt).unwrap().1,
            Some(code)
        );
    }

    // Non-EPSG authorities and zero/invalid codes are skipped; last valid EPSG wins
    let wkt = r#"
            PROJCS["X",
                AUTHORITY["ESRI","102100"],
                AUTHORITY["EPSG","0"],
                AUTHORITY["EPSG","abc"],
                ID["EPSG",32632],
                AUTHORITY["OGC","CRS84"],
                AUTHORITY["EPSG","3857"]]
        "#;
    let node = parse_wkt_typed(wkt).unwrap();
    assert_eq!(node.top_level_epsg_code(), Some(3857));
}

#[test]
fn helper_functions_normalize_angular_diff_and_classifications() {
    assert_eq!(
        normalize_label("  NAD_83 / UTM-zone  32N! "),
        "nad 83 utm zone 32n"
    );
    assert_eq!(normalize_label("---"), "");

    // Angular difference wraps across ±180°
    assert!((angular_diff_deg(179.0, -179.0) - 2.0).abs() < 1e-12);
    assert!((angular_diff_deg(-180.0, 180.0) - 0.0).abs() < 1e-12);
    assert!((angular_diff_deg(360.0, 0.0) - 0.0).abs() < 1e-12);
    assert!((angular_diff_deg(-10.0, 10.0) - 20.0).abs() < 1e-12);

    // Datum name classification precedence (specific vintages before generic)
    assert_eq!(
        classify_datum_name("European_Datum_1950_1977"),
        Some(DatumClass::OtherNonWgs84 {
            label: "ED50(1977)".into(),
            epsg: Some(6154),
        })
    );
    assert_eq!(
        classify_datum_name("European Datum 1950"),
        Some(DatumClass::OtherNonWgs84 {
            label: "ED50".into(),
            epsg: Some(6230),
        })
    );
    assert_eq!(
        classify_datum_name("Pulkovo 1942(58)"),
        Some(DatumClass::OtherNonWgs84 {
            label: "Pulkovo 1942(58)".into(),
            epsg: Some(6179),
        })
    );
    assert_eq!(
        classify_datum_name("North_American_Datum_1927"),
        Some(DatumClass::Known(ExpectedDatum::Nad27))
    );
    assert_eq!(
        classify_datum_name("WGS_1984"),
        Some(DatumClass::Known(ExpectedDatum::Wgs84Like))
    );
    assert_eq!(classify_datum_name("Unrecognized Custom Datum"), None);

    // Projection method classification
    assert_eq!(
        classify_projection_method("Popular Visualisation Pseudo Mercator"),
        Some(ExpectedMethod::PseudoMercator)
    );
    assert_eq!(
        classify_projection_method("tmerc"),
        Some(ExpectedMethod::TransverseMercator)
    );
    assert_eq!(
        classify_projection_method("Mercator (variant A)"),
        Some(ExpectedMethod::Mercator)
    );
    assert_eq!(
        classify_projection_method("Lambert Conic Conformal (2SP)"),
        Some(ExpectedMethod::LambertConformalConic)
    );
    assert_eq!(
        classify_projection_method("Albers Equal Area"),
        Some(ExpectedMethod::Albers)
    );
    assert_eq!(
        classify_projection_method("Polar_Stereographic"),
        Some(ExpectedMethod::PolarStereographic)
    );
    assert_eq!(
        classify_projection_method("Oblique_Stereographic"),
        Some(ExpectedMethod::ObliqueStereographic)
    );
    assert_eq!(
        classify_projection_method("Lambert Azimuthal Equal Area"),
        Some(ExpectedMethod::Laea)
    );
    assert_eq!(
        classify_projection_method("Sinusoidal"),
        Some(ExpectedMethod::Sinusoidal)
    );
    assert_eq!(
        classify_projection_method("Plate_Carree"),
        Some(ExpectedMethod::Equirectangular)
    );
    assert_eq!(
        classify_projection_method("Equidistant_Cylindrical"),
        Some(ExpectedMethod::Equirectangular)
    );
    assert_eq!(
        classify_projection_method("Laborde_Madagascar"),
        Some(ExpectedMethod::HotineObliqueMercator)
    );
    assert_eq!(
        classify_projection_method("Swiss_Oblique_Cylindrical"),
        Some(ExpectedMethod::SwissObliqueMercator)
    );
    assert_eq!(
        classify_projection_method("Krovak"),
        Some(ExpectedMethod::Krovak)
    );
    assert_eq!(
        classify_projection_method("Geostationary_Satellite"),
        Some(ExpectedMethod::Geostationary)
    );
    assert_eq!(
        classify_projection_method("Mollweide"),
        Some(ExpectedMethod::Mollweide)
    );
    assert_eq!(classify_projection_method("Robinson"), None);
}

#[test]
fn validate_wkt_against_model_with_explicit_sphere_ellipsoid() {
    let gfs_sphere_wkt = concat!(
        r#"GEOGCRS["unknown",DATUM["unknown","#,
        r#"ELLIPSOID["unknown",6371229,0,LENGTHUNIT["metre",1]]],"#,
        r#"CS[ellipsoidal,2],AXIS["lon",east,ORDER[1]],AXIS["lat",north,ORDER[2]]]"#,
    );
    let clarke_wkt = concat!(
        r#"GEOGCRS["unknown",DATUM["unknown","#,
        r#"ELLIPSOID["Clarke 1866",6378206.4,294.978698213898,LENGTHUNIT["metre",1]]],"#,
        r#"CS[ellipsoidal,2],AXIS["lon",east,ORDER[1]],AXIS["lat",north,ORDER[2]]]"#,
    );

    // Matching explicit sphere ellipsoid succeeds
    validate_wkt_against_model_with_ellipsoid(
        gfs_sphere_wkt,
        &CrsModel::WGS84,
        Some(Ellipsoid::sphere(6_371_229.0)),
    )
    .expect("matching explicit sphere ellipsoid should succeed");

    // Explicit WGS84 rejects sphere WKT
    let err = validate_wkt_against_model_with_ellipsoid(
        gfs_sphere_wkt,
        &CrsModel::WGS84,
        Some(Ellipsoid::WGS84),
    )
    .unwrap_err();
    assert!(err.contains("ellipsoid"), "{err}");

    // Explicit sphere rejects Clarke 1866 WKT
    let err = validate_wkt_against_model_with_ellipsoid(
        clarke_wkt,
        &CrsModel::WGS84,
        Some(Ellipsoid::sphere(6_371_229.0)),
    )
    .unwrap_err();
    assert!(err.contains("ellipsoid"), "{err}");

    // Omitted ellipsoid on Geographic accepts Earth sphere, rejects Clarke 1866
    validate_wkt_against_model_with_ellipsoid(gfs_sphere_wkt, &CrsModel::WGS84, None)
        .expect("Earth sphere should be accepted when ellipsoid is omitted on Geographic");
    let err =
        validate_wkt_against_model_with_ellipsoid(clarke_wkt, &CrsModel::WGS84, None).unwrap_err();
    assert!(err.contains("ellipsoid"), "{err}");

    // Explicit EPSG:4326 validation STILL rejects sphere WKT
    let epsg_err = validate_wkt_against_epsg(gfs_sphere_wkt, 4326, &CrsModel::WGS84).unwrap_err();
    assert!(epsg_err.contains("ellipsoid"), "{epsg_err}");
}

// -----------------------------------------------------------------------
// Regression (#1): nonpositive / nonfinite unit factors, parser budgets
// -----------------------------------------------------------------------

const UTM32N_WKT: &str = r#"PROJCS["WGS 84 / UTM zone 32N",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",9],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","32632"]]"#;

const MOLLWEIDE_NO_AUTH_WKT: &str = r#"PROJCS["World_Mollweide",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Mollweide"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",0.0],UNIT["Meter",1.0]]"#;

const BAD_UNIT_FACTORS: &[&str] = &[
    "0", "0.0", "-0", "-1", "-0.3048", "NaN", "nan", "inf", "-inf", "Infinity", "1e999", "abc",
];

#[test]
fn from_wkt_rejects_nonpositive_and_nonfinite_linear_unit_on_epsg_path() {
    assert!(CrsModel::from_wkt(UTM32N_WKT).is_ok());
    for bad in BAD_UNIT_FACTORS {
        let wkt = UTM32N_WKT.replace(r#"UNIT["metre",1,"#, &format!(r#"UNIT["x",{bad},"#));
        assert!(
            CrsModel::from_wkt(&wkt).is_err(),
            "UNIT factor {bad} must be rejected"
        );
        assert!(crate::wkt::extract_epsg(&wkt).is_none(), "{bad}");
        let model = CrsModel::from_epsg(32632).unwrap();
        assert!(validate_wkt_against_epsg(&wkt, 32632, &model).is_err());
        assert!(validate_wkt_against_model(&wkt, &model).is_err());
    }
}

#[test]
fn from_wkt_rejects_bad_angular_unit_factor() {
    for bad in BAD_UNIT_FACTORS {
        let wkt = UTM32N_WKT.replace(
            r#"UNIT["degree",0.0174532925199433]"#,
            &format!(r#"UNIT["degree",{bad}]"#),
        );
        assert!(CrsModel::from_wkt(&wkt).is_err(), "angular {bad}");
    }
}

#[test]
fn from_wkt_rejects_bad_unit_on_authority_free_path() {
    assert!(CrsModel::from_wkt(MOLLWEIDE_NO_AUTH_WKT).is_ok());
    for bad in BAD_UNIT_FACTORS {
        let wkt = MOLLWEIDE_NO_AUTH_WKT
            .replace(r#"UNIT["Meter",1.0]"#, &format!(r#"UNIT["Meter",{bad}]"#));
        assert!(CrsModel::from_wkt(&wkt).is_err(), "Mollweide unit {bad}");
    }
}

#[test]
fn from_wkt_rejects_bad_wkt2_lengthunit() {
    let wkt2 = r#"PROJCRS["x",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]]],CONVERSION["UTM zone 32N",METHOD["Transverse Mercator"]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",32632]]"#;
    assert!(CrsModel::from_wkt(wkt2).is_ok());
    for bad in ["0", "-1", "NaN", "inf"] {
        let w = wkt2.replace(
            r#"ORDER[1],LENGTHUNIT["metre",1]"#,
            &format!(r#"ORDER[1],LENGTHUNIT["metre",{bad}]"#),
        );
        assert!(CrsModel::from_wkt(&w).is_err(), "LENGTHUNIT {bad}");
    }
}

#[test]
fn validate_crs_params_rejects_nonpositive_or_nonfinite_linear_unit() {
    let model = CrsModel::from_epsg(32632).unwrap();
    let projected = |unit: f64| DeclaredCrs {
        kind: DeclaredKind::Projected(DeclaredProjection {
            linear_unit_m: Some(unit),
            ..DeclaredProjection::default()
        }),
        ..DeclaredCrs::default()
    };
    let opts = ValidateOptions::new().with_epsg(32632);
    for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let err = projected(bad)
            .validate_against_with(&model, &opts)
            .unwrap_err();
        assert!(matches!(err.kind(), MismatchKind::InvalidLinearUnit { .. }));
        assert!(
            err.to_string().contains("invalid linear unit"),
            "{bad}: {err}"
        );
        assert!(projected(bad).validate_against(&model).is_err());
    }
    projected(1.0).validate_against_with(&model, &opts).unwrap();
}

fn limit_of(wkt: &str) -> Option<WktLimit> {
    match parse_wkt_typed(wkt) {
        Err(WktParseError::Limit(l)) => Some(l),
        _ => None,
    }
}

#[test]
fn parse_wkt_rejects_multi_megabyte_input_fast() {
    let mut big = String::from(r#"GEOGCS["#);
    big.push('"');
    big.push_str(&"a".repeat(4 * 1024 * 1024));
    big.push_str("\"]");
    let t = std::time::Instant::now();
    assert_eq!(limit_of(&big), Some(WktLimit::Bytes));
    assert!(matches!(
        CrsModel::from_wkt_with_authority(&big),
        Err(crate::CrsError::WktLimitExceeded {
            limit: WktLimit::Bytes
        })
    ));
    assert!(crate::wkt::extract_epsg(&big).is_none());
    assert!(t.elapsed() < std::time::Duration::from_millis(500));

    // Exactly at the limit is not rejected for size (it is syntactically fine but unknown root).
    let mut at_limit = String::from("GEOGCS[\"");
    at_limit.push_str(&"a".repeat(MAX_WKT_BYTES - at_limit.len() - 2));
    at_limit.push_str("\"]");
    assert_eq!(at_limit.len(), MAX_WKT_BYTES);
    assert!(parse_wkt_typed(&at_limit).is_ok());
}

#[test]
fn parse_wkt_rejects_too_many_siblings_in_one_node() {
    let mut wide = String::from("GEOGCS[\"x\"");
    for _ in 0..MAX_WKT_NODE_ARGS {
        wide.push_str(",1");
    }
    wide.push(']');
    assert_eq!(limit_of(&wide), Some(WktLimit::NodeArgs));
    assert!(matches!(
        CrsModel::from_wkt_with_authority(&wide),
        Err(crate::CrsError::WktLimitExceeded {
            limit: WktLimit::NodeArgs
        })
    ));

    // One below the per-node cap still parses.
    let mut ok = String::from("GEOGCS[\"x\"");
    for _ in 0..MAX_WKT_NODE_ARGS - 2 {
        ok.push_str(",1");
    }
    ok.push(']');
    assert!(parse_wkt_typed(&ok).is_ok());
}

#[test]
fn parse_wkt_rejects_too_many_total_items_with_bounded_width_and_depth() {
    // 64-deep chain where every level has many siblings: each node stays under the per-node
    // cap, but the total item budget is exceeded well before the byte budget.
    let per_level = MAX_WKT_NODE_ARGS / 2;
    let mut s = String::new();
    for _ in 0..MAX_WKT_DEPTH {
        s.push_str("GEOGCS[");
        for _ in 0..per_level {
            s.push_str("1,");
        }
    }
    s.push('1');
    for _ in 0..MAX_WKT_DEPTH {
        s.push(']');
    }
    assert!(s.len() <= MAX_WKT_BYTES, "{}", s.len());
    let t = std::time::Instant::now();
    assert_eq!(limit_of(&s), Some(WktLimit::Items));
    assert!(t.elapsed() < std::time::Duration::from_millis(500));
}

#[test]
fn parse_wkt_depth_limit_is_typed() {
    let mut deep = String::new();
    for _ in 0..=MAX_WKT_DEPTH + 2 {
        deep.push_str("PROJCS[");
    }
    deep.push_str("\"x\"");
    for _ in 0..=MAX_WKT_DEPTH + 2 {
        deep.push(']');
    }
    assert_eq!(limit_of(&deep), Some(WktLimit::Depth));
    let err = CrsModel::from_wkt(&deep).unwrap_err();
    assert_eq!(
        err,
        CrsError::WktLimitExceeded {
            limit: WktLimit::Depth
        }
    );
}

#[test]
fn from_wkt_error_does_not_echo_huge_input() {
    let mut s = String::from("PROJCS[\"");
    s.push_str(&"b".repeat(100_000));
    s.push_str("\",UNIT[\"m\",0]]");
    match CrsModel::from_wkt_with_authority(&s) {
        Err(crate::CrsError::Invalid { input, .. }) => {
            assert!(input.chars().count() <= 257, "{}", input.len());
        }
        other => panic!("expected InvalidCrsString, got {other:?}"),
    }
}

#[test]
fn quoted_or_nested_unit_factor_is_not_silently_dropped() {
    let m32632 = CrsModel::from_epsg(32632).unwrap();
    let base = r#"PROJCS["WGS 84 / UTM zone 32N",
            GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],
            PROJECTION["Transverse_Mercator"],
            PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",9],
            PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],
            PARAMETER["false_northing",0],
            UNIT["metre",1],AUTHORITY["EPSG","32632"]]"#;
    validate_wkt_against_epsg(base, 32632, &m32632).unwrap();

    // Quoted factor must still be compared against the EPSG unit (foot != metre).
    let quoted = base.replace(r#"UNIT["metre",1]"#, r#"UNIT["foot","0.3048"]"#);
    let err = validate_wkt_against_epsg(&quoted, 32632, &m32632).unwrap_err();
    assert!(err.contains("linear unit"), "{err}");

    // A nested node in the factor position is rejected outright.
    let nested = base.replace(r#"UNIT["metre",1]"#, r#"UNIT["foot",ID["EPSG",9002]]"#);
    let err = validate_wkt_against_epsg(&nested, 32632, &m32632).unwrap_err();
    assert!(err.contains("conversion factor"), "{err}");
}

#[test]
fn extract_params_propagates_malformed_proj4_extension() {
    let wkt = r#"PROJCS["x",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
        PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Geostationary_Satellite"],
        UNIT["metre",1],EXTENSION["PROJ4","+proj=geos +sweep=q +h=35785831"]]"#;
    let root = parse_wkt_typed(wkt).unwrap();
    let err = DeclaredCrs::from_wkt_node(&root).unwrap_err().to_string();
    assert!(err.contains("sweep"), "{err}");
    assert!(validate_wkt_against_model_with_ellipsoid(wkt, &CrsModel::WGS84, None).is_err());
}

#[test]
fn single_standard_parallel_validated_for_cea_polar_ts_and_merc2sp() {
    // 1. Cylindrical Equal Area (EPSG:6933, expected lat_ts = 30.0°)
    let m6933 = CrsModel::from_epsg(6933).unwrap();
    let cea_wkt1 = |sp1: f64| {
        format!(
            r#"PROJCS["WGS 84 / NSIDC EASE-Grid 2.0 Global",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Cylindrical_Equal_Area"],
                PARAMETER["standard_parallel_1",{sp1}],
                PARAMETER["central_meridian",0],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","6933"]]"#
        )
    };
    validate_wkt_against_epsg(&cea_wkt1(30.0), 6933, &m6933).unwrap();
    // CEA scale is symmetric about the equator: -30° is equivalent to +30°.
    validate_wkt_against_epsg(&cea_wkt1(-30.0), 6933, &m6933).unwrap();
    let err = validate_wkt_against_epsg(&cea_wkt1(60.0), 6933, &m6933).unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");

    // Bare "standard_parallel" alias
    let cea_bare_sp = cea_wkt1(60.0).replace("standard_parallel_1", "standard_parallel");
    let err = validate_wkt_against_epsg(&cea_bare_sp, 6933, &m6933).unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");

    // WKT2 alias: "Latitude of 1st standard parallel" and "Latitude of standard parallel"
    let cea_wkt2 = |param_name: &str, sp: f64| {
        format!(
            r#"PROJCRS["WGS 84 / NSIDC EASE-Grid 2.0 Global",
                BASEGEOGCRS["WGS 84",
                    DATUM["World Geodetic System 1984",
                        ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]]],
                CONVERSION["US NSIDC EASE-Grid 2.0 Global",
                    METHOD["Lambert Cylindrical Equal Area",ID["EPSG",9835]],
                    PARAMETER["{param_name}",{sp},ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["Longitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["False easting",0,LENGTHUNIT["metre",1]],
                    PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],
                CS[Cartesian,2],
                AXIS["easting (X)",east,LENGTHUNIT["metre",1]],
                AXIS["northing (Y)",north,LENGTHUNIT["metre",1]],
                ID["EPSG",6933]]"#
        )
    };
    validate_wkt_against_epsg(
        &cea_wkt2("Latitude of 1st standard parallel", 30.0),
        6933,
        &m6933,
    )
    .unwrap();
    validate_wkt_against_epsg(
        &cea_wkt2("Latitude of standard parallel", 30.0),
        6933,
        &m6933,
    )
    .unwrap();
    let err = validate_wkt_against_epsg(
        &cea_wkt2("Latitude of standard parallel", 60.0),
        6933,
        &m6933,
    )
    .unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");

    // PROJJSON for EPSG:6933
    #[cfg(feature = "projjson")]
    {
        let cea_projjson = |sp: f64| {
            format!(
                r#"{{
                    "type": "ProjectedCRS",
                    "name": "WGS 84 / NSIDC EASE-Grid 2.0 Global",
                    "base_crs": {{
                        "name": "WGS 84",
                        "datum": {{
                            "type": "GeodeticReferenceFrame",
                            "name": "World Geodetic System 1984",
                            "ellipsoid": {{"name": "WGS 84", "semi_major_axis": 6378137, "inverse_flattening": 298.257223563}}
                        }}
                    }},
                    "conversion": {{
                        "name": "US NSIDC EASE-Grid 2.0 Global",
                        "method": {{"name": "Lambert Cylindrical Equal Area", "id": {{"authority": "EPSG", "code": 9835}}}},
                        "parameters": [
                            {{"name": "Latitude of 1st standard parallel", "value": {sp}, "unit": "degree"}},
                            {{"name": "Longitude of natural origin", "value": 0, "unit": "degree"}},
                            {{"name": "False easting", "value": 0, "unit": "metre"}},
                            {{"name": "False northing", "value": 0, "unit": "metre"}}
                        ]
                    }},
                    "coordinate_system": {{
                        "subtype": "Cartesian",
                        "axis": [
                            {{"name": "Easting", "abbreviation": "X", "direction": "east", "unit": "metre"}},
                            {{"name": "Northing", "abbreviation": "Y", "direction": "north", "unit": "metre"}}
                        ]
                    }},
                    "id": {{"authority": "EPSG", "code": 6933}}
                }}"#
            )
        };
        let opts6933 = ValidateOptions::default().with_epsg(6933);
        let ok_json: serde_json::Value = serde_json::from_str(&cea_projjson(30.0)).unwrap();
        DeclaredCrs::from_projjson(&ok_json)
            .unwrap()
            .validate_against_with(&m6933, &opts6933)
            .unwrap();
        let bad_json: serde_json::Value = serde_json::from_str(&cea_projjson(60.0)).unwrap();
        let err = DeclaredCrs::from_projjson(&bad_json)
            .unwrap()
            .validate_against_with(&m6933, &opts6933)
            .unwrap_err();
        assert!(err.to_string().contains("standard parallel"), "{err}");
    }

    // 2. Polar Stereographic variant B (EPSG:3413, expected lat_ts = 70.0°)
    let m3413 = CrsModel::from_epsg(3413).unwrap();
    let polar_wkt2 = |sp: f64| {
        format!(
            r#"PROJCRS["WGS 84 / NSIDC Sea Ice Polar Stereographic North",
                BASEGEOGCRS["WGS 84",
                    DATUM["World Geodetic System 1984",
                        ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]]],
                CONVERSION["US NSIDC Sea Ice polar stereographic north",
                    METHOD["Polar Stereographic (variant B)",ID["EPSG",9829]],
                    PARAMETER["Latitude of standard parallel",{sp},ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["Longitude of origin",-45,ANGLEUNIT["degree",0.0174532925199433]],
                    PARAMETER["False easting",0,LENGTHUNIT["metre",1]],
                    PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],
                CS[Cartesian,2],
                AXIS["easting (X)",south,MERIDIAN[90],LENGTHUNIT["metre",1]],
                AXIS["northing (Y)",south,MERIDIAN[180],LENGTHUNIT["metre",1]],
                ID["EPSG",3413]]"#
        )
    };
    validate_wkt_against_epsg(&polar_wkt2(70.0), 3413, &m3413).unwrap();
    let err = validate_wkt_against_epsg(&polar_wkt2(75.0), 3413, &m3413).unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");
    let err = validate_wkt_against_epsg(&polar_wkt2(-70.0), 3413, &m3413).unwrap_err();
    assert!(err.contains("standard parallel"), "{err}");

    // WKT1 PolarTs carrying lat_ts in latitude_of_origin accepts 70° and 90°, but rejects 75°.
    let polar_wkt1 = |lat0: f64| {
        format!(
            r#"PROJCS["WGS 84 / NSIDC Sea Ice Polar Stereographic North",
                GEOGCS["WGS 84",
                    DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                    PRIMEM["Greenwich",0],
                    UNIT["degree",0.0174532925199433]],
                PROJECTION["Polar_Stereographic"],
                PARAMETER["latitude_of_origin",{lat0}],
                PARAMETER["central_meridian",-45],
                PARAMETER["false_easting",0],
                PARAMETER["false_northing",0],
                UNIT["metre",1],
                AUTHORITY["EPSG","3413"]]"#
        )
    };
    validate_wkt_against_epsg(&polar_wkt1(70.0), 3413, &m3413).unwrap();
    validate_wkt_against_epsg(&polar_wkt1(90.0), 3413, &m3413).unwrap();
    let err = validate_wkt_against_epsg(&polar_wkt1(75.0), 3413, &m3413).unwrap_err();
    assert!(err.contains("latitude of origin"), "{err}");

    // PROJJSON for EPSG:3413
    #[cfg(feature = "projjson")]
    {
        let polar_projjson = |sp: f64| {
            format!(
                r#"{{
                    "type": "ProjectedCRS",
                    "name": "WGS 84 / NSIDC Sea Ice Polar Stereographic North",
                    "base_crs": {{
                        "name": "WGS 84",
                        "datum": {{
                            "type": "GeodeticReferenceFrame",
                            "name": "World Geodetic System 1984",
                            "ellipsoid": {{"name": "WGS 84", "semi_major_axis": 6378137, "inverse_flattening": 298.257223563}}
                        }}
                    }},
                    "conversion": {{
                        "name": "US NSIDC Sea Ice polar stereographic north",
                        "method": {{"name": "Polar Stereographic (variant B)", "id": {{"authority": "EPSG", "code": 9829}}}},
                        "parameters": [
                            {{"name": "Latitude of standard parallel", "value": {sp}, "unit": "degree"}},
                            {{"name": "Longitude of origin", "value": -45, "unit": "degree"}},
                            {{"name": "False easting", "value": 0, "unit": "metre"}},
                            {{"name": "False northing", "value": 0, "unit": "metre"}}
                        ]
                    }},
                    "id": {{"authority": "EPSG", "code": 3413}}
                }}"#
            )
        };
        let opts3413 = ValidateOptions::default().with_epsg(3413);
        let ok_json: serde_json::Value = serde_json::from_str(&polar_projjson(70.0)).unwrap();
        DeclaredCrs::from_projjson(&ok_json)
            .unwrap()
            .validate_against_with(&m3413, &opts3413)
            .unwrap();
        let bad_json: serde_json::Value = serde_json::from_str(&polar_projjson(75.0)).unwrap();
        let err = DeclaredCrs::from_projjson(&bad_json)
            .unwrap()
            .validate_against_with(&m3413, &opts3413)
            .unwrap_err();
        assert!(err.to_string().contains("standard parallel"), "{err}");
    }

    // 3. Mercator (variant B / 2SP) (EPSG:3994, expected lat_ts = -41.0°)
    #[cfg(feature = "epsg-extended")]
    {
        let m3994 = CrsModel::from_epsg(3994).unwrap();
        let merc_wkt1 = |sp1: f64| {
            format!(
                r#"PROJCS["WGS 84 / Mercator 41",
                    GEOGCS["WGS 84",
                        DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],
                        PRIMEM["Greenwich",0],
                        UNIT["degree",0.0174532925199433]],
                    PROJECTION["Mercator_2SP"],
                    PARAMETER["standard_parallel_1",{sp1}],
                    PARAMETER["central_meridian",100],
                    PARAMETER["false_easting",0],
                    PARAMETER["false_northing",0],
                    UNIT["metre",1],
                    AUTHORITY["EPSG","3994"]]"#
            )
        };
        validate_wkt_against_epsg(&merc_wkt1(-41.0), 3994, &m3994).unwrap();
        // Merc2sp scale is symmetric about the equator: +41° is equivalent to -41°.
        validate_wkt_against_epsg(&merc_wkt1(41.0), 3994, &m3994).unwrap();
        let err = validate_wkt_against_epsg(&merc_wkt1(-20.0), 3994, &m3994).unwrap_err();
        assert!(err.contains("standard parallel"), "{err}");

        #[cfg(feature = "projjson")]
        {
            let merc_projjson = |sp: f64| {
                format!(
                    r#"{{
                        "type": "ProjectedCRS",
                        "name": "WGS 84 / Mercator 41",
                        "base_crs": {{
                            "name": "WGS 84",
                            "datum": {{
                                "type": "GeodeticReferenceFrame",
                                "name": "World Geodetic System 1984",
                                "ellipsoid": {{"name": "WGS 84", "semi_major_axis": 6378137, "inverse_flattening": 298.257223563}}
                            }}
                        }},
                        "conversion": {{
                            "name": "Mercator 41",
                            "method": {{"name": "Mercator (variant B)", "id": {{"authority": "EPSG", "code": 9805}}}},
                            "parameters": [
                                {{"name": "Latitude of 1st standard parallel", "value": {sp}, "unit": "degree"}},
                                {{"name": "Longitude of natural origin", "value": 100, "unit": "degree"}},
                                {{"name": "False easting", "value": 0, "unit": "metre"}},
                                {{"name": "False northing", "value": 0, "unit": "metre"}}
                            ]
                        }},
                        "id": {{"authority": "EPSG", "code": 3994}}
                    }}"#
                )
            };
            let opts3994 = ValidateOptions::default().with_epsg(3994);
            let ok_json: serde_json::Value = serde_json::from_str(&merc_projjson(-41.0)).unwrap();
            DeclaredCrs::from_projjson(&ok_json)
                .unwrap()
                .validate_against_with(&m3994, &opts3994)
                .unwrap();
            let sym_json: serde_json::Value = serde_json::from_str(&merc_projjson(41.0)).unwrap();
            DeclaredCrs::from_projjson(&sym_json)
                .unwrap()
                .validate_against_with(&m3994, &opts3994)
                .unwrap();
            let bad_json: serde_json::Value = serde_json::from_str(&merc_projjson(-20.0)).unwrap();
            let err = DeclaredCrs::from_projjson(&bad_json)
                .unwrap()
                .validate_against_with(&m3994, &opts3994)
                .unwrap_err();
            assert!(err.to_string().contains("standard parallel"), "{err}");
        }
    }
}

#[test]
fn hom_wkt_validation_uses_projection_centre_lonc_not_derived_lon0() {
    let model = CrsModel::from_epsg(3168).unwrap();
    let wkt = r#"PROJCS["Kertau (RSO) / RSO Malaya (m)",GEOGCS["Kertau (RSO)",DATUM["Kertau_RSO",SPHEROID["Everest 1830 (RSO 1969)",6377295.664,300.8017]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Hotine_Oblique_Mercator"],PARAMETER["latitude_of_center",4],PARAMETER["longitude_of_center",102.25],PARAMETER["azimuth",323.0257905],PARAMETER["rectified_grid_angle",323.130102361111],PARAMETER["scale_factor",0.99984],PARAMETER["false_easting",804670.24],PARAMETER["false_northing",0],UNIT["metre",1],AUTHORITY["EPSG","3168"]]"#;
    assert_eq!(extract_epsg(wkt), Some(3168));
    assert_eq!(
        CrsModel::from_wkt_with_authority(wkt).unwrap(),
        (model.clone(), Some(3168))
    );

    let wrong = wkt.replace("102.25", "105.23644288274969");
    let err = DeclaredCrs::from_wkt(&wrong)
        .unwrap()
        .validate_against(&model)
        .unwrap_err();
    assert!(matches!(err.kind(), MismatchKind::CentralMeridian { .. }));
}

#[test]
fn krovak_wkt_validates_origin_scale_and_false_origins() {
    let model = CrsModel::from_epsg(5514).unwrap();
    let wkt = r#"PROJCRS["S-JTSK / Krovak East North",BASEGEOGCRS["S-JTSK",DATUM["System of the Unified Trigonometrical Cadastral Network",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4156]],CONVERSION["Krovak East North (Greenwich)",METHOD["Krovak (North Orientated)",ID["EPSG",1041]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",24.8333333333333,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",5514]]"#;
    let declared = DeclaredCrs::from_wkt(wkt).unwrap();
    assert_eq!(declared.projection().unwrap().k0, Some(0.9999));
    assert_eq!(
        CrsModel::from_wkt_with_authority(wkt).unwrap(),
        (model.clone(), Some(5514))
    );

    let bad_k0 = wkt.replace("0.9999", "0.5");
    let err = DeclaredCrs::from_wkt(&bad_k0)
        .unwrap()
        .validate_against(&model)
        .unwrap_err();
    assert!(matches!(err.kind(), MismatchKind::ScaleFactor { .. }));

    let bad_lon0 = wkt.replace("24.8333333333333", "0.0");
    let err = DeclaredCrs::from_wkt(&bad_lon0)
        .unwrap()
        .validate_against(&model)
        .unwrap_err();
    assert!(matches!(err.kind(), MismatchKind::CentralMeridian { .. }));
}

#[test]
fn wkt1_paris_primem_in_grad_geogcs_preserves_degree_longitude() {
    // GDAL/ESRI WKT1 emits Paris as 2.33722917 degrees even when GEOGCS uses grad.
    let gdal_wkt1 = r#"GEOGCS["Tananarive (Paris)",DATUM["Tananarive_1925_Paris",SPHEROID["International 1924",6378388,297]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4810"]]"#;
    let pm = DeclaredCrs::from_wkt(gdal_wkt1)
        .unwrap()
        .datum
        .prime_meridian_deg
        .unwrap();
    assert!((pm - 2.337_229_17).abs() < 1e-6, "got {pm}");

    // Strict OGC 01-009 grad value (2.5969213 grad) still scales to 2.33722917°.
    let ogc_wkt1 = gdal_wkt1.replace("2.33722917", "2.5969213");
    let pm_ogc = DeclaredCrs::from_wkt(&ogc_wkt1)
        .unwrap()
        .datum
        .prime_meridian_deg
        .unwrap();
    assert!((pm_ogc - 2.337_229_17).abs() < 1e-6, "got {pm_ogc}");

    // Arbitrary Paris longitude is not silently rewritten.
    let tampered = gdal_wkt1.replace("2.33722917", "90.0");
    let pm_tampered = DeclaredCrs::from_wkt(&tampered)
        .unwrap()
        .datum
        .prime_meridian_deg
        .unwrap();
    assert!((pm_tampered - 81.0).abs() < 1e-6, "got {pm_tampered}");
}

#[test]
fn unsupported_and_geocentric_wkt_roots_are_rejected_before_epsg_resolution() {
    // Non-horizontal WKT1/WKT2 roots carrying a valid horizontal EPSG code must be rejected.
    for wkt in [
        r#"VERTCRS["Example",ID["EPSG",4326]]"#,
        r#"VERTICALCRS["Example",ID["EPSG",4326]]"#,
        r#"VERT_CS["Example",AUTHORITY["EPSG","4326"]]"#,
        r#"GEOCCS["WGS 84 (geocentric)",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],AUTHORITY["EPSG","4326"]]"#,
        r#"COMPOUNDCRS["Example",ID["EPSG",4326]]"#,
        r#"COMPD_CS["Example",AUTHORITY["EPSG","4326"]]"#,
        r#"ENGCRS["Example",ID["EPSG",4326]]"#,
        r#"LOCAL_CS["Example",AUTHORITY["EPSG","4326"]]"#,
        r#"BOUNDCRS[SOURCECRS[GEOGCRS["WGS 84",ID["EPSG",4326]]],TARGETCRS[GEOGCRS["WGS 84",ID["EPSG",4326]]],ID["EPSG",4326]]"#,
    ] {
        let err = CrsModel::from_wkt(wkt).unwrap_err();
        assert!(
            matches!(err, crate::CrsError::Invalid { .. }),
            "expected Invalid for {wkt}, got {err:?}"
        );
        assert_eq!(
            crate::wkt::extract_epsg(wkt),
            None,
            "extract_epsg must reject horizontal EPSG on non-horizontal root: {wkt}"
        );
    }

    // GEODCRS / GEODETICCRS with Cartesian, spherical, or malformed CS are not horizontal geographic.
    for wkt in [
        r#"GEODCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[Cartesian,3],ID["EPSG",4326]]"#,
        r#"GEODCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[Cartesian,3],ID["EPSG",32632]]"#,
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[Cartesian,3],ID["EPSG",4326]]"#,
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[spherical,3],ID["EPSG",4326]]"#,
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal],ID["EPSG",4326]]"#,
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal,0],ID["EPSG",4326]]"#,
    ] {
        let declared = DeclaredCrs::from_wkt(wkt).unwrap();
        assert_eq!(declared.kind, DeclaredKind::Unknown, "{wkt}");
        let err = CrsModel::from_wkt(wkt).unwrap_err();
        assert!(
            matches!(err, crate::CrsError::Invalid { .. }),
            "expected Invalid for geocentric/malformed {wkt}, got {err:?}"
        );
        assert_eq!(
            crate::wkt::extract_epsg(wkt),
            None,
            "extract_epsg must reject geocentric/malformed {wkt}"
        );
    }

    // Ellipsoidal GEODETICCRS and GEODCRS are classified as Geographic and validated normally.
    for wkt in [
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal,2],ID["EPSG",4326]]"#,
        r#"GEODCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal,2],ID["EPSG",4326]]"#,
        r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],ID["EPSG",4326]]"#,
    ] {
        let declared = DeclaredCrs::from_wkt(wkt).unwrap();
        assert_eq!(declared.kind, DeclaredKind::Geographic, "{wkt}");
        let (model, code) = CrsModel::from_wkt_with_authority(wkt).unwrap();
        assert_eq!(code, Some(4326));
        assert!(model.is_geographic());
    }

    // Ellipsoidal GEODETICCRS carrying a projected EPSG code must fail kind validation.
    let mismatch_geod = r#"GEODETICCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]],CS[ellipsoidal,2],ID["EPSG",32632]]"#;
    let err = CrsModel::from_wkt(mismatch_geod).unwrap_err();
    assert!(
        matches!(err, crate::CrsError::Mismatch(_)),
        "expected Mismatch for GEODETICCRS with projected EPSG, got {err:?}"
    );
}

#[test]
fn validate_against_infers_model_epsg_for_non_greenwich_pm_and_shifted_datums() {
    let wkt_2065 = r#"PROJCRS["S-JTSK (Ferro) / Krovak",BASEGEOGCRS["S-JTSK (Ferro)",DATUM["System of the Unified Trigonometrical Cadastral Network (Ferro)",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Ferro",-17.6666666666667,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4818]],CONVERSION["Krovak",METHOD["Krovak",ID["EPSG",9819]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Longitude of origin",42.5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1]],PARAMETER["False easting",0,LENGTHUNIT["metre",1]],PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],CS[Cartesian,2],AXIS["southing",south,LENGTHUNIT["metre",1]],AXIS["westing",west,LENGTHUNIT["metre",1]],ID["EPSG",2065]]"#;
    let declared_2065 = DeclaredCrs::from_wkt(wkt_2065).unwrap();
    let model_2065 = CrsModel::from_epsg(2065).unwrap();
    declared_2065.validate_against(&model_2065).unwrap();

    // Explicit Greenwich opts.epsg(5513) still rejects Ferro prime meridian.
    assert!(
        declared_2065
            .validate_against_with(&model_2065, &ValidateOptions::new().with_epsg(5513))
            .is_err()
    );

    // Tananarive (Paris) EPSG:29702 also validates without manual opts.epsg.
    let wkt_29702 = r#"PROJCRS["Tananarive (Paris) / Laborde Grid approximation",BASEGEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4810]],CONVERSION["Laborde Grid approximation",METHOD["Hotine Oblique Mercator (variant B)",ID["EPSG",9815]],PARAMETER["Latitude of projection centre",-21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Longitude of projection centre",49,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Azimuth at projection centre",21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Angle from Rectified to Skew Grid",21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Scale factor at projection centre",0.9995,SCALEUNIT["unity",1]],PARAMETER["Easting at projection centre",400000,LENGTHUNIT["metre",1]],PARAMETER["Northing at projection centre",800000,LENGTHUNIT["metre",1]]],CS[Cartesian,2],AXIS["easting",east,LENGTHUNIT["metre",1]],AXIS["northing",north,LENGTHUNIT["metre",1]],ID["EPSG",29702]]"#;
    let declared_29702 = DeclaredCrs::from_wkt(wkt_29702).unwrap();
    let model_29702 = CrsModel::from_epsg(29702).unwrap();
    declared_29702.validate_against(&model_29702).unwrap();
}

#[test]
fn validate_rejects_mutated_params_on_special_and_eqc_projections() {
    // 1. Hardcoded EPSG:27700 (Transverse Mercator, lat0 = 49°): mutated lat0 must fail.
    let bng_bad_lat0 = r#"PROJCRS["OSGB36 / British National Grid",BASEGEOGCRS["OSGB36",DATUM["OSGB 1936",ELLIPSOID["Airy 1830",6377563.396,299.3249646,LENGTHUNIT["metre",1]]],CS[ellipsoidal,2]],CONVERSION["British National Grid",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",54,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Longitude of natural origin",-2,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Scale factor at natural origin",0.9996012717,SCALEUNIT["unity",1]],PARAMETER["False easting",400000,LENGTHUNIT["metre",1]],PARAMETER["False northing",-100000,LENGTHUNIT["metre",1]]],CS[Cartesian,2],ID["EPSG",27700]]"#;
    assert!(matches!(
        CrsModel::from_wkt_with_authority(bng_bad_lat0),
        Err(crate::CrsError::Mismatch(_))
    ));

    // 2. Hardcoded EPSG:5514 (Krovak): mutated false easting, lat0, k0, and pseudo std parallel must fail.
    let krovak_bad_fe = r#"PROJCRS["S-JTSK / Krovak East North",BASEGEOGCRS["S-JTSK",DATUM["System of the Unified Trigonometrical Cadastral Network",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],CS[ellipsoidal,2]],CONVERSION["Krovak East North",METHOD["Krovak (North Orientated)"],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Longitude of origin",24.8333333333333,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1]],PARAMETER["False easting",500,LENGTHUNIT["metre",1]],PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],CS[Cartesian,2],ID["EPSG",5514]]"#;
    assert!(matches!(
        CrsModel::from_wkt_with_authority(krovak_bad_fe),
        Err(crate::CrsError::Mismatch(_))
    ));

    // 3. Table-driven EPSG:4087 (Equidistant Cylindrical, lat_ts = 0°): mutated lat_ts must fail.
    #[cfg(feature = "epsg-extended")]
    {
        let eqc_bad_lat_ts = r#"PROJCRS["WGS 84 / World Equidistant Cylindrical",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563,LENGTHUNIT["metre",1]]],CS[ellipsoidal,2]],CONVERSION["World Equidistant Cylindrical",METHOD["Equidistant Cylindrical"],PARAMETER["Latitude of 1st standard parallel",5,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433]],PARAMETER["False easting",0,LENGTHUNIT["metre",1]],PARAMETER["False northing",0,LENGTHUNIT["metre",1]]],CS[Cartesian,2],ID["EPSG",4087]]"#;
        assert!(matches!(
            CrsModel::from_wkt_with_authority(eqc_bad_lat_ts),
            Err(crate::CrsError::Mismatch(_))
        ));
    }
}

#[test]
fn non_greenwich_epsg_validates_expected_prime_meridian() {
    let valid_2065 = r#"PROJCS["S-JTSK (Ferro) / Krovak",GEOGCS["S-JTSK (Ferro)",DATUM["System_Jednotne_Trigonometricke_Site_Katastralni_Ferro",SPHEROID["Bessel 1841",6377397.155,299.1528128]],PRIMEM["Ferro",-17.6666666666667],UNIT["degree",0.0174532925199433]],PROJECTION["Krovak"],UNIT["metre",1],AUTHORITY["EPSG","2065"]]"#;
    assert!(CrsModel::from_wkt(valid_2065).is_ok());

    // Tampered Ferro PM on 2065 and 5221 (including Greenwich 0°).
    for (code, bad_pm) in [(2065, "90"), (2065, "0"), (5221, "45"), (5221, "0")] {
        let tampered = valid_2065
            .replace("-17.6666666666667", bad_pm)
            .replace("2065", &code.to_string());
        let err = CrsModel::from_wkt(&tampered).unwrap_err();
        assert!(
            matches!(err, crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::PrimeMeridian { .. })),
            "EPSG:{code} with PM={bad_pm} must fail with PrimeMeridian mismatch, got {err:?}"
        );
    }

    // Tampered Paris PM on 29702 must fail while authentic Paris PM (2.5969213 grad) passes.
    let valid_29702 = r#"PROJCRS["Tananarive (Paris) / Laborde Grid approximation",BASEGEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4810]],CONVERSION["Laborde Grid approximation",METHOD["Hotine Oblique Mercator (variant B)",ID["EPSG",9815]],PARAMETER["Latitude of projection centre",-21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Longitude of projection centre",49,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Azimuth at projection centre",21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Angle from Rectified to Skew Grid",21,ANGLEUNIT["grad",0.0157079632679489]],PARAMETER["Scale factor at projection centre",0.9995,SCALEUNIT["unity",1]],PARAMETER["Easting at projection centre",400000,LENGTHUNIT["metre",1]],PARAMETER["Northing at projection centre",800000,LENGTHUNIT["metre",1]]],CS[Cartesian,2],AXIS["easting",east,LENGTHUNIT["metre",1]],AXIS["northing",north,LENGTHUNIT["metre",1]],ID["EPSG",29702]]"#;
    assert!(CrsModel::from_wkt(valid_29702).is_ok());
    for bad_pm in ["90", "0"] {
        let tampered = valid_29702.replace("2.5969213", bad_pm);
        let err = CrsModel::from_wkt(&tampered).unwrap_err();
        assert!(
            matches!(err, crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::PrimeMeridian { .. })),
            "EPSG:29702 with PM={bad_pm} must fail with PrimeMeridian mismatch, got {err:?}"
        );
    }
}

#[test]
fn hotine_oblique_mercator_validates_all_parameters_and_preserves_variants() {
    let base_3168 = r#"PROJCS["Kertau (RSO) / RSO Malaya (m)",GEOGCS["Kertau (RSO)",DATUM["Kertau_RSO",SPHEROID["Everest 1830 (RSO 1969)",6377295.664,300.8017]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],PROJECTION["Hotine_Oblique_Mercator"],PARAMETER["latitude_of_center",4],PARAMETER["longitude_of_center",102.25],PARAMETER["azimuth",323.0257905],PARAMETER["rectified_grid_angle",323.130102361111],PARAMETER["scale_factor",0.99984],PARAMETER["false_easting",804670.24],PARAMETER["false_northing",0],UNIT["metre",1],AUTHORITY["EPSG","3168"]]"#;
    assert!(CrsModel::from_wkt(base_3168).is_ok());

    // Equivalent mod-360° negative azimuth & rectified_grid_angle must still pass.
    let wrapped_3168 = base_3168
        .replace("323.0257905", "-36.9742095")
        .replace("323.130102361111", "-36.869897638889");
    assert!(CrsModel::from_wkt(&wrapped_3168).is_ok());

    // Each HOM parameter tampered individually must fail with its specific MismatchKind.
    let err_lat = CrsModel::from_wkt_with_authority(&base_3168.replace(
        r#"PARAMETER["latitude_of_center",4]"#,
        r#"PARAMETER["latitude_of_center",40]"#,
    ))
    .unwrap_err();
    assert!(matches!(
        err_lat,
        crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::LatitudeOfOrigin { .. })
    ));

    let err_k0 = CrsModel::from_wkt_with_authority(&base_3168.replace(
        r#"PARAMETER["scale_factor",0.99984]"#,
        r#"PARAMETER["scale_factor",0.5]"#,
    ))
    .unwrap_err();
    assert!(matches!(
        err_k0,
        crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::ScaleFactor { .. })
    ));

    let err_az = CrsModel::from_wkt_with_authority(&base_3168.replace(
        r#"PARAMETER["azimuth",323.0257905]"#,
        r#"PARAMETER["azimuth",90]"#,
    ))
    .unwrap_err();
    assert!(matches!(
        err_az,
        crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::Azimuth { .. })
    ));

    let err_rga = CrsModel::from_wkt_with_authority(&base_3168.replace(
        r#"PARAMETER["rectified_grid_angle",323.130102361111]"#,
        r#"PARAMETER["rectified_grid_angle",0]"#,
    ))
    .unwrap_err();
    assert!(matches!(
        err_rga,
        crate::CrsError::Mismatch(ref m) if matches!(m.kind(), MismatchKind::RectifiedGridAngle { .. })
    ));
}

#[test]
fn declared_crs_eq_ignores_hidden_angular_unit_ulp_noise() {
    let wkt_a = r#"GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]]"#;
    let wkt_b = r#"GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.01745329251994328],AUTHORITY["EPSG","4326"]]"#;
    let a = DeclaredCrs::from_wkt(wkt_a).unwrap();
    let b = DeclaredCrs::from_wkt(wkt_b).unwrap();
    assert_eq!(a, b);
}

#[test]
fn wkt_horizontal_axis_directions() {
    let projected = |method: &str, a: &str, b: &str| {
        let height = if method.starts_with("Geostationary") {
            r#",PARAMETER["Satellite Height",35785831]"#
        } else {
            ""
        };
        format!(
            r#"PROJCRS["unknown",BASEGEOGCRS["unknown",DATUM["Unknown based on WGS 84 ellipsoid",ELLIPSOID["WGS 84",6378137,298.257223563]]],
        CONVERSION["unknown",METHOD["{method}"]{height}],CS[Cartesian,2],
        AXIS["X",{a},ORDER[1],LENGTHUNIT["metre",1]],AXIS["Y",{b},ORDER[2],LENGTHUNIT["metre",1]]]"#
        )
    };
    for (a, b) in [("east", "north"), ("north", "east")] {
        let model = CrsModel::from_wkt(&projected("Mollweide", a, b)).unwrap();
        let (x, y) = model.projection().forward_deg(1.0, 2.0);
        assert!((x - 100185.08827080029).abs() < 1e-8 && (y - 247270.49102313418).abs() < 1e-8);
    }
    let reject = |wkt: &str| {
        let err = CrsModel::from_wkt(wkt).unwrap_err();
        assert!(err.to_string().contains("AXIS"), "{err}");
    };
    for (a, b) in [
        ("west", "south"),
        ("South", "WEST"),
        ("west", "north"),
        ("east", "south"),
    ] {
        reject(&projected("Mollweide", a, b));
    }
    reject(&projected(
        "Transverse Mercator (South Orientated)",
        "west",
        "south",
    ));
    let geos = "Geostationary Satellite (Sweep X)";
    assert!(CrsModel::from_wkt(&projected(geos, "east", "north")).is_ok());
    reject(&projected(geos, "west", "south"));
    reject(
        r#"PROJCS["World",PROJECTION["Mollweide"],AXIS["X",WEST],AXIS["Y",SOUTH],AUTHORITY["ESRI","54009"]]"#,
    );
    reject(r#"GEOGCRS["WGS 84",AXIS["Lon",west],AXIS["Lat",north],ID["EPSG",4326]]"#);
    for axis in ["wsu", "swu"] {
        let ext = format!(
            r#"PROJCS["World",PROJECTION["Mollweide"],EXTENSION["PROJ4","+proj=moll +axis={axis}"]]"#
        );
        assert!(
            CrsModel::from_wkt_with_authority(&ext)
                .unwrap_err()
                .to_string()
                .contains("+axis")
        );
        assert!(CrsModel::from_user_str(&format!("+proj=moll +ellps=WGS84 +axis={axis}")).is_err());
    }
}

#[test]
fn krovak_axes_must_match_the_authority() {
    let wkt = |code, a: &str, b: &str| {
        format!(r#"PROJCRS["Krovak",AXIS["X",{a}],AXIS["Y",{b}],ID["EPSG",{code}]]"#)
    };
    for (code, a, b) in [
        (5513, "south", "west"),
        (2065, "south", "west"),
        (5514, "east", "north"),
    ] {
        assert!(CrsModel::from_wkt(&wkt(code, a, b)).is_ok());
    }
    for (code, a, b) in [
        (5513, "west", "south"),
        (5513, "east", "north"),
        (5514, "south", "west"),
    ] {
        assert!(CrsModel::from_wkt(&wkt(code, a, b)).is_err());
    }
}

#[cfg(feature = "epsg-extended")]
#[test]
fn north_polar_laea_accepts_south_axes_with_meridians() {
    let wkt = r#"PROJCRS["WGS 84 / NSIDC EASE-Grid 2.0 North",
        BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]]],
        CONVERSION["US NSIDC EASE-Grid 2.0 North",METHOD["Lambert Azimuthal Equal Area"],
            PARAMETER["Latitude of natural origin",90],PARAMETER["Longitude of natural origin",0],
            PARAMETER["False easting",0],PARAMETER["False northing",0]],
        CS[Cartesian,2],
        AXIS["easting (X)",south,MERIDIAN[90,ANGLEUNIT["degree",0.0174532925199433]],ORDER[1],LENGTHUNIT["metre",1]],
        AXIS["northing (Y)",south,MERIDIAN[180,ANGLEUNIT["degree",0.0174532925199433]],ORDER[2],LENGTHUNIT["metre",1]],
        ID["EPSG",6931]]"#;
    CrsModel::from_wkt_with_authority(wkt).unwrap();
}

#[test]
fn idless_north_polar_stereographic_accepts_south_axes_with_meridians() {
    let wkt = r#"PROJCRS["unknown",
        BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["WGS 84",6378137,298.257223563]]],
        CONVERSION["unknown",METHOD["Polar Stereographic (variant B)"],
            PARAMETER["Latitude of standard parallel",70],PARAMETER["Longitude of origin",-45],
            PARAMETER["False easting",0],PARAMETER["False northing",0]],
        CS[Cartesian,2],
        AXIS["(E)",south,MERIDIAN[90,ANGLEUNIT["degree",0.0174532925199433]],ORDER[1],LENGTHUNIT["metre",1]],
        AXIS["(N)",south,MERIDIAN[180,ANGLEUNIT["degree",0.0174532925199433]],ORDER[2],LENGTHUNIT["metre",1]]]"#;
    assert_eq!(DeclaredCrs::from_wkt(wkt).unwrap().epsg, None);
}

#[test]
fn gdal_polar_wkt1_axes() {
    // GDAL 3.12.2 WKT1 exports share the same geographic CRS.
    let geog = r#"GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4326"]]"#;
    for (code, wkt) in [
        (
            3413,
            format!(
                r#"PROJCS["WGS 84 / NSIDC Sea Ice Polar Stereographic North",{geog},PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",70],PARAMETER["central_meridian",-45],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",SOUTH],AXIS["Northing",SOUTH],AUTHORITY["EPSG","3413"]]"#
            ),
        ),
        (
            32661,
            format!(
                r#"PROJCS["WGS 84 / UPS North (N,E)",{geog},PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",90],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.994],PARAMETER["false_easting",2000000],PARAMETER["false_northing",2000000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Northing",SOUTH],AXIS["Easting",SOUTH],AUTHORITY["EPSG","32661"]]"#
            ),
        ),
        (
            5041,
            format!(
                r#"PROJCS["WGS 84 / UPS North (E,N)",{geog},PROJECTION["Polar_Stereographic"],PARAMETER["latitude_of_origin",90],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.994],PARAMETER["false_easting",2000000],PARAMETER["false_northing",2000000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",SOUTH],AXIS["Northing",SOUTH],AUTHORITY["EPSG","5041"]]"#
            ),
        ),
        (
            6931,
            format!(
                r#"PROJCS["WGS 84 / NSIDC EASE-Grid 2.0 North",{geog},PROJECTION["Lambert_Azimuthal_Equal_Area"],PARAMETER["latitude_of_center",90],PARAMETER["longitude_of_center",0],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",SOUTH],AXIS["Northing",SOUTH],AUTHORITY["EPSG","6931"]]"#
            ),
        ),
        (
            6932,
            format!(
                r#"PROJCS["WGS 84 / NSIDC EASE-Grid 2.0 South",{geog},PROJECTION["Lambert_Azimuthal_Equal_Area"],PARAMETER["latitude_of_center",-90],PARAMETER["longitude_of_center",0],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",NORTH],AXIS["Northing",NORTH],AUTHORITY["EPSG","6932"]]"#
            ),
        ),
    ] {
        let (_, authority) = CrsModel::from_wkt_with_authority(&wkt).unwrap();
        assert_eq!(authority, Some(code));
        let xy = wkt.replace("Easting", "X").replace("Northing", "Y");
        CrsModel::from_wkt_with_authority(&xy).unwrap();
        let idless = xy.replace(&format!(r#",AUTHORITY["EPSG","{code}"]"#), "");
        DeclaredCrs::from_wkt(&idless).unwrap();
    }
}

#[test]
fn wkt1_rejects_inverted_axes_outside_polar_pair() {
    for code in [32631, 5514, 3035] {
        let wkt = format!(
            r#"PROJCS["inverted",AXIS["X",SOUTH],AXIS["Y",WEST],AUTHORITY["EPSG","{code}"]]"#
        );
        let err = CrsModel::from_wkt(&wkt).unwrap_err();
        assert!(
            err.to_string()
                .contains("unsupported AXIS direction 'SOUTH'"),
            "{err}"
        );
    }

    for (method, lat, second) in [
        ("Transverse_Mercator", 0, "WEST"),
        ("Krovak", 49, "WEST"),
        ("Lambert_Azimuthal_Equal_Area", 52, "SOUTH"),
        ("Polar_Stereographic", 70, "EAST"),
    ] {
        let wkt = format!(
            r#"PROJCS["custom",PROJECTION["{method}"],PARAMETER["latitude_of_origin",{lat}],UNIT["metre",1],AXIS["X",SOUTH],AXIS["Y",{second}]]"#
        );
        let err = DeclaredCrs::from_wkt(&wkt).unwrap_err();
        assert!(err.to_string().contains("unsupported AXIS"), "{err}");
    }
}
