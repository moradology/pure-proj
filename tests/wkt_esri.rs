//! WKT1_ESRI exports from pyproj 3.8.0 / PROJ 9.8.1.
#![cfg(feature = "epsg-extended")]

use pure_proj::CrsModel;
use pure_proj::wkt::{DeclaredCrs, DeclaredKind, MismatchKind};

fn wkt(code: u32) -> &'static str {
    match code {
        8395 => {
            r#"PROJCS["ETRS_1989_GK_CM_9E",GEOGCS["GCS_ETRS_1989",DATUM["D_ETRS_1989",SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Gauss_Kruger"],PARAMETER["False_Easting",500000.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",9.0],PARAMETER["Scale_Factor",1.0],PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]"#
        }
        3031 => {
            r#"PROJCS["WGS_1984_Antarctic_Polar_Stereographic",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Stereographic_South_Pole"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",-71.0],UNIT["Meter",1.0]]"#
        }
        5482 => {
            r#"PROJCS["RSRGD2000_RSPS2000",GEOGCS["GCS_RSRGD2000",DATUM["D_Ross_Sea_Region_Geodetic_Datum_2000",SPHEROID["GRS_1980",6378137.0,298.257222101]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Stereographic"],PARAMETER["False_Easting",5000000.0],PARAMETER["False_Northing",1000000.0],PARAMETER["Central_Meridian",180.0],PARAMETER["Scale_Factor",0.994],PARAMETER["Latitude_Of_Origin",-90.0],UNIT["Meter",1.0]]"#
        }
        3168 => {
            r#"PROJCS["Kertau_RSO_RSO_Malaya",GEOGCS["GCS_Kertau_RSO",DATUM["D_Kertau_RSO",SPHEROID["Everest_Modified_1969",6377295.664,300.8017]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Rectified_Skew_Orthomorphic_Natural_Origin"],PARAMETER["False_Easting",804670.24],PARAMETER["False_Northing",0.0],PARAMETER["Scale_Factor",0.99984],PARAMETER["Azimuth",-36.9742095],PARAMETER["Longitude_Of_Center",102.25],PARAMETER["Latitude_Of_Center",4.0],PARAMETER["XY_Plane_Rotation",-36.8698976388889],UNIT["Meter",1.0]]"#
        }
        3413 => {
            r#"PROJCS["WGS_1984_NSIDC_Sea_Ice_Polar_Stereographic_North",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Stereographic_North_Pole"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",-45.0],PARAMETER["Standard_Parallel_1",70.0],UNIT["Meter",1.0]]"#
        }
        28992 => {
            r#"PROJCS["RD_New",GEOGCS["GCS_Amersfoort",DATUM["D_Amersfoort",SPHEROID["Bessel_1841",6377397.155,299.1528128]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Double_Stereographic"],PARAMETER["False_Easting",155000.0],PARAMETER["False_Northing",463000.0],PARAMETER["Central_Meridian",5.38763888888889],PARAMETER["Scale_Factor",0.9999079],PARAMETER["Latitude_Of_Origin",52.1561605555556],UNIT["Meter",1.0]]"#
        }
        6933 => {
            r#"PROJCS["WGS_1984_EASE-Grid_2.0_Global",GEOGCS["GCS_WGS_1984",DATUM["D_WGS_1984",SPHEROID["WGS_1984",6378137.0,298.257223563]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Behrmann"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",30.0],UNIT["Meter",1.0]]"#
        }
        2175 => {
            r#"PROJCS["Pulkovo_1942_Adj_1958_Poland_Zone_V",GEOGCS["GCS_Pulkovo_1942_Adj_1958",DATUM["D_Pulkovo_1942_Adj_1958",SPHEROID["Krasovsky_1940",6378245.0,298.3]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Transverse_Mercator"],PARAMETER["False_Easting",237000.0],PARAMETER["False_Northing",-4700000.0],PARAMETER["Central_Meridian",18.9583333333333],PARAMETER["Scale_Factor",0.999983],PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]"#
        }
        2166 => {
            r#"PROJCS["Pulkovo_1942_Adj_1983_3_Degree_GK_Zone_3",GEOGCS["GCS_Pulkovo_1942_Adj_1983",DATUM["D_Pulkovo_1942_Adj_1983",SPHEROID["Krasovsky_1940",6378245.0,298.3]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Gauss_Kruger"],PARAMETER["False_Easting",3500000.0],PARAMETER["False_Northing",0.0],PARAMETER["Central_Meridian",9.0],PARAMETER["Scale_Factor",1.0],PARAMETER["Latitude_Of_Origin",0.0],UNIT["Meter",1.0]]"#
        }
        2057 => {
            r#"PROJCS["Rassadiran_Nakhl_e_Taqi",GEOGCS["GCS_Rassadiran",DATUM["D_Rassadiran",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Greenwich",0.0],UNIT["Degree",0.0174532925199433]],PROJECTION["Hotine_Oblique_Mercator_Azimuth_Center"],PARAMETER["False_Easting",658377.437],PARAMETER["False_Northing",3044969.194],PARAMETER["Scale_Factor",0.999895934],PARAMETER["Azimuth",0.571661194444444],PARAMETER["Longitude_Of_Center",52.6035391666667],PARAMETER["Latitude_Of_Center",27.5188288055556],UNIT["Meter",1.0]]"#
        }
        _ => unreachable!(),
    }
}

#[test]
fn esri_exports_validate() {
    for code in [8395, 3031, 5482, 3168, 3413, 28992, 6933, 2175, 2166, 2057] {
        let model = CrsModel::from_epsg(code).unwrap();
        let declaration = DeclaredCrs::from_wkt(wkt(code)).unwrap();
        declaration
            .validate_against(&model)
            .unwrap_or_else(|e| panic!("EPSG:{code}: {e}"));
    }
}

fn mismatch(code: u32, from: &str, to: &str) -> MismatchKind {
    let changed = wkt(code).replace(from, to);
    assert_ne!(changed, wkt(code));
    let model = CrsModel::from_epsg(code).unwrap();
    DeclaredCrs::from_wkt(&changed)
        .unwrap()
        .validate_against(&model)
        .unwrap_err()
        .kind()
        .clone()
}

#[test]
fn esri_method_constraints() {
    for (code, from, to) in [
        (3031, "Stereographic_South_Pole", "Stereographic_North_Pole"),
        (3413, "Stereographic_North_Pole", "Stereographic_South_Pole"),
        (8395, "Gauss_Kruger", "Stereographic_North_Pole"),
        (28992, "Double_Stereographic", "Stereographic"),
        (5482, "Stereographic", "Double_Stereographic"),
        (5482, "-90.0", "-45.0"),
        (
            2057,
            "Hotine_Oblique_Mercator_Azimuth_Center",
            "Rectified_Skew_Orthomorphic_Natural_Origin",
        ),
        (
            3168,
            "Rectified_Skew_Orthomorphic_Natural_Origin",
            "Hotine_Oblique_Mercator_Azimuth_Center",
        ),
        (6933, "Behrmann", "Gauss_Kruger"),
    ] {
        assert!(
            matches!(mismatch(code, from, to), MismatchKind::Method { .. }),
            "EPSG:{code}"
        );
    }
    assert!(matches!(
        mismatch(3168, "-36.8698976388889", "0.0"),
        MismatchKind::RectifiedGridAngle { .. }
    ));
}

#[test]
fn behrmann_default_and_explicit_parallel() {
    let implicit = wkt(6933).replace(r#"PARAMETER["Standard_Parallel_1",30.0],"#, "");
    assert_ne!(implicit, wkt(6933));
    let declaration = DeclaredCrs::from_wkt(&implicit).unwrap();
    declaration
        .validate_against(&CrsModel::from_epsg(6933).unwrap())
        .unwrap();
    let DeclaredKind::Projected(params) = declaration.kind else {
        panic!()
    };
    assert_eq!(params.std_parallel_1_deg, Some(30.0));
    assert!(matches!(
        mismatch(6933, "30.0", "40.0"),
        MismatchKind::StandardParallels { .. }
    ));
}

#[test]
fn pulkovo_adjustments_are_distinct() {
    for (code, datum, other) in [
        (2175, "D_Pulkovo_1942_Adj_1958", "D_Pulkovo_1942_Adj_1983"),
        (2166, "D_Pulkovo_1942_Adj_1983", "D_Pulkovo_1942_Adj_1958"),
    ] {
        for wrong in [other, "D_Pulkovo_1942"] {
            assert!(matches!(
                mismatch(code, datum, wrong),
                MismatchKind::Datum { .. }
            ));
        }
    }
}
