//! Differential oracle for WKT1/WKT2 `PRIMEM` angular unit interpretation against PROJ.
//!
//! Reference: PROJ 9.8.1 (`pyproj` 3.8.0).
//! Covers all 16 EPSG non-Greenwich grad-based CRSs (Paris meridian) across `WKT1_GDAL`,
//! `WKT1_ESRI`, and `WKT2_2019`, plus degree-based non-Greenwich controls (Ferro, Rome, Lisbon)
//! and synthetic OGC 01-009 / tampered-meridian edge cases.
//!
//! Regenerate/verify with:
//! `uv run --with pyproj==3.8.0 python3 -c "import pyproj; ..."`

use pure_proj::wkt::DeclaredCrs;

struct PrimemCase {
    epsg: u32,
    format: &'static str,
    expected_pm_deg: f64,
    wkt: &'static str,
}

const PROJ_CASES: &[PrimemCase] = &[
    PrimemCase {
        epsg: 4807,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]]"#,
    },
    PrimemCase {
        epsg: 4807,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]]"#,
    },
    PrimemCase {
        epsg: 4807,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],USAGE[SCOPE["Geodesy."],AREA["France - onshore - mainland and Corsica."],BBOX[41.31,-4.87,51.14,9.63]],ID["EPSG",4807]]"#,
    },
    PrimemCase {
        epsg: 4810,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["Tananarive (Paris)",DATUM["Tananarive_1925_Paris",SPHEROID["International 1924",6378388,297,AUTHORITY["EPSG","7022"]],AUTHORITY["EPSG","6810"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4810"]]"#,
    },
    PrimemCase {
        epsg: 4810,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["GCS_Tananarive_1925_Paris",DATUM["Tananarive_1925_(Paris)",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]]"#,
    },
    PrimemCase {
        epsg: 4810,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925 (Paris)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],USAGE[SCOPE["Geodesy."],AREA["Madagascar - onshore."],BBOX[-25.64,43.18,-11.89,50.56]],ID["EPSG",4810]]"#,
    },
    PrimemCase {
        epsg: 4811,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["Voirol 1875 (Paris)",DATUM["Voirol_1875_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6811"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4811"]]"#,
    },
    PrimemCase {
        epsg: 4811,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["GCS_Voirol_1875_Paris",DATUM["Voirol_1875_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]]"#,
    },
    PrimemCase {
        epsg: 4811,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCRS["Voirol 1875 (Paris)",DATUM["Voirol 1875 (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],USAGE[SCOPE["Geodesy."],AREA["Algeria - onshore north of 32°N."],BBOX[31.99,-2.95,37.14,9.09]],ID["EPSG",4811],REMARK["The appropriate usage of CRSs using the Voirol 1875 and 1879 datums is lost in antiquity. They differ by about 9 metres. Oil industry references to one could in reality be to either. All replaced by Nord Sahara 1959 (CRS code 4307)."]]"#,
    },
    PrimemCase {
        epsg: 4816,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["Carthage (Paris)",DATUM["Carthage_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6816"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4816"]]"#,
    },
    PrimemCase {
        epsg: 4816,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["GCS_Carthage_Paris",DATUM["Carthage_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]]"#,
    },
    PrimemCase {
        epsg: 4816,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCRS["Carthage (Paris)",DATUM["Carthage (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],USAGE[SCOPE["Geodesy."],AREA["Tunisia - onshore."],BBOX[30.23,7.49,37.4,11.59]],ID["EPSG",4816],REMARK["Replaced by Greenwich-based Carthage geogCRS."]]"#,
    },
    PrimemCase {
        epsg: 4821,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["Voirol 1879 (Paris)",DATUM["Voirol_1879_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6821"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4821"]]"#,
    },
    PrimemCase {
        epsg: 4821,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCS["GCS_Voirol_1879_Paris",DATUM["Voirol_1879_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]]"#,
    },
    PrimemCase {
        epsg: 4821,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"GEOGCRS["Voirol 1879 (Paris)",DATUM["Voirol 1879 (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["grad",0.0157079632679489]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["grad",0.0157079632679489]],USAGE[SCOPE["Geodesy."],AREA["Algeria - onshore north of 32°N."],BBOX[31.99,-2.95,37.14,9.09]],ID["EPSG",4821],REMARK["The appropriate usage of CRSs using the Voirol 1875 and 1879 datums is lost in antiquity. They differ by about 9 metres. Oil industry references to one could in reality be to either. All replaced by Nord Sahara 1959 (CRS code 4307)."]]"#,
    },
    PrimemCase {
        epsg: 22300,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Carthage (Paris) / Tunisia Mining Grid",GEOGCS["Carthage (Paris)",DATUM["Carthage_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6816"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4816"]],PROJECTION["Tunisia_Mining_Grid"],PARAMETER["latitude_of_origin",36.5964],PARAMETER["central_meridian",7.83445],PARAMETER["false_easting",270],PARAMETER["false_northing",360],UNIT["kilometre",1000,AUTHORITY["EPSG","9036"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","22300"]]"#,
    },
    PrimemCase {
        epsg: 22300,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Carthage_Paris_Tunisia_Mining_Grid",GEOGCS["GCS_Carthage_Paris",DATUM["Carthage_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Tunisia_Mining_Grid"],PARAMETER["Latitude of false origin",36.5964],PARAMETER["Longitude of false origin",7.83445],PARAMETER["Easting at false origin",270.0],PARAMETER["Northing at false origin",360.0],UNIT["kilometre",1000.0]]"#,
    },
    PrimemCase {
        epsg: 22300,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["Carthage (Paris) / Tunisia Mining Grid",BASEGEOGCRS["Carthage (Paris)",DATUM["Carthage (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4816]],CONVERSION["Tunisia Mining Grid",METHOD["Tunisia Mining Grid",ID["EPSG",9816]],PARAMETER["Latitude of false origin",36.5964,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8821]],PARAMETER["Longitude of false origin",7.83445,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8822]],PARAMETER["Easting at false origin",270,LENGTHUNIT["kilometre",1000],ID["EPSG",8826]],PARAMETER["Northing at false origin",360,LENGTHUNIT["kilometre",1000],ID["EPSG",8827]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["kilometre",1000]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["kilometre",1000]],USAGE[SCOPE["Minerals management (including oil and gas exploration and production)."],AREA["Tunisia - onshore."],BBOX[30.23,7.49,37.4,11.59]],ID["EPSG",22300]]"#,
    },
    PrimemCase {
        epsg: 27561,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert Nord France",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",55],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.999877341],PARAMETER["false_easting",600000],PARAMETER["false_northing",200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27561"]]"#,
    },
    PrimemCase {
        epsg: 27561,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Nord_France",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",55.0],PARAMETER["Scale_Factor",0.999877341],PARAMETER["Latitude_Of_Origin",55.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27561,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert Nord France",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert Nord France",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",55,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.999877341,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France mainland onshore north of 53.5 grads North (48°09'N)."],BBOX[48.14,-4.87,51.14,8.23]],ID["EPSG",27561]]"#,
    },
    PrimemCase {
        epsg: 27562,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert Centre France",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",52],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.99987742],PARAMETER["false_easting",600000],PARAMETER["false_northing",200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27562"]]"#,
    },
    PrimemCase {
        epsg: 27562,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Centre_France",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",52.0],PARAMETER["Scale_Factor",0.99987742],PARAMETER["Latitude_Of_Origin",52.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27562,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert Centre France",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert Centre France",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",52,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99987742,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France mainland onshore between 50.5 grads and 53.5 grads North (45°27'N to 48°09'N)."],BBOX[45.44,-4.8,48.15,7.63]],ID["EPSG",27562]]"#,
    },
    PrimemCase {
        epsg: 27563,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert Sud France",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",49],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.999877499],PARAMETER["false_easting",600000],PARAMETER["false_northing",200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27563"]]"#,
    },
    PrimemCase {
        epsg: 27563,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Sud_France",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",49.0],PARAMETER["Scale_Factor",0.999877499],PARAMETER["Latitude_Of_Origin",49.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27563,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert Sud France",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert Sud France",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",49,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.999877499,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France - mainland onshore south of 50.5 grads North (45°27'N)."],BBOX[42.33,-1.79,45.46,7.71]],ID["EPSG",27563]]"#,
    },
    PrimemCase {
        epsg: 27564,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert Corse",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",46.85],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.99994471],PARAMETER["false_easting",234.358],PARAMETER["false_northing",185861.369],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27564"]]"#,
    },
    PrimemCase {
        epsg: 27564,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Corse",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",234.358],PARAMETER["False_Northing",185861.369],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",46.85],PARAMETER["Scale_Factor",0.99994471],PARAMETER["Latitude_Of_Origin",46.85],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27564,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert Corse",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert Corse",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",46.85,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99994471,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",234.358,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",185861.369,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France - Corsica onshore."],BBOX[41.31,8.5,43.07,9.63]],ID["EPSG",27564]]"#,
    },
    PrimemCase {
        epsg: 27571,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert zone I",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",55],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.999877341],PARAMETER["false_easting",600000],PARAMETER["false_northing",1200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27571"]]"#,
    },
    PrimemCase {
        epsg: 27571,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Zone_I",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",1200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",55.0],PARAMETER["Scale_Factor",0.999877341],PARAMETER["Latitude_Of_Origin",55.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27571,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert zone I",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert zone I",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",55,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.999877341,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",1200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France mainland onshore north of 53.5 grads North (48°09'N)."],BBOX[48.14,-4.87,51.14,8.23]],ID["EPSG",27571]]"#,
    },
    PrimemCase {
        epsg: 27572,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert zone II",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",52],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.99987742],PARAMETER["false_easting",600000],PARAMETER["false_northing",2200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27572"]]"#,
    },
    PrimemCase {
        epsg: 27572,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Zone_II",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",2200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",52.0],PARAMETER["Scale_Factor",0.99987742],PARAMETER["Latitude_Of_Origin",52.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27572,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert zone II",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert zone II",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",52,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99987742,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",2200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France mainland onshore between 50.5 grads and 53.5 grads North (45°27'N to 48°09'N). Also used over all onshore mainland France."],BBOX[42.33,-4.87,51.14,8.23]],ID["EPSG",27572]]"#,
    },
    PrimemCase {
        epsg: 27573,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert zone III",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",49],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.999877499],PARAMETER["false_easting",600000],PARAMETER["false_northing",3200000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27573"]]"#,
    },
    PrimemCase {
        epsg: 27573,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Zone_III",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",600000.0],PARAMETER["False_Northing",3200000.0],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",49.0],PARAMETER["Scale_Factor",0.999877499],PARAMETER["Latitude_Of_Origin",49.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27573,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert zone III",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert zone III",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",49,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.999877499,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",600000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",3200000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France - mainland onshore south of 50.5 grads North (45°27'N)."],BBOX[42.33,-1.79,45.46,7.71]],ID["EPSG",27573]]"#,
    },
    PrimemCase {
        epsg: 27574,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF (Paris) / Lambert zone IV",GEOGCS["NTF (Paris)",DATUM["Nouvelle_Triangulation_Francaise_Paris",SPHEROID["Clarke 1880 (IGN)",6378249.2,293.466021293627,AUTHORITY["EPSG","7011"]],AUTHORITY["EPSG","6807"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4807"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",46.85],PARAMETER["central_meridian",0],PARAMETER["scale_factor",0.99994471],PARAMETER["false_easting",234.358],PARAMETER["false_northing",4185861.369],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","27574"]]"#,
    },
    PrimemCase {
        epsg: 27574,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["NTF_Paris_Lambert_Zone_IV",GEOGCS["GCS_NTF_Paris",DATUM["Nouvelle_Triangulation_Francaise_(Paris)",SPHEROID["Clarke_1880_IGN",6378249.2,293.466021293627]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Lambert_Conformal_Conic"],PARAMETER["False_Easting",234.358],PARAMETER["False_Northing",4185861.369],PARAMETER["Central_Meridian",0.0],PARAMETER["Standard_Parallel_1",46.85],PARAMETER["Scale_Factor",0.99994471],PARAMETER["Latitude_Of_Origin",46.85],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 27574,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["NTF (Paris) / Lambert zone IV",BASEGEOGCRS["NTF (Paris)",DATUM["Nouvelle Triangulation Francaise (Paris)",ELLIPSOID["Clarke 1880 (IGN)",6378249.2,293.466021293627,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4807]],CONVERSION["Lambert zone IV",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",46.85,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",0,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99994471,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",234.358,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",4185861.369,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["France - Corsica onshore."],BBOX[41.31,8.5,43.07,9.63]],ID["EPSG",27574]]"#,
    },
    PrimemCase {
        epsg: 29701,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Tananarive (Paris) / Laborde Grid",GEOGCS["Tananarive (Paris)",DATUM["Tananarive_1925_Paris",SPHEROID["International 1924",6378388,297,AUTHORITY["EPSG","7022"]],AUTHORITY["EPSG","6810"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4810"]],PROJECTION["Laborde_Oblique_Mercator"],PARAMETER["latitude_of_center",-21],PARAMETER["longitude_of_center",49],PARAMETER["azimuth",21],PARAMETER["scale_factor",0.9995],PARAMETER["false_easting",400000],PARAMETER["false_northing",800000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","29701"]]"#,
    },
    PrimemCase {
        epsg: 29701,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Tananarive_1925_Paris_Laborde_Grid",GEOGCS["GCS_Tananarive_1925_Paris",DATUM["Tananarive_1925_(Paris)",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Laborde_Oblique_Mercator"],PARAMETER["False_Easting",400000.0],PARAMETER["False_Northing",800000.0],PARAMETER["Scale_Factor",0.9995],PARAMETER["Azimuth",21.0],PARAMETER["Longitude_Of_Center",49.0],PARAMETER["Latitude_Of_Center",-21.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 29701,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["Tananarive (Paris) / Laborde Grid",BASEGEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925 (Paris)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4810]],CONVERSION["Laborde Grid",METHOD["Laborde Oblique Mercator",ID["EPSG",9813]],PARAMETER["Latitude of projection centre",-21,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8811]],PARAMETER["Longitude of projection centre",49,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8812]],PARAMETER["Azimuth at projection centre",21,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8813]],PARAMETER["Scale factor at projection centre",0.9995,SCALEUNIT["unity",1],ID["EPSG",8815]],PARAMETER["False easting",400000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",800000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["northing (X)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (Y)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Madagascar - onshore."],BBOX[-25.64,43.18,-11.89,50.56]],ID["EPSG",29701]]"#,
    },
    PrimemCase {
        epsg: 29702,
        format: "WKT1_GDAL",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Tananarive (Paris) / Laborde Grid approximation",GEOGCS["Tananarive (Paris)",DATUM["Tananarive_1925_Paris",SPHEROID["International 1924",6378388,297,AUTHORITY["EPSG","7022"]],AUTHORITY["EPSG","6810"]],PRIMEM["Paris",2.33722917,AUTHORITY["EPSG","8903"]],UNIT["grad",0.0157079632679489,AUTHORITY["EPSG","9105"]],AUTHORITY["EPSG","4810"]],PROJECTION["Hotine_Oblique_Mercator_Azimuth_Center"],PARAMETER["latitude_of_center",-21],PARAMETER["longitude_of_center",49],PARAMETER["azimuth",21],PARAMETER["rectified_grid_angle",21],PARAMETER["scale_factor",0.9995],PARAMETER["false_easting",400000],PARAMETER["false_northing",800000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","29702"]]"#,
    },
    PrimemCase {
        epsg: 29702,
        format: "WKT1_ESRI",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCS["Tananarive_Paris_Laborde_Grid_approximation",GEOGCS["GCS_Tananarive_1925_Paris",DATUM["Tananarive_1925_(Paris)",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Paris",2.33722917],UNIT["Grad",0.0157079632679489]],PROJECTION["Hotine_Oblique_Mercator_Azimuth_Center"],PARAMETER["False_Easting",400000.0],PARAMETER["False_Northing",800000.0],PARAMETER["Scale_Factor",0.9995],PARAMETER["Azimuth",21.0],PARAMETER["Longitude_Of_Center",49.0],PARAMETER["Latitude_Of_Center",-21.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 29702,
        format: "WKT2_2019",
        expected_pm_deg: 2.33722917,
        wkt: r#"PROJCRS["Tananarive (Paris) / Laborde Grid approximation",BASEGEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925 (Paris)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.5969213,ANGLEUNIT["grad",0.0157079632679489]],ID["EPSG",4810]],CONVERSION["Laborde Grid approximation",METHOD["Hotine Oblique Mercator (variant B)",ID["EPSG",9815]],PARAMETER["Latitude of projection centre",-21,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8811]],PARAMETER["Longitude of projection centre",49,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8812]],PARAMETER["Azimuth at projection centre",21,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8813]],PARAMETER["Angle from Rectified to Skew Grid",21,ANGLEUNIT["grad",0.0157079632679489],ID["EPSG",8814]],PARAMETER["Scale factor at projection centre",0.9995,SCALEUNIT["unity",1],ID["EPSG",8815]],PARAMETER["Easting at projection centre",400000,LENGTHUNIT["metre",1],ID["EPSG",8816]],PARAMETER["Northing at projection centre",800000,LENGTHUNIT["metre",1],ID["EPSG",8817]]],CS[Cartesian,2],AXIS["northing (X)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (Y)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Topographic mapping (medium scale)."],AREA["Madagascar - onshore."],BBOX[-25.64,43.18,-11.89,50.56]],ID["EPSG",29702]]"#,
    },
    PrimemCase {
        epsg: 2065,
        format: "WKT1_GDAL",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCS["S-JTSK (Ferro) / Krovak",GEOGCS["S-JTSK (Ferro)",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network_Ferro",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","6818"]],PRIMEM["Ferro",-17.6666666666667,AUTHORITY["EPSG","8909"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4818"]],PROJECTION["Krovak"],PARAMETER["latitude_of_center",49.5],PARAMETER["longitude_of_center",42.5],PARAMETER["azimuth",30.2881397527778],PARAMETER["pseudo_standard_parallel_1",78.5],PARAMETER["scale_factor",0.9999],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","2065"]]"#,
    },
    PrimemCase {
        epsg: 2065,
        format: "WKT1_ESRI",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCS["S-JTSK_Ferro_Krovak",GEOGCS["GCS_S_JTSK_Ferro",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network_(Ferro)",SPHEROID["Bessel_1841",6377397.155,299.1528128]],PRIMEM["Ferro",-17.6666666666667],UNIT["Degree",0.0174532925199433]],PROJECTION["Krovak"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Pseudo_Standard_Parallel_1",78.5],PARAMETER["Scale_Factor",0.9999],PARAMETER["Azimuth",30.2881397527778],PARAMETER["Longitude_Of_Center",42.5],PARAMETER["Latitude_Of_Center",49.5],PARAMETER["X_Scale",1.0],PARAMETER["Y_Scale",1.0],PARAMETER["XY_Plane_Rotation",0.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 2065,
        format: "WKT2_2019",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCRS["S-JTSK (Ferro) / Krovak",BASEGEOGCRS["S-JTSK (Ferro)",DATUM["System of the Unified Trigonometrical Cadastral Network (Ferro)",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Ferro",-17.6666666666667,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4818]],CONVERSION["Krovak",METHOD["Krovak",ID["EPSG",9819]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",42.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["southing (X)",south,ORDER[1],LENGTHUNIT["metre",1]],AXIS["westing (Y)",west,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Cadastre in Czechia."],AREA["Czechia; Slovakia."],BBOX[47.73,12.09,51.06,22.56]],ID["EPSG",2065]]"#,
    },
    PrimemCase {
        epsg: 5221,
        format: "WKT1_GDAL",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCS["S-JTSK (Ferro) / Krovak East North",GEOGCS["S-JTSK (Ferro)",DATUM["System_of_the_Unified_Trigonometrical_Cadastral_Network_Ferro",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","6818"]],PRIMEM["Ferro",-17.6666666666667,AUTHORITY["EPSG","8909"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4818"]],PROJECTION["Krovak"],PARAMETER["latitude_of_center",49.5],PARAMETER["longitude_of_center",42.5],PARAMETER["azimuth",30.2881397527778],PARAMETER["pseudo_standard_parallel_1",78.5],PARAMETER["scale_factor",0.9999],PARAMETER["false_easting",0],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","5221"]]"#,
    },
    PrimemCase {
        epsg: 5221,
        format: "WKT1_ESRI",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCS["S-JTSK_Ferro_Krovak_East_North",GEOGCS["GCS_S_JTSK_Ferro",DATUM["D_S_JTSK",SPHEROID["Bessel_1841",6377397.155,299.1528128]],PRIMEM["Ferro",-17.66666666666667],UNIT["Degree",0.0174532925199433]],PROJECTION["Krovak"],PARAMETER["False_Easting",0.0],PARAMETER["False_Northing",0.0],PARAMETER["Pseudo_Standard_Parallel_1",78.5],PARAMETER["Scale_Factor",0.9999],PARAMETER["Azimuth",30.28813975277778],PARAMETER["Longitude_Of_Center",42.5],PARAMETER["Latitude_Of_Center",49.5],PARAMETER["X_Scale",-1.0],PARAMETER["Y_Scale",1.0],PARAMETER["XY_Plane_Rotation",90.0],UNIT["Meter",1.0]]"#,
    },
    PrimemCase {
        epsg: 5221,
        format: "WKT2_2019",
        expected_pm_deg: -17.6666666667,
        wkt: r#"PROJCRS["S-JTSK (Ferro) / Krovak East North",BASEGEOGCRS["S-JTSK (Ferro)",DATUM["System of the Unified Trigonometrical Cadastral Network (Ferro)",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Ferro",-17.6666666666667,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4818]],CONVERSION["Krovak East North",METHOD["Krovak (North Orientated)",ID["EPSG",1041]],PARAMETER["Latitude of projection centre",49.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8811]],PARAMETER["Longitude of origin",42.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8833]],PARAMETER["Co-latitude of cone axis",30.2881397527778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",1036]],PARAMETER["Latitude of pseudo standard parallel",78.5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8818]],PARAMETER["Scale factor on pseudo standard parallel",0.9999,SCALEUNIT["unity",1],ID["EPSG",8819]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["easting (X)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["northing (Y)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["GIS."],AREA["Czechia; Slovakia."],BBOX[47.73,12.09,51.06,22.56]],ID["EPSG",5221]]"#,
    },
    PrimemCase {
        epsg: 4806,
        format: "WKT1_GDAL",
        expected_pm_deg: 12.4523333333,
        wkt: r#"GEOGCS["Monte Mario (Rome)",DATUM["Monte_Mario_Rome",SPHEROID["International 1924",6378388,297,AUTHORITY["EPSG","7022"]],AUTHORITY["EPSG","6806"]],PRIMEM["Rome",12.4523333333333,AUTHORITY["EPSG","8906"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4806"]]"#,
    },
    PrimemCase {
        epsg: 4806,
        format: "WKT1_ESRI",
        expected_pm_deg: 12.4523333333,
        wkt: r#"GEOGCS["GCS_Monte_Mario_Rome",DATUM["Monte_Mario_(Rome)",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Rome",12.4523333333333],UNIT["Degree",0.0174532925199433]]"#,
    },
    PrimemCase {
        epsg: 4806,
        format: "WKT2_2019",
        expected_pm_deg: 12.4523333333,
        wkt: r#"GEOGCRS["Monte Mario (Rome)",DATUM["Monte Mario (Rome)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Rome",12.4523333333333,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],USAGE[SCOPE["Geodesy, onshore minerals management."],AREA["Italy - onshore and offshore; San Marino, Vatican City State."],BBOX[34.76,5.93,47.1,18.99]],ID["EPSG",4806]]"#,
    },
    PrimemCase {
        epsg: 4803,
        format: "WKT1_GDAL",
        expected_pm_deg: -9.1319061111,
        wkt: r#"GEOGCS["Lisbon (Lisbon)",DATUM["Lisbon_1937_Lisbon",SPHEROID["International 1924",6378388,297,AUTHORITY["EPSG","7022"]],AUTHORITY["EPSG","6803"]],PRIMEM["Lisbon",-9.13190611111111,AUTHORITY["EPSG","8902"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4803"]]"#,
    },
    PrimemCase {
        epsg: 4803,
        format: "WKT1_ESRI",
        expected_pm_deg: -9.1319061111,
        wkt: r#"GEOGCS["GCS_Lisbon_Lisbon",DATUM["Lisbon_1937_(Lisbon)",SPHEROID["International_1924",6378388.0,297.0]],PRIMEM["Lisbon",-9.13190611111111],UNIT["Degree",0.0174532925199433]]"#,
    },
    PrimemCase {
        epsg: 4803,
        format: "WKT2_2019",
        expected_pm_deg: -9.1319061111,
        wkt: r#"GEOGCRS["Lisbon (Lisbon)",DATUM["Lisbon 1937 (Lisbon)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Lisbon",-9.13190611111111,ANGLEUNIT["degree",0.0174532925199433]],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1],ANGLEUNIT["degree",0.0174532925199433]],AXIS["geodetic longitude (Lon)",east,ORDER[2],ANGLEUNIT["degree",0.0174532925199433]],USAGE[SCOPE["Geodesy."],AREA["Portugal - mainland - onshore."],BBOX[36.95,-9.56,42.16,-6.19]],ID["EPSG",4803],REMARK["Replaces Lisbon 1890 (Lisbon) system which used Bessel 1841 ellipsoid (code 4904). Replaced by Datum 73 (code 4274)."]]"#,
    },
];

#[test]
fn wkt_primem_matches_proj_across_all_paris_grad_and_control_crss() {
    let mut failures = Vec::new();
    for c in PROJ_CASES {
        let declared = DeclaredCrs::from_wkt(c.wkt)
            .unwrap_or_else(|e| panic!("EPSG:{} ({}) failed to parse: {e}", c.epsg, c.format));
        let got = declared.datum.prime_meridian_deg.unwrap_or_else(|| {
            panic!(
                "EPSG:{} ({}) did not extract prime_meridian_deg",
                c.epsg, c.format
            )
        });
        if (got - c.expected_pm_deg).abs() > 1e-6 {
            failures.push(format!(
                "EPSG:{} ({}): expected {:.8}°, got {:.8}° (diff {:.6}°)",
                c.epsg,
                c.format,
                c.expected_pm_deg,
                got,
                (got - c.expected_pm_deg).abs()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{}/{} PROJ WKT PRIMEM cases mismatched:\n{}",
        failures.len(),
        PROJ_CASES.len(),
        failures.join("\n")
    );
}

#[test]
fn wkt_primem_grad_edge_cases_match_proj() {
    // 1. Strict OGC 01-009 WKT1: Paris written in grads (2.5969213) inside a grad GEOGCS.
    let ogc_grad_paris = r#"GEOGCS["T",DATUM["D",SPHEROID["S",6378388,297]],PRIMEM["Paris",2.5969213],UNIT["grad",0.0157079632679489]]"#;
    let d = DeclaredCrs::from_wkt(ogc_grad_paris).unwrap();
    let got = d.datum.prime_meridian_deg.unwrap();
    assert!(
        (got - 2.33722917).abs() < 1e-6,
        "OGC grad Paris expected 2.33722917°, got {got}"
    );

    // 2. Tampered Paris longitude (90.0) in a grad GEOGCS must NOT be rewritten to 2.33722917°;
    // PROJ interprets it as 90 grads = 81.0°.
    let tampered_paris = r#"GEOGCS["T",DATUM["D",SPHEROID["S",6378388,297]],PRIMEM["Paris",90.0],UNIT["grad",0.0157079632679489]]"#;
    let d = DeclaredCrs::from_wkt(tampered_paris).unwrap();
    let got = d.datum.prime_meridian_deg.unwrap();
    assert!(
        (got - 81.0).abs() < 1e-6,
        "tampered Paris expected 81.0°, got {got}"
    );

    // 3. Non-Paris custom meridian (10.0) in a grad GEOGCS scales by 0.9 -> 9.0° (matches PROJ 9.8.1).
    let custom_grad = r#"GEOGCS["T",DATUM["D",SPHEROID["S",6378388,297]],PRIMEM["Custom",10.0],UNIT["grad",0.0157079632679489]]"#;
    let d = DeclaredCrs::from_wkt(custom_grad).unwrap();
    let got = d.datum.prime_meridian_deg.unwrap();
    assert!(
        (got - 9.0).abs() < 1e-6,
        "custom grad PM expected 9.0°, got {got}"
    );

    // 4. WKT2 GEOGCRS with direct ANGLEUNIT["grad", ...] and unitless PRIMEM["Paris", 2.33722917]
    // matches PROJ 9.8.1 (2.33722917°).
    let wkt2_paris = r#"GEOGCRS["Tananarive (Paris)",DATUM["Tananarive 1925 (Paris)",ELLIPSOID["International 1924",6378388,297,LENGTHUNIT["metre",1]]],PRIMEM["Paris",2.33722917],CS[ellipsoidal,2],AXIS["geodetic latitude (Lat)",north,ORDER[1]],AXIS["geodetic longitude (Lon)",east,ORDER[2]],ANGLEUNIT["grad",0.0157079632679489]]"#;
    let d = DeclaredCrs::from_wkt(wkt2_paris).unwrap();
    let got = d.datum.prime_meridian_deg.unwrap();
    assert!(
        (got - 2.33722917).abs() < 1e-6,
        "WKT2 unitless Paris expected 2.33722917°, got {got}"
    );
}
