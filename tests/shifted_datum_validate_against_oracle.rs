//! Differential oracle for `DeclaredCrs::validate_against` on shifted-datum CRSs.
//!
//! Reference:
//! - Pinned verbatim `pyproj 3.8.0` / `PROJ 9.8.1` WKT2_2019, WKT1_GDAL, and PROJJSON
//!   declarations for 8 shifted-datum EPSG CRSs spanning both `epsg-extended` base geographic
//!   datums (`EPSG:2100`, `EPSG:3021`, `EPSG:31254`, `EPSG:2039`, `EPSG:2006`, `EPSG:2041`)
//!   and regional named-datum variants whose Helmert parameters differ from the core default
//!   (`EPSG:2085`, `EPSG:3795` — Cuba NAD27).
//! - Deterministic seeded parametric sweep (`seed = 202612130912`) over custom Helmert-shifted
//!   projected models verifying both acceptance of valid shifted-datum declarations and rejection
//!   of WGS84-like declarations.
//!
//! Replay:
//! ```text
//! cargo test --test shifted_datum_validate_against_oracle --all-features
//! cargo test --test shifted_datum_validate_against_oracle --no-default-features
//! ```

use pure_proj::projections::TransverseMercator;
use pure_proj::wkt::DeclaredCrs;
#[cfg(feature = "epsg-extended")]
use pure_proj::wkt::{MismatchKind, ValidateOptions};
use pure_proj::{CrsModel, Ellipsoid, HelmertTransform, Projection};

#[cfg(feature = "epsg-extended")]
struct PinnedCrs {
    code: u32,
    name: &'static str,
    wkt2: &'static str,
    wkt1: &'static str,
    #[cfg(feature = "projjson")]
    projjson: &'static str,
}

#[cfg(feature = "epsg-extended")]
const PINNED_SHIFTED_CRSES: &[PinnedCrs] = &[
    PinnedCrs {
        code: 2100,
        name: "GGRS87 / Greek Grid",
        wkt2: r###"PROJCRS["GGRS87 / Greek Grid",BASEGEOGCRS["GGRS87",DATUM["Greek Geodetic Reference System 1987",ELLIPSOID["GRS 1980",6378137,298.257222101,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4121]],CONVERSION["Greek Grid",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",24,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.9996,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",500000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Greece - onshore."],BBOX[34.88,19.57,41.75,28.3]],ID["EPSG",2100]]"###,
        wkt1: r###"PROJCS["GGRS87 / Greek Grid",GEOGCS["GGRS87",DATUM["Greek_Geodetic_Reference_System_1987",SPHEROID["GRS 1980",6378137,298.257222101,AUTHORITY["EPSG","7019"]],AUTHORITY["EPSG","6121"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4121"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",24],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","2100"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"GGRS87 / Greek Grid","base_crs":{"type":"GeographicCRS","name":"GGRS87","datum":{"type":"GeodeticReferenceFrame","name":"Greek Geodetic Reference System 1987","ellipsoid":{"name":"GRS 1980","semi_major_axis":6378137,"inverse_flattening":298.257222101}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4121}},"conversion":{"name":"Greek Grid","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":0,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":24,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":0.9996,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":500000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"N","direction":"north","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"Greece - onshore.","bbox":{"south_latitude":34.88,"west_longitude":19.57,"north_latitude":41.75,"east_longitude":28.3},"id":{"authority":"EPSG","code":2100}}"###,
    },
    PinnedCrs {
        code: 3021,
        name: "RT90 2.5 gon V",
        wkt2: r###"PROJCRS["RT90 2.5 gon V",BASEGEOGCRS["RT90",DATUM["Rikets koordinatsystem 1990",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4124]],CONVERSION["Sweden zone 2.5 gon V",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",15.8082777777778,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",1,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",1500000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["northing (X)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (Y)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Cadastre, engineering survey, topographic mapping (large scale)."],AREA["Sweden - communes between approximately 14°40'E and 16°55'E. See information source for map."],BBOX[55.95,13.66,67.18,17.73]],USAGE[SCOPE["Topographic mapping (medium and small scale)."],AREA["Sweden - onshore."],BBOX[55.28,10.93,69.07,24.17]],ID["EPSG",3021]]"###,
        wkt1: r###"PROJCS["RT90 2.5 gon V",GEOGCS["RT90",DATUM["Rikets_koordinatsystem_1990",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","6124"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4124"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",15.8082777777778],PARAMETER["scale_factor",1],PARAMETER["false_easting",1500000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","3021"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"RT90 2.5 gon V","base_crs":{"type":"GeographicCRS","name":"RT90","datum":{"type":"GeodeticReferenceFrame","name":"Rikets koordinatsystem 1990","ellipsoid":{"name":"Bessel 1841","semi_major_axis":6377397.155,"inverse_flattening":299.1528128}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4124}},"conversion":{"name":"Sweden zone 2.5 gon V","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":0,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":15.8082777777778,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":1,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":1500000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Northing","abbreviation":"X","direction":"north","unit":"metre"},{"name":"Easting","abbreviation":"Y","direction":"east","unit":"metre"}]},"usages":[{"scope":"Cadastre, engineering survey, topographic mapping (large scale).","area":"Sweden - communes between approximately 14°40'E and 16°55'E. See information source for map.","bbox":{"south_latitude":55.95,"west_longitude":13.66,"north_latitude":67.18,"east_longitude":17.73}},{"scope":"Topographic mapping (medium and small scale).","area":"Sweden - onshore.","bbox":{"south_latitude":55.28,"west_longitude":10.93,"north_latitude":69.07,"east_longitude":24.17}}],"id":{"authority":"EPSG","code":3021}}"###,
    },
    PinnedCrs {
        code: 31254,
        name: "MGI / Austria GK West",
        wkt2: r###"PROJCRS["MGI / Austria GK West",BASEGEOGCRS["MGI",DATUM["Militar-Geographische Institut",ELLIPSOID["Bessel 1841",6377397.155,299.1528128,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4312]],CONVERSION["Austria Gauss-Kruger West",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",10.3333333333333,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",1,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",-5000000,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["northing (X)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (Y)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Austria west of 11°50'E of Greenwich (29°30'E of Ferro)."],BBOX[46.77,9.53,47.61,11.84]],ID["EPSG",31254]]"###,
        wkt1: r###"PROJCS["MGI / Austria GK West",GEOGCS["MGI",DATUM["Militar-Geographische_Institut",SPHEROID["Bessel 1841",6377397.155,299.1528128,AUTHORITY["EPSG","7004"]],AUTHORITY["EPSG","6312"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4312"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",10.3333333333333],PARAMETER["scale_factor",1],PARAMETER["false_easting",0],PARAMETER["false_northing",-5000000],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","31254"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"MGI / Austria GK West","base_crs":{"type":"GeographicCRS","name":"MGI","datum":{"type":"GeodeticReferenceFrame","name":"Militar-Geographische Institut","ellipsoid":{"name":"Bessel 1841","semi_major_axis":6377397.155,"inverse_flattening":299.1528128}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4312},"remarks":"Retrospectively defined as derived after the introduction of geographic 3D CRS (code 9267)."},"conversion":{"name":"Austria Gauss-Kruger West","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":0,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":10.3333333333333,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":1,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":0,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":-5000000,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Northing","abbreviation":"X","direction":"north","unit":"metre"},{"name":"Easting","abbreviation":"Y","direction":"east","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"Austria west of 11°50'E of Greenwich (29°30'E of Ferro).","bbox":{"south_latitude":46.77,"west_longitude":9.53,"north_latitude":47.61,"east_longitude":11.84},"id":{"authority":"EPSG","code":31254}}"###,
    },
    PinnedCrs {
        code: 2039,
        name: "Israel 1993 / Israeli TM Grid",
        wkt2: r###"PROJCRS["Israel 1993 / Israeli TM Grid",BASEGEOGCRS["Israel 1993",DATUM["Israel 1993",ELLIPSOID["GRS 1980",6378137,298.257222101,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4141]],CONVERSION["Israeli TM",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",31.7343936111111,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",35.2045169444444,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",1.0000067,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",219529.584,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",626907.39,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Cadastre, engineering survey, topographic mapping (large and medium scale)."],AREA["Israel - onshore; Palestine onshore."],BBOX[29.45,34.17,33.28,35.69]],ID["EPSG",2039]]"###,
        wkt1: r###"PROJCS["Israel 1993 / Israeli TM Grid",GEOGCS["Israel 1993",DATUM["Israel_1993",SPHEROID["GRS 1980",6378137,298.257222101,AUTHORITY["EPSG","7019"]],AUTHORITY["EPSG","6141"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4141"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",31.7343936111111],PARAMETER["central_meridian",35.2045169444444],PARAMETER["scale_factor",1.0000067],PARAMETER["false_easting",219529.584],PARAMETER["false_northing",626907.39],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","2039"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"Israel 1993 / Israeli TM Grid","base_crs":{"type":"GeographicCRS","name":"Israel 1993","datum":{"type":"GeodeticReferenceFrame","name":"Israel 1993","ellipsoid":{"name":"GRS 1980","semi_major_axis":6378137,"inverse_flattening":298.257222101}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4141},"remarks":"Replaces Palestine 1923 (CRS code 4281) from June 1998. Replaced by IGD05 (CRS code 6980) from January 2005."},"conversion":{"name":"Israeli TM","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":31.7343936111111,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":35.2045169444444,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":1.0000067,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":219529.584,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":626907.39,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"N","direction":"north","unit":"metre"}]},"scope":"Cadastre, engineering survey, topographic mapping (large and medium scale).","area":"Israel - onshore; Palestine onshore.","bbox":{"south_latitude":29.45,"west_longitude":34.17,"north_latitude":33.28,"east_longitude":35.69},"id":{"authority":"EPSG","code":2039}}"###,
    },
    PinnedCrs {
        code: 2006,
        name: "St. Lucia 1955 / British West Indies Grid",
        wkt2: r###"PROJCRS["St. Lucia 1955 / British West Indies Grid",BASEGEOGCRS["St. Lucia 1955",DATUM["St. Lucia 1955",ELLIPSOID["Clarke 1880 (RGS)",6378249.145,293.465,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4606]],CONVERSION["British West Indies Grid",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",-62,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.9995,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",400000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["St Lucia - onshore."],BBOX[13.66,-61.13,14.16,-60.82]],ID["EPSG",2006]]"###,
        wkt1: r###"PROJCS["St. Lucia 1955 / British West Indies Grid",GEOGCS["St. Lucia 1955",DATUM["St_Lucia_1955",SPHEROID["Clarke 1880 (RGS)",6378249.145,293.465,AUTHORITY["EPSG","7012"]],AUTHORITY["EPSG","6606"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4606"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",-62],PARAMETER["scale_factor",0.9995],PARAMETER["false_easting",400000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","2006"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"St. Lucia 1955 / British West Indies Grid","base_crs":{"type":"GeographicCRS","name":"St. Lucia 1955","datum":{"type":"GeodeticReferenceFrame","name":"St. Lucia 1955","ellipsoid":{"name":"Clarke 1880 (RGS)","semi_major_axis":6378249.145,"inverse_flattening":293.465}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4606}},"conversion":{"name":"British West Indies Grid","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":0,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":-62,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":0.9995,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":400000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"N","direction":"north","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"St Lucia - onshore.","bbox":{"south_latitude":13.66,"west_longitude":-61.13,"north_latitude":14.16,"east_longitude":-60.82},"id":{"authority":"EPSG","code":2006}}"###,
    },
    PinnedCrs {
        code: 2041,
        name: "Abidjan 1987 / TM 5 NW",
        wkt2: r###"PROJCRS["Abidjan 1987 / UTM zone 30N",BASEGEOGCRS["Abidjan 1987",DATUM["Abidjan 1987",ELLIPSOID["Clarke 1880 (RGS)",6378249.145,293.465,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4143]],CONVERSION["UTM zone 30N",METHOD["Transverse Mercator",ID["EPSG",9807]],PARAMETER["Latitude of natural origin",0,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",-3,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.9996,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",500000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Côte d'Ivoire (Ivory Coast) east of 6°W."],BBOX[4.92,-6,10.46,-2.48]],ID["EPSG",2041]]"###,
        wkt1: r###"PROJCS["Abidjan 1987 / UTM zone 30N",GEOGCS["Abidjan 1987",DATUM["Abidjan_1987",SPHEROID["Clarke 1880 (RGS)",6378249.145,293.465,AUTHORITY["EPSG","7012"]],AUTHORITY["EPSG","6143"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4143"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",-3],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","2041"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"Abidjan 1987 / UTM zone 30N","base_crs":{"type":"GeographicCRS","name":"Abidjan 1987","datum":{"type":"GeodeticReferenceFrame","name":"Abidjan 1987","ellipsoid":{"name":"Clarke 1880 (RGS)","semi_major_axis":6378249.145,"inverse_flattening":293.465}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4143},"remarks":"Replaces Locodjo 1965 (EPSG code 4142)."},"conversion":{"name":"UTM zone 30N","method":{"name":"Transverse Mercator","id":{"authority":"EPSG","code":9807}},"parameters":[{"name":"Latitude of natural origin","value":0,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":-3,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":0.9996,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":500000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":0,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Easting","abbreviation":"E","direction":"east","unit":"metre"},{"name":"Northing","abbreviation":"N","direction":"north","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"Côte d'Ivoire (Ivory Coast) east of 6°W.","bbox":{"south_latitude":4.92,"west_longitude":-6,"north_latitude":10.46,"east_longitude":-2.48},"id":{"authority":"EPSG","code":2041}}"###,
    },
    PinnedCrs {
        code: 2085,
        name: "NAD27 / Cuba Norte",
        wkt2: r###"PROJCRS["NAD27 / Cuba Norte",BASEGEOGCRS["NAD27",DATUM["North American Datum 1927",ELLIPSOID["Clarke 1866",6378206.4,294.978698213898,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4267]],CONVERSION["Cuba Norte",METHOD["Lambert Conic Conformal (1SP)",ID["EPSG",9801]],PARAMETER["Latitude of natural origin",22.35,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",-81,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["Scale factor at natural origin",0.99993602,SCALEUNIT["unity",1],ID["EPSG",8805]],PARAMETER["False easting",500000,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",280296.016,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["northing (Y)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (X)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Cuba - onshore north of 21°30'N but also including all of Isla de la Juventud."],BBOX[21.38,-85.01,23.25,-76.91]],ID["EPSG",2085]]"###,
        wkt1: r###"PROJCS["NAD27 / Cuba Norte (deprecated)",GEOGCS["NAD27",DATUM["North_American_Datum_1927",SPHEROID["Clarke 1866",6378206.4,294.978698213898,AUTHORITY["EPSG","7008"]],AUTHORITY["EPSG","6267"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4267"]],PROJECTION["Lambert_Conformal_Conic_1SP"],PARAMETER["latitude_of_origin",22.35],PARAMETER["central_meridian",-81],PARAMETER["scale_factor",0.99993602],PARAMETER["false_easting",500000],PARAMETER["false_northing",280296.016],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","2085"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"NAD27 / Cuba Norte","base_crs":{"type":"GeographicCRS","name":"NAD27","datum":{"type":"GeodeticReferenceFrame","name":"North American Datum 1927","ellipsoid":{"name":"Clarke 1866","semi_major_axis":6378206.4,"semi_minor_axis":6356583.8}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4267},"remarks":"Note: this CRS includes longitudes which are POSITIVE EAST. Replaced by NAD27(76) (code 4608) in Ontario, CGQ77 (code 4609) in Quebec, Mexican Datum of 1993 (code 4483) in Mexico, NAD83 (code 4269) in Canada (excl. Ontario & Quebec) & USA."},"conversion":{"name":"Cuba Norte","method":{"name":"Lambert Conic Conformal (1SP)","id":{"authority":"EPSG","code":9801}},"parameters":[{"name":"Latitude of natural origin","value":22.35,"unit":"degree","id":{"authority":"EPSG","code":8801}},{"name":"Longitude of natural origin","value":-81,"unit":"degree","id":{"authority":"EPSG","code":8802}},{"name":"Scale factor at natural origin","value":0.99993602,"unit":"unity","id":{"authority":"EPSG","code":8805}},{"name":"False easting","value":500000,"unit":"metre","id":{"authority":"EPSG","code":8806}},{"name":"False northing","value":280296.016,"unit":"metre","id":{"authority":"EPSG","code":8807}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Northing","abbreviation":"Y","direction":"north","unit":"metre"},{"name":"Easting","abbreviation":"X","direction":"east","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"Cuba - onshore north of 21°30'N but also including all of Isla de la Juventud.","bbox":{"south_latitude":21.38,"west_longitude":-85.01,"north_latitude":23.25,"east_longitude":-76.91},"id":{"authority":"EPSG","code":2085}}"###,
    },
    PinnedCrs {
        code: 3795,
        name: "NAD27 / Cuba Sur",
        wkt2: r###"PROJCRS["NAD27 / Cuba Norte",BASEGEOGCRS["NAD27",DATUM["North American Datum 1927",ELLIPSOID["Clarke 1866",6378206.4,294.978698213898,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]],ID["EPSG",4267]],CONVERSION["Cuba Norte",METHOD["Lambert Conic Conformal (2SP)",ID["EPSG",9802]],PARAMETER["Latitude of false origin",22.35,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8821]],PARAMETER["Longitude of false origin",-81,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8822]],PARAMETER["Latitude of 1st standard parallel",23,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8823]],PARAMETER["Latitude of 2nd standard parallel",21.7,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8824]],PARAMETER["Easting at false origin",500000,LENGTHUNIT["metre",1],ID["EPSG",8826]],PARAMETER["Northing at false origin",280296.016,LENGTHUNIT["metre",1],ID["EPSG",8827]]],CS[Cartesian,2],AXIS["northing (Y)",north,ORDER[1],LENGTHUNIT["metre",1]],AXIS["easting (X)",east,ORDER[2],LENGTHUNIT["metre",1]],USAGE[SCOPE["Engineering survey, topographic mapping."],AREA["Cuba - onshore north of 21°30'N but also including all of Isla de la Juventud."],BBOX[21.38,-85.01,23.25,-76.91]],ID["EPSG",3795]]"###,
        wkt1: r###"PROJCS["NAD27 / Cuba Norte",GEOGCS["NAD27",DATUM["North_American_Datum_1927",SPHEROID["Clarke 1866",6378206.4,294.978698213898,AUTHORITY["EPSG","7008"]],AUTHORITY["EPSG","6267"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4267"]],PROJECTION["Lambert_Conformal_Conic_2SP"],PARAMETER["latitude_of_origin",22.35],PARAMETER["central_meridian",-81],PARAMETER["standard_parallel_1",23],PARAMETER["standard_parallel_2",21.7],PARAMETER["false_easting",500000],PARAMETER["false_northing",280296.016],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AUTHORITY["EPSG","3795"]]"###,
        #[cfg(feature = "projjson")]
        projjson: r###"{"$schema":"https://proj.org/schemas/v0.7/projjson.schema.json","type":"ProjectedCRS","name":"NAD27 / Cuba Norte","base_crs":{"type":"GeographicCRS","name":"NAD27","datum":{"type":"GeodeticReferenceFrame","name":"North American Datum 1927","ellipsoid":{"name":"Clarke 1866","semi_major_axis":6378206.4,"semi_minor_axis":6356583.8}},"coordinate_system":{"subtype":"ellipsoidal","axis":[{"name":"Geodetic latitude","abbreviation":"Lat","direction":"north","unit":"degree"},{"name":"Geodetic longitude","abbreviation":"Lon","direction":"east","unit":"degree"}]},"id":{"authority":"EPSG","code":4267},"remarks":"Note: this CRS includes longitudes which are POSITIVE EAST. Replaced by NAD27(76) (code 4608) in Ontario, CGQ77 (code 4609) in Quebec, Mexican Datum of 1993 (code 4483) in Mexico, NAD83 (code 4269) in Canada (excl. Ontario & Quebec) & USA."},"conversion":{"name":"Cuba Norte","method":{"name":"Lambert Conic Conformal (2SP)","id":{"authority":"EPSG","code":9802}},"parameters":[{"name":"Latitude of false origin","value":22.35,"unit":"degree","id":{"authority":"EPSG","code":8821}},{"name":"Longitude of false origin","value":-81,"unit":"degree","id":{"authority":"EPSG","code":8822}},{"name":"Latitude of 1st standard parallel","value":23,"unit":"degree","id":{"authority":"EPSG","code":8823}},{"name":"Latitude of 2nd standard parallel","value":21.7,"unit":"degree","id":{"authority":"EPSG","code":8824}},{"name":"Easting at false origin","value":500000,"unit":"metre","id":{"authority":"EPSG","code":8826}},{"name":"Northing at false origin","value":280296.016,"unit":"metre","id":{"authority":"EPSG","code":8827}}]},"coordinate_system":{"subtype":"Cartesian","axis":[{"name":"Northing","abbreviation":"Y","direction":"north","unit":"metre"},{"name":"Easting","abbreviation":"X","direction":"east","unit":"metre"}]},"scope":"Engineering survey, topographic mapping.","area":"Cuba - onshore north of 21°30'N but also including all of Isla de la Juventud.","bbox":{"south_latitude":21.38,"west_longitude":-85.01,"north_latitude":23.25,"east_longitude":-76.91},"id":{"authority":"EPSG","code":3795}}"###,
    },
];

#[cfg(feature = "epsg-extended")]
#[test]
fn validate_against_accepts_official_proj_shifted_datum_declarations() {
    let mut total = 0usize;
    let mut failures = Vec::new();

    for case in PINNED_SHIFTED_CRSES {
        let model = CrsModel::from_epsg(case.code)
            .unwrap_or_else(|e| panic!("EPSG:{} ({}) model failed: {e}", case.code, case.name));

        for &(fmt, text) in &[("wkt2", case.wkt2), ("wkt1", case.wkt1)] {
            total += 1;
            let declared = DeclaredCrs::from_wkt(text)
                .unwrap_or_else(|e| panic!("EPSG:{} {fmt} parse failed: {e}", case.code));
            if let Err(err) = declared.validate_against(&model) {
                failures.push(format!("EPSG:{} ({}) {fmt}: {err}", case.code, case.name));
            }
            // Also verify `validate_against_with` with explicit EPSG still agrees.
            if let Err(err) =
                declared.validate_against_with(&model, &ValidateOptions::new().with_epsg(case.code))
            {
                failures.push(format!(
                    "EPSG:{} ({}) {fmt} with_epsg: {err}",
                    case.code, case.name
                ));
            }
        }

        #[cfg(feature = "projjson")]
        {
            total += 1;
            let val: serde_json::Value = serde_json::from_str(case.projjson).unwrap();
            let declared = DeclaredCrs::from_projjson(&val)
                .unwrap_or_else(|e| panic!("EPSG:{} projjson parse failed: {e}", case.code));
            if let Err(err) = declared.validate_against(&model) {
                failures.push(format!(
                    "EPSG:{} ({}) projjson: {err}",
                    case.code, case.name
                ));
            }
            if let Err(err) =
                declared.validate_against_with(&model, &ValidateOptions::new().with_epsg(case.code))
            {
                failures.push(format!(
                    "EPSG:{} ({}) projjson with_epsg: {err}",
                    case.code, case.name
                ));
            }
        }
    }

    assert!(
        failures.is_empty(),
        "shifted-datum validate_against oracle: {}/{total} failed:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[cfg(feature = "epsg-extended")]
#[test]
fn validate_against_still_rejects_mismatched_datums() {
    // 1. Declaring WGS84 against an `epsg-extended` shifted-datum model (RT90, EPSG:3021) must fail.
    let rt90 = CrsModel::from_epsg(3021).unwrap();
    let wgs84_tampered = DeclaredCrs::from_wkt(
        r#"PROJCRS["WGS 84 / Tampered RT90",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["GRS 1980",6378137,298.257222101]],ID["EPSG",4326]],CONVERSION["Swedish National Projection",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",0],PARAMETER["Longitude of natural origin",15.8082777777778],PARAMETER["Scale factor at natural origin",1],PARAMETER["False easting",1500000],PARAMETER["False northing",0]],CS[Cartesian,2],AXIS["Northing",north],AXIS["Easting",east],UNIT["metre",1]]"#,
    )
    .unwrap();
    let err = wgs84_tampered
        .validate_against(&rt90)
        .expect_err("WGS84 declaration must be rejected against RT90 model");
    assert!(
        matches!(
            err.kind(),
            MismatchKind::Datum { .. } | MismatchKind::BaseGeographic { .. }
        ),
        "expected datum/base-geographic mismatch, got {err}"
    );

    // 2. With explicit `with_epsg(3021)` (RT90, datum 6124), declaring DHDN (datum 6314) must fail.
    let dhdn_declared = DeclaredCrs::from_wkt(
        r#"PROJCRS["Tampered DHDN",BASEGEOGCRS["DHDN",DATUM["Deutsches Hauptdreiecksnetz",ELLIPSOID["GRS 1980",6378137,298.257222101]],ID["EPSG",4314]],CONVERSION["Swedish National Projection",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",0],PARAMETER["Longitude of natural origin",15.8082777777778],PARAMETER["Scale factor at natural origin",1],PARAMETER["False easting",1500000],PARAMETER["False northing",0]],CS[Cartesian,2],AXIS["Northing",north],AXIS["Easting",east],UNIT["metre",1]]"#,
    )
    .unwrap();
    let err = dhdn_declared
        .validate_against_with(&rt90, &ValidateOptions::new().with_epsg(3021))
        .expect_err("DHDN must be rejected when explicit EPSG:3021 (RT90) is validated");
    assert!(
        matches!(
            err.kind(),
            MismatchKind::Datum { .. }
                | MismatchKind::DatumEpsg { .. }
                | MismatchKind::BaseGeographic { .. }
        ),
        "expected datum mismatch for DHDN vs EPSG:3021, got {err}"
    );

    // 3. Against a known core shifted datum (OSGB36, EPSG:27700), declaring NAD27 must still fail.
    let osgb36 = CrsModel::from_epsg(27700).unwrap();
    let nad27_on_bng = DeclaredCrs::from_wkt(
        r#"PROJCRS["Tampered NAD27",BASEGEOGCRS["NAD27",DATUM["North American Datum 1927",ELLIPSOID["Airy 1830",6377563.396,299.3249646]],ID["EPSG",4267]],CONVERSION["British National Grid",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",49],PARAMETER["Longitude of natural origin",-2],PARAMETER["Scale factor at natural origin",0.9996012717],PARAMETER["False easting",400000],PARAMETER["False northing",-100000]],CS[Cartesian,2],AXIS["Easting",east],AXIS["Northing",north],UNIT["metre",1]]"#,
    )
    .unwrap();
    let err = nad27_on_bng
        .validate_against(&osgb36)
        .expect_err("NAD27 must be rejected against OSGB36 model");
    assert!(
        matches!(
            err.kind(),
            MismatchKind::Datum { .. } | MismatchKind::BaseGeographic { .. }
        ),
        "expected datum mismatch for NAD27 vs OSGB36, got {err}"
    );
}

#[test]
fn custom_helmert_shifted_models_accept_shifted_base_geog_and_reject_wgs84() {
    // Deterministic SplitMix64 sweep (`seed = 202612130912`) over custom Helmert-shifted
    // Transverse Mercator models with non-core shift parameters.
    let mut state: u64 = 202612130912;
    let mut next_u64 = || -> u64 {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };

    let base_geog_cases = [
        ("NAD27", "North American Datum 1927", 4267u32),
        ("OSGB36", "Ordnance Survey of Great Britain 1936", 4277),
        ("ED50", "European Datum 1950", 4230),
        ("DHDN", "Deutsches Hauptdreiecksnetz", 4314),
        ("NZGD49", "New Zealand Geodetic Datum 1949", 4272),
        ("AGD66", "Australian Geodetic Datum 1966", 4202),
    ];

    let ellip = Ellipsoid::new(6_378_388.0, 297.0); // International 1924
    let mut total = 0usize;
    let mut failures = Vec::new();

    for i in 0..48usize {
        let lon0 = ((next_u64() % 340) as f64) - 170.0;
        let lat0 = ((next_u64() % 120) as f64) - 60.0;
        let dx = ((next_u64() % 400) as f64) - 200.0;
        let dy = ((next_u64() % 400) as f64) - 200.0;
        let dz = ((next_u64() % 400) as f64) - 200.0;
        let helmert = HelmertTransform::position_vector(ellip, [dx, dy, dz], [0.0; 3], 0.0);
        let tm = TransverseMercator::new(ellip, lat0, lon0, 0.9996, 500_000.0, 0.0);
        let model = CrsModel::new(Projection::TransverseMercator(tm)).with_helmert(helmert);

        let (geog_name, datum_name, base_epsg) = base_geog_cases[i % base_geog_cases.len()];
        let valid_wkt = format!(
            r#"PROJCRS["Custom Shifted {i}",BASEGEOGCRS["{geog_name}",DATUM["{datum_name}",ELLIPSOID["International 1924",6378388,297]],ID["EPSG",{base_epsg}]],CONVERSION["TM",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",{lat0}],PARAMETER["Longitude of natural origin",{lon0}],PARAMETER["Scale factor at natural origin",0.9996],PARAMETER["False easting",500000],PARAMETER["False northing",0]],CS[Cartesian,2],AXIS["Easting",east],AXIS["Northing",north],UNIT["metre",1]]"#
        );
        total += 1;
        let declared = DeclaredCrs::from_wkt(&valid_wkt).unwrap();
        if let Err(err) = declared.validate_against(&model) {
            failures.push(format!(
                "case {i} ({geog_name} EPSG:{base_epsg}) rejected: {err}"
            ));
        }

        // Tampered WGS84 declaration with the same projection/ellipsoid must be rejected.
        let bad_wkt = format!(
            r#"PROJCRS["Tampered WGS84 {i}",BASEGEOGCRS["WGS 84",DATUM["World Geodetic System 1984",ELLIPSOID["International 1924",6378388,297]],ID["EPSG",4326]],CONVERSION["TM",METHOD["Transverse Mercator"],PARAMETER["Latitude of natural origin",{lat0}],PARAMETER["Longitude of natural origin",{lon0}],PARAMETER["Scale factor at natural origin",0.9996],PARAMETER["False easting",500000],PARAMETER["False northing",0]],CS[Cartesian,2],AXIS["Easting",east],AXIS["Northing",north],UNIT["metre",1]]"#
        );
        total += 1;
        let bad_declared = DeclaredCrs::from_wkt(&bad_wkt).unwrap();
        if bad_declared.validate_against(&model).is_ok() {
            failures.push(format!("case {i} tampered WGS84 unexpectedly accepted"));
        }
    }

    assert!(
        failures.is_empty(),
        "custom Helmert validate_against sweep: {}/{total} failed:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
