//! Guards the EPSG coverage numbers advertised in `README.md` and the crate description so
//! they cannot silently drift from the generated tables.

use pure_proj::{CrsModel, SHIFTED_GCS, epsg_table::EPSG_TABLE, epsg_table::WGS84_LIKE_GCS};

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

fn resolvable_codes() -> usize {
    (1..=u16::MAX)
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
    let shifted = format!("{} shifted geographic codes", thousands(SHIFTED_GCS.len()));
    assert!(README.contains(&shifted), "README must mention `{shifted}`");
}

#[cfg(feature = "epsg-extended")]
#[test]
fn readme_extended_table_counts_match_generated_tables() {
    use pure_proj::epsg_extended_table::{EXTENDED_GCS_TABLE, EXTENDED_PROJ_TABLE};
    let ext = format!(
        "{} extended projected codes",
        thousands(EXTENDED_PROJ_TABLE.len())
    );
    assert!(README.contains(&ext), "README must mention `{ext}`");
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
