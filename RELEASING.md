# Releasing

## Release verification

Before tagging, run the oracle workflow manually on the candidate commit. Its **Verify release candidate** job requires the differential comparison to pass and then runs `cargo publish --dry-run`. It does not publish.

## Before tagging

- Regenerate EPSG tables if the PROJ/EPSG pin changed (see the "EPSG data version" section of [README.md](README.md)), then update the counts it mentions.
- Run `cargo fmt --check`, `cargo clippy --all-targets -- -D warnings`, `cargo test`, and `cargo test --doc`.
