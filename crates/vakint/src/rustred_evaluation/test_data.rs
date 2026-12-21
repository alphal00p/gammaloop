//! Shared external-data fixtures for unit tests that need the 4L/5L packs.
use crate::Vakint;
use std::path::PathBuf;

/// The external-data checkout named by `VAKINT_TEST_EXTERNAL_DATA`. This crate
/// downloads nothing: tests that need the 4L/5L packs are ignored by default
/// and run explicitly with that variable set. Ordinary engine construction
/// remains offline and vendors only 1L–3L.
pub(super) fn external_path() -> PathBuf {
    external_path_through(4)
}

pub(super) fn external_path_through(max_loop_count: usize) -> PathBuf {
    match std::env::var_os("VAKINT_TEST_EXTERNAL_DATA") {
        Some(path) => PathBuf::from(path),
        None => panic!(
            "set VAKINT_TEST_EXTERNAL_DATA to a local external-data checkout with the 1L-{max_loop_count}L packs"
        ),
    }
}

/// Share immutable program ownership (validated 1L–4L data) between tests while
/// giving each test a fresh engine.
pub(super) fn external_engine() -> Vakint {
    static DATA: std::sync::OnceLock<std::sync::Arc<super::data::RustRedData>> =
        std::sync::OnceLock::new();
    let data = DATA.get_or_init(|| {
        super::data::RustRedData::from_directory(&external_path(), "latest", 4)
            .expect("external test data must validate and load")
    });
    let mut engine = Vakint::new().unwrap();
    engine.rustred_data = Some(std::sync::Arc::clone(data));
    engine
}
