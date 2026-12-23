use std::env;
use std::fs;
use std::path::PathBuf;

/// Write the package stub and one stub per HEPKit domain submodule.
///
/// Generator-owned stubs of submodules that the active feature set disables, such as
/// `ufo.pyi` without the `ufo` feature, are removed so the package never ships stale stubs.
fn main() -> pyo3_stub_gen::Result<()> {
    let root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(|root| PathBuf::from(root).join("crates/feynkit-py"))
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")));
    let python = root.join("python");
    let info = feynkit_py::stub_info()?;
    for file in feynkit_py::stub_files(&info)? {
        fs::write(python.join(&file.path), file.source)?;
    }
    for path in feynkit_py::stale_stub_paths() {
        let path = python.join(path);
        if path.is_file() {
            fs::remove_file(path)?;
        }
    }
    Ok(())
}
