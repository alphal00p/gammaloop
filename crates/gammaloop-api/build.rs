use std::{env, path::PathBuf};

// Linked from crates/linnest so the published package carries its own copy.
mod build_assets;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("cargo:rerun-if-env-changed=EXTRA_MACOS_LIBS_FOR_GNU_GCC");

    #[cfg(feature = "python")]
    pyo3_build_config::add_extension_module_link_args();

    #[cfg(target_os = "macos")]
    if std::env::var_os("EXTRA_MACOS_LIBS_FOR_GNU_GCC").is_some() {
        println!("cargo:rustc-link-lib=gcc_s");
        println!("cargo:rustc-link-lib=gcc");
        println!("cargo:rustc-link-lib=gfortran");
    }

    // `assets/embedded` and `typst-packages/*` link to the shared workspace sources.
    let manifest = PathBuf::from(env::var("CARGO_MANIFEST_DIR").unwrap());

    println!("cargo:rerun-if-changed=build_assets.rs");
    let mut embedded_assets = std::fs::File::create(
        PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("embedded_assets.rs"),
    )?;
    build_assets::embed_dir(
        &mut embedded_assets,
        "GAMMALOOP_TEMPLATE_ASSETS",
        &manifest.join("assets/embedded/drawing/templates"),
        |path| path.extension().is_some_and(|extension| extension == "typ"),
    )?;
    build_assets::embed_typst_packages(&mut embedded_assets, &manifest.join("typst-packages"))?;

    // The justfile is embedded with `include_bytes!`, which Cargo already tracks. The built-in
    // models are embedded, and tracked, by gammalooprs.
    Ok(())
}
