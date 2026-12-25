use std::{env, fs::File, path::PathBuf};

// Linked from crates/linnest so the published package carries its own copy.
mod build_assets;

fn main() -> std::io::Result<()> {
    let manifest = PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").expect("manifest directory"));
    println!("cargo:rerun-if-changed=build_assets.rs");
    let mut output = File::create(
        PathBuf::from(env::var_os("OUT_DIR").expect("output directory")).join("embedded_assets.rs"),
    )?;
    build_assets::embed_dir(
        &mut output,
        "TEMPLATE_ASSETS",
        &manifest.join("templates"),
        |_| true,
    )?;
    build_assets::embed_typst_packages(&mut output, &manifest.join("typst-packages"))?;
    Ok(())
}
