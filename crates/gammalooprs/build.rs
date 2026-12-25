fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("cargo:rerun-if-env-changed=EXTRA_MACOS_LIBS_FOR_GNU_GCC");

    #[cfg(target_os = "macos")]
    if std::env::var_os("EXTRA_MACOS_LIBS_FOR_GNU_GCC").is_some() {
        println!("cargo:rustc-link-lib=gcc_s");
        println!("cargo:rustc-link-lib=gcc");
        println!("cargo:rustc-link-lib=gfortran");
    }

    // `include_dir!` does not tell Cargo which files it embedded. `assets/models/json` links to
    // the workspace's built-in models, so follow it and track every model file.
    let models = std::path::Path::new("assets/models/json");
    println!("cargo:rerun-if-changed={}", models.display());
    for entry in walkdir::WalkDir::new(models).follow_links(true) {
        let entry = entry?;
        if entry.file_type().is_file() {
            println!("cargo:rerun-if-changed={}", entry.path().display());
        }
    }
    Ok(())
}
