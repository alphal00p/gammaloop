//! `gammaloop-renorm <plan|drive|worker|merge|report>` with the back-ends of
//! this crate (the synthetic one). The GammaLoop binary runs the same command
//! line as `gammaloop renorm ...` with the back-ends that need the forest.

fn main() {
    let registry = gammaloop_renorm::backend::Registry::with_builtin();
    match gammaloop_renorm::cli::main_with(&registry, std::env::args_os().skip(1)) {
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("gammaloop-renorm: {e:#}");
            std::process::exit(1);
        }
    }
}
