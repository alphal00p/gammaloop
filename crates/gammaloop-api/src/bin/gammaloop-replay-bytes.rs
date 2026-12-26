//! `gammaloop-replay-bytes`: replayed records against reference records, byte by byte (the field `gammaloop_id`
//! cut; fail-closed: `gammaloop_api::commands::replay_bytes`).
//!
//! ```text
//! gammaloop-replay-bytes --reference R.jsonl --candidate C.jsonl --out OUT.json
//! ```
//!
//! Exit 0: every line equal; 1: a line different; 2: an error (an unreadable or empty file, a malformed line, an id
//! twice, different id sets: nothing is decided).

use std::path::PathBuf;

use clap::Parser;
use gammaloop_api::commands::replay_bytes::compare_files;

#[derive(Parser)]
#[command(about = "Replayed records against reference records, byte by byte (gammaloop_id cut)")]
struct Cli {
    #[arg(long)]
    reference: PathBuf,
    #[arg(long)]
    candidate: PathBuf,
    #[arg(long)]
    out: PathBuf,
}

fn main() {
    let cli = Cli::parse();
    match compare_files(&cli.reference, &cli.candidate) {
        Ok(comparison) => {
            let text = serde_json::to_string_pretty(&comparison.to_json()).expect("json");
            std::fs::write(&cli.out, format!("{text}\n")).expect("write the comparison");
            println!("{text}");
            std::process::exit(if comparison.all_equal() { 0 } else { 1 });
        }
        Err(error) => {
            eprintln!("gammaloop-replay-bytes: {error:#}");
            std::process::exit(2);
        }
    }
}
