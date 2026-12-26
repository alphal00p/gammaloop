//! `feynkit-index-model check <model.json> --level schema|run`
//!
//! Checks a format-2 model file and its block
//! `extensions.hepkit_renorm.index_model`: `--level schema` runs `validate`,
//! `--level run` runs `admit_for_run`. The flag is REQUIRED (no silent default;
//! every option is honoured or refused). Exit 0 and `ACCEPT ...` on stdout when
//! the model passes; exit 1 and `REFUSE <name>: <context>` on stderr when it is
//! refused; exit 2 on a usage error.

use std::process::ExitCode;

use feynkit_renorm::index_model::{admit_for_run_text, validate_text};

const USAGE: &str = "usage: feynkit-index-model check <model.json> --level schema|run";

fn main() -> ExitCode {
    // The producers' fields of this process's inputs, the engine's and the fits' window (prime offset 0, the only
    // admitted one); see certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut path = None;
    let mut level = None;
    let mut k = 0;
    if args.first().map(String::as_str) != Some("check") {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    k += 1;
    while k < args.len() {
        match args[k].as_str() {
            "--level" => {
                let Some(v) = args.get(k + 1) else {
                    eprintln!("--level needs a value\n{USAGE}");
                    return ExitCode::from(2);
                };
                if level.replace(v.clone()).is_some() {
                    eprintln!("--level given twice\n{USAGE}");
                    return ExitCode::from(2);
                }
                k += 2;
            }
            a if a.starts_with('-') => {
                eprintln!("unknown option {a}\n{USAGE}");
                return ExitCode::from(2);
            }
            a => {
                if path.replace(a.to_owned()).is_some() {
                    eprintln!("more than one model file\n{USAGE}");
                    return ExitCode::from(2);
                }
                k += 1;
            }
        }
    }
    let (Some(path), Some(level)) = (path, level) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let text = match std::fs::read_to_string(&path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("cannot read {path}: {e}");
            return ExitCode::from(2);
        }
    };
    let result = match level.as_str() {
        "schema" => validate_text(&text),
        "run" => admit_for_run_text(&text),
        other => {
            eprintln!("unknown level {other:?}\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    match result {
        Ok(m) => {
            println!(
                "ACCEPT level={level} file={path} index_model_sha256={} rules={} tensors={} largest_tie_set={}",
                m.fingerprint.as_deref().unwrap_or("none"),
                m.block.as_ref().map_or(0, |b| b.rules.len()),
                m.block.as_ref().map_or(0, |b| b.tensors.len()),
                m.largest_tie_set
            );
            for c in &m.conjugations {
                println!(
                    "conjugate {} -> {} perm {:?} factor {} ({}){}",
                    c.tensor,
                    c.target,
                    c.perm,
                    c.factor,
                    if c.declared { "declared" } else { "derived" },
                    if c.not_checked_by_value {
                        " NOT CHECKED BY VALUE (no concrete model with values of both)".to_owned()
                    } else {
                        format!(" checked by value in {:?}", c.checked_by_value_in)
                    }
                );
            }
            ExitCode::SUCCESS
        }
        Err(r) => {
            eprintln!("REFUSE {}: {}", r.name(), r.context);
            ExitCode::from(1)
        }
    }
}
