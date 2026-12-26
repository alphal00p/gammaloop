//! `feynkit-rules-min <model.json> <out.json> [<report.json>] [--review <dir> --commit <hash>]`: a
//! model file (format version 2) to its minimal form ([`feynkit_renorm::rules_min`]): every vertex
//! rule with the fewest Lorentz structures and couplings, each checked against the rule it replaces
//! (exact difference and explicit matrices); a rule that fails a check is kept as it is and listed.
//! With `--review <dir>` it also writes `review.json`, its text form and
//! `model_minimal_mapping.json` there ([`feynkit_renorm::rules_min::review`]), naming the commit
//! given by `--commit`. Prints the totals and the sha256 of the written file; exits with status 2
//! when a rule was kept.

use std::io::Write as _;

use sha2::{Digest, Sha256};

fn main() {
    // The producers' fields of this process's inputs, the engine's and the fits' window (prime offset 0, the only
    // admitted one); see certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let mut args: Vec<String> = Vec::new();
    let mut review_dir: Option<String> = None;
    let mut commit = String::from("unknown");
    let mut it = std::env::args();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--review" => review_dir = it.next(),
            "--commit" => commit = it.next().unwrap_or_default(),
            _ => args.push(a),
        }
    }
    if args.len() < 3 {
        eprintln!(
            "usage: feynkit-rules-min <model.json> <out.json> [<report.json>] [--review <dir> --commit <hash>]"
        );
        std::process::exit(1);
    }
    let text = std::fs::read_to_string(&args[1]).unwrap_or_else(|e| {
        eprintln!("{}: {e}", args[1]);
        std::process::exit(1)
    });
    let (out, m) = feynkit_renorm::rules_min::minimise_model_text(&text).unwrap_or_else(|e| {
        eprintln!("{e}");
        std::process::exit(1)
    });
    std::fs::File::create(&args[2])
        .and_then(|mut f| f.write_all(out.as_bytes()))
        .unwrap_or_else(|e| {
            eprintln!("{}: {e}", args[2]);
            std::process::exit(1)
        });
    let sha: String = Sha256::digest(out.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let sum = |f: fn(&feynkit_renorm::rules_min::RuleRecord) -> usize| -> usize {
        m.rules.iter().map(f).sum()
    };
    let structures = |d: &serde_json::Value, k: &str| d[k].as_array().map(|a| a.len()).unwrap_or(0);
    let before: serde_json::Value = serde_json::from_str(&text).unwrap_or_default();
    let after: serde_json::Value = serde_json::from_str(&out).unwrap_or_default();
    println!(
        "rules {} | Lorentz structures per rule {} -> {} | couplings per rule {} -> {} | terms {} -> {} | model tables: structures {} -> {}, couplings {} -> {} | exact ok {} | explicit ok {} | kept as is {} | sha256 {sha}",
        m.rules.len(),
        sum(|r| r.before.0),
        sum(|r| r.after.0),
        sum(|r| r.before.1),
        sum(|r| r.after.1),
        sum(|r| r.before.2),
        sum(|r| r.after.2),
        structures(&before, "lorentz_structures"),
        structures(&after, "lorentz_structures"),
        structures(&before, "couplings"),
        structures(&after, "couplings"),
        m.rules.iter().filter(|r| r.exact).count(),
        m.rules.iter().filter(|r| r.explicit).count(),
        m.kept.len(),
    );
    for (n, why) in &m.kept {
        println!("kept {n}: {why}");
    }
    if let Some(p) = args.get(3) {
        let rep = serde_json::json!({
            "sha256_in": Sha256::digest(text.as_bytes()).iter().map(|b| format!("{b:02x}")).collect::<String>(),
            "sha256_out": sha,
            "rules": m.rules.iter().map(|r| serde_json::json!({
                "rule": r.name, "before": [r.before.0, r.before.1, r.before.2], "after": [r.after.0, r.after.1, r.after.2],
                "exact_difference_zero": r.exact, "explicit_matrices": r.explicit, "flags": r.flags,
            })).collect::<Vec<_>>(),
            "kept": m.kept,
        });
        std::fs::write(p, serde_json::to_string_pretty(&rep).unwrap()).unwrap_or_else(|e| {
            eprintln!("{p}: {e}");
            std::process::exit(1)
        });
    }
    if let Some(dir) = review_dir {
        let sha_in: String = Sha256::digest(text.as_bytes())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        let (doc, md, map) =
            feynkit_renorm::rules_min::review::review(&before, &m, &sha_in, &sha, &commit);
        let dir = std::path::Path::new(&dir);
        let write = |name: &str, body: String| {
            std::fs::write(dir.join(name), body).unwrap_or_else(|e| {
                eprintln!("{name}: {e}");
                std::process::exit(1)
            })
        };
        write("review.json", serde_json::to_string_pretty(&doc).unwrap());
        write("review.md", md);
        write(
            "model_minimal_mapping.json",
            serde_json::to_string_pretty(&map).unwrap(),
        );
    }
    if !m.kept.is_empty() {
        std::process::exit(2);
    }
}
