//! `feynkit-multiplet-writer admission-record`: the ONE maker of the model admission records
//! (`feynkit_renorm::model_admission`): the RETROSPECTIVE record (the default kind) and the PRE-USE record (`--kind
//! pre_use`). It reads the regeneration evidence of one model file, every file by its pin, and writes the record only
//! when every check passed: the writer binary and its commit file, the writer's arguments (the first the writer's path;
//! every file argument pinned; no relative path), the receipt's `WRITE_RC=0`, and every regenerated output byte-equal
//! to its original. It runs no writer and decides nothing in a model: the regeneration is the evidence's, made before
//! by the pinned writer. With `--kind pre_use` it also requires: the arguments the DIRECT symbolic write of the order
//! (`write`, every option of `model_admission::DIRECT_WRITE_OPTIONS` once, `--loops direct --generations symbolic
//! --layout multiplet --max-loop-order <order - 1>`); every input file of the write (`--store`, `--producer`, `--base`,
//! `--base-rank-table`) a pinned `--input` whose pin is the write's digest argument, and no other `--input`; the
//! c-composition the write's `--store` and `--producer` with their digests; no `--sealed-plan-sha256`; a rank table;
//! the second write's two outputs in one directory apart from the originals (the resolved paths and the file
//! identities); the launcher's receipt lines `FRESH_DIR=<directory> entries=0` and `WROTE=<path> sha256=<hex>` for both
//! outputs. It then RUNS M13-ng's pre-launch stages (`m13_ng::pre_launch`, unbound; on the DIRECT composition of the
//! order only) on the model against the composition store; a refusal of the stages writes no record.
//!
//! ```text
//! feynkit-multiplet-writer admission-record --model <sealed model> --model-sha256 <hex> --port-model <name> --order <l>
//!     [--sealed-plan-sha256 <hex>] --writer <binary> --writer-sha256 <hex> --writer-commit <40 hex>
//!     --writer-commit-file <file> --arguments <argv.txt> --arguments-sha256 <hex> --receipt <rc.txt>
//!     --receipt-sha256 <hex> --write-log <file> --write-log-sha256 <hex> --script <file> --script-sha256 <hex>
//!     [--input <file>=<hex> ...] --document <regenerated document>
//!     [--rank-table <regenerated table> --rank-table-original <sealed table> --rank-table-original-sha256 <hex>]
//!     [--limit <text> ...] [--kind retrospective|pre_use]
//!     [--composition-store <file> --composition-store-sha256 <hex>
//!      --composition-producer <file> --composition-producer-sha256 <hex>]
//!     --out <record.json>
//! ```
//! The composition options are given together, with `--kind pre_use` only, and are then required. Every reader of the
//! record then states the TRUSTED composition, `--composition-producer-sha256` of this record, outside it (the plan
//! writer's option, the runner's `[backend] model_admission.composition_producer_sha256`). Every option but `--input`
//! and `--limit` at most once; `--out` must not exist (the record is never overwritten). Exit 0 with the record written,
//! 1 on a refusal (by name), 2 on a usage error.

use std::collections::BTreeMap;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use feynkit_renorm::model_admission::{
    Composition, KIND_PRE_USE, KIND_RETROSPECTIVE, MakeInputs, Output, Pinned, make_pre_use_checked, make_retrospective,
};

/// The options given at most once.
const ONCE: [&str; 27] = [
    "--model",
    "--model-sha256",
    "--port-model",
    "--order",
    "--sealed-plan-sha256",
    "--writer",
    "--writer-sha256",
    "--writer-commit",
    "--writer-commit-file",
    "--arguments",
    "--arguments-sha256",
    "--receipt",
    "--receipt-sha256",
    "--write-log",
    "--write-log-sha256",
    "--script",
    "--script-sha256",
    "--document",
    "--rank-table",
    "--rank-table-original",
    "--rank-table-original-sha256",
    "--out",
    "--kind",
    "--composition-store",
    "--composition-store-sha256",
    "--composition-producer",
    "--composition-producer-sha256",
];

/// The options given any number of times.
const REPEATED: [&str; 2] = ["--input", "--limit"];

/// The required options.
const REQUIRED: [&str; 18] = [
    "--model",
    "--model-sha256",
    "--port-model",
    "--order",
    "--writer",
    "--writer-sha256",
    "--writer-commit",
    "--writer-commit-file",
    "--arguments",
    "--arguments-sha256",
    "--receipt",
    "--receipt-sha256",
    "--write-log",
    "--write-log-sha256",
    "--script",
    "--script-sha256",
    "--document",
    "--out",
];

/// The rank-table options, together or none.
const TABLE: [&str; 3] = ["--rank-table", "--rank-table-original", "--rank-table-original-sha256"];

/// The composition options of a pre-use record, together or none; given with `--kind pre_use` only, and then required.
const COMPOSITION: [&str; 4] = [
    "--composition-store",
    "--composition-store-sha256",
    "--composition-producer",
    "--composition-producer-sha256",
];

/// The parsed options: each once-option's value, each repeated option's values in order.
struct Options {
    once: BTreeMap<&'static str, String>,
    inputs: Vec<(PathBuf, String)>,
    limits: Vec<String>,
}

/// Every argument a known option followed by its value; a once-option twice, an unknown option, a missing value, a
/// missing required option or a partial rank-table group refused.
fn parse(args: &[String]) -> Result<Options, String> {
    let mut o = Options { once: BTreeMap::new(), inputs: Vec::new(), limits: Vec::new() };
    let mut k = 0;
    while k < args.len() {
        let name = args[k].as_str();
        let value = args.get(k + 1).ok_or_else(|| format!("option {name} without its value"))?;
        if let Some(n) = ONCE.iter().find(|n| **n == name) {
            if o.once.insert(*n, value.clone()).is_some() {
                return Err(format!("option {name} given twice"));
            }
        } else if name == REPEATED[0] {
            let (path, sha) =
                value.rsplit_once('=').ok_or_else(|| format!("--input {value}: not <file>=<sha256>"))?;
            o.inputs.push((PathBuf::from(path), sha.to_owned()));
        } else if name == REPEATED[1] {
            o.limits.push(value.clone());
        } else {
            return Err(format!("unknown option {name}"));
        }
        k += 2;
    }
    if let Some(n) = REQUIRED.iter().find(|n| !o.once.contains_key(**n)) {
        return Err(format!("option {n} is required"));
    }
    let given = TABLE.iter().filter(|n| o.once.contains_key(**n)).count();
    if given != 0 && given != TABLE.len() {
        return Err(format!("the options {TABLE:?} are given together or not at all"));
    }
    let kind = o.once.get("--kind").map_or(KIND_RETROSPECTIVE, String::as_str);
    if kind != KIND_RETROSPECTIVE && kind != KIND_PRE_USE {
        return Err(format!("--kind {kind}: not {KIND_RETROSPECTIVE} or {KIND_PRE_USE}"));
    }
    let given = COMPOSITION.iter().filter(|n| o.once.contains_key(**n)).count();
    match (kind == KIND_PRE_USE, given) {
        (true, n) if n == COMPOSITION.len() => {}
        (false, 0) => {}
        (true, _) => return Err(format!("--kind {KIND_PRE_USE} requires the options {COMPOSITION:?}")),
        (false, _) => return Err(format!("the options {COMPOSITION:?} are read with --kind {KIND_PRE_USE} only")),
    }
    Ok(o)
}

/// `admission-record` (see the module).
pub fn run(args: &[String]) -> ExitCode {
    let o = match parse(args) {
        Ok(o) => o,
        Err(e) => {
            eprintln!("REFUSE usage: {e}");
            return ExitCode::from(2);
        }
    };
    let v = |n: &str| o.once.get(n).map(String::as_str);
    let p = |n: &str| v(n).map(Path::new);
    let order = match v("--order").map(str::parse::<u32>) {
        Some(Ok(l)) => l,
        _ => {
            eprintln!("REFUSE usage: --order is not a loop order");
            return ExitCode::from(2);
        }
    };
    let out = PathBuf::from(v("--out").unwrap_or_default());
    if out.exists() {
        eprintln!("REFUSE usage: --out {} exists (a record is never overwritten)", out.display());
        return ExitCode::from(2);
    }
    let pinned = |path: &str, sha: &str| match (p(path), v(sha)) {
        (Some(path), Some(sha256)) => Some(Pinned { path, sha256 }),
        _ => None,
    };
    let rank_table = match (p("--rank-table"), pinned("--rank-table-original", "--rank-table-original-sha256")) {
        (Some(regenerated), Some(original)) => Some(Output { regenerated, original }),
        _ => None,
    };
    let (Some(model), Some(writer), Some(arguments), Some(receipt), Some(write_log), Some(script)) = (
        pinned("--model", "--model-sha256"),
        pinned("--writer", "--writer-sha256"),
        pinned("--arguments", "--arguments-sha256"),
        pinned("--receipt", "--receipt-sha256"),
        pinned("--write-log", "--write-log-sha256"),
        pinned("--script", "--script-sha256"),
    ) else {
        eprintln!("REFUSE usage: a required option is missing");
        return ExitCode::from(2);
    };
    let inp = MakeInputs {
        model,
        port_model: v("--port-model").unwrap_or_default(),
        order,
        sealed_plan_sha256: v("--sealed-plan-sha256"),
        writer,
        writer_commit: v("--writer-commit").unwrap_or_default(),
        writer_commit_file: p("--writer-commit-file").unwrap_or(Path::new("")),
        arguments,
        receipt,
        write_log,
        script,
        inputs: o.inputs.iter().map(|(path, sha)| Pinned { path: path.as_path(), sha256: sha.as_str() }).collect(),
        document: p("--document").unwrap_or(Path::new("")),
        rank_table,
        limits: o.limits.clone(),
    };
    let made = match (pinned("--composition-store", "--composition-store-sha256"), pinned("--composition-producer", "--composition-producer-sha256")) {
        (Some(store), Some(producer)) => make_pre_use_checked(&inp, &Composition { store, producer }),
        _ => make_retrospective(&inp),
    };
    let bytes = match made {
        Ok(b) => b,
        Err(r) => {
            eprintln!("REFUSE {r}");
            return ExitCode::from(1);
        }
    };
    let written = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&out)
        .and_then(|mut f| f.write_all(&bytes).and_then(|()| f.sync_all()));
    match written {
        Ok(()) => {
            println!(
                "admission-record: {} sha256 {} ({} bytes)",
                out.display(),
                feynkit_renorm::certificate::sha256_hex(&bytes),
                bytes.len()
            );
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("REFUSE write: {}: {e}", out.display());
            ExitCode::from(1)
        }
    }
}
