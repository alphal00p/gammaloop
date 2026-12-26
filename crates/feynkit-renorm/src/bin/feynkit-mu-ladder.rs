//! `feynkit-mu-ladder`: the validation ladder's rungs that had no tool (`feynkit_renorm::mu_ladder`).
//!
//! ```text
//! feynkit-mu-ladder rung-g --model M --component-model MJ --pairing PAIRING --order L --dots DIR --out DIR
//!                          [--plan2 PLAN2] [--class "W W" ...] [--jobs N]
//!     every class directory of DIR (multiplet DOTs and graphs.json) against the component graphs of each tuple:
//!     the groups of PLAN2 (a component plan /2 of MJ: its representative tuples), else every component tuple;
//!     DIR_OUT/<class>.json per class (resumable: an existing file is kept), DIR_OUT/summary.json at the end.
//! ```
//!
//! Every option is read through the one parser `feynkit_renorm::cli_args`. The header of every output states the
//! build's commit (`feynkit_renorm::build_identity::build_commit`).
//!
//! THE ENTRY of the solve is `order-step` / `order1-step` (full and `--admission-only`) and `compare-stores`; every
//! other command is a development tool outside the entry's contract (`COMMANDS`). THE READING RULE of a step's
//! outputs: a store is valid only together with the report of the same invocation, which states the store's sha256; a
//! store without that report is an unfinished invocation. A step's output directory must not exist or must be empty
//! (refused otherwise, before any input is opened), so that the report beside a store is always the report of the
//! invocation that wrote that store.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use feynkit_renorm::cli_args::Args;
use feynkit_renorm::cli_io::{self, Scope, direct_output_dir, output_dir_why_not, write_file};
use feynkit_renorm::mu_ladder::provenance::Outcome;
use feynkit_renorm::mu_ladder::rung_g::{Ctx, Side, run_class};
use rayon::prelude::*;
use serde_json::{Value, json};

type Res<T> = Result<T, String>;



/// THE BOUNDARY, in ONE place: every command of this binary, its scope and its function. The ENTRY is `order-step`
/// and `order1-step` (full and `--admission-only`, at every order), `compare-stores` and the direct closing's
/// entries `direct-step`, `direct-composition`, the post-solve `direct-stage4-check` and the F1 comparison
/// `direct-f1-compare`; every other command is a DEVELOPMENT TOOL. `main` dispatches through this table only, and
/// the one writer of reports marks a development tool's report from it.
const COMMANDS: [(&str, Scope, fn(&[String]) -> Res<()>); 24] = [
    ("order-step", Scope::Entry, order_step_cmd),
    ("order1-step", Scope::Entry, order1_step),
    ("compare-stores", Scope::Entry, compare_stores_cmd),
    ("direct-step", Scope::Entry, direct_step_cmd),
    ("direct-composition", Scope::Entry, direct_composition_cmd),
    ("direct-stage4-check", Scope::Entry, direct_stage4_check_cmd),
    ("direct-f1-compare", Scope::Entry, direct_f1_compare_cmd),
    ("partial-step", Scope::DevelopmentTool, partial_step_cmd),
    ("convert-store", Scope::DevelopmentTool, convert_store_cmd),
    ("cycle-route", Scope::DevelopmentTool, cycle_route_cmd),
    ("key-census", Scope::DevelopmentTool, key_census),
    ("key-zero-test", Scope::DevelopmentTool, key_zero_test),
    ("graph-rules", Scope::DevelopmentTool, graph_rules),
    ("transverse", Scope::DevelopmentTool, transverse),
    ("rung-g", Scope::DevelopmentTool, rung_g),
    ("same-records", Scope::DevelopmentTool, same_records),
    ("map-keys", Scope::DevelopmentTool, map_keys),
    ("record-zeros", Scope::DevelopmentTool, record_zeros),
    ("transverse-coefficient", Scope::DevelopmentTool, transverse_coefficient),
    ("plant-plan", Scope::DevelopmentTool, plant_plan_cmd),
    ("plant-model", Scope::DevelopmentTool, plant_model),
    ("plant-json", Scope::DevelopmentTool, plant_json),
    ("direct-sources", Scope::DevelopmentTool, direct_sources_cmd),
    ("direct-admission", Scope::DevelopmentTool, direct_admission_cmd),
];

/// The scope of the command this process runs (set once by `main` from [`COMMANDS`]).
static SCOPE: std::sync::OnceLock<Scope> = std::sync::OnceLock::new();

/// The scope of the command this process runs, for [`cli_io::sealed_report_text`]: as before the move, a scope not
/// set reads as NOT the entry (the report is marked a development tool's, never evidence by itself).
fn scope() -> Scope {
    match SCOPE.get() {
        Some(s) => *s,
        None => Scope::DevelopmentTool,
    }
}

fn main() {
    // The producers' fields of this process's OWN inputs, the engine's and the fits' window (prime offset 0);
    // order-step and partial-step bind their inputs' own (their offset and the lower store's chain) to the call; see
    // certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some((_, scope, command)) = args.first().and_then(|c| COMMANDS.iter().find(|(n, _, _)| n == c)) else {
        let entry: Vec<&str> = COMMANDS.iter().filter(|c| c.1 == Scope::Entry).map(|c| c.0).collect();
        let tools: Vec<&str> = COMMANDS.iter().filter(|c| c.1 == Scope::DevelopmentTool).map(|c| c.0).collect();
        eprintln!(
            "usage: feynkit-mu-ladder <command> ... (see the code); the entry: {}; development tools: {}",
            entry.join(", "),
            tools.join(", ")
        );
        std::process::exit(1);
    };
    let _ = SCOPE.set(*scope);
    std::process::exit(run(command(&args[1..])));
}

fn run(r: Res<()>) -> i32 {
    match r {
        Ok(()) => {
            let unread = feynkit_renorm::cli_args::unread_options();
            if unread.is_empty() {
                0
            } else {
                eprintln!("feynkit-mu-ladder: option(s) {} given and never read: REFUSED", unread.join(", "));
                2
            }
        }
        Err(e) => {
            eprintln!("feynkit-mu-ladder: {e}");
            2
        }
    }
}

/// The three basis files of the order loop under a fixtures directory, named for the port model
/// (`order_loop::BasesPaths::under`: `bases/<model>_counterterm_Q.json.gz`, `bases/<model>_breaking_N.json.gz`,
/// `bases_rows/singular<multiplicity>.json.gz`; for `sm_one_family` the three names read before).
fn bases_under(dir: &Path, model: &feynkit_renorm::spec::Model) -> feynkit_renorm::order_loop::BasesPaths {
    feynkit_renorm::order_loop::BasesPaths::under(dir, model)
}

/// Whether the port model of `--port-model` has a SYMBOLIC multiplicity (`sm_ng`), decided from its specification
/// before any file is opened.
fn symbolic_port(a: &Args) -> Res<bool> {
    let name = a.one("port-model")?;
    let spec = feynkit_renorm::spec::Model::builtin_spec(name).map_err(|e| format!("--port-model {name:?}: {e}"))?;
    Ok(matches!(spec.generations, feynkit_renorm::spec::Multiplicity::Symbol(_)))
}

/// `--sampling-margin K` of a symbolic port model (default 0): the margin over the step's sampling minimum
/// (`classes::step_model`), recorded in the report's header (`port_sampling`).
fn sampling_margin(a: &Args) -> Res<Option<usize>> {
    a.opt("sampling-margin")?
        .map(|t| t.parse::<usize>().map_err(|e| format!("--sampling-margin {t:?}: {e}")))
        .transpose()
}

/// The refusal of a comparison store for a symbolic port model: `sm_ng` has no verified component store, and its
/// store is compared by its own tool (`feynkit-ng-compare`), never by the step's producer comparison.
const SYMBOLIC_NO_COMPARE: &str = "a store of a symbolic port model (no verified component store) is compared by its own tool (feynkit-ng-compare), not by the step (refused)";

/// `order-step --port-model NAME --model M --classes DIR --plan PLAN3 --bases DIR --order L --target T [--lower STORE
///  --lower-producer REPORT --lower-producer-sha256 HEX] --verdict BINDING --verdict-sha256 HEX [--row-form F]
///  [--component-model MJ --component-model-receipt RECEIPT] [--admission-only] [--compare-store STORE ...] --out DIR`:
///  the order-L step on class records (`mu_ladder::order_l::order_step`), on the HASH CHAIN(module docs of
///  `mu_ladder::binding`): `--verdict` the run's binding (its gate verdict; at order 1 the index of the rehearsal) and
///  `--verdict-sha256` its pin, both REQUIRED; the plan against the digest the verdict states; of `--classes DIR` only
///  `DIR/<id>/class_record.json` of each class the binding names, each against the digest it states (nothing of DIR is
///  listed). No run directory is given or read. `--lower` the NATIVE store of the orders below (required at L >= 2,
///  absent at L = 1, read by `OrderStore::from_native_json`: a store of the oracle's format is refused), bound by its
///  producer's report `--lower-producer` and that report's pin `--lower-producer-sha256`; `--row-form` the run's row
///  form (default `exact_rank`); `--component-model` the run's component model file (required at L >= 2:
///  `order_l::admit_run_model`) and `--component-model-receipt` its publication receipt (required with it:
///  `writer::receipt`: absent only for the two pinned model files, `order_l::R_PIN`, refused `ReceiptMissing` by the
///  library otherwise); `--admission-only` stops after the reading and the admissions. Writes
///  `DIR/order<L>_T<T>_step.json` and (unless admission-only) the native store `DIR/store_o<L>_T<T>.json`; with
///  `--compare-store`, the store compared by value with each store given (read for cross-validation, either format;
///  `pass` requires every comparison to pass). This command reads only the binding; every other file of the chain is
///  read by the library after its parent is verified and decoded after its own digest is (verdict, plan, model,
///  records; producer report, lower store); the component model only after the pin is verified, and the output
///  directory only after the step returns. The header states the sha256 of every input read as given, computed on the
///  bytes decoded: the three basis files (compressed), the component model, the plan. The report's `provenance.final`
///  is the one rule's (`mu_ladder::provenance`): true only when this invocation wrote the store with every check passed
///  and the inputs allow it (`provenance.inputs_allow_final`); an admission-only report is never final.
///
/// A SYMBOLIC port model (`sm_ng`): the model is built at the step's sampling size (`classes::step_model`: the sampling
/// minimum of order L derived from the model's enumeration plus `--sampling-margin K`, default 0, read only for such a
/// model; both in the header's `port_sampling`), its basis files are `--bases
/// DIR/bases/<model>_{counterterm_Q,breaking_N}.json.gz` and `DIR/bases_rows/singular<symbol>.json.gz`
/// (`BasesPaths::under`), and `--compare-store` is refused (`feynkit-ng-compare` compares its store).
///
/// `--breaking-out FILE` (full step only): writes `X_L` as the step formed it, whole and per ghost-number-1 fit class
/// (`order_l::breaking_out`); the report is unchanged. FILE and `FILE.tmp` must not exist, FILE's directory must, and
/// FILE must lie outside `--out` (neither inside it nor an ancestor of it; `cli_io::side_file_why_not`), all refused
/// before any input is opened; `publish` writes FILE first, exclusively (`cli_io::write_new_file`: never replacing),
/// after the report is sealed, then the store and the report LAST, and removes FILE again when the store or the report
/// cannot be written. FILE does not end in a separator or `/.`; the check binds FILE's directory (its path and
/// identity), into which alone FILE is written; beside FILE the store and the report are written exclusively too (an
/// occupied name fails, never replaced); FILE is removed only while it is still the file this invocation made
/// (`cli_io::withdraw_new_file`). These are decisions under `cli_io`'s SINGLE-WRITER contract (no other process changes
/// the invocation's directories or their ancestors, writes in them, or recycles the identities of its files while it
/// runs; path-based snapshots, no guarantee against such a mutator); the report's hard link is the last fallible step:
/// a report once published stays with every other output, and the exit is its `pass`.
fn order_step_cmd(args: &[String]) -> Res<()> {
    let a = Args::parse(
        args,
        &["admission-only"],
        &["port-model", "model", "classes", "plan", "bases", "order", "target", "lower", "verdict",
          "verdict-sha256", "row-form", "component-model", "component-model-receipt", "compare-store", "lower-producer", "lower-producer-sha256", "seed", "prime-offset", "sampling-margin", "out", "breaking-out"],
    )?;
    // RULE 1: the options THIS invocation reads, decided from the order and the mode before any file is opened: the
    // lower store's three options and the component model only at order >= 2; the comparison stores only when the
    // full step runs; any other option given is refused here. The REQUIRED ones of this order, the root's pin
    // first, refused missing before any file is opened
    a.requires(&["order", "target"])?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let target: u32 = a.one("target")?.parse().map_err(|e| format!("--target: {e}"))?;
    let only = a.flag("admission-only")?;
    let mut reads = vec!["port-model", "model", "classes", "plan", "bases", "order", "target", "verdict", "verdict-sha256",
        "row-form", "seed", "prime-offset", "out", "admission-only"];
    let mut required = vec!["verdict-sha256", "verdict", "plan", "model", "classes", "bases", "port-model", "order", "target", "out"];
    if order >= 2 {
        reads.extend(["lower", "lower-producer", "lower-producer-sha256", "component-model", "component-model-receipt"]);
        // The receipt is read when given; its absence is the library's to refuse (the pin admits its two files only)
        required.extend(["lower-producer-sha256", "lower-producer", "lower", "component-model"]);
    }
    // A symbolic port model reads its sampling margin and never a comparison store
    let symbolic = a.given("port-model") && symbolic_port(&a)?;
    if symbolic && a.given("compare-store") {
        return Err(format!("--compare-store: {SYMBOLIC_NO_COMPARE}"));
    }
    if symbolic {
        reads.push("sampling-margin");
    }
    if !only && !symbolic {
        reads.push("compare-store");
    }
    // The step's X_L as a side file, only when the full step runs
    if !only {
        reads.push("breaking-out");
    }
    a.reads(&reads)?;
    a.requires(&required)?;
    let margin = if symbolic { sampling_margin(&a)? } else { None };
    let lower = if order >= 2 { a.opt("lower")?.map(str::to_owned) } else { None };
    let compare = if only || symbolic { Vec::new() } else { a.many("compare-store")? };
    let verdict = a.opt("verdict")?.map(str::to_owned);
    let mj = if order >= 2 { a.opt("component-model")?.map(str::to_owned) } else { None };
    let mj_receipt = if order >= 2 { a.opt("component-model-receipt")?.map(str::to_owned) } else { None };
    let rf = a.opt("row-form")?.unwrap_or("exact_rank").to_owned();
    run_step(&a, order, target, lower.as_deref(), verdict.as_deref(), (mj.as_deref(), mj_receipt.as_deref()), &rf, only, &compare, sampling_options(&a)?, margin)
}

/// The binding options of a step: `--verdict FILE` (read as bytes) and `--verdict-sha256 HEX` (its pin), both
/// required and refused by name when absent; the LIBRARY admits them (`order_l::VerifiedBinding`).
fn binding_options(a: &Args, verdict_path: Option<&str>) -> Res<(Vec<u8>, String)> {
    // the pin first, the file it pins only then (the entry commands refuse both missing earlier, `Args::requires`)
    let pin = a.opt("verdict-sha256")?.ok_or("BindingNotPinned: the binding's pin (--verdict-sha256: the digest that was accepted) is required (refused)")?;
    let p = verdict_path.ok_or("NoVerdict: the run's binding (--verdict: its gate verdict; at order 1 the run's outputs index) is required (refused)")?;
    let bytes = std::fs::read(p).map_err(|e| format!("{p}: {e}"))?;
    Ok((bytes, pin.to_owned()))
}

/// The seed and the prime offset of the matching context (the independent repeat): `--seed N` and `--prime-offset
/// K`, each optional, 0 by default (every earlier output's).
fn sampling_options(a: &Args) -> Res<feynkit_renorm::mu_ladder::order_l::Sampling> {
    let seed = a.opt("seed")?.map(|s| s.parse::<u64>().map_err(|e| format!("--seed {s}: {e}"))).transpose()?.unwrap_or(0);
    let prime_offset = a.opt("prime-offset")?.map(|s| s.parse::<usize>().map_err(|e| format!("--prime-offset {s}: {e}"))).transpose()?.unwrap_or(0);
    // The offset is admitted here, before anything is read
    feynkit_renorm::mu_ladder::order_l::Sampling::new(seed, prime_offset)
}

/// The lower store's producer report and its pin: `--lower-producer REPORT` and `--lower-producer-sha256 HEX`, the
/// pin required with the report; the report's PATH (the library reads it against the pin before anything else of
/// the lower store).
fn producer_paths(a: &Args) -> Res<Option<(PathBuf, String)>> {
    match (a.opt("lower-producer")?, a.opt("lower-producer-sha256")?) {
        (None, None) => Ok(None),
        (Some(rp), Some(pin)) => Ok(Some((PathBuf::from(rp), pin.to_owned()))),
        (Some(_), None) => Err("LowerProducerNotPinned: --lower-producer needs --lower-producer-sha256, the pin of that report (refused)".into()),
        (None, Some(_)) => Err("--lower-producer-sha256 without --lower-producer (refused)".into()),
    }
}

#[allow(clippy::too_many_arguments)]
fn run_step(
    a: &Args,
    order: u32,
    target: u32,
    lower_path: Option<&str>,
    verdict_path: Option<&str>,
    (mj_path, mj_receipt): (Option<&str>, Option<&str>),
    rf: &str,
    admission_only: bool,
    compare: &[String],
    sampling: feynkit_renorm::mu_ladder::order_l::Sampling,
    margin: Option<usize>,
) -> Res<()> {
    use feynkit_renorm::mu_ladder::order_l::{StepInputs, order_step};
    use feynkit_renorm::store::OrderStore;
    // Before any input is opened: the step's output directory must not exist or must be empty
    let out = PathBuf::from(a.one("out")?);
    fresh_output_dir(&out)?;
    // The side file of X_L, refused before any input is opened when it or its staging name exists, when its directory
    // does not, or when it overlaps the output directory (`cli_io::side_file_why_not`) read only where given: the
    // order-1 step does not declare it (every subcommand that declares it refuses it given and not read,
    // `Args::reads`, and one that does not refuses it given, `Args::parse`)
    let breaking_out = if a.given("breaking-out") { a.opt("breaking-out")?.map(PathBuf::from) } else { None };
    // The check BINDS the side file's directory; `publish` writes the side file into that directory only, and the
    // store and the report beside it exclusively
    let side_dir = match &breaking_out {
        Some(b) => Some(cli_io::side_file_why_not(b, &out).map_err(|why| {
            format!("--breaking-out {}: {why}: REFUSED before any input is opened", b.display())
        })?),
        None => None,
    };
    let port_name = a.one("port-model")?;
    // A symbolic port model at the step's sampling size; a numeric one as built
    let (model, port_sampling) = feynkit_renorm::classes::step_model(port_name, order, margin)
        .map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    // the chain's files are given to the library as PATHS: it opens each only after its parent is verified, and decodes
    // it only after its own digest is; this command opens none of them
    let model_path = PathBuf::from(a.one("model")?);
    // the records' directory: the library reads only <dir>/<id>/class_record.json of each class the binding names
    let classes = PathBuf::from(a.one("classes")?);
    let plan_path = PathBuf::from(a.one("plan")?);
    // the lower store, its producer's report and that report's pin, as paths and the pin
    let (lower_store, producer) = match (order, lower_path) {
        (1, None) => (None, None),
        (1, Some(_)) => return Err("--lower at order 1: the store of the orders below 1 is empty (refused)".into()),
        (_, None) => return Err(format!("NoLowerStore: order {order} needs --lower (the native store of the orders below), --lower-producer (its producer's report) and --lower-producer-sha256 (that report's pin)")),
        (_, Some(p)) => {
            let pr = producer_paths(a)?.ok_or("NoLowerProducer: --lower needs --lower-producer, the report of the step that produced the lower store, and its pin --lower-producer-sha256 (refused)")?;
            (Some(PathBuf::from(p)), Some(pr))
        }
    };
    let lower_input = match (&lower_store, &producer) {
        (Some(s), Some((r, pin))) => Some(feynkit_renorm::mu_ladder::order_l::LowerInput {
            store: s,
            producer: r,
            producer_pin: pin,
        }),
        _ => None,
    };
    // the binding (the chain's root) read once, as bytes, with its pin: the library verifies it first; the component
    // model is passed as a PATH, read by the library only after the pin and the chain are verified, and the output
    // directory is created only after the step returns
    let (bytes, pin) = binding_options(a, verdict_path)?;
    // A symbolic port model's bases must have been generated at the step's sampling size (their manifest). The
    // library's order_step admits them, after the binding, the plan and the model file are verified, and binds the
    // digests it decodes to the manifest's; this command passes the directory only
    let bases_dir = PathBuf::from(a.one("bases")?);
    let mj_file = mj_path.map(PathBuf::from);
    let mj_receipt_file = mj_receipt.map(PathBuf::from);
    let inp = StepInputs {
        model: &model,
        model_file: &model_path,
        classes_dir: &classes,
        bases: bases_under(&bases_dir, &model),
        bases_dir: Some(&bases_dir),
        order,
        target,
        lower: lower_input,
        plan_file: &plan_path,
        row_form: rf,
        binding: feynkit_renorm::mu_ladder::order_l::BindingInput { bytes: &bytes, pin: &pin },
        component_model: mj_file.as_deref(),
        component_model_receipt: mj_receipt_file.as_deref(),
        admission_only,
        sampling,
    };
    let (mut report, solved) = order_step(&inp)?;
    // the library's admission of the bases (a symbolic model; null otherwise): stated in the header, as before
    let bases_sampling = report["inputs"].as_object_mut().and_then(|o| o.remove("bases_sampling")).filter(|v| !v.is_null());
    // RULE 2: every input before the first output. The comparison stores are read, hashed and decoded NOW (after the
    // chain was verified in order_step), the store serialised and every comparison computed, before anything is
    // written; `publish` then writes the store and the report, the report last
    let mut pass = true;
    let mut store_out: Option<(PathBuf, String)> = None;
    if let Some(solved) = &solved {
        let store_path = out.join(format!("store_o{order}_T{target}.json"));
        let text = solved.order.store.to_native_json().map_err(|e| e.to_string())?;
        report["store"] = json!({"path": store_path.display().to_string(), "format": feynkit_renorm::store::NATIVE_STORE_FORMAT,
            "sha256": feynkit_renorm::group_graphs::sha256_hex(text.as_bytes())});
        let mut cmps = serde_json::Map::new();
        for c in compare {
            let t = read(c)?;
            let other = OrderStore::from_json(&model, &t).map_err(|e| format!("--compare-store {c}: {e}"))?;
            let r = feynkit_renorm::mu_ladder::order1::compare_stores(&model, &solved.order.store, &other)?;
            pass &= r["pass"] == true;
            eprintln!("compared with {c} (sha256 {}): pass {}, {} equal, {} differ, {} undecided", &feynkit_renorm::group_graphs::sha256_hex(t.as_bytes())[..12],
                r["pass"], r["equal"], r["differ"].as_array().map_or(0, Vec::len), r["undecided"].as_array().map_or(0, Vec::len));
            cmps.insert(format!("{c} (sha256 {})", feynkit_renorm::group_graphs::sha256_hex(t.as_bytes())), r);
        }
        if !compare.is_empty() {
            report["comparisons"] = Value::Object(cmps);
        }
        store_out = Some((store_path, text));
    }
    report["pass"] = json!(pass);
    // the header: every input's sha256 as the library computed it on the very bytes it decoded (the three basis files
    // among them)
    let inputs = report["inputs"].clone();
    report["header"] = json!({
        "tool": "feynkit-mu-ladder order-step",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "model_file_sha256": inputs["model"]["sha256"],
        "lower_store_sha256": inputs["lower_store"]["sha256"],
        "lower_producer_pin": producer.as_ref().map(|(_, p)| p.clone()),
        "binding": report["binding"].clone(),
        "component_model_sha256": inputs["component_model"],
        "component_model_receipt_sha256": inputs["component_model_receipt"],
        "plan_sha256": inputs["plan"]["sha256"],
        "bases_sha256": inputs["bases"],
        "port_model": port_name,
        "classes_dir": classes.display().to_string(),
        "store_validity": STORE_VALIDITY,
    });
    // How a symbolic port model was sampled (absent for a numeric one)
    if let Some((step, size)) = &port_sampling {
        report["header"]["port_sampling"] = feynkit_renorm::classes::sampling_record(step, size);
    }
    if let Some(b) = bases_sampling {
        report["header"]["bases_sampling"] = b;
    }
    let name = format!("order{order}_T{target}_step.json");
    // the report's own flag, by the one rule for what THIS invocation did: the full step, whose store `publish`
    // writes BEFORE this report (the report exists only if the store was written), with every check passed (then
    // final as far as the inputs allow); or admission only
    let store_written = store_out.is_some();
    let outcome = if solved.is_some() {
        Outcome::Step { store_written, checks_passed: pass }
    } else {
        Outcome::AdmissionOnly
    };
    eprintln!("order-step: order {order}, target {target}: {}; checks {}; pass {pass}",
        if solved.is_some() { "solved" } else { "admitted (no fit)" }, report["loop_checks"]);
    // X_L of the step (the D-dimensional checks and the restoring solve takes), formed before anything is written;
    // the report's bytes are the same with or without the flag. A failure to form it is refused before any output;
    // `publish` writes it first, exclusively, once the report is sealed
    let side = match (&breaking_out, &solved, &side_dir) {
        (Some(b), Some(s), Some(d)) => Some((b.clone(), d, (|| -> Res<String> {
            let mut v = feynkit_renorm::mu_ladder::order_l::breaking_out(&model, &s.restoring.breaking)?;
            let class_count = v["class_count"].clone();
            v["header"] = json!({
                "what": "X_L of the order step (order_loop::loop_order_step_solving's x: restoring_input, or restoring_input_direct on direct data), canonical Symbolica text; never -b DeltaS",
                "build_commit": report["header"]["build_commit"], "port_model": port_name, "order": order, "target": target,
                "model_file_sha256": report["header"]["model_file_sha256"], "store_sha256": report["store"]["sha256"],
                "plan_sha256": report["header"]["plan_sha256"], "verdict_sha256": report["binding"]["sha256"],
                "value_form": report["solve_admission"]["value_form"], "class_count": class_count,
            });
            serde_json::to_string_pretty(&v).map_err(|e| e.to_string())
        })().map_err(|e| format!("--breaking-out {}: {e}", b.display()))?)),
        _ => None,
    };
    publish(side.as_ref().map(|(b, d, t)| (b.as_path(), t.as_str(), *d)), store_out.as_ref().map(|(p, t)| (p.as_path(), t.as_str())), &out.join(&name), &report, outcome)
}

/// `order1-step --port-model NAME --model M --classes DIR --store VERIFIED --bases DIR --plan PLAN3 --verdict BINDING
/// --verdict-sha256 HEX --out DIR` (`--verdict` required: the run's gate verdict, or the order-1 run's merged outputs
/// index; the pin `--verdict-sha256` required; no `--run`): rung 1 (`mu_ladder::order1`): `order-step` at order 1,
/// target 2, compared with the verified store; the fixed empty-class rule (a class the plan refused is refused, never
/// zero). A SYMBOLIC port model (`sm_ng`): no `--store` (refused: there is no verified component store;
/// `feynkit-ng-compare` compares), `--sampling-margin K` instead (as `order-step`).
fn order1_step(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["port-model", "model", "classes", "store", "bases", "out", "plan", "verdict", "verdict-sha256", "sampling-margin"])?;
    // A numeric port model reads the verified component store it is compared with (`--store`); a symbolic one
    // (`sm_ng`) has none (refused) and reads its sampling margin instead
    let symbolic = a.given("port-model") && symbolic_port(&a)?;
    if symbolic && a.given("store") {
        return Err(format!("--store: {SYMBOLIC_NO_COMPARE}"));
    }
    let mut reads = vec!["port-model", "model", "classes", "bases", "out", "plan", "verdict", "verdict-sha256"];
    reads.push(if symbolic { "sampling-margin" } else { "store" });
    a.reads(&reads)?;
    // Every option of order1-step is required, the root's pin first
    if symbolic {
        a.requires(&["verdict-sha256", "verdict", "plan", "model", "classes", "bases", "port-model", "out"])?;
    } else {
        a.requires(&["verdict-sha256", "verdict", "plan", "model", "classes", "bases", "store", "port-model", "out"])?;
    }
    let store = if symbolic { Vec::new() } else { vec![a.one("store")?.to_owned()] };
    let margin = if symbolic { sampling_margin(&a)? } else { None };
    // the binding of the records is required: the run's gate verdict or, at order 1, its outputs index
    let verdict = a.one("verdict")?.to_owned();
    run_step(&a, 1, 2, None, Some(&verdict), (None, None), "exact_rank", false, &store, feynkit_renorm::mu_ladder::order_l::Sampling::default(), margin)
}

/// `plant-plan --plan P --model M --port-model NAME (--refuse ID | --relabel ID --from ID2 | --alias ID [--position
/// first|last] | --permute ID) --out FILE` (`--alias`, `--permute`): a PLANTED copy of a plan /3 for the controls:
/// `--refuse ID` the class ID refused (`undecided_empty`), its basis and proof removed; `--relabel ID --from ID2` the
/// class ID given the particle tuple of ID2 under its own field labels, status proved empty, no graph, and its proof
/// RE-MADE for that document by the plan's own function (`plan3::empty_proof`), as a forger would; the totals
/// recomputed (`Plan3::to_json`). No '-' in FILE.
fn plant_plan_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::plan3::{ClassRefusalRef, ClassStatus, Plan3, ProofContext, empty_proof};
    let a = Args::parse(args, &[], &["plan", "model", "port-model", "refuse", "relabel", "from", "alias", "position", "permute", "out"])?;
    // rule 1: `--from` is read only with `--relabel`, `--position` only with `--alias`
    let mut reads = vec!["plan", "model", "port-model", "refuse", "relabel", "alias", "permute", "out"];
    if a.given("relabel") {
        reads.push("from");
    }
    if a.given("alias") {
        reads.push("position");
    }
    a.reads(&reads)?;
    let out = a.one("out")?;
    if Path::new(out).file_name().is_some_and(|n| n.to_string_lossy().contains('-')) {
        return Err("--out: a file name holds no '-'".into());
    }
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let mut plan = Plan3::read(&read(a.one("plan")?)?).map_err(|e| e.to_string())?;
    let model_text = read(a.one("model")?)?;
    let port_name = a.one("port-model")?;
    let port = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| e.to_string())?;
    let scheme = feynkit_renorm::group_graphs::Scheme::from_text(&model_text).map_err(|e| e.to_string())?;
    let rules = feynkit_renorm::empty_groups::RuleSet::from_text(&model_text)?;
    let cycle = feynkit_renorm::one_loop_route::CycleRules::from_text(&model_text)?;
    let ctx = ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: Some(&cycle) };
    let order = plan.header.order;
    let pos = |id: &str, p: &Plan3| p.classes.iter().position(|c| c.id == id).ok_or_else(|| format!("no class {id}"));
    if let Some(id) = a.opt("refuse")? {
        let k = pos(id, &plan)?;
        let c = &mut plan.classes[k];
        c.status = Some(ClassStatus::Refused);
        c.refusal = Some(ClassRefusalRef { name: "undecided_empty".into(), detail: "planted by --plant".into() });
        c.basis = None;
        c.proof = None;
        eprintln!("plant-plan: {id} refused");
    }
    if let Some(id) = a.opt("relabel")? {
        let from = a.one("from")?;
        let k = pos(id, &plan)?;
        let legs = plan.classes[pos(from, &plan)?].legs.clone();
        let c = &mut plan.classes[k];
        c.legs = legs
            .into_iter()
            .zip(c.class_fields.clone())
            .map(|(mut l, f)| {
                l.field = f;
                l
            })
            .collect();
        c.status = Some(ClassStatus::ProvedEmpty);
        c.graphs = Some((1..=order).map(|l| (l, 0usize)).collect());
        c.basis = None;
        c.refusal = None;
        c.proof = None;
        let proof = empty_proof(&ctx, order, plan.header.vertex_cut, c)?;
        c.proof = Some(proof);
        eprintln!("plant-plan: {id} relabelled with the tuple of {from}, its proof re-made: {}", c.proof.as_ref().map(|p| p["route"].clone()).unwrap_or_default());
    }
    // the class's legs reversed (fields, particles, flags, slots together), renumbered
    let reversed = |c: &feynkit_renorm::group_plan::plan3::Plan3Class| {
        let mut r = c.clone();
        r.class_fields.reverse();
        r.legs.reverse();
        for (k, l) in r.legs.iter_mut().enumerate() {
            l.leg = u32::try_from(k + 1).unwrap_or(u32::MAX);
        }
        r.id = r.class_fields.join("_");
        r
    };
    if let Some(id) = a.opt("alias")? {
        // a SECOND row for the same physical class, refused, its legs reversed, another id
        let k = pos(id, &plan)?;
        let mut r = reversed(&plan.classes[k]);
        r.status = Some(ClassStatus::Refused);
        r.refusal = Some(ClassRefusalRef { name: "class_basis_missing".into(), detail: "planted by --plant".into() });
        r.basis = None;
        r.proof = None;
        match a.opt("position")?.unwrap_or("first") {
            "first" => plan.classes.insert(0, r),
            "last" => plan.classes.push(r),
            other => return Err(format!("--position {other}: first or last")),
        }
        eprintln!("plant-plan: a refused alias row of {id} added ({} rows)", plan.classes.len());
    }
    if let Some(id) = a.opt("permute")? {
        // the only row of the class in another leg order than the enumeration
        let k = pos(id, &plan)?;
        let r = reversed(&plan.classes[k]);
        eprintln!("plant-plan: the row {id} now {}", r.id);
        plan.classes[k] = r;
    }
    write_file(Path::new(out), &serde_json::to_string_pretty(&plan.to_json()).map_err(|e| e.to_string())?)
}

/// `cycle-route --model M --plan PLAN [--empty-routes PORT_ENUM_EMPTY.json] [--show N] --out FILE`: route 4 of the
/// proofs of vanishing (`feynkit_renorm::one_loop_route`) on EVERY group of an order-1 plan, or of an order-2 plan of
/// the graphs with a counterterm vertex (/3 multiplet or /2 component: each group's tuple of particles and ghost
/// number), with its positive controls: on every group the generator counted graphs for, the route's count must EQUAL
/// the generator's; on every group the plan proves empty (/3: status `proved empty`) or routes 1-3 prove empty
/// (`--empty-routes`: `feynkit-port-enum empty`'s output for a /2 plan), the route must find none; the groups without a
/// graph and without a proof are listed with the route's count (0: proved empty by route 4, with the reason routes 1-3
/// gave; else a disagreement). `--show N`: the graphs of classes with at most N graphs, written out. Exit 2 when a
/// control fails.
fn cycle_route_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::vertex_cut::VertexCut;
    use feynkit_renorm::one_loop_route::{CycleRules, record, search_under};
    let a = Args::parse(args, &[], &["model", "plan", "empty-routes", "show", "out"])?;
    a.reads_all()?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let plan_text = read(a.one("plan")?)?;
    let plan: Value = serde_json::from_str(&plan_text).map_err(|e| format!("--plan: {e}"))?;
    let cut = VertexCut::read_stamp(&plan).map_err(|e| format!("--plan: {e}"))?;
    if cut != VertexCut::Counterterms {
        cut.require_uncut("--plan")?;
    }
    let model_text = read(a.one("model")?)?;
    let rules = CycleRules::from_text(&model_text)?;
    let order = plan["order"].as_u64().ok_or("--plan: no order")? as usize;
    let show: usize = a.opt("show")?.map_or(Ok(0), str::parse).map_err(|e| format!("--show: {e}"))?;
    let mut routes13: std::collections::BTreeMap<String, Value> = std::collections::BTreeMap::new();
    if let Some(p) = a.opt("empty-routes")? {
        let doc: Value = serde_json::from_str(&read(p)?).map_err(|e| format!("{p}: {e}"))?;
        for g in doc["groups"].as_array().ok_or("--empty-routes: no groups")? {
            if let Some(id) = g["id"].as_str() {
                routes13.insert(id.to_owned(), g.clone());
            }
        }
    }
    let t0 = std::time::Instant::now();
    let mut rows = Vec::new();
    let (mut with_graphs, mut equal, mut proved, mut proved_zero, mut open_zero) = (0usize, 0usize, 0usize, 0usize, 0usize);
    let (mut mismatch, mut false_graph, mut open_graphs) = (Vec::new(), Vec::new(), Vec::new());
    for g in plan["groups"].as_array().ok_or("--plan: no groups")? {
        let id = g["id"].as_str().unwrap_or("?").to_owned();
        let tuple: Vec<String> = g["legs"].as_array().into_iter().flatten().filter_map(|l| l["particle"].as_str().map(str::to_owned)).collect();
        let ghost = g["ghost_number"].as_i64().unwrap_or(-1);
        let generator = g["graphs"]["total"].as_u64();
        if tuple.is_empty() || !(0..=1).contains(&ghost) {
            rows.push(json!({"id": id, "skipped": "no tuple (refused before generation) or a ghost number outside 0..=1"}));
            continue;
        }
        let s = search_under(&rules, &tuple, (order, cut), ghost as usize).map_err(|e| format!("{id}: {e}"))?;
        let n = s.graphs.len();
        // what the plan or routes 1-3 say of an empty group
        let r13 = routes13.get(&id);
        let plan_proof = (g["status"] == "proved empty").then(|| g["proof"]["route"].clone());
        let r13_decided = r13.is_some_and(|x| x["decided"] == true);
        let mut row = json!({"id": id, "class": g["class_id"], "tuple": tuple, "ghost_number": ghost,
            "generator_graphs": generator, "route_graphs": n, "nodes": s.nodes, "placements": s.placements});
        match generator {
            Some(m) if m > 0 => {
                with_graphs += 1;
                if m as usize == n {
                    equal += 1;
                } else {
                    mismatch.push(format!("{id}: generator {m}, route {n}"));
                    if n == 0 {
                        // (the planted control: a class with graphs on the plan's model, none on this one)
                        row["route_4_record_on_this_model"] = record(&rules, &tuple, ghost as usize, &s,
                            &format!("the plan's generator counted {m} graph(s) on the model {}", plan["model"]["sha256"]));
                    }
                }
                if n <= show {
                    row["graphs"] = json!(s.graphs);
                }
            }
            _ => {
                if plan_proof.is_some() || r13_decided {
                    proved += 1;
                    if n == 0 {
                        proved_zero += 1;
                    } else {
                        false_graph.push(format!("{id}: proved empty by {} and the route finds {n} graph(s), e.g. {}",
                            plan_proof.clone().unwrap_or_else(|| r13.map(|x| x["route"].clone()).unwrap_or_default()), s.graphs[0]));
                    }
                    row["proved_empty_by"] = plan_proof.clone().unwrap_or_else(|| r13.map(|x| x["route"].clone()).unwrap_or_default());
                } else {
                    let why = r13.and_then(|x| x["why"].as_str().map(str::to_owned))
                        .or_else(|| g["refusal"]["detail"].as_str().map(str::to_owned))
                        .unwrap_or_else(|| "no graph generated, no proof".into());
                    row["routes_1_to_3"] = json!(why);
                    if n == 0 {
                        open_zero += 1;
                        row["route_4"] = record(&rules, &tuple, ghost as usize, &s, &why);
                    } else {
                        open_graphs.push(format!("{id}: no graph generated, the route finds {n}, e.g. {}", s.graphs[0]));
                    }
                }
            }
        }
        rows.push(row);
    }
    let pass = mismatch.is_empty() && false_graph.is_empty() && open_graphs.is_empty();
    let doc = json!({
        "tool": "feynkit-mu-ladder cycle-route", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "route": feynkit_renorm::one_loop_route::ROUTE, "model_sha256": rules.model_sha256,
        "plan_sha256": feynkit_renorm::group_graphs::sha256_hex(plan_text.as_bytes()), "order": order,
        "controls": {
            "groups_with_graphs": with_graphs, "route_count_equal_to_the_generator": equal, "mismatches": mismatch,
            "groups_proved_empty_by_the_plan_or_routes_1_to_3": proved, "of_which_the_route_finds_none": proved_zero, "false_graphs": false_graph,
        },
        "groups_without_graph_and_without_proof": {"route_finds_none": open_zero, "route_finds_graphs": open_graphs},
        "pass": pass, "seconds": t0.elapsed().as_secs_f64(), "groups": rows,
    });
    eprintln!("cycle-route: model {}: {with_graphs} groups with graphs, {equal} equal counts, mismatches {}; proved empty {proved}, route none on {proved_zero}; without graph and proof: route none on {open_zero}, graphs on {}; pass {pass}",
        &rules.model_sha256[..12], mismatch.len(), open_graphs.len());
    publish(None, None, Path::new(a.one("out")?), &doc, Outcome::Diagnostic)
}

/// `partial-step --port-model NAME --model M --classes DIR --plan PLAN3 --bases DIR --order L --target T --lower STORE
///  [--lower-producer REPORT --lower-producer-sha256 HEX] --class "B B" --class "B gh_B" --verdict BINDING
///  --verdict-sha256 HEX [--compare REPORT] --out FILE`: the order-L step's fits on the NAMED classes' records
///  (`DIR/<fields joined by _>/class_record.json`) and what a subset allows (`mu_ladder::order_l::partial_step`, which
///  does the whole admission: the binding with its pin, the plan and the model along the chain, the joins, the zero
///  data). This command reads only the binding; the library reads every file of the chain after its parent is
///  verified. The report is a diagnostic: its `provenance.final` is false, always. With `--compare`, a report of the
///  component route, read once: its `deltaS^(L)` per pole and `X_L` per class compared BY VALUE (a cross-validation),
///  the sha256 reported being that of the buffer compared.
fn partial_step_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::order_l::{BindingInput, PartialInputs, partial_step, same_text_value};
    let a = Args::parse(args, &[], &["port-model", "model", "classes", "plan", "bases", "order", "target", "lower", "lower-producer", "lower-producer-sha256", "class", "compare", "verdict", "verdict-sha256", "seed", "prime-offset", "out"])?;
    a.reads_all()?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let target: u32 = a.one("target")?.parse().map_err(|e| format!("--target: {e}"))?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    // the chain's files as PATHS: the library opens each only after its parent is verified
    let model_path = PathBuf::from(a.one("model")?);
    let plan_path = PathBuf::from(a.one("plan")?);
    let lower_path = PathBuf::from(a.one("lower")?);
    let producer = producer_paths(&a)?;
    // the records' directory and the named classes' ids: the library reads only <dir>/<id>/class_record.json of those
    let dir = PathBuf::from(a.one("classes")?);
    let ids: Vec<String> = a.many("class")?.iter().map(|c| c.split_whitespace().collect::<Vec<_>>().join("_")).collect();
    let (bytes, pin) = binding_options(&a, a.opt("verdict")?)?;
    let inp = PartialInputs {
        model: &model,
        model_file: &model_path,
        classes_dir: &dir,
        classes: &ids,
        bases: bases_under(Path::new(a.one("bases")?), &model),
        order,
        target,
        lower_store: &lower_path,
        lower_producer: producer.as_ref().map(|(r, p)| (r.as_path(), p.as_str())),
        plan_file: &plan_path,
        row_form: "exact_rank",
        binding: BindingInput { bytes: &bytes, pin: &pin },
        sampling: sampling_options(&a)?,
    };
    let mut report = partial_step(&inp)?;
    let mut pass = true;
    if let Some(cp) = a.opt("compare")? {
        // read ONCE: the buffer that is parsed and compared is the buffer whose sha256 is reported
        let compared = std::fs::read(cp).map_err(|e| format!("{cp}: {e}"))?;
        let compared_sha256 = feynkit_renorm::group_graphs::sha256_hex(&compared);
        let theirs: Value = serde_json::from_slice(&compared).map_err(|e| format!("{cp}: {e}"))?;
        let mut items = serde_json::Map::new();
        for (j, t) in theirs["deltaS^(L) per pole"].as_object().ok_or("--compare: no deltaS^(L) per pole")? {
            let mine = report["deltaS per pole"][j].as_str().ok_or(format!("no deltaS at {j} here"))?;
            let eq = same_text_value(&model, mine, t.as_str().ok_or("not a text")?)?;
            pass &= eq == Some(true);
            items.insert(format!("deltaS^({order}) {j}"), json!(eq));
        }
        for (c, t) in theirs["X_L on the ghost-1 classes taken"].as_object().ok_or("--compare: no X_L")? {
            let mine = report["X_L per ghost-1 class taken"][c]["text"].as_str().ok_or(format!("no X_L on {c} here"))?;
            let eq = same_text_value(&model, mine, t["text"].as_str().ok_or("not a text")?)?;
            pass &= eq == Some(true);
            items.insert(format!("X_{order} on {c}"), json!(eq));
        }
        let c2 = report["C2 closed"].as_array().map_or(0, Vec::len);
        let c3 = report["C3: P c1[0, k] decided zero"].as_object().is_some_and(|m| !m.is_empty() && m.values().all(|v| v == true));
        pass &= c2 == theirs["closed"].as_array().map_or(usize::MAX, Vec::len) && c3;
        items.insert("C2 closed (count, theirs)".into(), json!([c2, theirs["closed"].as_array().map_or(0, Vec::len)]));
        items.insert("C3 all decided zero".into(), json!(c3));
        report["compared with"] = json!({"report": cp, "sha256": compared_sha256,
            "their lower store": theirs["hand-over"]["lower_store_sha256"], "items": items});
    }
    report["pass"] = json!(pass);
    // every input's sha256 as the library computed it on the bytes it decoded
    let inputs = report["inputs"].clone();
    report["header"] = json!({"tool": "feynkit-mu-ladder partial-step", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "binding": report["binding"].clone(),
        "model_file_sha256": inputs["model"]["sha256"], "plan_sha256": inputs["plan"]["sha256"],
        "lower_store_sha256": inputs["lower_store"]["sha256"], "lower_producer_pin": producer.as_ref().map(|(_, p)| p.clone()),
        "bases_sha256": inputs["bases"]});
    eprintln!("partial-step: pass {pass}; C2 closed {}; compared {}", report["C2 closed"].as_array().map_or(0, Vec::len), report["compared with"]["items"]);
    publish(None, None, Path::new(a.one("out")?), &report, Outcome::Partial)
}

/// `compare-stores --port-model NAME --a STORE --b STORE --out FILE`: two stores (either format: a comparison is
/// cross-validation) compared by value per entry, key and class (`mu_ladder::order1::compare_stores`).
fn compare_stores_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::store::OrderStore;
    let a = Args::parse(args, &[], &["port-model", "a", "b", "out"])?;
    a.reads_all()?;
    // Every option of compare-stores is required
    a.requires(&["port-model", "a", "b", "out"])?;
    let port_name = a.one("port-model")?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let (ta, tb) = (read(a.one("a")?)?, read(a.one("b")?)?);
    // the model the two stores were produced with, loaded as their producers load it (a numeric one as before; a
    // symbolic one at the stores' loop order; headers that disagree refused by name)
    let model = feynkit_renorm::mu_ladder::order1::compare_port_model(port_name, &ta, &tb)?;
    let sa = OrderStore::from_json(&model, &ta).map_err(|e| format!("--a: {e}"))?;
    let sb = OrderStore::from_json(&model, &tb).map_err(|e| format!("--b: {e}"))?;
    let mut r = feynkit_renorm::mu_ladder::order1::compare_stores(&model, &sa, &sb)?;
    // a comparison of two stores carries no binding of its own and is never final (its flag the one rule's); each
    // store's own provenance (its header's, at L >= 2) is carried; an order-1 store's travels with its producer's
    // report
    r["provenance"] = json!({
        "note": "a comparison of two stores by value: it carries no binding of its own and is never final; each store's provenance travels with its producer's report",
        "a": {"sha256": feynkit_renorm::group_graphs::sha256_hex(ta.as_bytes()), "store_provenance": sa.provenance()},
        "b": {"sha256": feynkit_renorm::group_graphs::sha256_hex(tb.as_bytes()), "store_provenance": sb.provenance()}});
    r["header"] = json!({"tool": "feynkit-mu-ladder compare-stores", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "a": a.one("a")?, "a_sha256": feynkit_renorm::group_graphs::sha256_hex(ta.as_bytes()),
        "b": a.one("b")?, "b_sha256": feynkit_renorm::group_graphs::sha256_hex(tb.as_bytes()),
        "same_values": sa.same_values(&sb)});
    // The two documents by bytes too (entries, the other keys, the header's leaves, the stage scopes)
    let doc = |t: &str, w: &str| serde_json::from_str::<Value>(t).map_err(|e| format!("--{w}: {e}"));
    r["bytes"] = feynkit_renorm::mu_ladder::order1::compare_store_bytes(&doc(&ta, "a")?, &doc(&tb, "b")?);
    eprintln!("compare-stores: pass {}, {} equal, {} differ, {} undecided; same values {}; entries byte-identical {} ({} of {})",
        r["pass"], r["equal"], r["differ"].as_array().map_or(0, Vec::len), r["undecided"].as_array().map_or(0, Vec::len),
        r["header"]["same_values"], r["bytes"]["entries_byte_identical"], r["bytes"]["entries_identical"], r["bytes"]["entries_compared"]);
    publish(None, None, Path::new(a.one("out")?), &r, Outcome::Comparison)
}

/// `direct-sources --port-model NAME --store STORE --base-store STORE --upto N --out-store FILE --out REPORT`: the
/// direct method's source `a^(1)` from the action and its checks, then the direct insertion store
/// (`feynkit_renorm::direct_sources::sources_run`): `a^(1)` from the order-1 store `--store` (its `deltaS1`, `DeltaS1`)
/// and from `--base-store` (the store the B* insertion model was written from) through `eps^N` (N at least the target's
/// depth), N1, P-B, the equality with each store's `hatDelta1` to its certified depth (a diagnostic), `a^(1)` on the
/// B*-only supports. `--out-store` (`--base-store` without `hatDelta1`, `E1`, `Lambda1`, `deltaS1_eta`, with the entry
/// `a1`, role breaking: the input of `feynkit-multiplet-writer write --as-is`) is written ONLY when N1 holds and the
/// two sources are equal by value; the report always. `pass`: N1, the sources equal, the store made.
fn direct_sources_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::{direct_sources as ds, store::OrderStore};
    let keys = ["port-model", "store", "base-store", "upto", "out-store", "out"];
    let a = Args::parse(args, &[], &keys)?;
    a.reads_all()?;
    a.requires(&keys)?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let (store_path, base_path) = (a.one("store")?.to_owned(), a.one("base-store")?.to_owned());
    let (ts, tb) = (read(&store_path)?, read(&base_path)?);
    let store = OrderStore::from_json(&model, &ts).map_err(|e| format!("--store: {e}"))?;
    let base = OrderStore::from_json(&model, &tb).map_err(|e| format!("--base-store: {e}"))?;
    let upto: u32 = a.one("upto")?.parse().map_err(|e| format!("--upto: {e}"))?;
    // every option read before any output (the parser refuses an output written before an option is read)
    let (out_store, out_report) = (a.one("out-store")?.to_owned(), a.one("out")?.to_owned());
    let t0 = std::time::Instant::now();
    let run = ds::sources_run(&model, &store, &base, upto)?;
    let mut r = run.report;
    // every decision before the first output (the binary's rule of order): the store's text and the report first
    let store_text = match &run.store {
        Some(st) => {
            let text = st.to_json().map_err(|e| e.to_string())?;
            r["direct_store"]["path"] = json!(out_store);
            r["direct_store"]["sha256"] = json!(feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()));
            Some(text)
        }
        None => None,
    };
    r["header"] = json!({"tool": "feynkit-mu-ladder direct-sources", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "store": store_path, "store_sha256": feynkit_renorm::group_graphs::sha256_hex(ts.as_bytes()),
        "base_store": base_path, "base_store_sha256": feynkit_renorm::group_graphs::sha256_hex(tb.as_bytes()),
        "upto": upto});
    r["seconds"] = json!(t0.elapsed().as_secs_f64());
    eprintln!("direct-sources: pass {}; N1 {}; sources equal {}; eps^n terms non-zero {}; unequal classes: store {}, base store {}; B*-only terms {}; store written {}",
        r["pass"], r["n1"]["pass"], r["sources_equal"], r["pb"]["nonzero"].as_array().map_or(0, Vec::len),
        r["equality"]["with_store"]["unequal"], r["equality"]["with_base_store"]["unequal"], r["bstar_only_supports"]["terms"],
        store_text.is_some());
    if let Some(t) = &store_text {
        write_file(Path::new(&out_store), t)?;
    }
    publish(None, None, Path::new(&out_report), &r, Outcome::Diagnostic)
}

/// The direct option of `--option` (`A` or `C`; refused otherwise).
fn direct_option(a: &Args) -> Res<feynkit_renorm::direct::DirectOptionLabel> {
    let o = a.one("option")?;
    feynkit_renorm::direct::option_from_json(&json!(o)).map_err(|e| format!("--option {o:?}: {e}"))
}

/// The certificate records as `certificates.jsonl` text (one record per line, `Certificate::to_json`).
fn certificates_text(certs: &[feynkit_renorm::certificate::Certificate]) -> String {
    let mut text = String::new();
    for c in certs {
        text.push_str(&c.to_json().to_string());
        text.push('\n');
    }
    text
}

/// The outputs of a direct entry: the store's text and `certificates.jsonl`'s made first (their sha256 into the
/// report); `certificates.jsonl` written, then [`publish`]: the report sealed first, the store, the report LAST. A
/// sealing refusal inside `publish` leaves `certificates.jsonl` without its report, an unfinished invocation
/// (`STORE_VALIDITY`), and the command fails.
fn publish_direct(
    out: &Path,
    name: &str,
    tool: &str,
    store: Option<(&str, &feynkit_renorm::store::OrderStore)>,
    certificates: &[feynkit_renorm::certificate::Certificate],
    mut report: Value,
    outcome: Outcome,
) -> Res<()> {
    let sha = |t: &str| feynkit_renorm::group_graphs::sha256_hex(t.as_bytes());
    // the header of every output states the build's commit (module documentation: the writer copies a producer
    // report's `header.tool` and `header.build_commit` into the model's provenance)
    if report.get("header").is_none() {
        report["header"] = json!({"tool": tool, "build_commit": feynkit_renorm::build_identity::build_commit()});
    }
    let store_out = match store {
        Some((file, st)) => {
            let text = st.to_native_json().map_err(|e| e.to_string())?;
            report["store"]["path"] = json!(out.join(file).display().to_string());
            report["store"]["format"] = json!(feynkit_renorm::store::NATIVE_STORE_FORMAT);
            report["store"]["sha256"] = json!(sha(&text));
            Some((out.join(file), text))
        }
        None => None,
    };
    let certs = certificates_text(certificates);
    report["certificates"]["path"] = json!(out.join("certificates.jsonl").display().to_string());
    report["certificates"]["sha256"] = json!(sha(&certs));
    write_file(&out.join("certificates.jsonl"), &certs)?;
    publish(None, store_out.as_ref().map(|(p, t)| (p.as_path(), t.as_str())), &out.join(name), &report, outcome)
}

/// A refusal of a direct entry is persisted too: its report, the refusal by name and the evidence gathered up to it,
/// never final; then the command fails.
fn refused_direct(out: &Path, name: &str, r: &feynkit_renorm::direct_closing::Refused) -> Res<()> {
    let report = json!({"pass": false, "refusal": {"name": r.refusal.name(), "detail": r.refusal.detail()},
        "evidence": r.evidence});
    let outcome = Outcome::Step { store_written: false, checks_passed: false };
    write_report(&out.join(name), &report, outcome)?;
    Err(format!("{}: {}", r.refusal.name(), r.refusal.detail()))
}

/// `direct-step --port-model NAME --model M --classes DIR --plan PLAN3 --counterterm-basis Q --breaking-basis N
/// --singular-basis S --class-bases JSONL --order L --target T --option A|C --verdict BINDING --verdict-sha256 HEX
/// --out DIR [--row-form F] [--seed N] [--prime-offset K] [--admission-only] [--bases-dir DIR] [--provisional-direct]`,
/// at `L >= 2` also `--lower S --lower-producer R --lower-producer-sha256 HEX --component-model MJ --publication
/// MANIFEST` (`--publication` not required, not read, under `--provisional-direct`): the direct closing of ONE order
/// through `direct_closing::step`. The basis files are the declared inputs, by path (no file name of a model in this
/// code). The output directory must be new or empty before any input is opened; the lower chain's options are read at
/// every order and refuse `LowerAtOrderOne` at `L = 1`, and a binding file that cannot be read refuses
/// `BindingUnreadable`, each with its report; the library reads the chain; the store and `certificates.jsonl` are
/// written first, the sealed report last; a refusal writes its report and fails. A SYMBOLIC port model (`sm_ng`) is
/// built at the step's sampling (`classes::step_model`, as `order-step` builds it; a numeric one as before) and its
/// bases are admitted against `--bases-dir`'s manifest (`order_l::admit_bases_sampling`; the three basis files lie
/// under that directory); a numeric model reads no `--bases-dir`. `--stage-scope full|no_stage5|stages_1_2` (default
/// `full`, today's step): the step's stage scope, which the run's (its plan's) must cover. `--model-admission RECORD
/// --model-admission-sha256 HEX` (both or neither; every mode of [`direct_cmd`]; retrospective and pre-use records):
/// the run model's admission record, read by the library only on a symbolic model at a target of at least 3
/// (`model_admission::rule_at`), where a retrospective record is required to re-close a sealed lower order (1 or 2)
/// below the target, and a pre-use record on the pre-use route (a symbolic order >= 3), admitted only when
/// `--port-model`, the verified plan's port model and the record's are one symbolic port and the plan names this pin
/// (`model_admission::admit_at`).
/// `--campaign-a-verdict V --campaign-a-verdict-sha256 HEX --campaign-a-plan PLAN3 --campaign-a-model M
/// --campaign-a-classes DIR --campaign-a-class-bases JSONL --join PROOF --join-sha256 HEX` (all eight or none;
/// `direct_closing::JoinedCampaign`): an order computed in two campaigns. These name the campaign of the graphs whose
/// vertices all have loop order 0 and the proof of the join; every option above is then the other campaign's.
fn direct_step_cmd(args: &[String]) -> Res<()> {
    direct_cmd(args, DirectMode::Step)
}

/// `direct-stage4-check`, the options of `direct-step` without `--stage-scope` and `--admission-only`, plus `--solved
/// STORE --solved-sha256 HEX`: the post-solve stage-4 check of a store solved under `stages_1_2`
/// (`direct_closing::stage4_check`): the step rerun under `no_stage5`, the recomputed `deltaS<l>` and `DeltaS<l>` equal
/// to the store's byte for byte, `b DeltaS + X = 0` decided with the store's `DeltaS<l>`. It writes
/// `certificates.jsonl` and the sealed `stage4_check_verdict.json` into the new `--out`; no store. A refusal writes its
/// report and fails.
fn direct_stage4_check_cmd(args: &[String]) -> Res<()> {
    direct_cmd(args, DirectMode::Stage4)
}

/// `direct-f1-compare`, the options of `direct-step` without `--stage-scope` and `--admission-only` (V2's run: its
/// verdict, plan and chain), plus `--v1 V1 --v1-sha256 HEX --plan1 PLAN --s1 STORE --s1-producer REPORT
/// --s1-producer-sha256 HEX --s2 STORE --s2-producer REPORT --s2-producer-sha256 HEX`: the F1 comparison
/// (`direct_closing::f1_compare`) of S1 (solved under `stages_1_2` on V1) and S2 (solved under `no_stage5` on V2), each
/// store through its own pinned producer report, V2's run read under `no_stage5`, admission only. It writes
/// `certificates.jsonl` and the sealed `f1_compare_verdict.json` into the new `--out`; no store. A refusal writes its
/// report and fails.
fn direct_f1_compare_cmd(args: &[String]) -> Res<()> {
    direct_cmd(args, DirectMode::F1)
}

/// The entry [`direct_cmd`] serves.
#[derive(Clone, Copy, PartialEq, Eq)]
enum DirectMode {
    /// `direct-step`.
    Step,
    /// `direct-stage4-check`.
    Stage4,
    /// `direct-f1-compare`.
    F1,
}

/// The F1 comparison's own options (`direct-f1-compare`), every one required.
const F1_KEYS: [&str; 9] =
    ["v1", "v1-sha256", "plan1", "s1", "s1-producer", "s1-producer-sha256", "s2", "s2-producer", "s2-producer-sha256"];

/// The options of an order computed in two campaigns (`direct-step`, `direct-stage4-check`), all or none.
const JOIN_KEYS: [&str; 8] = ["campaign-a-verdict", "campaign-a-verdict-sha256", "campaign-a-plan", "campaign-a-model",
    "campaign-a-classes", "campaign-a-class-bases", "join", "join-sha256"];

/// `direct-step`, `direct-stage4-check` and `direct-f1-compare` ([`DirectMode`]): ONE reading of the chain's options.
#[allow(clippy::too_many_lines)]
fn direct_cmd(args: &[String], mode: DirectMode) -> Res<()> {
    // the subcommand's flags, in ONE list: declared here and skipped by the value reads below (the read loop skipped
    // only `admission-only`, so `--provisional-direct` was read as a key it does not declare)
    const FLAGS: [&str; 2] = ["admission-only", "provisional-direct"];
    const STAGE4_FLAGS: [&str; 1] = ["provisional-direct"];
    let flags: &[&str] = if mode == DirectMode::Step { &FLAGS } else { &STAGE4_FLAGS };
    let mut keys = vec!["port-model", "model", "classes", "plan", "counterterm-basis", "breaking-basis", "singular-basis",
          "class-bases", "order", "target", "option", "lower", "verdict", "verdict-sha256", "row-form",
          "component-model", "publication", "lower-producer", "lower-producer-sha256", "seed", "prime-offset", "out",
          "bases-dir", "model-admission", "model-admission-sha256"];
    keys.extend(match mode {
        DirectMode::Step => &["stage-scope"][..],
        DirectMode::Stage4 => &["solved", "solved-sha256"][..],
        DirectMode::F1 => &F1_KEYS[..],
    });
    if mode != DirectMode::F1 {
        keys.extend(JOIN_KEYS);
    }
    let a = Args::parse(args, flags, &keys)?;
    a.requires(&["order", "target"])?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let target: u32 = a.one("target")?.parse().map_err(|e| format!("--target: {e}"))?;
    let only = mode == DirectMode::Step && a.flag("admission-only")?;
    // The step's `provisional` (the step-4c field)
    let provisional = a.flag("provisional-direct")?;
    // the lower chain's options are read at EVERY order: given at order 1 they refuse LowerAtOrderOne, with a report
    let lower_keys = ["lower", "lower-producer", "lower-producer-sha256"];
    let mut reads = vec!["port-model", "model", "classes", "plan", "counterterm-basis", "breaking-basis",
        "singular-basis", "class-bases", "order", "target", "option", "verdict", "verdict-sha256", "row-form", "seed",
        "prime-offset", "out", "bases-dir", "provisional-direct", "model-admission", "model-admission-sha256"];
    reads.extend(lower_keys);
    let mut required = vec!["verdict-sha256", "verdict", "plan", "model", "classes", "counterterm-basis",
        "breaking-basis", "singular-basis", "class-bases", "port-model", "order", "target", "option", "out"];
    match mode {
        DirectMode::Step => reads.extend(["admission-only", "stage-scope"]),
        DirectMode::Stage4 => {
            reads.extend(["solved", "solved-sha256"]);
            required.extend(["solved", "solved-sha256"]);
        }
        DirectMode::F1 => {
            reads.extend(F1_KEYS);
            required.extend(F1_KEYS);
        }
    }
    if mode != DirectMode::F1 {
        reads.extend(JOIN_KEYS);
    }
    if order >= 2 {
        reads.extend(["component-model", "publication"]);
        required.extend(["lower-producer-sha256", "lower-producer", "lower", "component-model"]);
        if !provisional {
            required.push("publication");
        }
    }
    a.reads(&reads)?;
    a.requires(&required)?;
    // The run model's admission record and its pin, both or neither (the library's target rule decides whether one
    // is read, required or refused)
    let admission = match (a.opt("model-admission")?, a.opt("model-admission-sha256")?) {
        (Some(p), Some(s)) => Some((PathBuf::from(p), s.to_owned())),
        (None, None) => None,
        _ => return Err("--model-admission and --model-admission-sha256 are given together or not at all".to_owned()),
    };
    // the other campaign of a joined order: its eight options, all or none
    let mut campaign_a = Vec::new();
    if mode != DirectMode::F1 {
        for k in JOIN_KEYS {
            campaign_a.extend(a.opt(k)?.map(str::to_owned));
        }
        if !campaign_a.is_empty() && campaign_a.len() != JOIN_KEYS.len() {
            return Err(format!("--{} are given together or not at all", JOIN_KEYS.join(", --")));
        }
    }
    // Before any input is opened
    let out = PathBuf::from(a.one("out")?);
    direct_output_dir(&out)?;
    let name = match mode {
        DirectMode::Step => format!("direct_order{order}_T{target}_step.json"),
        DirectMode::Stage4 => "stage4_check_verdict.json".to_owned(),
        DirectMode::F1 => "f1_compare_verdict.json".to_owned(),
    };
    // every given option of this invocation is read now (its value only, nothing opened), so that a refusal's report
    // can be written (write_file's unread-option rule)
    for k in reads.iter().filter(|k| !flags.contains(*k) && **k != "admission-only") {
        a.opt(k)?;
    }
    let mut lower_given = false;
    for k in lower_keys {
        lower_given |= a.opt(k)?.is_some();
    }
    if let Err(r) = feynkit_renorm::direct_closing::lower_options_at(order, target, lower_given) {
        return refused_direct(&out, &name, &r);
    }
    let option = direct_option(&a)?;
    let port_name = a.one("port-model")?;
    // A symbolic port model at the step's sampling; a numeric one is `Model::builtin`'s model
    let (model, _) = feynkit_renorm::classes::step_model(port_name, order, None)
        .map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let bases_dir = a.opt("bases-dir")?.map(PathBuf::from);
    let model_path = PathBuf::from(a.one("model")?);
    let classes = PathBuf::from(a.one("classes")?);
    let plan_path = PathBuf::from(a.one("plan")?);
    let lower_store = if order >= 2 { a.opt("lower")?.map(PathBuf::from) } else { None };
    let producer = if order >= 2 { producer_paths(&a)? } else { None };
    let lower = match (&lower_store, &producer) {
        (Some(s), Some((r, pin))) => Some(feynkit_renorm::mu_ladder::order_l::LowerInput { store: s, producer: r, producer_pin: pin }),
        _ => None,
    };
    // the pin is required above; the file it pins is read by name (BindingUnreadable, with its report)
    let pin = a.one("verdict-sha256")?.to_owned();
    let bytes = match feynkit_renorm::direct_closing::read_direct_binding(Path::new(a.one("verdict")?), order, target) {
        Ok(b) => b,
        Err(r) => return refused_direct(&out, &name, &r),
    };
    let joined_bytes = match campaign_a.first() {
        None => Vec::new(),
        Some(v) => match feynkit_renorm::direct_closing::read_direct_binding(Path::new(v), order, target) {
            Ok(b) => b,
            Err(r) => return refused_direct(&out, &name, &r),
        },
    };
    let joined = match campaign_a.as_slice() {
        [_, pin, plan, model, classes, bases, proof, proof_pin] => Some(feynkit_renorm::direct_closing::JoinedCampaign {
            binding: feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &joined_bytes, pin },
            plan_file: Path::new(plan),
            model_file: Path::new(model),
            classes_dir: Path::new(classes),
            class_bases: Path::new(bases),
            proof: feynkit_renorm::direct_closing::PinnedFile { path: Path::new(proof), pin: proof_pin },
        }),
        _ => None,
    };
    let mj = if order >= 2 { a.opt("component-model")?.map(PathBuf::from) } else { None };
    let publication = if order >= 2 { a.opt("publication")?.map(PathBuf::from) } else { None };
    let rf = a.opt("row-form")?.unwrap_or("exact_rank").to_owned();
    let class_bases = PathBuf::from(a.one("class-bases")?);
    // The step's stage scope (default `full`); the stage-4 check reruns under `no_stage5`, and the F1 comparison
    // reads V2's run under it
    let stage_scope = if mode != DirectMode::Step {
        feynkit_renorm::group_plan::StageScope::NoStage5
    } else {
        match a.opt("stage-scope")? {
            None => feynkit_renorm::group_plan::StageScope::Full,
            Some(t) => feynkit_renorm::group_plan::StageScope::parse(t).map_err(|e| format!("--stage-scope: {e}"))?,
        }
    };
    let inp = feynkit_renorm::direct_closing::DirectStepInputs {
        model: &model,
        model_file: &model_path,
        classes_dir: &classes,
        bases: feynkit_renorm::order_loop::BasesPaths {
            counterterm: PathBuf::from(a.one("counterterm-basis")?),
            breaking: PathBuf::from(a.one("breaking-basis")?),
            singular: PathBuf::from(a.one("singular-basis")?),
        },
        bases_dir: bases_dir.as_deref(),
        class_bases: &class_bases,
        order,
        target,
        option,
        lower,
        plan_file: &plan_path,
        row_form: &rf,
        binding: feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &bytes, pin: &pin },
        component_model: mj.as_deref(),
        publication: publication.as_deref(),
        // the command sets it from `--provisional-direct`
        provisional,
        // the F1 comparison reads V2's run admission only (no fit, no solve)
        admission_only: only || mode == DirectMode::F1,
        sampling: sampling_options(&a)?,
        stage_scope,
        model_admission: admission
            .as_ref()
            .map(|(p, s)| feynkit_renorm::direct_closing::PinnedFile { path: p, pin: s }),
        joined,
    };
    if mode == DirectMode::F1 {
        let (v1, plan1) = (PathBuf::from(a.one("v1")?), PathBuf::from(a.one("plan1")?));
        let (s1, s1_report) = (PathBuf::from(a.one("s1")?), PathBuf::from(a.one("s1-producer")?));
        let (s2, s2_report) = (PathBuf::from(a.one("s2")?), PathBuf::from(a.one("s2-producer")?));
        let (v1_pin, s1_pin, s2_pin) =
            (a.one("v1-sha256")?.to_owned(), a.one("s1-producer-sha256")?.to_owned(), a.one("s2-producer-sha256")?.to_owned());
        let (v1_file, s1_file, s2_file) = (
            feynkit_renorm::direct_closing::PinnedFile { path: &v1, pin: &v1_pin },
            feynkit_renorm::direct_closing::PinnedFile { path: &s1_report, pin: &s1_pin },
            feynkit_renorm::direct_closing::PinnedFile { path: &s2_report, pin: &s2_pin },
        );
        let f1 = feynkit_renorm::direct_closing::F1Inputs {
            v1: v1_file,
            plan1: &plan1,
            s1: feynkit_renorm::direct_closing::ReportedStore { store: &s1, report: s1_file },
            s2: feynkit_renorm::direct_closing::ReportedStore { store: &s2, report: s2_file },
        };
        return match feynkit_renorm::direct_closing::f1_compare(&inp, &f1) {
            Err(r) => refused_direct(&out, &name, &r),
            Ok(o) => {
                eprintln!("direct-f1-compare: order {order}, target {target}, option {}: S1 (stages_1_2) and S2 (no_stage5) compared, no store written",
                    option.label());
                publish_direct(&out, &name, "feynkit-mu-ladder direct-f1-compare", None, &o.certificates, o.verdict, Outcome::Diagnostic)
            }
        };
    }
    if mode == DirectMode::Stage4 {
        let solved_path = PathBuf::from(a.one("solved")?);
        let solved_pin = a.one("solved-sha256")?.to_owned();
        let solved = feynkit_renorm::direct_closing::SolvedStore { path: &solved_path, pin: &solved_pin };
        return match feynkit_renorm::direct_closing::stage4_check(&inp, &solved) {
            Err(r) => refused_direct(&out, &name, &r),
            Ok(o) => {
                eprintln!("direct-stage4-check: order {order}, target {target}, option {}: the solved store's DeltaS<{order}> checked by stage 4",
                    option.label());
                publish_direct(&out, &name, "feynkit-mu-ladder direct-stage4-check", None, &o.certificates, o.verdict, Outcome::Diagnostic)
            }
        };
    }
    match feynkit_renorm::direct_closing::step(&inp) {
        Err(r) => refused_direct(&out, &name, &r),
        Ok(o) => {
            let outcome = if only {
                Outcome::AdmissionOnly
            } else {
                Outcome::Step { store_written: o.store.is_some(), checks_passed: o.report["pass"] == Value::Bool(true) }
            };
            let file = format!("direct_store_o{order}_T{target}.json");
            eprintln!("direct-step: order {order}, target {target}, option {}: {}", option.label(),
                if only { "admitted (no fit)" } else { "closed" });
            publish_direct(&out, &name, "feynkit-mu-ladder direct-step", o.store.as_ref().map(|s| (file.as_str(), s)), &o.certificates, o.report, outcome)
        }
    }
}

/// `direct-composition --port-model NAME --lower S --lower-producer R --lower-producer-sha256 HEX --order C --target T
/// --option A|C --out DIR`: the insertion store of the consuming order `C` through `direct_closing::composition_step`
/// (its own certificate scope, the lower store admitted, the ONE composition, the gate of step 15). The output
/// directory must be new or empty first; the store and `certificates.jsonl` are written first, the sealed report last;
/// a refusal writes its report and fails. A symbolic port model is built at the sampling of the consuming order's step
/// (`classes::step_model(.., C, None)`).
fn direct_composition_cmd(args: &[String]) -> Res<()> {
    let a = Args::parse(
        args,
        &[],
        &[
            "port-model",
            "lower",
            "lower-producer",
            "lower-producer-sha256",
            "order",
            "target",
            "option",
            "out",
        ],
    )?;
    a.reads_all()?;
    a.requires(&["lower-producer-sha256", "lower-producer", "lower", "port-model", "order", "target", "option", "out"])?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let target: u32 = a.one("target")?.parse().map_err(|e| format!("--target: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    direct_output_dir(&out)?;
    let option = direct_option(&a)?;
    let port_name = a.one("port-model")?;
    // A symbolic port model at the consuming order's step sampling; a numeric one is `Model::builtin`'s
    let (model, _) = feynkit_renorm::classes::step_model(port_name, order, None)
        .map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let store = PathBuf::from(a.one("lower")?);
    let (producer, pin) = producer_paths(&a)?.ok_or("NoLowerProducer: --lower needs --lower-producer and --lower-producer-sha256 (refused)")?;
    let inp = feynkit_renorm::direct_closing::CompositionInputs {
        model: &model,
        lower: feynkit_renorm::mu_ladder::order_l::LowerInput { store: &store, producer: &producer, producer_pin: &pin },
        order,
        target,
        option,
    };
    let name = format!("direct_composition_o{order}_T{target}.json");
    match feynkit_renorm::direct_closing::composition_step(&inp) {
        Err(r) => refused_direct(&out, &name, &r),
        Ok(o) => {
            let file = format!("direct_insertion_store_o{order}_T{target}.json");
            eprintln!("direct-composition: order {order}, target {target}, option {}: written", option.label());
            let outcome = Outcome::Step { store_written: true, checks_passed: o.report["pass"] == Value::Bool(true) };
            publish_direct(&out, &name, "feynkit-mu-ladder direct-composition", Some((file.as_str(), &o.store)), &o.certificates, o.report, outcome)
        }
    }
}

/// `direct-admission --port-model NAME --lower STORE --model RUN --component-model MJ --out REPORT --tagged`: the
/// TAGGED model admission of the order step on given files, without class records (`order_l::admit_run_model`), for the
/// controls. `pass`: the admission returned without a refusal. On direct data (without `--tagged`) it is RETIRED: the
/// one model admission of a direct run is `direct_closing::admit_run_model`, the exact comparison;
/// `order_l::admit_run_model_direct` (single-prime `model_values::compare`) is a second comparator, so the command
/// refuses `DirectAdmissionRetired` before any file is read and writes no report. `order_l` keeps the function. With
/// `--tagged` the DATA FORM decides: a lower store whose provenance carries the direct stamp
/// (`direct_closing::has_direct_stamp`, the records' scheme) is direct data and is refused `DirectAdmissionRetired` the
/// same way, after reading that store only, before any admission and with no report. The command calls
/// `order_l::admit_run_model` with NO publication receipt and the producers' fields `engine_and_fit_window(0)` (offset
/// 0 is the only one admitted; the command reads `--lower` only, so its chain's offsets are not known): any component
/// model other than the two pinned model files is therefore refused `ReceiptMissing`, by the name (fail closed).
fn direct_admission_cmd(args: &[String]) -> Res<()> {
    let keys = ["port-model", "lower", "model", "component-model", "out"];
    let a = Args::parse(args, &["tagged"], &keys)?;
    a.reads_all()?;
    a.requires(&keys)?;
    let tagged = a.flag("tagged")?;
    let retired = |on: &str| {
        format!("DirectAdmissionRetired: direct-admission on direct data ({on}) is retired; the direct M13 is direct_closing::admit_run_model through direct-step (check 10); no report is written (refused)")
    };
    if !tagged {
        return Err(retired("without --tagged"));
    }
    let lp = a.one("lower")?.to_owned();
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let lt = read(&lp)?;
    let lower_doc: Value = serde_json::from_str(&lt).map_err(|e| format!("--lower {lp}: {e}"))?;
    if feynkit_renorm::direct_closing::has_direct_stamp(&lower_doc["header"]["provenance"]) {
        return Err(retired("--tagged given, the lower store carries the direct stamp"));
    }
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let (mp, cp, out) = (a.one("model")?.to_owned(), a.one("component-model")?.to_owned(), a.one("out")?.to_owned());
    let (mt, ct) = (read(&mp)?, read(&cp)?);
    let lower = feynkit_renorm::store::OrderStore::from_native_json(&model, &lt).map_err(|e| format!("--lower: {e}"))?;
    let t0 = std::time::Instant::now();
    // No receipt (only the pinned files admit without one), the only admitted offset's fields
    let producers = feynkit_renorm::certificate::engine_and_fit_window(0)?;
    // a binary's command is a non-closing entry: the not-carried scope
    let res = feynkit_renorm::certificate::bd_prunes_not_carried("bin/feynkit-mu-ladder.rs:direct-admission", || {
        feynkit_renorm::mu_ladder::order_l::admit_run_model(&model, &lower, &mt, &ct, None, &producers)
    });
    let sha = |t: &str| feynkit_renorm::group_graphs::sha256_hex(t.as_bytes());
    let (pass, admission) = match res {
        Ok(v) => (true, v),
        Err(e) => (false, json!({"refusal": e})),
    };
    let r = json!({
        "header": {"tool": "feynkit-mu-ladder direct-admission", "build_commit": feynkit_renorm::build_identity::build_commit(),
            "admission": "tagged (admit_run_model)",
            "lower": lp, "lower_sha256": sha(&lt), "model": mp, "model_sha256": sha(&mt),
            "component_model": cp, "component_model_sha256": sha(&ct)},
        "admission": admission, "seconds": t0.elapsed().as_secs_f64(), "pass": pass,
    });
    eprintln!("direct-admission ({}): pass {pass}; {}", r["header"]["admission"],
        r["admission"]["refusal"].as_str().map_or_else(String::new, |e| e.chars().take(300).collect()));
    publish(None, None, Path::new(&out), &r, Outcome::Diagnostic)
}

/// `convert-store --port-model NAME --in STORE --out FILE`: a store of the oracle's format written in the NATIVE format
/// (`OrderStore::to_native_json`; a conversion for cross-validation only), read back and checked equal by value.
fn convert_store_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::store::OrderStore;
    let a = Args::parse(args, &[], &["port-model", "in", "out"])?;
    a.reads_all()?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let p = a.one("in")?;
    let text = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let s = OrderStore::from_json(&model, &text).map_err(|e| format!("--in {p}: {e}"))?;
    let native = s.to_native_json().map_err(|e| e.to_string())?;
    let back = OrderStore::from_native_json(&model, &native).map_err(|e| format!("read back: {e}"))?;
    if !s.same_values(&back) {
        return Err("convert-store: the native store read back differs from the input (refused)".into());
    }
    let out = a.one("out")?;
    write_file(Path::new(out), &native)?;
    eprintln!("convert-store: {p} (sha256 {}) -> {out} (sha256 {}), equal by value read back",
        &feynkit_renorm::group_graphs::sha256_hex(text.as_bytes())[..16], &feynkit_renorm::group_graphs::sha256_hex(native.as_bytes())[..16]);
    Ok(())
}

/// The class records of a directory of class directories (`<dir>/<class>/class_record.json`), sorted by path.
fn read_class_records(classes: &Path) -> Res<Vec<(String, String)>> {
    let read = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()));
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(classes)
        .map_err(|e| format!("{}: {e}", classes.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .collect();
    dirs.sort();
    let mut records = Vec::new();
    for d in dirs {
        let f = d.join("class_record.json");
        if f.is_file() {
            records.push((f.display().to_string(), read(&f)?));
        }
    }
    Ok(records)
}

/// `key-census --port-model NAME --model M --classes DIR [--plan PLAN3] [--jobs N] --out FILE`: the census of the
/// dimension bounds of every key of the class records (`mu_ladder::order_l::key_census`); with `--plan`, the plan's
/// stage per class in the table.
fn key_census(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["port-model", "model", "classes", "plan", "jobs", "out"])?;
    a.reads_all()?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let model_path = a.one("model")?;
    let model_text = std::fs::read_to_string(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let classes = PathBuf::from(a.one("classes")?);
    let records = read_class_records(&classes)?;
    let mut stages = std::collections::BTreeMap::new();
    if let Some(p) = a.opt("plan")? {
        let text = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        let plan = feynkit_renorm::group_plan::vertex_cut::whole_order_plan(&text, "--plan")?;
        for g in plan["groups"].as_array().ok_or("plan: no groups")? {
            let mut c: Vec<String> = g["class_id"].as_str().ok_or("plan: class_id")?.split(' ').map(str::to_owned).collect();
            c.sort();
            if let Some(s) = g["stage"].as_str() {
                stages.insert(c, s.to_owned());
            }
        }
    }
    let jobs: usize = a.opt("jobs")?.map_or(Ok(8), str::parse).map_err(|e| format!("--jobs: {e}"))?;
    let mut doc = feynkit_renorm::mu_ladder::order_l::key_census(&model, &model_text, &records, &stages, jobs)?;
    doc["header"] = json!({
        "tool": "feynkit-mu-ladder key-census",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "model_file_sha256": feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes()),
        "port_model": port_name,
        "classes_dir": classes.display().to_string(),
        "class_records_sha256": records.iter().map(|(p, t)| json!({"path": p, "sha256": feynkit_renorm::group_graphs::sha256_hex(t.as_bytes())})).collect::<Vec<_>>(),
    });
    // the census checks nothing of its own: its report is data, `pass` true (rule 2: the exit is the report's `pass`)
    doc["pass"] = json!(true);
    eprintln!(
        "key-census: {} class records, {} keys, undecided up to D = 14: {}, refused by the count: {}; by zero-test dimension {}",
        doc["class_records"], doc["keys"], doc["undecided_up_to_14"].as_array().map_or(0, Vec::len),
        doc["reduction_or_count_refused"].as_array().map_or(0, Vec::len), doc["keys_by_zero_test_dimension"]
    );
    publish(None, None, Path::new(a.one("out")?), &doc, Outcome::Diagnostic)
}

/// `key-zero-test --port-model NAME --model M --classes DIR [--class "G gh_G U Ubar"]... [--key R,K]... [--by-invariant]
/// [--jobs N] --out FILE`: the census's FULL zero test (`mu_ladder::order_l::key_zero_tests`): per key of the class
/// records (all, or the classes and keys named; with `--by-invariant` also per invariant j of each key) the dimension
/// rule's verdict and the full test's (the exact reduction, then the group step `vanishes_modulo_group`); exit 2 when a
/// verdict pair disagrees or a rule refuses (all rows are written first).
fn key_zero_test(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["by-invariant"], &["port-model", "model", "classes", "class", "key", "jobs", "out"])?;
    a.reads_all()?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let model_path = a.one("model")?;
    let model_text = std::fs::read_to_string(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let classes = PathBuf::from(a.one("classes")?);
    let records = read_class_records(&classes)?;
    let only_classes: BTreeSet<Vec<String>> = a.many("class")?.iter().map(|c| c.split_whitespace().map(str::to_owned).collect()).collect();
    let mut only_keys: BTreeSet<(i32, i32)> = BTreeSet::new();
    for k in a.many("key")? {
        let (r, kk) = k.split_once(',').ok_or(format!("--key {k:?}: R,K"))?;
        only_keys.insert((r.trim().parse().map_err(|e| format!("--key {k:?}: {e}"))?, kk.trim().parse().map_err(|e| format!("--key {k:?}: {e}"))?));
    }
    let jobs: usize = a.opt("jobs")?.map_or(Ok(8), str::parse).map_err(|e| format!("--jobs: {e}"))?;
    let mut doc = feynkit_renorm::mu_ladder::order_l::key_zero_tests(
        &model, &model_text, &records,
        (!only_classes.is_empty()).then_some(&only_classes),
        (!only_keys.is_empty()).then_some(&only_keys),
        a.flag("by-invariant")?, jobs,
    )?;
    doc["header"] = json!({
        "tool": "feynkit-mu-ladder key-zero-test",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "model_file_sha256": feynkit_renorm::group_graphs::sha256_hex(model_text.as_bytes()),
        "port_model": port_name,
        "classes_dir": classes.display().to_string(),
        "class_records_sha256": records.iter().map(|(p, t)| json!({"path": p, "sha256": feynkit_renorm::group_graphs::sha256_hex(t.as_bytes())})).collect::<Vec<_>>(),
    });
    let n = |k: &str| doc[k].as_array().map_or(0, Vec::len);
    // pass: no verdict pair disagrees and no rule refuses (the exit of every earlier round, now the report's own)
    let pass = n("disagree") + n("refused") == 0;
    eprintln!(
        "key-zero-test: {} classes, {} keys, {} rows: agree {} (zero by both {}, non-zero by both {}); zero only after the group step {}; DISAGREE {}; refused {}",
        doc["classes_tested"], doc["keys"], doc["rows"], doc["agree"], doc["zero_by_both"], doc["non_zero_by_both"],
        n("zero_only_after_the_group_step"), n("disagree"), n("refused")
    );
    doc["pass"] = json!(pass);
    publish(None, None, Path::new(a.one("out")?), &doc, Outcome::Diagnostic)
}

/// `graph-rules --dots DIR --model M [--class "W W"]... [--with RULE[,RULE..] --and-kind KIND] --out FILE`:
/// per class (a class directory of DIR) the kinds of rule its graphs hold (`mu_ladder::graph_rules::class_kinds`);
/// with `--with`, the graphs that hold one of those rules AND a rule with a leg of kind KIND (the prediction of a
/// planted rule's reach, written before the run).
fn graph_rules(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::graph_rules::{class_kinds, model_rules, predict, read_class};
    let a = Args::parse(args, &[], &["dots", "model", "class", "with", "and-kind", "out"])?;
    // rule 1: `--with` and `--and-kind` are read as a pair; one of them alone is not read, so it is refused
    let mut reads = vec!["dots", "model", "class", "out"];
    if a.given("with") && a.given("and-kind") {
        reads.extend(["with", "and-kind"]);
    }
    a.reads(&reads)?;
    let dots = PathBuf::from(a.one("dots")?);
    let rt: Value = serde_json::from_str(
        &std::fs::read_to_string(a.one("model")?).map_err(|e| format!("--model: {e}"))?,
    )
    .map_err(|e| e.to_string())?;
    let rank = model_rules(&rt)?;
    let only: BTreeSet<String> = a.many("class")?.into_iter().collect();
    let with: Option<BTreeSet<String>> = a.opt("with")?.map(|w| w.split(',').map(str::to_owned).collect());
    let and_kind = a.opt("and-kind")?.map(str::to_owned);
    let mut out = serde_json::Map::new();
    let mut names: Vec<String> = std::fs::read_dir(&dots)
        .map_err(|e| format!("{}: {e}", dots.display()))?
        .filter_map(|e| e.ok())
        .filter(|e| e.path().join("graphs.json").is_file())
        .map(|e| e.file_name().to_string_lossy().to_string())
        .collect();
    names.sort();
    for name in names {
        if !only.is_empty() && !only.contains(&name.replace('_', " ")) && !only.contains(&name) {
            continue;
        }
        let graphs = read_class(&dots.join(&name))?;
        let mut v = class_kinds(&graphs, &rank)?;
        if let (Some(w), Some(k)) = (&with, &and_kind) {
            let p = predict(&graphs, w, k, &rank)?;
            v["prediction"] = json!({"with": w, "and_kind": k, "graphs": p.len(), "ids": p});
        }
        out.insert(name, v);
    }
    let doc = json!({"tool": "feynkit-mu-ladder graph-rules", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "dots": dots.display().to_string(), "classes": out, "pass": true});
    publish(None, None, Path::new(a.one("out")?), &doc, Outcome::Diagnostic)
}

/// `transverse --model M --class-record CR --dots CLASS_DOT_DIR --fields "W gh_W" --loops 2 --contracted F.. --out FILE`:
/// rung K's transversality (`mu_ladder::transverse`): the graphs of the class whose internal lines all carry fields of
/// `--fields` and whose loop count is `--loops` (the pure-gauge part), summed with the class record's weights,
/// contracted with p; and the planted control (the first selected graph negated) must break it.
fn transverse(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::graph_rules::read_class;
    use feynkit_renorm::mu_ladder::transverse::check;
    let a = Args::parse(args, &[], &["model", "class-record", "dots", "fields", "loops", "contracted", "out"])?;
    a.reads_all()?;
    let side = feynkit_renorm::mu_ladder::rung_g::Side::load(Path::new(a.one("model")?))?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let cr: Value = serde_json::from_str(&read(a.one("class-record")?)?).map_err(|e| e.to_string())?;
    let mut weights = std::collections::BTreeMap::new();
    for g in cr["graphs"].as_array().ok_or("class record: graphs")? {
        weights.insert(
            g["id"].as_str().ok_or("graph id")?.to_owned(),
            g["weight"].as_i64().ok_or("graph weight")?,
        );
    }
    let fields: BTreeSet<String> = a.one("fields")?.split(' ').map(str::to_owned).collect();
    let loops: u64 = a.one("loops")?.parse().map_err(|e| format!("--loops: {e}"))?;
    let graphs = read_class(Path::new(a.one("dots")?))?;
    let mut selected = Vec::new();
    for g in &graphs {
        let mut pure = g.loops == loops;
        for p in &g.internal_particles {
            if !fields.contains(side.field(p)?) {
                pure = false;
            }
        }
        if pure {
            selected.push(g.id.clone());
        }
    }
    let mut lines = Vec::new();
    for f in a.many("contracted")? {
        for l in read(&f)?.lines().filter(|l| !l.trim().is_empty()) {
            lines.push(serde_json::from_str::<Value>(l).map_err(|e| format!("{f}: {e}"))?);
        }
    }
    let real = check(&lines, &weights, &selected, None)?;
    // the planted control is negated on the first selected graph that is not transverse by itself (a graph that is
    // cannot make the plant fire); the graphs transverse by themselves are reported
    let mut alone_transverse = Vec::new();
    let mut plant_graph = None;
    for g in &selected {
        let one = check(&lines, &weights, std::slice::from_ref(g), None)?;
        if one["transverse"] == true {
            alone_transverse.push(g.clone());
        } else if plant_graph.is_none() {
            plant_graph = Some(g.clone());
        }
    }
    let planted = match &plant_graph {
        Some(g) => check(&lines, &weights, &selected, Some(g))?,
        None => Value::Null,
    };
    let doc = json!({
        "tool": "feynkit-mu-ladder transverse", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "class": cr["header"]["class"], "fields": fields, "loops": loops, "graphs_in_class": graphs.len(),
        "selected": selected, "result": real, "graphs_transverse_alone": alone_transverse,
        "plant": {"graph_negated": plant_graph, "result": planted,
            "fired": planted["transverse"] == false},
    });
    eprintln!(
        "transverse: {} selected graphs of {}; transverse {}; plant (one graph negated) fired {}",
        doc["selected"].as_array().map_or(0, Vec::len), graphs.len(), doc["result"]["transverse"], doc["plant"]["fired"]
    );
    // pass: transverse (the exit of every earlier round, now the report's own)
    let mut doc = doc;
    doc["pass"] = json!(doc["result"]["transverse"] == true);
    publish(None, None, Path::new(a.one("out")?), &doc, Outcome::Diagnostic)
}

/// RULE 2, in ONE place: the END of every command that writes a report. It is called when every input has been read and
/// every check computed. The report is sealed by the one rule (`mu_ladder::provenance::seal`) for what THIS invocation
/// does (`outcome`) and serialised first (nothing is written yet); then `cli_io::write_outputs` writes the side file,
/// when there is one (`order-step --breaking-out`, exclusively), the store, when there is one, and the report, the LAST
/// file; nothing that can fail runs after it, and the exit status is the report's own `pass`: `Ok` if and only if the
/// report says `pass: true`. A completed invocation leaves its outputs AND its report; a failed write of the store or
/// the report removes the side file (only while it is the file this invocation made; it is published into its bound
/// directory, and the store and the report beside it are written exclusively), and a store without its report is an
/// unfinished invocation (`STORE_VALIDITY`).
fn publish(side: Option<(&Path, &str, &cli_io::SideDir)>, store: Option<(&Path, &str)>, report_path: &Path, report: &Value, outcome: Outcome) -> Res<()> {
    let pass = report["pass"] == Value::Bool(true);
    let text = cli_io::sealed_report_text(report, outcome, scope())?;
    cli_io::write_outputs(side, store, (report_path, &text))?;
    if pass {
        Ok(())
    } else {
        Err(format!("the report says pass false (see {})", report_path.display()))
    }
}

/// A report that is not the last output of its invocation (rung-g's per-class files, written before their summary):
/// sealed and serialised, then written; its invocation ends with [`publish`].
fn write_report(path: &Path, v: &Value, outcome: Outcome) -> Res<()> {
    let text = cli_io::sealed_report_text(v, outcome, scope())?;
    write_file(path, &text)
}


/// The reading rule of a step's outputs, in every step report's header (`header.store_validity`)
/// and in the module documentation.
const STORE_VALIDITY: &str = "a store is valid only together with the report of the same invocation, which states the store's sha256; a store without that report is an unfinished invocation";

/// A step's output directory must not exist, or must be an empty directory; anything else (a file, a directory
/// with anything in it, e.g. an earlier invocation's store or report) is refused here, with the options, before
/// any input is opened.
fn fresh_output_dir(out: &Path) -> Res<()> {
    output_dir_why_not(out).map_err(|why| {
        format!(
            "OutputNotFresh: --out {}: {why}; a step's output directory must not exist or must be empty, so that the report beside a store is the report of the invocation that wrote it: REFUSED before any input is opened (the options: --out DIR, a new or empty directory)",
            out.display()
        )
    })
}





fn rung_g(args: &[String]) -> Res<()> {
    let a = Args::parse(
        args,
        &[],
        &["model", "component-model", "pairing", "order", "dots", "out", "plan2", "class", "jobs"],
    )?;
    a.reads_all()?;
    let plan2 = match a.opt("plan2")? {
        Some(p) => {
            let text = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
            Some((p, feynkit_renorm::group_plan::vertex_cut::whole_order_plan(&text, "--plan2")?))
        }
        None => None,
    };
    let mult = Side::load(Path::new(a.one("model")?))?;
    let comp = Side::load(Path::new(a.one("component-model")?))?;
    let ctx = Ctx::new(mult, comp, Path::new(a.one("pairing")?))?;
    let order: usize = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let dots = PathBuf::from(a.one("dots")?);
    let out = PathBuf::from(a.one("out")?);
    let only: BTreeSet<String> = a.many("class")?.into_iter().collect();
    let jobs: usize = a.opt("jobs")?.map(str::parse).transpose().map_err(|e| format!("--jobs: {e}"))?.unwrap_or(8);
    let plan2: Option<Value> = match plan2 {
        Some((p, v)) => {
            let sha = v["model"]["sha256"].as_str().unwrap_or_default();
            if sha != ctx.comp.sha256 {
                return Err(format!(
                    "--plan2 {p}: model sha256 {sha} is not the component model's {}",
                    ctx.comp.sha256
                ));
            }
            if v["order"].as_u64() != Some(order as u64) {
                return Err(format!("--plan2 {p}: order {} is not {order}", v["order"]));
            }
            Some(v)
        }
        None => None,
    };
    let fields = ctx.mult.scheme.fields();
    let mut classes: Vec<(String, Vec<String>)> = Vec::new();
    for e in std::fs::read_dir(&dots).map_err(|e| format!("{}: {e}", dots.display()))? {
        let e = e.map_err(|e| e.to_string())?;
        let name = e.file_name().to_string_lossy().to_string();
        if !e.path().join("graphs.json").is_file() {
            continue;
        }
        let f = feynkit_renorm::group_graphs::split_class(&name, &fields).map_err(|e| format!("{name}: {e}"))?;
        if only.is_empty() || only.contains(&f.join(" ")) {
            classes.push((name, f));
        }
    }
    classes.sort();
    if !only.is_empty() && classes.len() != only.len() {
        let have: BTreeSet<String> = classes.iter().map(|(_, f)| f.join(" ")).collect();
        let missing: Vec<&String> = only.difference(&have).collect();
        return Err(format!("--class without a class directory: {missing:?}"));
    }
    let header = json!({
        "tool": "feynkit-mu-ladder rung-g",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "model_sha256": ctx.mult.sha256,
        "component_model_sha256": ctx.comp.sha256,
        "pairing_sha256": ctx.pairing_sha256,
        "order": order,
        "dots": dots.display().to_string(),
        "tuples_from": if plan2.is_some() { "the plan /2's groups (representative tuples)" } else { "every component tuple" },
        "vertex_table_entries": ctx.table_entries,
    });
    eprintln!("rung-g: {} classes, {} vertex-table entries", classes.len(), ctx.table_entries);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build().map_err(|e| e.to_string())?;
    // rule 2: every class is computed (or its earlier file read) BEFORE any file is written; the new class files
    // are written after, then the summary, the LAST file (`publish`)
    let results: Vec<Res<(Value, bool)>> = pool.install(|| {
        classes
            .par_iter()
            .map(|(name, f)| {
                let path = out.join(format!("{name}.json"));
                let manifest = dots.join(name).join("graphs.json");
                let graphs_sha = std::fs::read(&manifest)
                    .map(|b| feynkit_renorm::group_graphs::sha256_hex(&b))
                    .map_err(|e| format!("{}: {e}", manifest.display()))?;
                if path.is_file() {
                    let v: Value = serde_json::from_str(&std::fs::read_to_string(&path).map_err(|e| e.to_string())?)
                        .map_err(|e| format!("{}: {e}", path.display()))?;
                    // A cached class is taken only when it is this invocation's: the same header (order, models,
                    // pairing, DOT directory, tuple source; the build commit aside) and the same class graph manifest;
                    // else it is refused (an error of the class, so the summary does not pass)
                    let key = |h: &Value| {
                        let mut h = h.clone();
                        if let Some(o) = h.as_object_mut() {
                            o.remove("build_commit");
                        }
                        h
                    };
                    if key(&v["header"]) != key(&header) || v["graphs_json_sha256"] != json!(graphs_sha) {
                        return Err(format!(
                            "{name}: the cached class file {} is not this invocation's (its order, models, pairing, DOTs, tuple source or class graph manifest differ): refused; use a new --out",
                            path.display()
                        ));
                    }
                    return Ok((v, false));
                }
                let tuples: Vec<Vec<String>> = match &plan2 {
                    Some(p) => {
                        let id = f.join(" ");
                        p["groups"]
                            .as_array()
                            .ok_or("plan /2: no groups")?
                            .iter()
                            .filter(|g| g["class_id"].as_str() == Some(id.as_str()))
                            .map(|g| {
                                g["legs"]
                                    .as_array()
                                    .ok_or("plan /2: legs")?
                                    .iter()
                                    .map(|l| l["particle"].as_str().map(str::to_owned).ok_or("leg particle"))
                                    .collect::<Result<Vec<String>, _>>()
                            })
                            .collect::<Result<_, _>>()?
                    }
                    None => ctx.comp.scheme.component_tuples(f).map_err(|e| format!("{name}: {e}"))?,
                };
                let mut v = run_class(&ctx, &dots.join(name), f, &tuples, order).map_err(|e| format!("{name}: {e}"))?;
                v["header"] = header.clone();
                v["graphs_json_sha256"] = json!(graphs_sha);
                eprintln!(
                    "{} {name}: {} graphs, {} tuples, {} component graphs, {} pairs unequal (counting), {} unequal (signed), {:.1} s",
                    v["verdict"], v["multiplet_graphs"], v["tuples"], v["component_graphs"], v["pairs_unequal"],
                    v["pairs_unequal_signed"], v["seconds"].as_f64().unwrap_or(0.0)
                );
                Ok((v, true))
            })
            .collect()
    });
    let mut errors = Vec::new();
    let mut rows = Vec::new();
    let mut new_files: Vec<(PathBuf, Value)> = Vec::new();
    let (mut pass, mut fail) = (0usize, 0usize);
    let mut totals = [0u64; 7];
    for ((name, _), r) in classes.iter().zip(results) {
        match r {
            Ok((v, new)) => {
                if new {
                    new_files.push((out.join(format!("{name}.json")), v.clone()));
                }
                if v["verdict"] == "pass" {
                    pass += 1;
                } else {
                    fail += 1;
                }
                for (i, k) in ["multiplet_graphs", "tuples", "component_graphs", "pairs_compared", "pairs_unequal",
                    "pairs_unequal_signed", "multiplet_keys"].iter().enumerate()
                {
                    totals[i] += v[*k].as_u64().unwrap_or(0);
                }
                rows.push(json!({"class": name, "verdict": v["verdict"], "graphs": v["multiplet_graphs"],
                    "keys": v["multiplet_keys"], "tuples": v["tuples"], "component_graphs": v["component_graphs"],
                    "pairs_unequal": v["pairs_unequal"], "pairs_unequal_signed": v["pairs_unequal_signed"],
                    "without_colouring": v["multiplet_graphs_without_colouring"].as_array().map(Vec::len),
                    "plant_symmetry_factor_pairs_fired": v["plants"]["symmetry_factor_as_weight"]["pairs_fired"],
                    "plant_dropped_graph": v["plants"]["graph_dropped"]["graph"],
                    "plant_dropped_pairs_fired": v["plants"]["graph_dropped"]["pairs_fired"],
                    "plant_dropped_exact": v["plants"]["graph_dropped"]["fired_exactly_where_expected"],
                    "seconds": v["seconds"]}));
            }
            Err(e) => errors.push(json!({"class": name, "error": e})),
        }
    }
    // `pass` the report's own boolean (rule 2: the exit is the summary's `pass`): no class failed or was refused; the
    // per-class counts are `classes_pass`, `classes_fail`
    let all_pass = fail == 0 && errors.is_empty();
    let summary = json!({
        "header": header,
        "classes": classes.len(), "classes_pass": pass, "classes_fail": fail, "errors": errors,
        "pass": all_pass,
        "multiplet_graphs": totals[0], "multiplet_keys": totals[6], "tuples": totals[1], "component_graphs": totals[2],
        "pairs_compared": totals[3], "pairs_unequal": totals[4], "pairs_unequal_signed": totals[5],
        "per_class": rows,
    });
    eprintln!(
        "rung-g summary: {} classes, pass {pass}, fail {fail}, errors {}; graphs {}, tuples {}, component graphs {}, pairs {} ({} unequal counting), {} unequal signed",
        classes.len(), summary["errors"].as_array().map(Vec::len).unwrap_or(0), totals[0], totals[1], totals[2],
        totals[3], totals[4], totals[5]
    );
    for (path, v) in &new_files {
        write_report(path, v, Outcome::Diagnostic)?;
    }
    publish(None, None, &out.join("summary.json"), &summary, Outcome::Diagnostic)
}

/// `same-records --first F --second F --out FILE [--verify-mode MODE] [--expect-keys EXPECT]`: rung D
/// (`mu_ladder::determinism::same_records_with`): the records of the same graphs from two fresh processes in opposite
/// (default), forward, permuted, or unordered orders, by value and by bytes across both mass states, coordinates,
/// decision evidence, elements, and status.
fn same_records(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::determinism::{
        KeysExpectation, SameRecordsOptions, VerifyMode, same_records_with,
    };
    let a = Args::parse(
        args,
        &[],
        &["first", "second", "out", "verify-mode", "expect-keys"],
    )?;
    a.reads_all()?;
    let verify_mode = if a.given("verify-mode") {
        VerifyMode::parse(a.one("verify-mode")?)?
    } else {
        VerifyMode::Reversed
    };
    let keys_expectation = if a.given("expect-keys") {
        KeysExpectation::parse(a.one("expect-keys")?)?
    } else {
        KeysExpectation::Any
    };
    // Both records files through their journals' scheme (their `begin` lines), both of ONE method, a direct run's
    // checked complete before any line is parsed
    let (first, second) = (PathBuf::from(a.one("first")?), PathBuf::from(a.one("second")?));
    feynkit_renorm::records_read::scheme_of_files(&[first.clone(), second.clone()])
        .map_err(|refusal| format!("REFUSED {refusal}"))?;
    let read = |p: &Path| {
        feynkit_renorm::records_read::read_records_text(p)
            .map(|(_, text)| text)
            .map_err(|refusal| format!("REFUSED {refusal}"))
    };
    let opts = SameRecordsOptions {
        verify_mode,
        keys_expectation,
    };
    let mut v = same_records_with(&read(&first)?, &read(&second)?, opts)?;
    v["header"] = json!({
        "tool": "feynkit-mu-ladder same-records",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "first": a.one("first")?,
        "second": a.one("second")?,
        "first_sha256": v["first_sha256"],
        "second_sha256": v["second_sha256"],
        "verify_mode": verify_mode.as_str(),
        "keys_expectation": keys_expectation.as_str(),
    });
    eprintln!(
        "same-records ({}): {} graphs, identical {}, reversed {}, {} keys ({} pre-mass, {} elem), {} equal by value, {} by bytes; pass {}",
        verify_mode.as_str(),
        v["graphs"],
        v["orders_identical"],
        v["orders_reversed"],
        v["keys"],
        v["pre_mass_keys"],
        v["element_keys"],
        v["equal_by_value"],
        v["equal_by_bytes"],
        v["pass"]
    );
    publish(None, None, Path::new(a.one("out")?), &v, Outcome::Diagnostic)
}

/// `map-keys --model M --component-model MJ --pairing P --component-dots DIR --multiplet-dots DIR --out FILE`: each
/// component DOT of DIR mapped to the multiplet graphs of the other DIR with its rung-G key (the multiplet form of a
/// set of component graphs).
fn map_keys(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::rung_g::{component_key, multiplet_dot_key};
    let a = Args::parse(args, &[], &["model", "component-model", "pairing", "component-dots", "multiplet-dots", "out"])?;
    a.reads_all()?;
    let ctx = Ctx::new(
        Side::load(Path::new(a.one("model")?))?,
        Side::load(Path::new(a.one("component-model")?))?,
        Path::new(a.one("pairing")?),
    )?;
    let dots = |d: &str| -> Res<Vec<(String, String)>> {
        let mut v: Vec<(String, String)> = std::fs::read_dir(d)
            .map_err(|e| format!("{d}: {e}"))?
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| p.extension().is_some_and(|x| x == "dot"))
            .map(|p| {
                let id = p.file_stem().unwrap_or_default().to_string_lossy().to_string();
                std::fs::read_to_string(&p).map(|t| (id, t)).map_err(|e| format!("{}: {e}", p.display()))
            })
            .collect::<Res<_>>()?;
        v.sort();
        Ok(v)
    };
    let mut by_key: std::collections::BTreeMap<String, Vec<String>> = std::collections::BTreeMap::new();
    for (id, t) in dots(a.one("multiplet-dots")?)? {
        by_key.entry(multiplet_dot_key(&ctx, &t)?).or_default().push(id);
    }
    let mut map = serde_json::Map::new();
    let mut unmatched = 0;
    for (id, t) in dots(a.one("component-dots")?)? {
        let k = component_key(&ctx, &t)?;
        let m = by_key.get(&k).cloned().unwrap_or_default();
        if m.is_empty() {
            unmatched += 1;
        }
        map.insert(id, json!(m));
    }
    let v = json!({"tool": "feynkit-mu-ladder map-keys", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "map": map, "unmatched": unmatched, "pass": unmatched == 0});
    eprintln!("map-keys: {unmatched} component graphs without a multiplet graph");
    publish(None, None, Path::new(a.one("out")?), &v, Outcome::Diagnostic)
}

/// `record-zeros --records F [--model M --dots DIR --expect-model M0 --expect-dots DIR0 --expect-ids ID,..] --out FILE`
/// (`--model` and `--dots` only with `--expect-ids`): per graph of a records file the keys that are not identically
/// zero; the graphs with one, identified by their rung-G key (from the DOTs of DIR, model M); with `--expect-*`,
/// compared with the graphs predicted BEFORE the run (ids of DIR0, model M0, identified by the same key: graph ids
/// depend on the model).
fn record_zeros(args: &[String]) -> Res<()> {
    use feynkit_renorm::mu_ladder::determinism::nonzero_keys;
    let a = Args::parse(
        args,
        &[],
        &["model", "records", "dots", "expect-model", "expect-dots", "expect-ids", "out"],
    )?;
    // rule 1: the model and the DOTs (both sides) are read only with `--expect-ids`
    if a.given("expect-ids") {
        a.reads_all()?;
    } else {
        a.reads(&["records", "out"])?;
    }
    let read = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()));
    let key_of = |model: &str, dir: &str, id: &str| -> Res<String> {
        let side = Side::load(Path::new(model))?;
        let g = feynkit_renorm::group_graphs::dot::parse(&read(&Path::new(dir).join(format!("{id}.dot")))?)
            .map_err(|e| e.to_string())?;
        feynkit_renorm::group_graphs::multiplet_key_by(&g, &side.scheme, &|rule, _| Ok(rule.to_owned()))
            .map_err(|e| e.to_string())
    };
    // The records file through its journal's scheme (its `begin` line), a direct run's checked complete before any line
    // is parsed
    let (_, records_text) = feynkit_renorm::records_read::read_records_text(Path::new(a.one("records")?))
        .map_err(|refusal| format!("REFUSED {refusal}"))?;
    let rows = nonzero_keys(&records_text)?;
    let nonzero: Vec<&String> = rows.iter().filter(|r| r.2 > 0).map(|r| &r.0).collect();
    let mut v = json!({
        "tool": "feynkit-mu-ladder record-zeros", "build_commit": feynkit_renorm::build_identity::build_commit(),
        "records": rows.len(), "keys": rows.iter().map(|r| r.1).sum::<usize>(),
        "nonzero_keys": rows.iter().map(|r| r.2).sum::<usize>(), "graphs_with_a_nonzero_key": nonzero,
    });
    if let Some(ids) = a.opt("expect-ids")? {
        let (m0, d0) = (a.one("expect-model")?, a.one("expect-dots")?);
        let (m, d) = (a.one("model")?, a.one("dots")?);
        let expected: BTreeSet<String> =
            ids.split(',').map(|id| key_of(m0, d0, id)).collect::<Res<_>>()?;
        let found: BTreeSet<String> = nonzero.iter().map(|id| key_of(m, d, id)).collect::<Res<_>>()?;
        v["expected_graphs"] = json!(ids.split(',').collect::<Vec<_>>());
        v["fired_exactly_on_the_expected_graphs"] = json!(expected == found);
        v["expected_not_fired"] = json!(expected.difference(&found).count());
        v["fired_not_expected"] = json!(found.difference(&expected).count());
    }
    // pass: with --expect-ids the requested comparison (fired exactly on the expected graphs); else nothing is compared
    // and the report is data
    v["pass"] = json!(v["fired_exactly_on_the_expected_graphs"].as_bool().unwrap_or(true));
    eprintln!("record-zeros: {} records, {} non-zero keys, graphs with one: {}; exact {}", v["records"],
        v["nonzero_keys"], nonzero.len(), v["fired_exactly_on_the_expected_graphs"]);
    publish(None, None, Path::new(a.one("out")?), &v, Outcome::Diagnostic)
}

/// `plant-model --model M --rules R1,R2 --lorentz NAME --structure TEXT --out FILE`: a PLANTED copy of a model file:
/// a new Lorentz structure NAME (spins copied from the rules' current first structure) and the rules R1, R2, ... made
/// to use it instead of their own (a data-level plant; the file name must hold no '-').
fn plant_model(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["model", "rules", "lorentz", "structure", "out"])?;
    a.reads_all()?;
    let out = a.one("out")?;
    if Path::new(out).file_name().is_some_and(|n| n.to_string_lossy().contains('-')) {
        return Err("--out: a model file name must hold no '-'".into());
    }
    let mut m: Value = serde_json::from_str(
        &std::fs::read_to_string(a.one("model")?).map_err(|e| format!("--model: {e}"))?,
    )
    .map_err(|e| e.to_string())?;
    let name = a.one("lorentz")?.to_owned();
    let rules: Vec<String> = a.one("rules")?.split(',').map(str::to_owned).collect();
    let mut spins = Value::Null;
    let mut changed = 0;
    let lorentz = m["lorentz_structures"].as_array().ok_or("model: lorentz_structures")?.clone();
    if lorentz.iter().any(|l| l["name"] == name.as_str()) {
        return Err(format!("Lorentz structure {name} exists already"));
    }
    for r in m["vertex_rules"].as_array_mut().ok_or("model: vertex_rules")? {
        if rules.iter().any(|x| r["name"] == x.as_str()) {
            let old = r["lorentz_structures"][0].as_str().ok_or("rule's Lorentz structure")?.to_owned();
            spins = lorentz.iter().find(|l| l["name"] == old.as_str()).map(|l| l["spins"].clone()).unwrap_or(Value::Null);
            r["lorentz_structures"] = json!([name]);
            changed += 1;
        }
    }
    if changed != rules.len() {
        return Err(format!("{changed} of {} rules found", rules.len()));
    }
    m["lorentz_structures"]
        .as_array_mut()
        .expect("checked")
        .push(json!({"name": name, "spins": spins, "structure": a.one("structure")?}));
    write_file(Path::new(out), &serde_json::to_string(&m).map_err(|e| e.to_string())?)?;
    eprintln!("plant-model: {changed} rules now use {name}");
    Ok(())
}

/// `transverse-coefficient --class-record CR --key R,K --expect POLY --out FILE`: rung K, a two-point gauge class
/// against a polynomial of the caller: `X` of the key's four-dimensional transverse structure (`mu_ladder::transverse::
/// transverse_coefficient`, basis element `j = 0`) compared by value with POLY (and with its negative, the sign
/// convention stated).
fn transverse_coefficient(args: &[String]) -> Res<()> {
    use symbolica::atom::{Atom, AtomCore};
    let a = Args::parse(args, &[], &["class-record", "key", "expect", "out"])?;
    a.reads_all()?;
    let cr: Value = serde_json::from_str(
        &std::fs::read_to_string(a.one("class-record")?).map_err(|e| format!("--class-record: {e}"))?,
    )
    .map_err(|e| e.to_string())?;
    let (r, k) = a.one("key")?.split_once(',').ok_or("--key R,K")?;
    let (r, k): (i64, i64) = (r.parse().map_err(|_| "--key")?, k.parse().map_err(|_| "--key")?);
    let key = cr["keys"]
        .as_array()
        .ok_or("keys")?
        .iter()
        .find(|x| x["r"].as_i64() == Some(r) && x["k"].as_i64() == Some(k))
        .ok_or("no such key")?;
    let iv = key["by_invariant"].as_array().ok_or("by_invariant")?;
    if iv.len() != 1 || iv[0]["j"].as_i64() != Some(0) {
        return Err("not a class of one basis element".into());
    }
    if iv[0].get("flavour").is_some() {
        return Err("a value with a flavour factor (not handled here: refused)".into());
    }
    let v = Atom::parse(iv[0]["value"].as_str().ok_or("value")?, "feynkit_renorm_mu_ladder", Default::default())
        .map_err(|e| e.to_string())?;
    let x = feynkit_renorm::mu_ladder::transverse::transverse_coefficient(&v)?;
    let expect = Atom::parse(a.one("expect")?, "feynkit_renorm_mu_ladder", Default::default()).map_err(|e| e.to_string())?;
    let same = (&x - &expect).expand().is_zero();
    let opposite = (&x + &expect).expand().is_zero();
    let out = json!({"tool": "feynkit-mu-ladder transverse-coefficient",
        "build_commit": feynkit_renorm::build_identity::build_commit(), "class": cr["header"]["class"], "key": [r, k],
        "X": x.to_string(), "expected": expect.to_string(), "equal": same, "equal_to_minus_expected": opposite,
        "pass": same || opposite});
    // pass: the requested comparison, X equal to the expected value up to the stated sign convention
    eprintln!("transverse-coefficient: X = {x}; equal {same}; equal to minus the expected {opposite}");
    publish(None, None, Path::new(a.one("out")?), &out, Outcome::Diagnostic)
}

/// `plant-json --model M --pointer /json/pointer (--value JSON | --negate | --remove) --out FILE`: a PLANTED copy of a JSON file (a
/// model, a class record) with the value at one JSON pointer replaced, or a text value wrapped as `-(...)`, the
/// value at one JSON pointer replaced (a data-level plant; the old and new values are printed; no '-' in FILE).
fn plant_json(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["negate", "remove"], &["model", "pointer", "value", "out"])?;
    // rule 1: one mode: `--remove` reads no value and no `--negate`; `--negate` reads no value; else `--value`
    let reads: &[&str] = if a.given("remove") {
        &["model", "pointer", "out", "remove"]
    } else if a.given("negate") {
        &["model", "pointer", "out", "negate", "remove"]
    } else {
        &["model", "pointer", "value", "out", "negate", "remove"]
    };
    a.reads(reads)?;
    let out = a.one("out")?;
    if Path::new(out).file_name().is_some_and(|n| n.to_string_lossy().contains('-')) {
        return Err("--out: a model file name must hold no '-'".into());
    }
    let mut m: Value = serde_json::from_str(
        &std::fs::read_to_string(a.one("model")?).map_err(|e| format!("--model: {e}"))?,
    )
    .map_err(|e| e.to_string())?;
    let negate = a.flag("negate")?;
    if a.flag("remove")? {
        // `--remove`: the element at the pointer removed from its array (e.g. one vertex rule of a model)
        let p = a.one("pointer")?;
        let (parent, last) = p.rsplit_once('/').ok_or_else(|| format!("--pointer {p}: no parent"))?;
        let k: usize = last.parse().map_err(|_| format!("--pointer {p}: --remove takes an array index"))?;
        let arr = m.pointer_mut(parent).and_then(Value::as_array_mut).ok_or_else(|| format!("--pointer {p}: the parent is no array"))?;
        if k >= arr.len() {
            return Err(format!("--pointer {p}: index {k} beyond the array ({})", arr.len()));
        }
        let gone = arr.remove(k);
        eprintln!("plant-json: {p} removed: {:.200}", gone.to_string());
    } else {
        let new: Option<Value> = if negate { None } else { Some(serde_json::from_str(a.one("value")?).map_err(|e| format!("--value: {e}"))?) };
        let p = a.one("pointer")?;
        let slot = m.pointer_mut(p).ok_or_else(|| format!("--pointer {p}: not in the model"))?;
        let new = match new {
            Some(v) => v,
            None => json!(format!("-({})", slot.as_str().ok_or("--negate: the value at the pointer is not a text")?)),
        };
        eprintln!("plant-json: {p}: {:.200} -> {:.200}", slot.to_string(), new.to_string());
        *slot = new;
    }
    // rule 2: the one output, last
    let text = serde_json::to_string(&m).map_err(|e| e.to_string())?;
    write_file(Path::new(out), &text)
}

#[cfg(test)]
mod tests {
    use super::{direct_output_dir, fresh_output_dir};

    #[test]
    fn a_used_output_directory_is_refused_by_each_entrys_name() {
        let base = std::env::temp_dir().join(format!("dc_om5_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let (absent, empty, used) = (base.join("absent"), base.join("empty"), base.join("used"));
        std::fs::create_dir_all(&empty).unwrap();
        std::fs::create_dir_all(&used).unwrap();
        std::fs::write(used.join("store.json"), "{}").unwrap();
        let direct = direct_output_dir(&used).unwrap_err();
        let tagged = fresh_output_dir(&used).unwrap_err();
        let taken = [&absent, &empty].map(|d| (direct_output_dir(d).is_ok(), fresh_output_dir(d).is_ok()));
        let _ = std::fs::remove_dir_all(&base);
        assert!(direct.starts_with("OutputNotEmpty: --out ") && direct.contains("not empty (it holds store.json)"), "{direct}");
        assert!(tagged.starts_with("OutputNotFresh: --out ") && tagged.contains("not empty (it holds store.json)"), "{tagged}");
        assert_eq!(taken, [(true, true), (true, true)]);
    }
}
