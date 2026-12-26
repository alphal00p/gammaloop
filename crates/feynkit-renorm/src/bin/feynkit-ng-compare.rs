//! `feynkit-ng-compare`: the comparison tool for the `sm_ng` stores ([`feynkit_renorm::ng_compare`]).
//!
//! ```text
//! feynkit-ng-compare compare --domain d1|d2|d3 --a <sm_ng store> --b <store> --ledger-a <L> --ledger-b <L>
//!                            [--entries e1,e2] [--out <verdict.json>]
//! feynkit-ng-compare selftest --pin <one-family T2 store> --pin-ledger <L> --three <three-family store> --out <dir>
//! feynkit-ng-compare words --model sm|sm_ng --store <store> --entries e1,e2 --out <census.json>
//! feynkit-ng-compare lift --in <one-family store> --out <sm_ng store>          (a TEST FIXTURE, never a result)
//! feynkit-ng-compare lower --in <three-family store> --entries e1,e2 --out <sm_ng store>   (a TEST FIXTURE)
//! feynkit-ng-compare reality --parameters-file <model file> --parameters-sha256 <its pin> --model-file <the run's model file>
//!                            --store <store> --step <its step record> --step-sha256 <its pin> [--store ... --step ...]
//!                            --bases <dir> [--prefixes DeltaS1,DeltaS2] [--entries DeltaS1,DeltaS2] --out <report.json>
//!     the READ-ONLY reality check of the values in given files (`ng_compare::reality`; check-only): (a) every parameter of the
//!     parameters file with a prefix, resolved to the external real parameters, real iff its images under i -> +s and
//!     i -> -s agree (two primes); (b) the entries of each store fitted class by class onto the Hermitian basis Q of
//!     <dir>/bases/<port model>_counterterm_Q.json.gz, each coefficient real iff its two images agree (two primes,
//!     D = 6, 8). Each store is bound to its step record (the i-th --step and --step-sha256) and the run's model file
//!     (`ng_result::bind_tool`); the port model is the one the records name (all the same), and
//!     each store is read and fitted on ITS OWN bound model (the port model at its record's order), the basis
//!     included. Q's bytes must have every record's `inputs.bases.counterterm` (`ng_result::bind_basis`), the
//!     parameters file's bytes the caller's `--parameters-sha256` (`ng_result::pinned_bytes`; no record names it).
//!     Exit status 0: every value tested real and no class undecided; 1 otherwise; 2 an input refusal.
//! feynkit-ng-compare covariance --store <store> --step <its step record> --step-sha256 <its pin>
//!                               --model-file <the run's model file> [--order L] [--dimension D] [--samples N]
//!                               [--declared-not-checked "<entry> (r, k): <why>"] --out <report.json>
//!     Flavour (spurion) covariance of every entry and key of a store (`flavour_checks::covariance`
//!     on the model the store's STEP RECORD names, bound by `ng_result::bind_tool` (the record by
//!     its pin and the project's ledger, the store and the model file by the record's digests, the store header's
//!     model and target, the model file's name; `--model` and a `declared:` statement do not bind), at the step's
//!     sampling size of the record's order L (`--order`, when given, must be it); a symbolic model is decided in the
//!     decision fields), D default 6, N samples per class default 4; pi at
//!     a rational drawn from the store's digest. Exit status 0: every non-zero piece received a verdict and every one
//!     is covariant; 1 otherwise, refused by name in the report (`no_samples`; `not_checked`, a piece
//!     the library could not check and that was not declared; `nothing_tested`; `all_zero`); 2 an input refusal.
//! feynkit-ng-compare bcheck --store <order-1 store> --step <its step record> --step-sha256 <its pin>
//!                           --model-file <the run's model file> --verdict <gate verdict> --verdict-sha256 <pin> --plan <plan>
//!                           --classes <records dir> --values <file>:<sha256> [--values ...]
//!                           [--samples N] [--ids a,b] [--plant none|one_coefficient|alias] [--plant-class "f1 f2"]
//!                           --out <report.json>
//!     The B check (`ng_compare::bcheck`; check-only), on the model the store's step record names
//!     (`ng_result::bind_tool`, as covariance), with `--verdict-sha256` the record's `inputs.binding.pin` and the
//!     plan's bytes its `inputs.plan.sha256` (`ng_result::bind_run_records`, before anything else is read): for every class of the store, the records'
//!     numeric contracted values at the size N of each digest-bound values file (the tables of the check of every class) against the
//!     store's readouts specialised at the same N, decided in the fields; N samples per class default 3 (at least
//!     one: zero is refused `not_evaluated` by the library); the rows those of the order's definition (a missing entry
//!     or key refused `key_missing`). Exit status 0: every row and class equal at every size; 1 otherwise; 2 an input
//!     refusal.
//! feynkit-ng-compare d18-result --step <order step record> --step-sha256 <its pin> --store <the store it wrote>
//!                               --model-file <the run's model file> --producer-binary <the binary that ran the step>
//!                               --producer-sums <the producer's bin/<short commit>/SHA256SUMS> --out <result.json>
//!     The result file `feynkit-renorm-d18-result/3` (`ng_result::write_result`
//!     ): identity, the agreed entries, the sha256 of each agreed slot's stored
//!     string and the zero slots by name. The producer binary's sha256 is computed here from its bytes; its file name
//!     and the name of the sums' directory are handed to the library. `--out` is written as `<out>.tmp` (created new,
//!     synced), then hard-linked to `<out>` (which must not exist), then the tmp is removed: a refusal or a failed
//!     write leaves no `<out>`. Exit status 0: written (its sha256 printed); 1 refused by name; 2 an input refusal of
//!     the tool.
//! compare options (declared, written into the verdict): --exclude-classes pure-gauge, --no-restoring-metadata
//! ```
//!
//! `<L>` (repeatable: one per loop order of the store's entries) is `step:<order step record>` (the highest order bound
//! to the store file's sha256, each lower one to the lower store the next record names) or `declared:<statement>`. Side
//! A is read with `sm_ng`; side B with `sm_one_family`, `sm` or `sm_ng`. A `.gz` store is read decompressed. Exit
//! status: 0 pass, 1 a comparison failed (the verdict says where), 2 an input refusal.

use std::io::Read;

use feynkit_renorm::cli_args::{Args, unread_options};
use feynkit_renorm::ng_compare::{Domain, Ledger, Options, Side, compare, fixtures};
use feynkit_renorm::spec::Model;
use feynkit_renorm::store::OrderStore;

fn read_text(path: &str) -> Result<String, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    if path.ends_with(".gz") {
        let mut s = String::new();
        flate2::read::GzDecoder::new(&bytes[..]).read_to_string(&mut s).map_err(|e| format!("{path}: {e}"))?;
        Ok(s)
    } else {
        String::from_utf8(bytes).map_err(|e| format!("{path}: {e}"))
    }
}

fn file_sha(path: &str) -> Result<String, String> {
    use sha2::Digest;
    let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
    Ok(format!("{:x}", sha2::Sha256::digest(&bytes)))
}

fn ledger(spec: &str) -> Result<Ledger, String> {
    if let Some(path) = spec.strip_prefix("step:") {
        let v: serde_json::Value = serde_json::from_str(&read_text(path)?).map_err(|e| format!("{path}: {e}"))?;
        Ledger::from_step_record(path, &v, Some(file_sha(path)?)).map_err(|e| e.to_string())
    } else if let Some(s) = spec.strip_prefix("declared:") {
        if s.trim().is_empty() {
            return Err("an empty declared: ledger (state what the provenance is)".into());
        }
        Ok(Ledger::Declared(s.to_owned()))
    } else {
        Err(format!("a ledger is step:<path> or declared:<statement>, got {spec:?}"))
    }
}

fn side(label: &str, model: Model, path: &str, led: &[String]) -> Result<Side, String> {
    let text = read_text(path)?;
    let store = OrderStore::from_json(&model, &text).map_err(|e| format!("{path}: {e}"))?;
    let ledgers = led.iter().map(|l| ledger(l)).collect::<Result<Vec<_>, _>>()?;
    Ok(Side { label: format!("{label}: {path}"), model, store, sha256: Some(file_sha(path)?), ledgers })
}

fn write(path: &str, v: &serde_json::Value) -> Result<(), String> {
    let text = serde_json::to_string_pretty(v).map_err(|e| e.to_string())?;
    std::fs::write(path, text + "\n").map_err(|e| format!("{path}: {e}"))
}

/// A refusal of the binding of a store to its step record (`ng_result::bind_tool`), as the tool's error: exit status
/// 2, the name first.
fn refused(r: feynkit_renorm::ng_result::ResultRefusal) -> String {
    format!("REFUSED {r}")
}

/// A file the binding reads, parsed by the tool (`serde_json`, as every parse of these tools); not JSON is refused
/// `Input` (`ng_result::INPUT`).
fn parse_json(what: &str, path: &str, bytes: &[u8]) -> Result<serde_json::Value, String> {
    serde_json::from_slice(bytes)
        .map_err(|e| refused(feynkit_renorm::ng_result::ResultRefusal { name: feynkit_renorm::ng_result::INPUT, detail: format!("{what} {path} is not JSON: {e}") }))
}

/// A store bound to its step record and the run's model file ([`bound_store`]): the bound model, the BYTES the binding
/// hashed (the store's text, the model file's text; no tool re-reads either file), and the paths of the record and the
/// model file.
struct BoundStore {
    b: feynkit_renorm::ng_result::BoundModel,
    text: String,
    model_text: String,
    step_path: String,
    model_path: String,
}

/// The store `store_path` bound to its step record (`--step`, `--step-sha256`) and the run's model file
/// (`--model-file`) by `ng_result::bind_tool`; `opts` are the three options and `--model` as the tool read them
/// (`ng_result::tool_options`).
fn bound_store(opts: (Option<&str>, Option<&str>, Option<&str>, Option<&str>), store_path: &str) -> Result<BoundStore, String> {
    use feynkit_renorm::ng_result::{ToolBinding, bind_tool, tool_options};
    let (step_path, pin, model_path) = tool_options(opts.0, opts.1, opts.2, opts.3).map_err(refused)?;
    let step = std::fs::read(step_path).map_err(|e| format!("{step_path}: {e}"))?;
    let text = read_text(store_path)?;
    let model_file = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let record = parse_json("the step record", step_path, &step)?;
    let store_doc = parse_json("the store", store_path, text.as_bytes())?;
    let model_doc = parse_json("the model file", model_path, &model_file)?;
    let b = bind_tool(&ToolBinding {
        step_record: &step,
        step_record_sha256: pin,
        record: &record,
        store: text.as_bytes(),
        store_doc: &store_doc,
        model_file: &model_file,
        model_doc: &model_doc,
    })
    .map_err(refused)?;
    // bind_tool admitted the model file as UTF-8 (its Input)
    let model_text = String::from_utf8(model_file).map_err(|e| format!("{model_path}: {e}"))?;
    Ok(BoundStore { b, text, model_text, step_path: step_path.to_owned(), model_path: model_path.to_owned() })
}

/// The binding block of a report.
fn binding_json(b: &feynkit_renorm::ng_result::BoundModel, step_path: &str, model_path: &str) -> serde_json::Value {
    serde_json::json!({
        "by": "feynkit_renorm::ng_result::bind_tool (the store's step record)",
        "step_record": {"path": step_path, "sha256": b.bound.step_record_sha256},
        "store_sha256": b.bound.store_sha256,
        "model_file": {"path": model_path, "sha256": b.bound.model_file_sha256},
        "port_model": b.port_model, "order": b.order, "target": b.target,
    })
}

fn run_compare(args: &[String]) -> Result<i32, String> {
    let a = Args::parse(args, &["no-restoring-metadata"], &["domain", "a", "b", "ledger-a", "ledger-b", "entries", "exclude-classes", "out"])?;
    a.requires(&["domain", "a", "b", "ledger-a", "ledger-b"])?;
    let domain = Domain::parse(a.one("domain")?).ok_or("--domain is d1, d2 or d3")?;
    let ng = fixtures::sm_ng()?;
    let b_model = match domain {
        Domain::OneFamily => Model::builtin("sm_one_family").map_err(|e| e.to_string())?,
        Domain::ThreeFamily => Model::builtin("sm").map_err(|e| e.to_string())?,
        Domain::Words => fixtures::sm_ng()?,
    };
    let sa = side("A", ng, a.one("a")?, &a.many("ledger-a")?)?;
    let sb = side("B", b_model, a.one("b")?, &a.many("ledger-b")?)?;
    let scope: Option<Vec<String>> = a.opt("entries")?.map(|s| s.split(',').map(str::to_owned).collect());
    let out = a.opt("out")?.map(str::to_owned);
    let options = Options {
        exclude_pure_gauge: match a.opt("exclude-classes")? {
            None => false,
            Some("pure-gauge") => true,
            Some(x) => return Err(format!("--exclude-classes takes pure-gauge, got {x:?}")),
        },
        no_restoring_metadata: a.flag("no-restoring-metadata")?,
    };
    match compare(domain, &sa, &sb, scope.as_deref(), &options) {
        Ok(v) => {
            let j = v.to_json();
            if let Some(p) = &out {
                write(p, &j)?;
            }
            println!("{} pass={} refusal={:?} counts={:?}", domain.as_str(), v.pass, v.refusal, v.counts);
            for f in v.failures.iter().take(10) {
                println!("  {f}");
            }
            Ok(if v.pass { 0 } else { 1 })
        }
        Err(r) => {
            println!("{} INPUT REFUSAL {r}", domain.as_str());
            if let Some(p) = &out {
                write(p, &serde_json::json!({"input_refusal": r.to_string()}))?;
            }
            Ok(2)
        }
    }
}

fn run_selftest(args: &[String]) -> Result<i32, String> {
    let a = Args::parse(args, &[], &["pin", "pin-ledger", "three", "out"])?;
    a.requires(&["pin", "pin-ledger", "three", "out"])?;
    let one = Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
    let sm = Model::builtin("sm").map_err(|e| e.to_string())?;
    let pin_path = a.one("pin")?;
    let pin = OrderStore::from_json(&one, &read_text(pin_path)?).map_err(|e| format!("{pin_path}: {e}"))?;
    let led = a.many("pin-ledger")?.iter().map(|l| ledger(l)).collect::<Result<Vec<Ledger>, _>>()?;
    let three_path = a.one("three")?;
    let three = OrderStore::from_json(&sm, &read_text(three_path)?).map_err(|e| format!("{three_path}: {e}"))?;
    let dir = a.one("out")?;
    std::fs::create_dir_all(dir).map_err(|e| format!("{dir}: {e}"))?;
    let cases = fixtures::selftest(&pin, Some(file_sha(pin_path)?), led, &three)?;
    let mut ok = true;
    let mut rows = Vec::new();
    for (k, c) in cases.iter().enumerate() {
        ok &= c.ok();
        println!("{:>2} {} {} expected={:?} got={:?} {}", k, if c.ok() { "OK  " } else { "FAIL" }, c.domain, c.expected, c.got, c.name);
        write(&format!("{dir}/case_{k:02}.json"), &c.verdict)?;
        rows.push(serde_json::json!({"case": k, "name": c.name, "domain": c.domain, "expected": c.expected,
            "got": c.got, "only_expected": c.only_expected, "ok": c.ok()}));
    }
    write(
        &format!("{dir}/selftest.json"),
        &serde_json::json!({"pin": pin_path, "pin_sha256": file_sha(pin_path)?, "three": three_path,
            "three_sha256": file_sha(three_path)?, "all_ok": ok, "cases": rows}),
    )?;
    println!("selftest all_ok={ok} ({} cases)", cases.len());
    Ok(if ok { 0 } else { 1 })
}

fn run_words(args: &[String]) -> Result<i32, String> {
    let a = Args::parse(args, &[], &["model", "store", "entries", "out"])?;
    a.requires(&["model", "store", "entries", "out"])?;
    let model = match a.one("model")? {
        "sm_ng" => fixtures::sm_ng()?,
        m => Model::builtin(m).map_err(|e| e.to_string())?,
    };
    let path = a.one("store")?;
    let store = OrderStore::from_json(&model, &read_text(path)?).map_err(|e| format!("{path}: {e}"))?;
    let scope: Vec<String> = a.one("entries")?.split(',').map(str::to_owned).collect();
    let mut v = feynkit_renorm::ng_compare::word_census(&model, &store, &scope).map_err(|e| e.to_string())?;
    v["store"] = serde_json::json!(path);
    v["store_sha256"] = serde_json::json!(file_sha(path)?);
    println!("one-family-invisible groups: {}", v["one_family_invisible_groups"].as_array().map_or(0, Vec::len));
    write(a.one("out")?, &v)?;
    Ok(0)
}

/// A TEST FIXTURE store: `lift` an accepted one-family store to `sm_ng` (plain rule: the smallest typed word per
/// monomial, no `N_g`, no pair), or `lower` a three-family store to `sm_ng` on the named entries (no `N_g`).
fn run_fixture(kind: &str, args: &[String]) -> Result<i32, String> {
    let a = Args::parse(args, &[], &["in", "entries", "out"])?;
    a.requires(&["in", "out"])?;
    let ng = fixtures::sm_ng()?;
    let path = a.one("in")?;
    let store = if kind == "lift" {
        let one = Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
        let pin = OrderStore::from_json(&one, &read_text(path)?).map_err(|e| format!("{path}: {e}"))?;
        let mut lifted = fixtures::lift(&pin, &one, &ng, &fixtures::LiftRule::default())?;
        lifted.set_provenance(serde_json::json!({"test_fixture": "lift (plain rule)", "lifted_from_sha256": file_sha(path)?}));
        lifted
    } else {
        let sm = Model::builtin("sm").map_err(|e| e.to_string())?;
        let three = OrderStore::from_json(&sm, &read_text(path)?).map_err(|e| format!("{path}: {e}"))?;
        let scope: Vec<String> = a.one("entries")?.split(',').map(str::to_owned).collect();
        fixtures::lower(&three, 3, &ng, &scope, &Default::default())?
    };
    let text = store.to_native_json().map_err(|e| e.to_string())?;
    std::fs::write(a.one("out")?, text).map_err(|e| e.to_string())?;
    println!("{kind}: {path} -> {} (TEST FIXTURE, sha256 {})", a.one("out")?, fixtures::sha256(&store.to_native_json().map_err(|e| e.to_string())?));
    Ok(0)
}

/// The run's gate verdict and plan of a records' command, tied to the step record (`ng_result::bind_run_records`).
fn run_records_json(verdict_pin: &str, plan_sha256: &str) -> serde_json::Value {
    serde_json::json!({
        "by": "feynkit_renorm::ng_result::bind_run_records (the step record's inputs.binding.pin and inputs.plan.sha256)",
        "verdict_pin": verdict_pin, "plan_sha256": plan_sha256,
    })
}

/// The reality check (module documentation; `feynkit_renorm::ng_compare::reality`).
fn run_reality(args: &[String]) -> Result<i32, String> {
    use feynkit_renorm::ng_compare::{reality, value};
    use feynkit_renorm::ng_result::{INPUT, PARAMETERS_BOUND_BY, bind_basis, pinned_bytes};
    let a = Args::parse(
        args,
        &[],
        &[
            "model-file", "parameters-file", "parameters-sha256", "store", "step", "step-sha256", "model", "bases", "prefixes",
            "entries", "out",
        ],
    )?;
    a.requires(&["parameters-file", "store", "bases", "out"])?;
    // the parameters file is bound only by the caller's pin
    let params_pin = a
        .opt("parameters-sha256")?
        .ok_or_else(|| format!("REFUSED {INPUT}: --parameters-file without --parameters-sha256 (its pin; no step record names this file)"))?;
    // EACH store bound to its step record (the i-th --step and --step-sha256) and the run's model file by
    // ng_result::bind_tool; the model is the one the records name, and every record names the same
    let stores = a.many("store")?;
    let (steps, pins) = (a.many("step")?, a.many("step-sha256")?);
    if steps.len() != stores.len() || pins.len() != stores.len() {
        return Err(format!(
            "REFUSED {INPUT}: {} --store, {} --step and {} --step-sha256: one step record and one pin per store",
            stores.len(),
            steps.len(),
            pins.len()
        ));
    }
    let mut bound = Vec::new();
    for ((s, st), pin) in stores.iter().zip(&steps).zip(&pins) {
        bound.push(bound_store((Some(st.as_str()), Some(pin.as_str()), a.opt("model-file")?, a.opt("model")?), s)?);
    }
    let first = &bound.first().ok_or("--store: at least one store")?.b;
    if let Some(x) = bound.iter().find(|x| x.b.port_model != first.port_model) {
        return Err(format!(
            "REFUSED {INPUT}: the stores' step records name the port models {:?} and {:?}: one model per run of the check",
            first.port_model, x.b.port_model
        ));
    }
    let port = first.port_model.clone();
    // each store read on ITS OWN bound model: the record's port model at the record's order
    let mut read = Vec::new();
    for (s, x) in stores.iter().zip(&bound) {
        let m = &x.b.model;
        let store = OrderStore::from_json(m, &x.text).map_err(|e| format!("{s}: {e}"))?;
        eprintln!(
            "reality (store) {s}: read on the port model {} of its own step record, order {}, sampling size {}",
            m.name(),
            x.b.order,
            m.generations()
        );
        read.push(store);
    }
    // the parameters file against the caller's pin, and the basis Q against EVERY bound record's
    // inputs.bases.counterterm, before the basis reader runs
    let model_path = a.one("parameters-file")?;
    let pbytes = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let p_sha = pinned_bytes("the parameters file", &pbytes, params_pin).map_err(refused)?;
    let qpath = std::path::Path::new(a.one("bases")?).join(format!("bases/{port}_counterterm_Q.json.gz"));
    let qpath = qpath.to_str().ok_or("the bases path is not UTF-8")?.to_owned();
    let qbytes = std::fs::read(&qpath).map_err(|e| format!("{qpath}: {e}"))?;
    let mut q_sha = String::new();
    for x in &bound {
        q_sha = bind_basis(&x.b, "counterterm", &qbytes).map_err(refused)?;
    }
    let list = |k: &str| -> Result<Vec<String>, String> {
        Ok(a.opt(k)?.unwrap_or("DeltaS1,DeltaS2").split(',').map(str::to_owned).collect())
    };
    let prefixes = list("prefixes")?;
    let entries = list("entries")?;
    // the fields: drawn after every input is read, from all their digests; the digests of the bytes bound
    let mut digests = vec![p_sha.clone(), q_sha.clone()];
    for x in &bound {
        digests.push(x.b.bound.store_sha256.clone());
    }
    let seed = format!("reality|{}", digests.join("|"));
    let fields = value::verification_fields(&seed, &Default::default());
    let doc: serde_json::Value = serde_json::from_slice(&pbytes).map_err(|e| format!("{model_path}: {e}"))?;
    let pre: Vec<&str> = prefixes.iter().map(String::as_str).collect();
    let pa = reality::model_parameters(&doc, &pre, &fields, &seed).map_err(|e| e.to_string())?;
    eprintln!("reality (a) {model_path}: {} tested, {} real, {} meet the imaginary unit, {} not real", pa.tested, pa.real, pa.meets_i, pa.not_real.len());
    let mut qtext = String::new();
    flate2::read::GzDecoder::new(&qbytes[..]).read_to_string(&mut qtext).map_err(|e| format!("{qpath}: {e}"))?;
    let qdoc: serde_json::Value = serde_json::from_str(&qtext).map_err(|e| format!("{qpath}: {e}"))?;
    let ent: Vec<&str> = entries.iter().map(String::as_str).collect();
    let mut sb = Vec::new();
    let mut all_real = pa.not_real.is_empty();
    for ((s, x), store) in stores.iter().zip(&bound).zip(&read) {
        // every model-dependent read on the store's own bound model, the basis included
        let m = &x.b.model;
        let q = feynkit_renorm::order_loop::basis_from_json(m, &qdoc).map_err(|e| format!("{qpath}: {e}"))?;
        let present: Vec<&str> = ent.iter().copied().filter(|e| store.entry(e).is_some()).collect();
        let r = reality::store_coefficients(m, store, &present, &q, &fields, &[6, 8], &seed).map_err(|e| e.to_string())?;
        eprintln!("reality (b) {s}: entries {present:?}, classes {:?}, {} coefficients tested, {} real, {} not real, {} classes undecided",
            r.classes, r.tested, r.real, r.not_real.len(), r.undecided.len());
        all_real &= r.not_real.is_empty() && r.undecided.is_empty();
        sb.push(serde_json::json!({
            "store": s, "sha256": x.b.bound.store_sha256, "entries": present, "classes_fitted": r.classes,
            "coefficients_tested": r.tested, "coefficients_real": r.real, "not_real": reality::not_real_json(&r.not_real),
            "classes_undecided": r.undecided,
            "read_on": {"model": m.name(), "order": x.b.order, "sampling_size": m.generations()},
            "basis_elements": q.elements.len(),
            "binding": binding_json(&x.b, &x.step_path, &x.model_path),
        }));
    }
    let report = serde_json::json!({
        "tool": "feynkit-ng-compare reality (check-only)",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "fields": fields.iter().map(|f| f.p()).collect::<Vec<_>>(),
        "dimensions_of_the_fits": [6, 8],
        "basis": {"path": qpath, "sha256": q_sha, "bound_by": "every step record's inputs.bases.counterterm (ng_result::bind_basis)"},
        "parameters_file": {"path": model_path, "sha256": p_sha, "bound_by": PARAMETERS_BOUND_BY, "prefixes": prefixes,
            "parameters_tested": pa.tested, "parameters_real": pa.real, "parameters_meeting_the_imaginary_unit": pa.meets_i,
            "external_parameters": pa.externals, "not_real": reality::not_real_json(&pa.not_real)},
        "stores": sb,
        "model_binding": feynkit_renorm::ng_result::MODEL_BINDING_LIMIT,
        "record_admission": feynkit_renorm::ng_result::RECORD_ADMISSION_LIMIT,
        "all_real": all_real,
    });
    write(a.one("out")?, &report)?;
    Ok(if all_real { 0 } else { 1 })
}

/// The flavour covariance (module documentation).
fn run_covariance(args: &[String]) -> Result<i32, String> {
    use feynkit_renorm::flavour_checks::{FlavourCheckError, covariance};
    use symbolica::atom::{Atom, AtomCore, Symbol};
    let a = Args::parse(
        args,
        &[],
        &["store", "step", "step-sha256", "model-file", "model", "order", "dimension", "samples", "declared-not-checked", "out"],
    )?;
    a.requires(&["store", "out"])?;
    // the model the store's STEP RECORD names, bound by ng_result::bind_tool
    let path = a.one("store")?;
    let BoundStore { b: bound, text, step_path, model_path, .. } =
        bound_store((a.opt("step")?, a.opt("step-sha256")?, a.opt("model-file")?, a.opt("model")?), path)?;
    let num = |k: &str, d: usize| -> Result<usize, String> {
        a.opt(k)?.map_or(Ok(d), |t| t.parse::<usize>().map_err(|e| format!("--{k} {t:?}: {e}")))
    };
    // --order, when given, is the record's order (the step's sampling size is the record's)
    let order = u32::try_from(num("order", bound.order as usize)?).map_err(|e| e.to_string())?;
    if order != bound.order {
        return Err(format!("REFUSED {}: --order {order}; the step record's order is {}", feynkit_renorm::ng_result::INPUT, bound.order));
    }
    let (dimension, samples) = (num("dimension", 6)?, num("samples", 4)?);
    // --declared-not-checked "<entry> (r, k): <why>" (repeatable): a piece the library cannot check (no class to
    // check), declared beforehand; any other such piece is refused
    let mut declared_pieces = std::collections::BTreeMap::new();
    for d in a.many("declared-not-checked")? {
        let (piece, why) = d.split_once(": ").ok_or_else(|| format!("--declared-not-checked {d:?}: \"<entry> (r, k): <why>\""))?;
        if why.trim().is_empty() {
            return Err(format!("--declared-not-checked {d:?}: state why"));
        }
        declared_pieces.insert(piece.trim().to_owned(), why.trim().to_owned());
    }
    // the bytes the binding hashed (no second read of the store)
    let sha = bound.bound.store_sha256.clone();
    let model = &bound.model;
    let store = OrderStore::from_json(model, &text).map_err(|e| format!("{path}: {e}"))?;
    let seed = u64::from_str_radix(&sha[..16], 16).map_err(|e| e.to_string())?;
    let (mut rows, mut all) = (Vec::new(), true);
    let (mut pieces, mut classes, mut nonzero, mut failed) = (0usize, 0usize, 0usize, 0usize);
    // success only when every required non-zero piece received a verdict: refused by name, each making all_covariant
    // false: no_samples, not_checked (a piece without a verdict, not declared), nothing_tested (no piece or no class
    // checked), all_zero (no non-zero piece, or no non-zero value)
    let mut refusals: Vec<(&str, String)> = Vec::new();
    if samples == 0 {
        refusals.push(("no_samples", "--samples 0: no sample, no verdict".to_owned()));
    }
    let mut stored = 0usize;
    for e in store.entries() {
        for (key, f) in &e.laurent {
            if f.is_zero() {
                continue;
            }
            stored += 1;
            let piece = format!("{} {key:?}", e.name);
            if samples == 0 {
                rows.push(serde_json::json!({"entry": e.name, "key": format!("{key:?}"), "not_checked": "zero samples"}));
                continue;
            }
            // pi (the loop factor (16 pi^2)^-L in the coefficients) at a rational drawn from the store's digest: pi is
            // transcendental, so a covariance identity holds for every value of it (the evaluator has no value for pi)
            let pi = (Atom::num(i64::try_from(seed % 1_000_003 + 3).expect("small")) / Atom::num(1_000_033)).to_pattern();
            let expr = f.density().expression().replace(Atom::var(Symbol::PI).to_pattern()).with(pi);
            let f = &feynkit_renorm::functional::LocalFunctional::integrate(
                feynkit_renorm::functional::Density::from_expression(model.fields(), &expr).map_err(|x| x.to_string())?,
            )
            .map_err(|x| x.to_string())?;
            let row = match covariance(model, f, dimension, samples, seed, 1) {
                Ok(c) => {
                    pieces += 1;
                    classes += c.classes;
                    nonzero += c.nonzero;
                    failed += c.failed.len();
                    all &= c.failed.is_empty();
                    serde_json::json!({"entry": e.name, "key": format!("{key:?}"), "classes": c.classes, "nonzero": c.nonzero,
                        "failed": c.failed.iter().map(|x| x.join(" ")).collect::<Vec<_>>()})
                }
                Err(FlavourCheckError::Missing(m)) => match declared_pieces.get(&piece) {
                    Some(why) => serde_json::json!({"entry": e.name, "key": format!("{key:?}"), "not_checked": m, "declared": why}),
                    None => {
                        refusals.push(("not_checked", format!("{piece}: {m} (not declared)")));
                        serde_json::json!({"entry": e.name, "key": format!("{key:?}"), "not_checked": m})
                    }
                },
                Err(x) => {
                    all = false;
                    serde_json::json!({"entry": e.name, "key": format!("{key:?}"), "refused": x.to_string()})
                }
            };
            rows.push(row);
        }
    }
    if stored == 0 {
        refusals.push(("all_zero", "the store has no non-zero piece".to_owned()));
    } else if samples > 0 && (pieces == 0 || classes == 0) {
        refusals.push(("nothing_tested", format!("{pieces} pieces and {classes} classes checked of {stored} non-zero pieces")));
    } else if samples > 0 && nonzero == 0 {
        refusals.push(("all_zero", format!("no non-zero value on the {classes} classes checked")));
    }
    all &= refusals.is_empty();
    eprintln!(
        "covariance {path}: {pieces} pieces checked, {classes} classes ({nonzero} non-zero), {failed} failed, {} refused ({}); all covariant: {all}",
        refusals.len(),
        refusals.iter().map(|(n, _)| *n).collect::<std::collections::BTreeSet<_>>().into_iter().collect::<Vec<_>>().join(", ")
    );
    let report = serde_json::json!({
        "tool": "feynkit-ng-compare covariance (check-only)",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "store": {"path": path, "sha256": sha}, "model": model.name(), "model_declared_by": "the store's step record (header.port_model)",
        "binding": binding_json(&bound, &step_path, &model_path),
        "model_binding": feynkit_renorm::ng_result::MODEL_BINDING_LIMIT,
        "record_admission": feynkit_renorm::ng_result::RECORD_ADMISSION_LIMIT,
        "sampling_size": model.generations(),
        "dimension": dimension, "samples_per_class": samples, "seed": seed,
        "pieces_checked": pieces, "nonzero_pieces": stored, "classes": classes, "nonzero": nonzero, "failed": failed,
        "refusals": refusals.iter().map(|(n, d)| serde_json::json!({"name": n, "detail": d})).collect::<Vec<_>>(),
        "all_covariant": all,
        "rows": rows,
    });
    write(a.one("out")?, &report)?;
    Ok(if all { 0 } else { 1 })
}

/// The B check (module documentation; `ng_compare::bcheck`).
fn run_bcheck(args: &[String]) -> Result<i32, String> {
    use feynkit_renorm::ng_compare::bcheck::{BInput, Plant, bcheck};
    let a = Args::parse(
        args,
        &[],
        &[
            "store", "step", "step-sha256", "model-file", "model", "verdict", "verdict-sha256", "plan", "classes", "values",
            "samples", "plant", "plant-class", "ids", "out",
        ],
    )?;
    a.requires(&["store", "verdict", "verdict-sha256", "plan", "classes", "values", "out"])?;
    let store_path = a.one("store")?;
    // the model the store's STEP RECORD names, bound by ng_result::bind_tool; the run's model file is the one the
    // record binds
    let BoundStore { b: bound, text: store_text, model_text, step_path, model_path } =
        bound_store((a.opt("step")?, a.opt("step-sha256")?, a.opt("model-file")?, a.opt("model")?), store_path)?;
    // the bytes the binding hashed (no second read of the store or the model file)
    let store_sha = bound.bound.store_sha256.clone();
    // the run's gate verdict (by its pin) and plan tied to the store's step record, before anything else is read
    // (ng_result::bind_run_records)
    let verdict_pin = a.one("verdict-sha256")?;
    let plan_path = a.one("plan")?;
    let plan_bytes = std::fs::read(plan_path).map_err(|e| format!("{plan_path}: {e}"))?;
    feynkit_renorm::ng_result::bind_run_records(&bound, verdict_pin, &plan_bytes).map_err(refused)?;
    let plan_text = String::from_utf8(plan_bytes).map_err(|e| format!("{plan_path}: {e}"))?;
    let verdict = std::fs::read(a.one("verdict")?).map_err(|e| format!("--verdict: {e}"))?;
    let samples = a.opt("samples")?.map_or(Ok(3), |t| t.parse::<usize>().map_err(|e| format!("--samples {t:?}: {e}")))?;
    let plant = Plant::parse(a.opt("plant")?.unwrap_or("none"))?;
    let plant_class: Option<Vec<String>> = a.opt("plant-class")?.map(|t| t.split_whitespace().map(str::to_owned).collect());
    let ids: Option<Vec<String>> = a.opt("ids")?.map(|t| t.split(',').map(str::to_owned).collect());
    let classes = std::path::PathBuf::from(a.one("classes")?);
    let mut out = Vec::new();
    let mut all = true;
    // --values <file>:<sha256>, one per size (N = 3 and N = 4)
    for spec in a.many("values")? {
        let (path, sha) = spec.rsplit_once(':').ok_or_else(|| format!("--values {spec:?}: <file>:<sha256>"))?;
        let bytes = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        let r = bcheck(&BInput {
            store_text: &store_text,
            store_sha256: &store_sha,
            verdict: &verdict,
            verdict_pin,
            plan_text: &plan_text,
            model_text: &model_text,
            port: bound.model.spec(),
            classes_dir: &classes,
            ids: ids.as_deref(),
            values: &bytes,
            values_sha256: sha,
            samples,
            plant,
            plant_class: plant_class.as_deref(),
        })
        // the library's refusals, named as the tool's other refusals are
        .map_err(|r| format!("REFUSED {r}"))?;
        eprintln!(
            "bcheck N = {}: {} classes, {} decisions, {} equal, {} non-zero, {} values, {} refusals ({}); pass {}",
            r.n,
            r.report["classes"],
            r.decisions,
            r.equal,
            r.nonzero,
            r.evaluations,
            r.refusals.len(),
            r.refusals.iter().map(|x| x.name).collect::<std::collections::BTreeSet<_>>().into_iter().collect::<Vec<_>>().join(", "),
            r.pass()
        );
        for x in r.refusals.iter().take(5) {
            eprintln!("  {x}");
        }
        all &= r.pass();
        out.push(r.report);
    }
    if out.is_empty() {
        return Err("--values: at least one values file".into());
    }
    let report = serde_json::json!({
        "tool": "feynkit-ng-compare bcheck (the B check: the DIRECT comparison; check-only)",
        "build_commit": feynkit_renorm::build_identity::build_commit(),
        "store": {"path": store_path, "sha256": store_sha},
        "binding": binding_json(&bound, &step_path, &model_path),
        "run_records": run_records_json(verdict_pin, &bound.plan_sha256),
        "model_binding": feynkit_renorm::ng_result::MODEL_BINDING_LIMIT,
        "record_admission": feynkit_renorm::ng_result::RECORD_ADMISSION_LIMIT,
        "pass": all, "sizes": out,
    });
    write(a.one("out")?, &report)?;
    Ok(if all { 0 } else { 1 })
}

fn run_d18_result(args: &[String]) -> Result<i32, String> {
    use feynkit_renorm::ng_result::{ResultInputs, write_result};
    let keys = ["step", "step-sha256", "store", "model-file", "producer-binary", "producer-sums", "out"];
    let a = Args::parse(args, &[], &keys)?;
    a.requires(&keys)?;
    let (step_path, model_path, out) = (a.one("step")?, a.one("model-file")?, a.one("out")?);
    let (binary_path, sums_path) = (a.one("producer-binary")?, a.one("producer-sums")?);
    let step = std::fs::read(step_path).map_err(|e| format!("{step_path}: {e}"))?;
    let store = read_text(a.one("store")?)?.into_bytes();
    let model_file = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let binary_sha256 = file_sha(binary_path)?;
    let binary_name = std::path::Path::new(binary_path)
        .file_name()
        .and_then(|n| n.to_str())
        .ok_or_else(|| format!("--producer-binary {binary_path:?}: no file name"))?
        .to_owned();
    let sums = std::fs::read(sums_path).map_err(|e| format!("{sums_path}: {e}"))?;
    let sums_dir = std::fs::canonicalize(sums_path)
        .map_err(|e| format!("{sums_path}: {e}"))?
        .parent()
        .and_then(|d| d.file_name())
        .and_then(|n| n.to_str())
        .map(str::to_owned)
        .ok_or_else(|| format!("--producer-sums {sums_path:?}: no directory name"))?;
    let inputs = ResultInputs {
        step_record: &step,
        step_record_sha256: a.one("step-sha256")?,
        store: &store,
        model_file: &model_file,
        producer_binary_sha256: &binary_sha256,
        producer_binary_name: &binary_name,
        producer_sums: &sums,
        producer_sums_dir: &sums_dir,
    };
    match write_result(&inputs) {
        Ok(bytes) => {
            feynkit_renorm::ng_result::write_atomically(std::path::Path::new(out), &bytes)?;
            println!("d18-result: written {out}, sha256 {}", feynkit_renorm::group_graphs::sha256_hex(&bytes));
            Ok(0)
        }
        Err(r) => {
            eprintln!("d18-result: REFUSED {r}");
            Ok(1)
        }
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let code = match argv.first().map(String::as_str) {
        Some("compare") => run_compare(&argv[1..]),
        Some("selftest") => run_selftest(&argv[1..]),
        Some("words") => run_words(&argv[1..]),
        Some(k @ ("lift" | "lower")) => run_fixture(k, &argv[1..]),
        Some("reality") => run_reality(&argv[1..]),
        Some("covariance") => run_covariance(&argv[1..]),
        Some("bcheck") => run_bcheck(&argv[1..]),
        Some("d18-result") => run_d18_result(&argv[1..]),
        _ => Err("usage: feynkit-ng-compare compare|selftest|words|lift|lower|reality|covariance|bcheck|d18-result ... (see the module documentation)".into()),
    };
    let code = match code {
        Ok(c) => {
            let unread = unread_options();
            if !unread.is_empty() {
                eprintln!("options given and never read: {unread:?}");
                2
            } else {
                c
            }
        }
        Err(e) => {
            eprintln!("feynkit-ng-compare: {e}");
            2
        }
    };
    std::process::exit(code);
}
