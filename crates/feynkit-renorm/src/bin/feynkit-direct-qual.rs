//! `feynkit-direct-qual`: a run of the direct (coloured-vertex) method compared with a run of the tagged method (B\*), class by class
//! (`feynkit_renorm::direct_qual`). Every input FILE is read only with its pin (`--<input>-sha256`), checked before
//! anything of it is decoded; every output is a new file or directory.
//!
//! ```text
//! feynkit-direct-qual bases     --direct F --bstar F --direct-model F (each with --<name>-sha256) --out F
//! feynkit-direct-qual rule-map  --port-model NAME --lower F --bstar-model F --direct-model F (pins) --out F
//! feynkit-direct-qual graph-set --plan F --rule-map F --bstar-model F --direct-model F (pins) --order L --out DIR
//!                               [--bstar-dots DIR] [--direct-dots DIR] [--bstar-run DIR]
//!                               [--bstar-verdict F --bstar-verdict-sha256 H --bstar-classes DIR]
//!                               [--direct-verdict F --direct-verdict-sha256 H --direct-classes DIR]
//!                               [--class ID ...] [--threads N]
//! feynkit-direct-qual prerun    --bstar-plan F --direct-plan F --graph-set F (pins) --out F
//! feynkit-direct-qual class     --port-model NAME --bases DIR (--counterterm-sha256 --breaking-sha256 --singular-sha256)
//!                               --order L --bstar-model F --bstar-verdict F (pins) --bstar-classes DIR --bstar-run DIR
//!                               [--direct-model F --direct-verdict F (pins) --direct-classes DIR --direct-run DIR
//!                                --graph-set DIR --graph-set-sha256 H] --class ID ... --out DIR [--flagged-out F]
//!                               (without the direct run: the B* side alone, the dry run: binding, fits, readouts)
//! feynkit-direct-qual rows      --port-model NAME --bases DIR (pins) --order L --plan F (pin)
//!                               --bstar-model F --bstar-verdict F --bstar-lower F (pins) --bstar-classes DIR
//!                               [--direct-model F --direct-verdict F --direct-lower F (pins) --direct-classes DIR]
//!                               --accepted-store F (pin) --class ID ... --out F
//! feynkit-direct-qual stores    --port-model NAME --direct F --accepted F (pins) --order L --out F
//! feynkit-direct-qual verdict   --report F ... --required ID ... [--model-file F --model-file-sha256 H] --out F
//! feynkit-direct-qual options   --port-model NAME --bases DIR (pins) --order L --model F (pin)
//!                               --a-verdict F (pin) --a-classes DIR --a-run DIR --c-verdict F (pin) --c-classes DIR
//!                               --c-run DIR --class ID ... --out F   (option C against option A on every graph: the
//!                               same model and graphs; every readout equal by the module's rule)
//! ```
//!
//! Exit 0 when the command ran and its `pass` holds, 1 when it ran and a check failed (the report says which), 2 on a
//! refusal (printed by name).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use feynkit_renorm::cli_args::Args;
use feynkit_renorm::direct_qual::{self as q, QualError, graphs, run};
use serde_json::{Value, json};

type Res<T> = Result<T, String>;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let r = match args.first().map(String::as_str) {
        Some("bases") => bases(&args[1..]),
        Some("rule-map") => rule_map(&args[1..]),
        Some("graph-set") => graph_set(&args[1..]),
        Some("prerun") => prerun(&args[1..]),
        Some("class") => class(&args[1..]),
        Some("rows") => rows(&args[1..]),
        Some("stores") => stores(&args[1..]),
        Some("verdict") => verdict(&args[1..]),
        Some("options") => options(&args[1..]),
        _ => Err("usage: feynkit-direct-qual bases|rule-map|graph-set|prerun|class|rows|stores|verdict ... (see the source)".into()),
    };
    let code = match r {
        Ok(pass) => {
            let unread = feynkit_renorm::cli_args::unread_options();
            if unread.is_empty() {
                i32::from(!pass)
            } else {
                eprintln!("feynkit-direct-qual: option(s) {} given and never read: REFUSED", unread.join(", "));
                2
            }
        }
        Err(e) => {
            eprintln!("feynkit-direct-qual: {e}");
            2
        }
    };
    std::process::exit(code);
}

fn qe(e: QualError) -> String {
    e.to_string()
}

/// The bytes of `--<k>` checked against `--<k>-sha256`.
fn pinned(a: &Args, k: &str) -> Res<(PathBuf, Vec<u8>, String)> {
    let path = PathBuf::from(a.one(k)?);
    let pin = a.one(&format!("{k}-sha256"))?.to_owned();
    let bytes = q::read_pinned(&path, &pin, &format!("--{k}")).map_err(qe)?;
    Ok((path, bytes, pin))
}

fn pinned_text(a: &Args, k: &str) -> Res<(PathBuf, String, String)> {
    let (p, b, pin) = pinned(a, k)?;
    let t = String::from_utf8(b).map_err(|e| format!("--{k}: not UTF-8: {e}"))?;
    Ok((p, t, pin))
}

fn new_file(path: &Path, v: &Value) -> Res<()> {
    if path.exists() {
        return Err(format!("{}: exists (an output is a new file; refused)", path.display()));
    }
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).map_err(|e| e.to_string())?;
    }
    std::fs::write(path, serde_json::to_string_pretty(v).map_err(|e| e.to_string())? + "\n").map_err(|e| e.to_string())
}

fn inputs_json(items: &[(&str, &Path, &str)]) -> Value {
    json!(items.iter().map(|(k, p, s)| (k.to_string(), json!({"path": p.display().to_string(), "sha256": s}))).collect::<BTreeMap<_, _>>())
}

fn port_model(a: &Args) -> Res<feynkit_renorm::spec::Model> {
    let name = a.one("port-model")?;
    feynkit_renorm::spec::Model::builtin(name).map_err(|e| format!("--port-model {name:?}: {e}"))
}

fn build() -> Value {
    json!({"tool": q::TOOL, "build": feynkit_renorm::build_identity::build_commit()})
}

// ------------------------------------------------------------------------------------------------ bases

const BASES_KEYS: &[&str] = &["direct", "direct-sha256", "bstar", "bstar-sha256", "direct-model", "direct-model-sha256", "out"];

fn bases(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], BASES_KEYS)?;
    a.requires(BASES_KEYS)?;
    let (dp, d, ds) = pinned_text(&a, "direct")?;
    let (bp, b, bs) = pinned_text(&a, "bstar")?;
    let (mp, m, ms) = pinned_text(&a, "direct-model")?;
    let fingerprint = feynkit_model::Model::from_json(&m).map_err(|e| format!("--direct-model: FeynKit does not load it: {e}"))?.fingerprint().to_string();
    let index = feynkit_renorm::index_model::model_fingerprint(&serde_json::from_str::<Value>(&m).map_err(|e| e.to_string())?)
        .ok_or("--direct-model: no index-model block")?;
    let mut r = q::compare_bases(&d, &b, &ms, &fingerprint, &index).map_err(qe)?;
    r["direct_index_model_sha256"] = json!(index);
    r["inputs"] = inputs_json(&[("direct", &dp, &ds), ("bstar", &bp, &bs), ("direct_model", &mp, &ms)]);
    r["direct_model_fingerprint"] = json!(fingerprint);
    r["build"] = build();
    new_file(Path::new(a.one("out")?), &r)?;
    println!("bases: {} direct, {} B* classes; {} equal; differ {}; one-sided {}; not bound {}; pass {}",
        r["classes"]["direct"], r["classes"]["bstar"], r["classes"]["equal_bases"],
        r["classes"]["differ"].as_array().map_or(0, Vec::len), r["classes"]["one_sided"].as_array().map_or(0, Vec::len),
        r["direct_lines_not_bound_to_the_direct_model"].as_array().map_or(0, Vec::len), r["pass"]);
    Ok(r["pass"] == json!(true))
}

// ------------------------------------------------------------------------------------------------ rule map

const RULE_MAP_KEYS: &[&str] = &["port-model", "lower", "lower-sha256", "bstar-model", "bstar-model-sha256", "direct-model", "direct-model-sha256", "out"];

fn rule_map(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], RULE_MAP_KEYS)?;
    a.requires(RULE_MAP_KEYS)?;
    let model = port_model(&a)?;
    let (lp, l, ls) = pinned_text(&a, "lower")?;
    let lower = feynkit_renorm::store::OrderStore::from_native_json(&model, &l).map_err(|e| format!("--lower: {e}"))?;
    let (bp, b, bs) = pinned_text(&a, "bstar-model")?;
    let (dp, d, ds) = pinned_text(&a, "direct-model")?;
    let scheme = feynkit_renorm::group_graphs::Scheme::from_text(&d).map_err(|e| format!("--direct-model: {e}"))?;
    let map = graphs::action_rule_map(&model, &lower, &b, &d, &scheme.fields()).map_err(qe)?;
    let mut v = map.to_json();
    v["inputs"] = inputs_json(&[("lower", &lp, &ls), ("bstar_model", &bp, &bs), ("direct_model", &dp, &ds)]);
    v["build"] = build();
    new_file(Path::new(a.one("out")?), &v)?;
    println!("rule-map: {} identity, {} renames {:?}, {} deletions {:?}; direct model checked", map.identity.len(),
        map.renames.len(), map.renames, map.deletions.len(), map.deletions);
    Ok(true)
}

// ------------------------------------------------------------------------------------------------ graph set

const GRAPH_SET_KEYS: &[&str] = &[
    "plan", "plan-sha256", "rule-map", "rule-map-sha256", "bstar-model", "bstar-model-sha256", "direct-model",
    "direct-model-sha256", "order", "out", "bstar-dots", "direct-dots", "bstar-run", "bstar-verdict", "bstar-verdict-sha256",
    "bstar-classes", "direct-verdict", "direct-verdict-sha256", "direct-classes", "class", "threads",
    "expect-bstar-only", "expect-source-pairs", "expect-flagged-pairs", "expect-pairs", "expect-classes",
];

/// Graph ids per class of the class records a pinned verdict binds (each record read and verified by its digest).
fn record_ids(a: &Args, side: &str, order: u32) -> Res<Option<BTreeMap<String, BTreeSet<String>>>> {
    if !a.given(&format!("{side}-verdict")) {
        return Ok(None);
    }
    let (_, bytes, pin) = pinned(a, &format!("{side}-verdict"))?;
    let vb = feynkit_renorm::mu_ladder::binding::VerifiedBinding::admit(
        &feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &bytes, pin: &pin }, order)?;
    let dir = PathBuf::from(a.one(&format!("{side}-classes"))?);
    q::admit_classes_dir(&dir).map_err(qe)?;
    let mut out = BTreeMap::new();
    for (path, text) in vb.read_records(&dir, None)? {
        let v: Value = serde_json::from_str(&text).map_err(|e| format!("{path}: {e}"))?;
        let id = v["header"]["class"].as_str().unwrap_or("?").to_owned();
        let ids: BTreeSet<String> = v["graphs"].as_array().into_iter().flatten().filter_map(|g| g["id"].as_str().map(str::to_owned)).collect();
        out.insert(id, ids);
    }
    Ok(Some(out))
}

fn load_model(text: &str, what: &str) -> Res<(Arc<feynkit_model::Model>, feynkit_renorm::group_graphs::Scheme)> {
    let scheme = feynkit_renorm::group_graphs::Scheme::from_text(text).map_err(|e| format!("{what}: {e}"))?;
    let model = feynkit_model::Model::from_json(text).map_err(|e| format!("{what}: FeynKit does not load it: {e}"))?;
    scheme.check_model(&model).map_err(|e| format!("{what}: {e}"))?;
    Ok((Arc::new(model), scheme))
}

fn graph_set(args: &[String]) -> Res<bool> {
    use rayon::prelude::*;
    let a = Args::parse(args, &[], GRAPH_SET_KEYS)?;
    a.requires(&["plan", "plan-sha256", "rule-map", "rule-map-sha256", "bstar-model", "bstar-model-sha256", "direct-model", "direct-model-sha256", "order", "out"])?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let threads: usize = a.opt("threads")?.unwrap_or("8").parse().map_err(|e| format!("--threads: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    if out.exists() {
        return Err(format!("{}: exists (refused)", out.display()));
    }
    let (pp, plan, ps) = pinned_text(&a, "plan")?;
    let (rp, rm, rs) = pinned_text(&a, "rule-map")?;
    let map = graphs::ActionRuleMap::read(&serde_json::from_str(&rm).map_err(|e| e.to_string())?).map_err(qe)?;
    let (bp, bt, bs) = pinned_text(&a, "bstar-model")?;
    let (dp, dt, ds) = pinned_text(&a, "direct-model")?;
    if map.report.is_null() {
        return Err("--rule-map: no report".into());
    }
    // the rule map was made from THESE models
    let rmv: Value = serde_json::from_str(&rm).map_err(|e| e.to_string())?;
    if rmv["inputs"]["bstar_model"]["sha256"] != json!(bs) || rmv["inputs"]["direct_model"]["sha256"] != json!(ds) {
        return Err("--rule-map: it was made from other models than --bstar-model / --direct-model (refused)".into());
    }
    let (bm, bsch) = load_model(&bt, "--bstar-model")?;
    let (dm, dsch) = load_model(&dt, "--direct-model")?;
    let mut classes = graphs::plan_classes(&plan, "--plan").map_err(qe)?;
    let only = a.many("class")?;
    if !only.is_empty() {
        let known: BTreeSet<&String> = classes.iter().map(|c| &c.id).collect();
        if let Some(c) = only.iter().find(|c| !known.contains(c)) {
            return Err(format!("--class {c}: not a class of the plan (refused)"));
        }
        classes.retain(|c| only.contains(&c.id));
    }
    let bids = record_ids(&a, "bstar", order)?;
    let dids = record_ids(&a, "direct", order)?;
    // Every bound class record is a class of the plan; B*'s gate verdict was made over THIS plan
    let plan_ids: BTreeSet<&String> = classes.iter().map(|c| &c.id).collect();
    for (side, ids) in [("B*", &bids), ("direct", &dids)] {
        if let Some(extra) = ids.as_ref().and_then(|m| m.keys().find(|k| !plan_ids.contains(k) && only.is_empty())) {
            return Err(format!("the {side} verdict binds a class record of {extra}, which the plan does not list (refused)"));
        }
    }
    let mut verdict_pins = serde_json::Map::new();
    for side in ["bstar", "direct"] {
        if a.given(&format!("{side}-verdict")) {
            let (vp, vb, vpin) = pinned(&a, &format!("{side}-verdict"))?;
            let v: Value = serde_json::from_slice(&vb).map_err(|e| format!("--{side}-verdict: {e}"))?;
            if side == "bstar" && v["plan_sha256"] != json!(ps) {
                return Err(format!("--bstar-verdict: its plan_sha256 {} is not --plan-sha256 (refused)", v["plan_sha256"]));
            }
            verdict_pins.insert(format!("{side}_verdict"), json!({"path": vp.display().to_string(), "sha256": vpin, "plan_sha256": v["plan_sha256"]}));
        }
    }
    let bdots = a.opt("bstar-dots")?.map(PathBuf::from);
    let ddots = a.opt("direct-dots")?.map(PathBuf::from);
    let braw = a.opt("bstar-run")?.map(PathBuf::from);
    // B*'s run read only through its pinned gate verdict's barrier
    let bbind = match &braw {
        Some(r) => Some(run::bind_run(r, &pinned(&a, "bstar-verdict")?.1).map_err(qe)?),
        None => None,
    };
    let inp = graphs::GraphSetInputs {
        bstar: (&bm, &bsch),
        direct: (&dm, &dsch),
        map: &map,
        order: order as usize,
        bstar_dots: bdots.as_deref(),
        direct_dots: ddots.as_deref(),
        bstar_record_ids: bids.as_ref(),
        direct_record_ids: dids.as_ref(),
        bstar_raw: braw.as_deref().zip(bbind.as_ref()),
    };
    std::fs::create_dir_all(out.join("classes")).map_err(|e| e.to_string())?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?;
    let t0 = std::time::Instant::now();
    let results: Vec<Result<Value, String>> = pool.install(|| {
        classes
            .par_iter()
            .map(|c| {
                let t = std::time::Instant::now();
                let (pairing, mut report) = graphs::graph_set_class(&inp, c).map_err(|e| format!("class {}: {e}", c.id))?;
                report["seconds"] = json!(t.elapsed().as_secs_f64());
                let doc = json!({"report": report, "pairing": pairing.to_json()});
                let text = serde_json::to_string(&doc).map_err(|e| e.to_string())?;
                std::fs::write(out.join("classes").join(format!("{}.json", c.id)), &text).map_err(|e| e.to_string())?;
                report["file_sha256"] = json!(feynkit_renorm::group_graphs::sha256_hex(text.as_bytes()));
                eprintln!("graph-set: {} pairs {} deleted {} direct-only {} ({:.1} s)", c.id, report["pairs"],
                    report["bstar_without_partner_deleted"], report["direct_without_partner"].as_array().map_or(0, Vec::len), report["seconds"].as_f64().unwrap_or(0.0));
                Ok(report)
            })
            .collect()
    });
    let mut summary = graphs::GraphSetSummary::default();
    let mut refused = Vec::new();
    for r in results {
        match r {
            Ok(v) => summary.classes.push(v),
            Err(e) => refused.push(e),
        }
    }
    let mut s = summary.to_json();
    // every per-class pairing file by its digest: `class` reads it only by this digest
    s["class_files"] = json!(summary.classes.iter().map(|c| (c["class"].as_str().unwrap_or("?").to_owned(), c["file_sha256"].clone())).collect::<BTreeMap<_, _>>());
    s["refused"] = json!(refused);
    s["pass"] = json!(s["pass"] == json!(true) && refused.is_empty());
    s["selection"] = if only.is_empty() { json!("every class of the plan") } else { json!(only) };
    s["bound"] = json!({"bstar_dots": bdots.is_some(), "direct_dots": ddots.is_some(), "bstar_record_ids": bids.is_some(),
        "direct_record_ids": dids.is_some(), "flagged_from_bstar_raw_records": braw.is_some()});
    // a QUALIFICATION result: every class of the plan, every input bound, and the expected counts where pinned
    let all_bound = s["bound"].as_object().is_some_and(|m| m.values().all(|x| *x == json!(true)));
    let mut expect_fail = Vec::new();
    for (opt, total) in [("expect-bstar-only", "bstar_without_partner_deleted"), ("expect-source-pairs", "source_pairs"),
                         ("expect-flagged-pairs", "flagged_pairs"), ("expect-pairs", "pairs")] {
        if let Some(n) = a.opt(opt)? {
            let want: u64 = n.parse().map_err(|e| format!("--{opt}: {e}"))?;
            if s["totals"][total].as_u64() != Some(want) {
                expect_fail.push(format!("{total}: {} (expected {want})", s["totals"][total]));
            }
        }
    }
    if let Some(n) = a.opt("expect-classes")? {
        let want: usize = n.parse().map_err(|e| format!("--expect-classes: {e}"))?;
        if summary.classes.len() != want {
            expect_fail.push(format!("classes: {} (expected {want})", summary.classes.len()));
        }
    }
    s["expectations_failed"] = json!(expect_fail);
    s["pass"] = json!(s["pass"] == json!(true) && expect_fail.is_empty());
    // the expectations checked, by name: a qualification-scope summary needs all five and a plan that is not empty
    let expectations: BTreeMap<&str, Value> = ["expect-classes", "expect-bstar-only", "expect-pairs", "expect-source-pairs", "expect-flagged-pairs"]
        .iter()
        .map(|o| Ok((*o, a.opt(o)?.map_or(Value::Null, |n| json!(n)))))
        .collect::<Res<_>>()?;
    let all_expected = expectations.values().all(|v| !v.is_null());
    s["expectations"] = json!(expectations);
    s["qualification_scope"] = json!(s["pass"] == json!(true) && only.is_empty() && all_bound && all_expected && !summary.classes.is_empty());
    s["inputs"] = inputs_json(&[("plan", &pp, &ps), ("rule_map", &rp, &rs), ("bstar_model", &bp, &bs), ("direct_model", &dp, &ds)]);
    for (k, v) in verdict_pins {
        s["inputs"][k] = v;
    }
    s["seconds"] = json!(t0.elapsed().as_secs_f64());
    s["build"] = build();
    new_file(&out.join("summary.json"), &s)?;
    println!("graph-set: {}", serde_json::to_string(&json!({"totals": s["totals"], "refused": refused.len(), "pass": s["pass"]})).map_err(|e| e.to_string())?);
    if !refused.is_empty() {
        return Err(format!("{} class(es) refused: {}", refused.len(), refused.join(" | ")));
    }
    Ok(s["pass"] == json!(true))
}

// ------------------------------------------------------------------------------------------------ prerun

const PRERUN_KEYS: &[&str] = &["bstar-plan", "bstar-plan-sha256", "direct-plan", "direct-plan-sha256", "graph-set", "graph-set-sha256", "out"];

fn prerun(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], PRERUN_KEYS)?;
    a.requires(PRERUN_KEYS)?;
    let (bp, b, bs) = pinned_text(&a, "bstar-plan")?;
    let (dp, d, ds) = pinned_text(&a, "direct-plan")?;
    let (gp, g, gs) = pinned_text(&a, "graph-set")?;
    let gv: Value = serde_json::from_str(&g).map_err(|e| e.to_string())?;
    if gv["kind"] != "graph_set" || gv["pass"] != json!(true) || gv["selection"] != "every class of the plan" {
        return Err("--graph-set: not a passed graph-set summary over every class of the plan (refused)".into());
    }
    // the summary was made over THIS B* plan
    if gv["inputs"]["plan"]["sha256"] != json!(bs) {
        return Err("--graph-set: it was made over another plan than --bstar-plan (refused)".into());
    }
    let mut deleted: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
    for (c, per) in gv["deleted_by_class"].as_object().into_iter().flatten() {
        deleted.insert(c.clone(), per.as_object().into_iter().flatten().filter_map(|(l, n)| n.as_u64().map(|n| (l.clone(), n))).collect());
    }
    let mut r = graphs::prerun_check(&graphs::plan_classes(&b, "--bstar-plan").map_err(qe)?, &graphs::plan_classes(&d, "--direct-plan").map_err(qe)?, &deleted);
    r["inputs"] = inputs_json(&[("bstar_plan", &bp, &bs), ("direct_plan", &dp, &ds), ("graph_set", &gp, &gs)]);
    r["build"] = build();
    new_file(Path::new(a.one("out")?), &r)?;
    println!("prerun: {} B* classes, {} direct; equal {}, equal but the deleted graphs {}; problems {}; pass {}", r["classes"]["bstar"],
        r["classes"]["direct"], r["classes"]["equal"], r["classes"]["equal_but_the_deleted_graphs"], r["problems"].as_array().map_or(0, Vec::len), r["pass"]);
    Ok(r["pass"] == json!(true))
}

// ------------------------------------------------------------------------------------------------ the order context

fn context<'m>(a: &Args, model: &'m feynkit_renorm::spec::Model, order: u32) -> Res<(feynkit_renorm::matching::OrderContext<'m>, Value)> {
    let dir = PathBuf::from(a.one("bases")?);
    let paths = feynkit_renorm::order_loop::BasesPaths {
        counterterm: dir.join("bases/sm_one_family_counterterm_Q.json.gz"),
        breaking: dir.join("bases/sm_one_family_breaking_N.json.gz"),
        singular: dir.join("bases_rows/singular1.json.gz"),
    };
    let (ctx, digests) = feynkit_renorm::order_loop::read_context_digested(model, order, &paths).map_err(|e| e.to_string())?;
    for (k, opt) in [("counterterm", "counterterm-sha256"), ("breaking", "breaking-sha256"), ("singular", "singular-sha256")] {
        let pin = a.one(opt)?;
        if digests.get(k).map(String::as_str) != Some(pin) {
            return Err(format!("PinMismatch: the basis {k} has sha256 {:?}; its pin is {pin} (refused)", digests.get(k)));
        }
    }
    Ok((ctx, json!(digests)))
}

// ------------------------------------------------------------------------------------------------ class

const CLASS_KEYS: &[&str] = &[
    "port-model", "bases", "counterterm-sha256", "breaking-sha256", "singular-sha256", "order", "bstar-model",
    "bstar-model-sha256", "bstar-verdict", "bstar-verdict-sha256", "bstar-classes", "bstar-run", "direct-model",
    "direct-model-sha256", "direct-verdict", "direct-verdict-sha256", "direct-classes", "direct-run", "graph-set",
    "graph-set-sha256", "class", "out", "flagged-out", "threads",
];

/// One side's bound class: the record bytes (verified by the verdict), the files, the bound graphs.
fn side_records(a: &Args, side: &str, order: u32, ids: &[String]) -> Res<(String, Vec<(String, String)>, Value)> {
    let (vp, bytes, pin) = pinned(a, &format!("{side}-verdict"))?;
    let (mp, mt, ms) = pinned_text(a, &format!("{side}-model"))?;
    let vb = feynkit_renorm::mu_ladder::binding::VerifiedBinding::admit(
        &feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &bytes, pin: &pin }, order)?;
    let recs = vb.read_records(Path::new(a.one(&format!("{side}-classes"))?), Some(ids))?;
    let inputs = json!({"verdict": {"path": vp.display().to_string(), "sha256": pin}, "model": {"path": mp.display().to_string(), "sha256": ms}});
    Ok((mt, recs, inputs))
}

/// The text sides of every graph of a bound class (each graph's contracted line; `direct`: the direct readouts, else
/// B*'s converted ones), over `threads` threads.
fn text_sides(bound: &run::BoundGraphs<'_>, files: &run::ClassFiles, direct: bool, order: u32, ghost_one: bool, threads: usize, sc: &q::keytext::Scalars) -> Res<BTreeMap<String, q::keytext::TextSide>> {
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build().map_err(|e| e.to_string())?;
    let ids = bound.ids();
    let sides: Vec<Res<q::keytext::TextSide>> = pool.install(|| {
        ids.par_iter()
            .map(|id| {
                let v = files.lines.get(id).ok_or_else(|| format!("graph {id}: no contracted line"))?;
                Ok(q::keytext::text_side(v, direct, order, ghost_one, sc))
            })
            .collect()
    });
    let mut out = BTreeMap::new();
    for s in sides {
        let s = s?;
        out.insert(s.id.clone(), s);
    }
    Ok(out)
}

fn class(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], CLASS_KEYS)?;
    a.requires(&["port-model", "bases", "counterterm-sha256", "breaking-sha256", "singular-sha256", "order", "bstar-model",
        "bstar-model-sha256", "bstar-verdict", "bstar-verdict-sha256", "bstar-classes", "bstar-run", "class", "out"])?;
    let model = port_model(&a)?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    if out.exists() {
        return Err(format!("{}: exists (refused)", out.display()));
    }
    let ids = a.many("class")?;
    let threads: usize = a.opt("threads")?.unwrap_or("1").parse().map_err(|e| format!("--threads: {e}"))?;
    let (ctx, bases) = context(&a, &model, order)?;
    let direct_mode = a.given("direct-verdict");
    q::admit_classes_dir(Path::new(a.one("bstar-classes")?)).map_err(qe)?;
    let (bmt, brecs, binputs) = side_records(&a, "bstar", order, &ids)?;
    let btemplate = feynkit_renorm::forest_keys::class_records::ClassRecordSource::new(&model, &bmt).map_err(|e| e.to_string())?;
    // the scalars a key text may hold: each side's model file
    let bscalars = q::keytext::Scalars::of_model_text(&bmt).map_err(|e| format!("--bstar-model: {e}"))?;
    let brun = PathBuf::from(a.one("bstar-run")?);
    // the run's result files bound to its pinned gate verdict (barrier, state hash)
    let bbind = run::bind_run(&brun, &pinned(&a, "bstar-verdict")?.1).map_err(qe)?;
    let dbind = if direct_mode { Some(run::bind_run(Path::new(a.one("direct-run")?), &pinned(&a, "direct-verdict")?.1).map_err(qe)?) } else { None };
    let direct = if direct_mode {
        q::admit_classes_dir(Path::new(a.one("direct-classes")?)).map_err(qe)?;
        let (dmt, drecs, dinputs) = side_records(&a, "direct", order, &ids)?;
        let (gp, g, gs) = pinned_text(&a, "graph-set")?;
        let gv: Value = serde_json::from_str(&g).map_err(|e| e.to_string())?;
        if gv["kind"] != "graph_set" || gv["pass"] != json!(true) {
            return Err("--graph-set: not a passed graph-set summary (refused)".into());
        }
        if gv["qualification_scope"] != json!(true) {
            return Err("--graph-set: not a qualification-scope summary (every class of the plan, every input bound, pass; refused)".into());
        }
        // the graph set was made from the same two models
        if gv["inputs"]["bstar_model"]["sha256"] != binputs["model"]["sha256"] || gv["inputs"]["direct_model"]["sha256"] != dinputs["model"]["sha256"] {
            return Err("--graph-set: it was made from other models than --bstar-model / --direct-model (refused)".into());
        }
        Some((dmt, drecs, dinputs, gp, gs, gv))
    } else {
        None
    };
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let mut flagged_lines: Vec<Value> = Vec::new();
    let mut certificate_lines: Vec<Value> = Vec::new();
    let mut all_pass = true;
    for (k, id) in ids.iter().enumerate() {
        let t = std::time::Instant::now();
        let bfiles = run::read_class_files(&brun, id, &bbind).map_err(qe)?;
        let bound_b = run::bind_graphs(&ctx, &btemplate, &brecs[k].1, &bfiles.lines).map_err(qe)?;
        let ghost_one = feynkit_renorm::matching::ghost_number(&model, bound_b.fields()).map_err(|e| e.to_string())? == 1;
        let bsides = text_sides(&bound_b, &bfiles, false, order, ghost_one, threads, &bscalars)?;
        let brec: Value = serde_json::from_str(&brecs[k].1).map_err(|e| e.to_string())?;
        // the class readouts on the bound class record's KEY TEXTS (no fit of one class)
        let bclass = q::keytext::record_readouts(&brec, bound_b.form(), order, ghost_one, &bscalars, &format!("class {id}: B*'s class record"));
        let mut report = match &direct {
            None => {
                let mut refused: BTreeMap<String, u64> = BTreeMap::new();
                let (mut terms, mut dropped) = (0u64, 0u64);
                let per: Vec<Value> = bsides
                    .values()
                    .map(|s| match &s.readouts {
                        Ok(r) => {
                            for p in &r.projection {
                                terms += p["terms"].as_u64().unwrap_or(0);
                                dropped += p["dropped"].as_u64().unwrap_or(0);
                            }
                            json!({"graph": s.id, "loops": s.loops, "projection": r.projection, "ignored_keys": r.ignored,
                                   "readouts_zero": r.named().iter().map(|(n, x)| (n.clone(), x.values().all(|v| v.is_zero()))).collect::<BTreeMap<_, _>>()})
                        }
                        Err(e) => {
                            *refused.entry(e.split(':').next().unwrap_or("").to_owned()).or_default() += 1;
                            json!({"graph": s.id, "loops": s.loops, "refused": e})
                        }
                    })
                    .collect();
                let nref: u64 = refused.values().sum();
                json!({"schema": q::REPORT_SCHEMA, "kind": "class_bstar_side", "class": id, "order": order, "ghost_number": u8::from(ghost_one),
                       "note": "the dry run: B*'s side alone (no direct record exists): the lines bound by the sum identity, B*'s converted KEY TEXTS per graph (P on the diagonal), the class-level fit's readouts",
                       "graphs": bsides.len(), "graphs_read": bsides.len() as u64 - nref, "graphs_refused": nref, "refusals": refused,
                       "projection": {"monomials": terms, "dropped": dropped},
                       "class_readouts": match &bclass { Ok(r) => json!({"read_on_key_texts": true, "readouts_zero": r.named().iter().map(|(n, f)| (n.clone(), f.values().all(|v| v.is_zero()))).collect::<BTreeMap<_, _>>()}), Err(e) => json!({"read_on_key_texts": false, "refused": e.to_string()}) },
                       "binding": bound_b.check(), "per_graph": per})
            }
            Some((dmt, drecs, _, gp, _, gv)) => {
                let dtemplate = feynkit_renorm::forest_keys::class_records::ClassRecordSource::new(&model, dmt).map_err(|e| e.to_string())?;
                let drun = PathBuf::from(a.one("direct-run")?);
                let dfiles = run::read_class_files(&drun, id, dbind.as_ref().ok_or("no direct run binding")?).map_err(qe)?;
                let bound_d = run::bind_graphs(&ctx, &dtemplate, &drecs[k].1, &dfiles.lines).map_err(qe)?;
                let dscalars = q::keytext::Scalars::of_model_text(dmt).map_err(|e| format!("--direct-model: {e}"))?;
                let dsides = text_sides(&bound_d, &dfiles, true, order, ghost_one, threads, &dscalars)?;
                let pdir = gp.parent().ok_or("--graph-set: no directory")?.join("classes").join(format!("{id}.json"));
                let pin = gv["class_files"][id.as_str()].as_str().ok_or_else(|| format!("--graph-set: the summary names no pairing file of class {id} (refused)"))?;
                let pbytes = q::read_pinned(&pdir, pin, &format!("the pairing of class {id}")).map_err(qe)?;
                let pv: Value = serde_json::from_slice(&pbytes).map_err(|e| e.to_string())?;
                let pairing = run::ClassPairing::read(&pv["pairing"]).map_err(qe)?;
                pairing.check_partition(id).map_err(qe)?;
                let flagged = if ghost_one { run::direct_flagged(&dfiles.raw).map_err(qe)? } else { BTreeMap::new() };
                for g in flagged.values().flatten() {
                    flagged_lines.push(g.to_json());
                }
                let gids: BTreeSet<String> = bound_d.ids().into_iter().collect();
                // every graph of the bound record has its raw record: a missing raw row never reads as a clean,
                // unflagged constant
                run::require_raw_coverage(&dfiles, &gids, id).map_err(qe)?;
                let unclean: Vec<String> = dfiles.raw.iter().filter(|(_, r)| r["coloured_elements_clean"] != json!(true)).map(|(i, _)| i.clone()).collect();
                let mut writer = q::class_writer_check(&dfiles.chunks, &gids, &q::NoErasureChecker);
                // the class sum's own receipts beside the direct class record
                let sum = q::class_sum_receipts(&Path::new(a.one("direct-classes")?).join(id), &q::NoErasureChecker);
                writer.missing.extend(sum.missing);
                writer.erasures.extend(sum.erasures);
                writer.calls += sum.calls;
                let drec: Value = serde_json::from_str(&drecs[k].1).map_err(|e| e.to_string())?;
                let decider = q::keytext::CrateTextDecider { model: &model, template: &btemplate, record: &brec };
                let input = q::keytext::TextClassInput {
                    class: id.clone(),
                    ghost_one,
                    order,
                    pairs: run::kinds(&pairing, &bfiles.raw).map_err(qe)?,
                    bstar_only: pairing.bstar_only.clone(),
                    direct_only: pairing.direct_only.clone(),
                    bstar: bsides,
                    direct: dsides,
                    flagged_constants: flagged,
                    unclean_elements: unclean,
                    writer: Some(writer),
                    share: ghost_one.then(|| q::keytext::class_text_share(&decider, (&brec, bound_b.form()), (&drec, bound_d.form()), order, ghost_one, &bscalars, id)),
                };
                let r = q::keytext::analyse_class_texts(&decider, &input).map_err(qe)?;
                certificate_lines.extend(r.certificates.iter().cloned());
                all_pass &= r.gate_pass && r.share_pass != Some(false);
                let mut j = r.json;
                j["graph_set"] = pv["report"].clone();
                j["binding"] = json!({"bstar": bound_b.check(), "direct": bound_d.check(),
                    "files": {"bstar": bfiles.read, "direct": dfiles.read}});
                j
            }
        };
        report["seconds"] = json!(t.elapsed().as_secs_f64());
        report["inputs"] = json!({"bstar": binputs, "direct": direct.as_ref().map(|d| d.2.clone()), "bases": bases,
            "graph_set": direct.as_ref().map(|d| json!({"path": d.3.display().to_string(), "sha256": d.4, "totals": d.5["totals"]}))});
        report["build"] = build();
        new_file(&out.join(format!("{id}.json")), &report)?;
        println!("class {id}: {} graphs in {:.1} s{}", report["graphs"], t.elapsed().as_secs_f64(),
            if direct.is_some() { format!("; gate {} (compared {}, equal {}, no B* partner {})", report["gate"]["pass"], report["gate"]["graphs_compared"], report["gate"]["graphs_equal"], report["gate"]["graphs_with_no_bstar_partner"]) } else { format!("; read {}, refused {}", report["graphs_read"], report["graphs_refused"]) });
    }
    if direct.is_some() {
        // one certificate line per decision of the gate and the share (the format)
        let text: String = certificate_lines.iter().map(|l| serde_json::to_string(l).unwrap_or_default() + "\n").collect();
        let p = out.join("certificates.jsonl");
        if p.exists() {
            return Err(format!("{}: exists (refused)", p.display()));
        }
        std::fs::write(&p, text).map_err(|e| e.to_string())?;
    }
    if let Some(f) = a.opt("flagged-out")? {
        let p = Path::new(f);
        if p.exists() {
            return Err(format!("{f}: exists (refused)"));
        }
        let text: String = flagged_lines.iter().map(|l| serde_json::to_string(l).unwrap_or_default() + "\n").collect();
        std::fs::write(p, text).map_err(|e| e.to_string())?;
    }
    Ok(all_pass)
}

// ------------------------------------------------------------------------------------------------ options


const OPTIONS_KEYS: &[&str] = &[
    "port-model", "bases", "counterterm-sha256", "breaking-sha256", "singular-sha256", "order", "model", "model-sha256",
    "a-verdict", "a-verdict-sha256", "a-classes", "a-run", "c-verdict", "c-verdict-sha256", "c-classes", "c-run", "class", "out",
];

/// Option C's direct run against option A's (C's readouts equal to A's on every graph): both runs' records of the same
/// model, each bound by its pinned verdict and its lines by the sum identity; the same graph ids; per graph every
/// readout equal (bytes, expansion, both deciders), the class sums too.
fn options(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], OPTIONS_KEYS)?;
    a.requires(OPTIONS_KEYS)?;
    let model = port_model(&a)?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let (ctx, bases) = context(&a, &model, order)?;
    let (_, mt, ms) = pinned_text(&a, "model")?;
    let template = feynkit_renorm::forest_keys::class_records::ClassRecordSource::new(&model, &mt).map_err(|e| e.to_string())?;
    let scalars = q::keytext::Scalars::of_model_text(&mt).map_err(|e| format!("--model: {e}"))?;
    let ids = a.many("class")?;
    let read = |side: &str| -> Res<Vec<(String, String)>> {
        let (_, bytes, pin) = pinned(&a, &format!("{side}-verdict"))?;
        let vb = feynkit_renorm::mu_ladder::binding::VerifiedBinding::admit(
            &feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &bytes, pin: &pin }, order)?;
        let dir = Path::new(a.one(&format!("{side}-classes"))?);
        q::admit_classes_dir(dir).map_err(qe)?;
        vb.read_records(dir, Some(&ids))
    };
    let (ra, rc) = (read("a")?, read("c")?);
    // each run's result files bound to its pinned gate verdict
    let abind = run::bind_run(Path::new(a.one("a-run")?), &pinned(&a, "a-verdict")?.1).map_err(qe)?;
    let cbind = run::bind_run(Path::new(a.one("c-run")?), &pinned(&a, "c-verdict")?.1).map_err(qe)?;
    let mut certificates: Vec<Value> = Vec::new();
    let mut classes = serde_json::Map::new();
    let mut pass = true;
    for (k, id) in ids.iter().enumerate() {
        #[allow(clippy::type_complexity)]
        let side = |recs: &[(String, String)], run: &str, want: feynkit_renorm::direct::DirectOptionLabel| -> Res<(BTreeMap<String, q::keytext::TextSide>, feynkit_renorm::direct::DataForm, q::WriterCheck, bool, BTreeMap<String, Value>)> {
            let files = run::read_class_files(Path::new(a.one(run)?), id, if run == "a-run" { &abind } else { &cbind }).map_err(qe)?;
            let bound = run::bind_graphs(&ctx, &template, &recs[k].1, &files.lines).map_err(qe)?;
            if bound.form().option() != Some(want) {
                return Err(format!("--{run}: the records of {id} are {} (option {} wanted; refused)", bound.form().describe(), want.label()));
            }
            let ghost_one = feynkit_renorm::matching::ghost_number(&model, bound.fields()).map_err(|e| e.to_string())? == 1;
            let gids: BTreeSet<String> = bound.ids().into_iter().collect();
            run::require_raw_coverage(&files, &gids, id).map_err(qe)?;
            let mut writer = q::class_writer_check(&files.chunks, &gids, &q::NoErasureChecker);
            // the class sum's own receipts beside each option's class record
            let sum = q::class_sum_receipts(&Path::new(a.one(&run.replace("-run", "-classes"))?).join(id), &q::NoErasureChecker);
            writer.missing.extend(sum.missing);
            writer.erasures.extend(sum.erasures);
            writer.calls += sum.calls;
            Ok((text_sides(&bound, &files, true, order, ghost_one, 1, &scalars)?, bound.form(), writer, ghost_one, files.raw))
        };
        let (sa, fa, wa, ghost_one, rawa) = side(&ra, "a-run", feynkit_renorm::direct::DirectOptionLabel::A)?;
        let (sc, fc, wc, _, rawc) = side(&rc, "c-run", feynkit_renorm::direct::DirectOptionLabel::C)?;
        // The coloured-elements check on BOTH options' raw records: flagged groups and
        // coloured_elements_clean
        let (flagged, unclean) = run::options_d21(&rawa, &rawc, ghost_one).map_err(qe)?;
        let writer = q::WriterCheck {
            missing: wa.missing.into_iter().chain(wc.missing).collect(),
            erasures: wa.erasures.into_iter().chain(wc.erasures).collect(),
            calls: wa.calls + wc.calls,
        };
        if sa.keys().ne(sc.keys()) {
            return Err(format!("class {id}: the two options' records list different graphs (refused)"));
        }
        let arec: Value = serde_json::from_str(&ra[k].1).map_err(|e| e.to_string())?;
        let crec: Value = serde_json::from_str(&rc[k].1).map_err(|e| e.to_string())?;
        let decider = q::keytext::CrateTextDecider { model: &model, template: &template, record: &arec };
        let input = q::keytext::TextClassInput {
            class: id.clone(),
            ghost_one,
            order,
            pairs: sa.keys().map(|g| (g.clone(), g.clone(), q::Kind::Unchanged)).collect(),
            writer: Some(writer),
            share: ghost_one.then(|| q::keytext::class_text_share(&decider, (&arec, fa), (&crec, fc), order, ghost_one, &scalars, id)),
            bstar: sa,
            direct: sc,
            flagged_constants: flagged,
            unclean_elements: unclean,
            ..Default::default()
        };
        let r = q::keytext::analyse_class_texts(&decider, &input).map_err(qe)?;
        certificates.extend(r.certificates.iter().map(|c| { let mut c = c.clone(); c["boundary"] = json!("direct_qual::options"); c }));
        let ok = r.gate_pass && r.share_pass != Some(false);
        pass &= ok;
        classes.insert(id.clone(), json!({"pass": ok, "graphs_compared": r.json["gate"]["graphs_compared"],
            "graphs_equal": r.json["gate"]["graphs_equal"], "routes": r.json["gate"]["routes"], "failures": r.json["gate"]["failures"], "sums": r.json["share"],
            "refusals": r.refusals, "writer_receipts": r.json["writer_receipts"], "flagged_constants": r.json["flagged_constants"],
            "coloured_elements_not_clean": r.json["coloured_elements_not_clean"]}));
        println!("options {id}: {} graphs compared, {} equal", r.json["gate"]["graphs_compared"], r.json["gate"]["graphs_equal"]);
    }
    let out = json!({"schema": q::REPORT_SCHEMA, "kind": "options", "order": order, "classes": classes, "pass": pass,
        "decider": {"independent_fields": true, "gap": null, "fields": feynkit_renorm::exact::decision_fields_text(), "scope": q::D18_SCOPE},
        "certificates": certificates,
        "inputs": {"model_sha256": ms, "bases": bases}, "build": build()});
    new_file(Path::new(a.one("out")?), &out)?;
    Ok(pass)
}

// ------------------------------------------------------------------------------------------------ rows

const ROWS_KEYS: &[&str] = &[
    "port-model", "bases", "counterterm-sha256", "breaking-sha256", "singular-sha256", "order", "plan", "plan-sha256",
    "bstar-model", "bstar-model-sha256", "bstar-verdict", "bstar-verdict-sha256", "bstar-lower", "bstar-lower-sha256",
    "bstar-classes", "direct-model", "direct-model-sha256", "direct-verdict", "direct-verdict-sha256", "direct-lower",
    "direct-lower-sha256", "direct-classes", "accepted-store", "accepted-store-sha256", "class", "out",
];

fn rows(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], ROWS_KEYS)?;
    a.requires(&["port-model", "bases", "counterterm-sha256", "breaking-sha256", "singular-sha256", "order", "plan", "plan-sha256",
        "bstar-model", "bstar-model-sha256", "bstar-verdict", "bstar-verdict-sha256", "bstar-lower", "bstar-lower-sha256",
        "bstar-classes", "accepted-store", "accepted-store-sha256", "class", "out"])?;
    let model = port_model(&a)?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let (ctx, bases) = context(&a, &model, order)?;
    let (_, plan, plan_sha) = pinned_text(&a, "plan")?;
    let plan = graphs::plan_classes(&plan, "--plan").map_err(qe)?;
    let by_fields: BTreeMap<Vec<String>, &graphs::PlanClass> = plan
        .iter()
        .map(|c| {
            let mut f = c.fields.clone();
            f.sort();
            (f, c)
        })
        .collect();
    // the named ghost-one classes, and the ghost-zero classes b_d couples into them (records, or proved-empty zero data)
    let ids = a.many("class")?;
    let named: Vec<&graphs::PlanClass> = ids
        .iter()
        .map(|i| plan.iter().find(|c| &c.id == i).ok_or_else(|| format!("--class {i}: not a class of the plan")))
        .collect::<Res<_>>()?;
    let couplings = feynkit_renorm::order_loop::bd_couplings(&ctx).map_err(|e| e.to_string())?;
    let zero_data = |pc: &graphs::PlanClass| graphs::rows_zero_data(pc).map_err(qe);
    let mut fit_ids: BTreeSet<String> = BTreeSet::new();
    let mut empty: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut ghost_one = Vec::new();
    for c in &named {
        if c.ghost_number != 1 {
            return Err(format!("--class {}: a row is read on a ghost-number-1 class only", c.id));
        }
        ghost_one.push(c.fields.clone());
        if zero_data(c)? {
            empty.insert(c.fields.clone());
        } else {
            fit_ids.insert(c.id.clone());
        }
        let mut key = c.fields.clone();
        key.sort();
        for g0 in couplings.get(&key).into_iter().flatten() {
            let pc = by_fields.get(g0).ok_or_else(|| format!("the coupled class {g0:?} is not in the plan"))?;
            if zero_data(pc)? {
                empty.insert(pc.fields.clone());
            } else {
                fit_ids.insert(pc.id.clone());
            }
        }
    }
    // closed under shared basis elements (a subset fit separates an element only on ALL its classes; as partial_step's
    // zero_data_classes, but a generated partner enters with its record, a proved-empty one as zero data)
    let mut elements: Vec<Vec<Vec<String>>> = Vec::new();
    for g in [0, 1] {
        let b = feynkit_renorm::orders::all_order(&ctx, g).map_err(|e| format!("the all-order basis, ghost number {g}: {e}"))?;
        elements.extend(b.elements.iter().map(|e| e.classes.iter().map(|c| { let mut c = c.clone(); c.sort(); c }).collect()));
    }
    let id_of: BTreeMap<String, Vec<String>> = by_fields.iter().map(|(f, c)| (c.id.clone(), f.clone())).collect();
    let mut have: BTreeSet<Vec<String>> = fit_ids.iter().filter_map(|i| id_of.get(i).cloned())
        .chain(empty.iter().map(|c| { let mut c = c.clone(); c.sort(); c })).collect();
    let mut closure_added: Vec<String> = Vec::new();
    loop {
        let mut added = false;
        for cs in &elements {
            if !cs.iter().any(|c| have.contains(c)) {
                continue;
            }
            for z in cs {
                if have.contains(z) {
                    continue;
                }
                let pc = by_fields.get(z).ok_or_else(|| format!("a class {z:?} of a basis element is not in the plan"))?;
                have.insert(z.clone());
                added = true;
                closure_added.push(pc.id.clone());
                if zero_data(pc)? {
                    empty.insert(pc.fields.clone());
                } else {
                    fit_ids.insert(pc.id.clone());
                }
            }
        }
        if !added {
            break;
        }
    }
    let fit_ids: Vec<String> = fit_ids.into_iter().collect();
    let empty: Vec<Vec<String>> = empty.into_iter().collect();
    let side = |s: &str| -> Res<(run::RowsSide, Value)> {
        let (vp, bytes, pin) = pinned(&a, &format!("{s}-verdict"))?;
        // B*'s gate verdict was made over THIS plan; the direct run's plan is its own (recorded)
        let vv: Value = serde_json::from_slice(&bytes).map_err(|e| format!("--{s}-verdict: {e}"))?;
        if s == "bstar" && vv["plan_sha256"] != json!(plan_sha) {
            return Err(format!("--bstar-verdict: its plan_sha256 {} is not --plan-sha256 (refused)", vv["plan_sha256"]));
        }
        let (_, mt, ms) = pinned_text(&a, &format!("{s}-model"))?;
        let (lp, lt, ls) = pinned_text(&a, &format!("{s}-lower"))?;
        let lower = feynkit_renorm::store::OrderStore::from_native_json(&model, &lt).map_err(|e| format!("--{s}-lower: {e}"))?;
        q::admit_classes_dir(Path::new(a.one(&format!("{s}-classes"))?)).map_err(qe)?;
        let r = run::rows_side(&ctx, &model, &mt,
            feynkit_renorm::mu_ladder::binding::BindingInput { bytes: &bytes, pin: &pin },
            Path::new(a.one(&format!("{s}-classes"))?), &fit_ids, &empty, &ghost_one, &lower).map_err(qe)?;
        Ok((r, json!({"verdict": {"path": vp.display().to_string(), "sha256": pin, "plan_sha256": vv["plan_sha256"]}, "model": {"sha256": ms}, "model_sha256": ms,
                      "lower": {"path": lp.display().to_string(), "sha256": ls}})))
    };
    let t0 = std::time::Instant::now();
    let (b, binputs) = side("bstar")?;
    let d = if a.given("direct-verdict") { Some(side("direct")?) } else { None };
    let (ap, at, as_) = pinned_text(&a, "accepted-store")?;
    let acc = feynkit_renorm::store::OrderStore::from_native_json(&model, &at).map_err(|e| format!("--accepted-store: {e}"))?;
    let e = acc.entry(&format!("DeltaS{order}")).ok_or("--accepted-store: no DeltaS of the order")?;
    let delta = feynkit_renorm::brst::without_loop_factor(model.fields(), &e.coefficient((0, 0)), order).map_err(|e| e.to_string())?;
    let mut r = run::rows(&ctx, &q::CrateDecider, &b, d.as_ref().map(|x| &x.0), &delta).map_err(qe)?;
    r["inputs"] = json!({"bstar": binputs, "direct": d.as_ref().map(|x| x.1.clone()), "bases": bases, "plan_sha256": plan_sha,
        "accepted_store": {"path": ap.display().to_string(), "sha256": as_}});
    r["selection"] = json!({"ghost_one": ids, "fitted_records": fit_ids, "proved_empty_zero_data": empty.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
        "added_by_the_closure_under_shared_elements": closure_added});
    r["seconds"] = json!(t0.elapsed().as_secs_f64());
    r["build"] = build();
    new_file(Path::new(a.one("out")?), &r)?;
    println!("rows: {} classes, direct side {}; pass {} ({:.1} s)", r["rows"].as_object().map_or(0, serde_json::Map::len), d.is_some(), r["pass"], t0.elapsed().as_secs_f64());
    Ok(r["pass"] == json!(true))
}

// ------------------------------------------------------------------------------------------------ stores

const STORES_KEYS: &[&str] = &["port-model", "direct", "direct-sha256", "accepted", "accepted-sha256", "order", "out"];

fn stores(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], STORES_KEYS)?;
    a.requires(STORES_KEYS)?;
    let model = port_model(&a)?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let (dp, d, ds) = pinned_text(&a, "direct")?;
    let (ap, ac, as_) = pinned_text(&a, "accepted")?;
    if ds == as_ {
        return Err("SameStoreOnBothSides: the direct store is the accepted store (the comparison needs a direct solve; refused)".into());
    }
    let read = |t: &str, w: &str| feynkit_renorm::store::OrderStore::from_native_json(&model, t).map_err(|e| format!("{w}: {e}"));
    let mut r = q::compare_order_store(&model, &read(&d, "--direct")?, &read(&ac, "--accepted")?, order).map_err(qe)?;
    r["inputs"] = inputs_json(&[("direct", &dp, &ds), ("accepted", &ap, &as_)]);
    r["decider"] = json!({"independent_fields": false, "gap": q::STORES_GAP});
    r["provenance_gap"] = json!(q::STORE_PROVENANCE_GAP);
    r["build"] = build();
    new_file(Path::new(a.one("out")?), &r)?;
    println!("stores (order {order}): pass {}; refusals {}", r["pass"], r["refusals"]);
    Ok(r["pass"] == json!(true))
}

// ------------------------------------------------------------------------------------------------ verdict

const VERDICT_KEYS: &[&str] = &["report", "report-sha256", "required", "order", "model-file", "model-file-sha256", "out"];

fn verdict(args: &[String]) -> Res<bool> {
    let a = Args::parse(args, &[], VERDICT_KEYS)?;
    a.requires(&["report", "report-sha256", "order", "required", "out"])?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let mut v = q::Verdict { required_classes: a.many("required")?, order, ..Default::default() };
    let mut read = Vec::new();
    let mut independent = true;
    let (paths, pins) = (a.many("report")?, a.many("report-sha256")?);
    if paths.len() != pins.len() {
        return Err(format!("--report given {} times and --report-sha256 {} times: every report is read by its pin, in order (refused)", paths.len(), pins.len()));
    }
    for (p, pin) in paths.iter().zip(&pins) {
        let bytes = q::read_pinned(Path::new(p), pin, "--report").map_err(qe)?;
        read.push(json!({"path": p, "sha256": pin}));
        let r: Value = serde_json::from_slice(&bytes).map_err(|e| format!("{p}: {e}"))?;
        if r["schema"] != q::REPORT_SCHEMA {
            return Err(format!("{p}: not a report of this tool (refused)"));
        }
        // the decider's fields only on the kinds that take zero decisions: the graph set takes none and carries no
        // decider
        let decides = r["kind"].as_str().is_some_and(|k| q::DECIDER_KINDS.contains(&k));
        if !decides && !r["decider"].is_null() {
            return Err(format!("{p}: a report of kind {} carries a decider (refused)", r["kind"]));
        }
        independent &= !decides || r["decider"]["independent_fields"] == json!(true);
        if decides && r["decider"]["independent_fields"] != json!(true) {
            let g = r["decider"]["gap"].as_str().unwrap_or(q::D18_GAP).to_owned();
            if !v.fields_gaps.contains(&g) {
                v.fields_gaps.push(g);
            }
        }
        match r["kind"].as_str() {
            Some("class") => v.classes.push(r),
            Some("rows") => {
                if v.rows.is_some() {
                    v.duplicates.push(format!("rows ({p})"));
                }
                v.rows = Some(r);
            }
            Some("store") => v.stores.push(r),
            Some("options") => {
                if v.options.is_some() {
                    v.duplicates.push(format!("options ({p})"));
                }
                v.options = Some(r);
            }
            Some("graph_set") => {
                if v.graph_set.is_some() {
                    v.duplicates.push(format!("graph_set ({p})"));
                }
                v.graph_set = Some(r);
                v.graph_set_sha256 = Some(pin.clone());
            }
            k => return Err(format!("{p}: a report of kind {k:?} does not enter the verdict (refused)")),
        }
    }
    v.independent_fields = independent && !read.is_empty();
    v.model_file_gap = Some(match a.opt("model-file")? {
        None => "ModelFileNotCompared: no --model-file given".to_owned(),
        Some(_) => {
            let (_, t, _) = pinned_text(&a, "model-file")?;
            let m: Value = serde_json::from_str(&t).map_err(|e| format!("--model-file: {e}"))?;
            format!("ModelFileReadbackNotOnBase: the model file (pin checked) is the writing of the store {} by its own provenance; reading its DeltaS2 rules back into functionals is not built: DeltaS2 is compared BY VALUE with the reference store only",
                m["provenance"]["store"]["sha256"].as_str().or_else(|| m.pointer("/extensions/hepkit_renorm/provenance/store/sha256").and_then(Value::as_str)).unwrap_or("(not found in the file)"))
        }
    });
    let mut out = v.to_json();
    out["reports"] = json!(read);
    out["build"] = build();
    new_file(Path::new(a.one("out")?), &out)?;
    println!("verdict: checks_pass {}, qualified {}; refusals {}; not qualified because {}", out["checks_pass"], out["qualified"],
        out["refusals"].as_array().map_or(0, Vec::len), out["not_qualified_because"].as_array().map_or(0, Vec::len));
    Ok(out["qualified"] == json!(true))
}
