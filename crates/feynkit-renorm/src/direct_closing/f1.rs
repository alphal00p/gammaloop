//! THE F1 COMPARISON: the deferred stage-4 qualification across TWO verdicts. V1 (stages 1 and 2a-2c) was solved under
//! `stages_1_2` into S1; V2 (the same records plus those of stage 4) under `no_stage5` into S2. Read only: it writes no
//! store and changes no admission. S1 stays provisional (the standing lower admission still refuses it,
//! `LowerStoreStage4Unchecked`); S2 is the lower store; no D-4 credit.
//!
//! 1. Pins and scopes. Each store is read through its OWN pinned producer report (the report states the store's
//!    sha256); V1 and V2 are admitted (`VerifiedBinding::admit_typed`); each plan is the one its verdict states
//!    (`F1PinMismatch`). V1, its plan, S1 and S1's report state `stages_1_2`; V2, its plan, S2 and S2's report
//!    `no_stage5` (`F1ScopeMismatch`).
//! 2. The same run (`F1RunMismatch`): the two plans byte-equal in compact form once ONLY the `stage_scope` stamp is
//!    removed (the complete enumeration, labels and proofs); both verdicts passing direct gate verdicts of the run's
//!    option with one declared ghost-one external space; the two stores' provenance equal but for `binding`, the stamp
//!    and the deferred list, each store and report bound to its own verdict's pin; the store headers otherwise equal;
//!    S2's space and lower chain those of V2's run as admitted now. The lower-producer fields of a store are of the
//!    PRIOR order and bind neither S1 nor S2.
//! 3. The primary inventory, exactly (`F1InventoryMismatch`): V1's rows against V2's on the classes `stages_1_2` admits
//!    on the plan, by class id, status and `class_record_sha256`; missing, extra, duplicate and changed rows named;
//!    V2's other rows of stage 4 only.
//! 4. The deferred classes, expected here (`F1DeferredMismatch`, `F1DeferredNotRestored`): `StepScope::settle_planless`
//!    for `stages_1_2` on V2's plan and basis in the run's ghost-one space; S1's `stage_scope_planless_dropped` equal
//!    to it, by class and unretained elements (omissions, extras, duplicates named); under `no_stage5` none dropped,
//!    and S2 carries no such list.
//! 5. C2 and the stage-4 residual from S2's own step (`F1S2NotChecked`), its pinned report: `pass`,
//!    `stage4_checked`, the residual passed, and every expected deferred class named at every pole `j = 1..l` of its
//!    C2 record with a decided zero (a class missing at any `j` is refused, never read as zero).
//! 6. The entries (`F1EntryMismatch`): S1's and S2's entries equal, every field, strings byte for byte; `deltaS<l>` and
//!    `DeltaS<l>` present in both. Then `b DeltaS + X = 0` on stage 4, decided for S2, holds for S1's solution.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::time::Instant;

use serde_json::{Value, json};

use super::closing::{at, producer_scope_step, read_and_close, release_with};
use super::decide::Decider;
use super::scope::PLANLESS_DROPPED_FIELD;
use super::step::{DirectStepInputs, Refused, read_direct_binding};
use super::{DirectClosingError as E, PRODUCER, restoring_name, serial, singular_name};
use crate::certificate::{self, Certificate};
use crate::group_plan::{STAGE_SCOPE_FIELD, StageScope, plans_equal_but_scope};
use crate::mu_ladder::binding::{BindingInput, BindingKind, VerifiedBinding};

/// The format of the F1 comparison's verdict.
pub const F1_FORMAT: &str = "feynkit-renorm/direct-f1-compare/1";

/// A file and its pin (the sha256 of its bytes).
#[derive(Clone, Copy, Debug)]
pub struct PinnedFile<'a> {
    /// The file.
    pub path: &'a Path,
    /// Its sha256.
    pub pin: &'a str,
}

/// A store and its OWN producer report, pinned: the report states the store's sha256.
#[derive(Clone, Copy, Debug)]
pub struct ReportedStore<'a> {
    /// The store (native format).
    pub store: &'a Path,
    /// Its producer report (the step's report) and the report's pin.
    pub report: PinnedFile<'a>,
}

/// The F1 comparison's own inputs; V2's run is the [`DirectStepInputs`] under `no_stage5`, admission only.
#[derive(Clone, Copy, Debug)]
pub struct F1Inputs<'a> {
    /// V1, the verdict of stages 1 and 2a-2c, and its pin.
    pub v1: PinnedFile<'a>,
    /// The plan V1 states.
    pub plan1: &'a Path,
    /// S1, solved under `stages_1_2` on V1.
    pub s1: ReportedStore<'a>,
    /// S2, solved under `no_stage5` on V2.
    pub s2: ReportedStore<'a>,
}

/// What the comparison returns: its verdict (it writes no store and changes no admission) and the certificates the
/// release gate released over the reading's decisions (as the admission-only step's).
#[derive(Debug)]
pub struct F1Output {
    /// The verdict (unsealed; the CLI writes the certificates first, then the verdict).
    pub verdict: Value,
    /// The released certificate records of the reading and the admissions.
    pub certificates: Vec<Certificate>,
}

/// One row of a verdict's inventory: class id, status, and the record's sha256 (`""`: a row without a record).
pub(crate) type Row = (String, String, String);

/// One deferred class: its fields (sorted, joined by a space) and its unretained elements (sorted).
pub(crate) type Deferred = (String, Vec<String>);

fn unreadable(what: &str, path: &Path, e: impl std::fmt::Display) -> E {
    E::F1PinMismatch(format!("{what} {} is unreadable: {e} (refused)", path.display()))
}

/// The bytes of `path` against `pin`.
fn pinned(path: &Path, pin: &str, what: &str) -> Result<Vec<u8>, E> {
    let bytes = std::fs::read(path).map_err(|e| unreadable(what, path, e))?;
    let got = certificate::sha256_hex(&bytes);
    if pin.is_empty() || got != pin {
        return Err(E::F1PinMismatch(format!("{what} {} has sha256 {got}; its pin is {pin:?} (refused)", path.display())));
    }
    Ok(bytes)
}

fn json_of(bytes: &[u8], what: &str) -> Result<Value, E> {
    serde_json::from_slice(bytes).map_err(|e| E::F1PinMismatch(format!("{what} is not JSON: {e} (refused)")))
}

/// A store read through its own pinned producer report.
struct Reported {
    report: Value,
    report_sha256: String,
    doc: Value,
    store_sha256: String,
}

fn read_reported(r: &ReportedStore<'_>, name: &str) -> Result<Reported, E> {
    let what = format!("{name}'s producer report");
    let report = json_of(&pinned(r.report.path, r.report.pin, &what)?, &what)?;
    let stated = report["store"]["sha256"].as_str().unwrap_or_default().to_owned();
    let doc = json_of(&pinned(r.store, &stated, &format!("{name} (the store its report states)"))?, name)?;
    Ok(Reported { report, report_sha256: r.report.pin.to_owned(), doc, store_sha256: stated })
}

/// Check 2 on the stores: every provenance field equal but `binding` (its kind equal), the stamp and the deferred list.
fn provenance_differences(p1: &Value, p2: &Value) -> Vec<String> {
    let skip = ["binding", STAGE_SCOPE_FIELD, PLANLESS_DROPPED_FIELD];
    let mut keys: BTreeSet<&String> = BTreeSet::new();
    for o in [p1.as_object(), p2.as_object()].into_iter().flatten() {
        keys.extend(o.keys().filter(|k| !skip.contains(&k.as_str())));
    }
    let mut out: Vec<String> = keys
        .into_iter()
        .filter(|k| p1.get(k.as_str()) != p2.get(k.as_str()))
        .map(|k| format!("provenance.{k}: S1 {}, S2 {}", p1[k.as_str()], p2[k.as_str()]))
        .collect();
    if p1["binding"]["kind"] != p2["binding"]["kind"] {
        out.push(format!("provenance.binding.kind: S1 {}, S2 {}", p1["binding"]["kind"], p2["binding"]["kind"]));
    }
    out
}

/// A verdict's rows as it lists them (duplicates kept, for the comparison to name).
fn rows_of(verdict: &Value) -> Vec<Row> {
    verdict["classes"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|c| {
            let s = |k: &str| c[k].as_str().unwrap_or_default().to_owned();
            (s("id"), s("status"), s("class_record_sha256"))
        })
        .collect()
}

fn index_rows(rows: &[Row], who: &str, bad: &mut Vec<String>) -> BTreeMap<String, (String, String)> {
    let mut m = BTreeMap::new();
    for (id, status, sha) in rows {
        if m.insert(id.clone(), (status.clone(), sha.clone())).is_some() {
            bad.push(format!("{who} lists the class {id} twice (duplicate)"));
        }
    }
    m
}

/// Check 3: V1's rows against V2's on the `primary` classes, EXACTLY (by class id, status and record sha256). Returns
/// the number of rows compared, or every difference: a duplicate row in either, a V1 row outside the primary classes,
/// a primary row missing from V2, one V2 has and V1 not, a changed status or record.
pub(crate) fn compare_inventory(v1: &[Row], v2: &[Row], primary: &BTreeSet<String>) -> Result<usize, Vec<String>> {
    let mut bad = Vec::new();
    let a = index_rows(v1, "V1", &mut bad);
    let all = index_rows(v2, "V2", &mut bad);
    let b: BTreeMap<&String, &(String, String)> = all.iter().filter(|(id, _)| primary.contains(*id)).collect();
    for (id, row) in &a {
        if !primary.contains(id) {
            bad.push(format!("{id}: in V1, outside stages 1 and 2a-2c (extra)"));
            continue;
        }
        match b.get(id) {
            None => bad.push(format!("{id}: in V1, missing from V2's primary inventory")),
            Some(r) if *r != row => {
                bad.push(format!("{id}: V1 {} {:?}, V2 {} {:?} (changed)", row.0, row.1, r.0, r.1));
            }
            Some(_) => {}
        }
    }
    for id in b.keys() {
        if !a.contains_key(*id) {
            bad.push(format!("{id}: in V2's primary inventory, not in V1 (extra)"));
        }
    }
    if bad.is_empty() { Ok(a.len()) } else { Err(bad) }
}

/// A deferred list as a store's provenance (or [`super::scope::StepScope::planless_record`]) writes it; `null`: none.
fn deferred_of(rec: &Value, what: &str) -> Result<Vec<Deferred>, String> {
    if rec.is_null() {
        return Ok(Vec::new());
    }
    let items = rec.as_array().ok_or_else(|| format!("{what} is not an array"))?;
    let mut out = Vec::new();
    for it in items {
        let class = it["class"].as_str().ok_or_else(|| format!("an item of {what} has no class"))?;
        let mut fields: Vec<&str> = class.split_whitespace().collect();
        fields.sort_unstable();
        let mut els = Vec::new();
        for e in it["unretained_elements"].as_array().ok_or_else(|| format!("{class} in {what}: no unretained_elements"))? {
            els.push(e.as_str().ok_or_else(|| format!("{class} in {what}: an element that is no name"))?.to_owned());
        }
        els.sort();
        out.push((fields.join(" "), els));
    }
    Ok(out)
}

fn index_deferred(rows: &[Deferred], who: &str, bad: &mut Vec<String>) -> BTreeMap<String, Vec<String>> {
    let mut m = BTreeMap::new();
    for (class, els) in rows {
        if m.insert(class.clone(), els.clone()).is_some() {
            bad.push(format!("{who} names the class {class} twice (duplicate)"));
        }
    }
    m
}

/// Check 4: S1's deferred list against the one computed here, exactly: omissions, extras, duplicates and changed
/// unretained elements, every one named.
pub(crate) fn compare_deferred(expected: &[Deferred], stored: &[Deferred]) -> Result<(), Vec<String>> {
    let mut bad = Vec::new();
    let want = index_deferred(expected, "the expected list", &mut bad);
    let got = index_deferred(stored, "S1's list", &mut bad);
    for (class, els) in &want {
        match got.get(class) {
            None => bad.push(format!("{class} (unretained {els:?}): expected, not in S1's list (omitted)")),
            Some(g) if g != els => bad.push(format!("{class}: unretained {els:?} expected, S1's list {g:?} (changed)")),
            Some(_) => {}
        }
    }
    for class in got.keys().filter(|c| !want.contains_key(*c)) {
        bad.push(format!("{class}: in S1's list, not expected (extra)"));
    }
    if bad.is_empty() { Ok(()) } else { Err(bad) }
}

/// Check 5 on S2's step report: `pass`, `stage4_checked`, the residual passed, and each deferred class at every pole
/// `j = 1..=l` of the C2 record decided zero (missing at any `j`: refused, never zero). Returns each class's line.
pub(crate) fn s2_checked(report: &Value, l: u32, deferred: &[Deferred]) -> Result<Vec<Value>, Vec<String>> {
    let mut bad = Vec::new();
    if report["pass"] != true {
        bad.push("S2's report does not say pass".to_owned());
    }
    if report["stage_scope"]["stage4_checked"] != true {
        bad.push("S2's report does not state stage4_checked: true".to_owned());
    }
    let checks: Vec<&Value> = report["checks"].as_array().into_iter().flatten().collect();
    let passed = |pred: &dyn Fn(&str) -> bool| {
        checks.iter().find(|c| c["check"].as_str().is_some_and(pred) && c["status"] == "passed").copied()
    };
    if passed(&|n: &str| n == "residual").is_none() {
        bad.push("S2's report has no passed residual check (b DeltaS + X = 0)".to_owned());
    }
    let c2 = passed(&|n: &str| n.starts_with("C2 direct"));
    if c2.is_none() {
        bad.push("S2's report has no passed C2 check".to_owned());
    }
    let poles: Vec<&Value> = c2.and_then(|c| c["detail"]["per_pole"].as_array()).into_iter().flatten().collect();
    let mut lines = Vec::new();
    for (class, unretained) in deferred {
        let mut per_j = Vec::new();
        for j in 1..=l {
            let rec = poles
                .iter()
                .find(|p| p["j"] == j)
                .and_then(|p| p["planless_classes"].as_array())
                .and_then(|a| a.iter().find(|x| x["class"] == class.as_str()));
            match rec {
                None => bad.push(format!("{class}: absent from S2's C2 record at j = {j} (refused, never read as zero)")),
                Some(r) if r["zero"] != true => bad.push(format!("{class}: C2 at j = {j} not decided zero in S2's step ({})", r["c2"])),
                Some(r) => per_j.push(json!({"j": j, "c2": r["c2"], "zero": true})),
            }
        }
        lines.push(json!({"class": class, "unretained_under_stages_1_2": unretained, "restored_by_s2": true, "c2": per_j}));
    }
    if bad.is_empty() { Ok(lines) } else { Err(bad) }
}

fn entries_of(doc: &Value, who: &str, bad: &mut Vec<String>) -> BTreeMap<String, Value> {
    let mut m = BTreeMap::new();
    for e in doc["entries"].as_array().into_iter().flatten() {
        let name = e["name"].as_str().unwrap_or_default().to_owned();
        if m.insert(name.clone(), e.clone()).is_some() {
            bad.push(format!("{who} has the entry {name} twice"));
        }
    }
    m
}

/// Check 6: every entry of S1 and S2 equal (every field, strings byte for byte), `deltaS<l>` and `DeltaS<l>` present
/// in both. Returns one record per entry: `{entry, equal, sha256_s1, sha256_s2}` (sha256 of its compact JSON).
pub(crate) fn compare_entries(s1: &Value, s2: &Value, l: u32) -> Result<Vec<Value>, Vec<String>> {
    let mut bad = Vec::new();
    let (a, b) = (entries_of(s1, "S1", &mut bad), entries_of(s2, "S2", &mut bad));
    for need in [singular_name(l), restoring_name(l)] {
        for (who, m) in [("S1", &a), ("S2", &b)] {
            if !m.contains_key(&need) {
                bad.push(format!("{who} has no {need}"));
            }
        }
    }
    let sha = |e: Option<&Value>| e.map(|e| certificate::sha256_hex(e.to_string().as_bytes()));
    let names: BTreeSet<&String> = a.keys().chain(b.keys()).collect();
    let mut lines = Vec::new();
    for n in names {
        let (x, y) = (a.get(n), b.get(n));
        let equal = x.is_some() && x == y;
        if !equal {
            bad.push(format!("{n}: S1 {:?}, S2 {:?}", sha(x), sha(y)));
        }
        lines.push(json!({"entry": n, "equal": equal, "sha256_s1": sha(x), "sha256_s2": sha(y)}));
    }
    if bad.is_empty() { Ok(lines) } else { Err(bad) }
}

/// THE F1 comparison (module doc), under the module's lock and a certificate scope. `inp` is V2's run under
/// `no_stage5`, admission only (the step's reading and admissions, no fit).
///
/// # Errors
///
/// Every refusal by name (module doc), with the evidence gathered up to it ([`Refused`]).
#[allow(clippy::too_many_lines)]
pub fn f1_compare(inp: &DirectStepInputs<'_>, f1: &F1Inputs<'_>) -> Result<F1Output, Refused> {
    let _lock = serial();
    let _scope = certificate::ScopeGuard::hold();
    let total = Instant::now();
    let l = inp.order;
    let (s12, ns5) = (StageScope::Stages12, StageScope::NoStage5);
    let mut ev = json!({"format": F1_FORMAT, "order": l, "target": inp.target,
        "v1": {"sha256": f1.v1.pin}, "v2": {"sha256": inp.binding.pin}});
    if inp.stage_scope != ns5 || !inp.admission_only {
        return Err(at(
            E::F1ScopeMismatch(format!(
                "the F1 comparison reads V2's run under {ns5}, admission only (got {}{}; refused)",
                inp.stage_scope,
                if inp.admission_only { "" } else { ", a full step" }
            )),
            &ev,
        ));
    }
    // 1. the pins: each store through its own report, the two verdicts, each plan its verdict's
    let s1 = read_reported(&f1.s1, "S1").map_err(|e| at(e, &ev))?;
    let s2 = read_reported(&f1.s2, "S2").map_err(|e| at(e, &ev))?;
    let v1_bytes = read_direct_binding(f1.v1.path, l, inp.target)?;
    let v1 = VerifiedBinding::admit_typed(&BindingInput { bytes: &v1_bytes, pin: f1.v1.pin }, l)
        .map_err(|r| at(E::Binding(r), &ev))?;
    let v2 = VerifiedBinding::admit_typed(&inp.binding, l).map_err(|r| at(E::Binding(r), &ev))?;
    let v1_doc = json_of(&v1_bytes, "V1").map_err(|e| at(e, &ev))?;
    let v2_doc = json_of(inp.binding.bytes, "V2").map_err(|e| at(e, &ev))?;
    let plan1_bytes = std::fs::read(f1.plan1).map_err(|e| at(unreadable("V1's plan", f1.plan1, e), &ev))?;
    let plan2_bytes = std::fs::read(inp.plan_file).map_err(|e| at(unreadable("V2's plan", inp.plan_file, e), &ev))?;
    let (plan1_sha, plan2_sha) = (certificate::sha256_hex(&plan1_bytes), certificate::sha256_hex(&plan2_bytes));
    for (who, b, sha) in [("V1", &v1, &plan1_sha), ("V2", &v2, &plan2_sha)] {
        if b.stated_plan() != Some(sha.as_str()) {
            return Err(at(
                E::F1PinMismatch(format!("{who} states the plan {:?}; the plan given has sha256 {sha} (refused)", b.stated_plan())),
                &ev,
            ));
        }
    }
    let plan1 = json_of(&plan1_bytes, "V1's plan").map_err(|e| at(e, &ev))?;
    let plan2 = json_of(&plan2_bytes, "V2's plan").map_err(|e| at(e, &ev))?;
    let (p1, p2) = (&s1.doc["header"]["provenance"], &s2.doc["header"]["provenance"]);
    let stamp = |doc: &Value| StageScope::read_stamp(doc).map_or_else(|e| e, |s| s.label().to_owned());
    let step_of = |r: &Value| r["stage_scope"]["step"].as_str().unwrap_or("none").to_owned();
    let mut bad = Vec::new();
    for (what, got, want) in [
        ("V1", v1.stage_scope().label().to_owned(), s12),
        ("V1's plan", stamp(&plan1), s12),
        ("S1", stamp(p1), s12),
        ("S1's report (its step scope)", step_of(&s1.report), s12),
        ("V2", v2.stage_scope().label().to_owned(), ns5),
        ("V2's plan", stamp(&plan2), ns5),
        ("S2", stamp(p2), ns5),
        ("S2's report (its step scope)", step_of(&s2.report), ns5),
    ] {
        if got != want.label() {
            bad.push(format!("{what} states {got}; the F1 comparison needs {want}"));
        }
    }
    if !bad.is_empty() {
        return Err(at(E::F1ScopeMismatch(format!("{} (refused)", bad.join("; "))), &ev));
    }
    ev["s1"] = json!({"store_sha256": s1.store_sha256, "producer_report_sha256": s1.report_sha256});
    ev["s2"] = json!({"store_sha256": s2.store_sha256, "producer_report_sha256": s2.report_sha256});
    // 2. the same run
    let plan_form = match plans_equal_but_scope(&plan1, &plan2) {
        Ok(sha) => sha,
        Err(e) => {
            bad.push(e);
            String::new()
        }
    };
    for (who, b) in [("V1", &v1), ("V2", &v2)] {
        if b.kind() != BindingKind::GateVerdictDirect {
            bad.push(format!("{who} is a {}, not a passing direct gate verdict", b.kind().as_str()));
        }
        if b.direct_option() != Some(inp.option) {
            bad.push(format!("{who} is of direct option {}, the run's {}", b.direct_option().map_or("none", |o| o.label()), inp.option.label()));
        }
    }
    let space = |b: &VerifiedBinding| b.run_evidence().map(|e| e.ghost_one_external_space);
    match (space(&v1), space(&v2)) {
        (Ok(Some(a)), Ok(Some(b))) if a == b => {}
        (a, b) => bad.push(format!("the declared ghost-one external spaces (one, the same, required): V1 {a:?}, V2 {b:?}")),
    }
    bad.extend(provenance_differences(p1, p2));
    for (who, p, r, pin) in [("S1", p1, &s1.report, f1.v1.pin), ("S2", p2, &s2.report, inp.binding.pin)] {
        if p["binding"]["pin"] != pin {
            bad.push(format!("{who}'s store binds {}, not its verdict's pin {pin}", p["binding"]["pin"]));
        }
        if r["binding"]["pin"] != pin {
            bad.push(format!("{who}'s report binds {}, not its verdict's pin {pin}", r["binding"]["pin"]));
        }
        if r["pass"] != true {
            bad.push(format!("{who}'s report does not say pass"));
        }
        for (k, want) in [("producer", json!(PRODUCER)), ("order", json!(l)), ("target", json!(inp.target)),
            (crate::direct::OPTION_FIELD, json!(inp.option.label()))]
        {
            if p[k] != want {
                bad.push(format!("{who}'s provenance.{k} {}, the run's {want}", p[k]));
            }
        }
    }
    let header = |d: &Value| {
        let mut h = d["header"].clone();
        if let Some(o) = h.as_object_mut() {
            o.remove("provenance");
        }
        h
    };
    if header(&s1.doc) != header(&s2.doc) {
        bad.push("the two store headers differ beyond their provenance".to_owned());
    }
    if !bad.is_empty() {
        return Err(at(E::F1RunMismatch(format!("{} (refused)", bad.join("; "))), &ev));
    }
    // 3. the primary inventory, exactly
    let stage_of: BTreeMap<String, String> = plan2["groups"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|g| (g["id"].as_str().unwrap_or_default().to_owned(), g["stage"].as_str().unwrap_or_default().to_owned()))
        .collect();
    let primary: BTreeSet<String> =
        stage_of.iter().filter(|(_, s)| matches!(s12.admits(Some(s.as_str())), Ok(true))).map(|(id, _)| id.clone()).collect();
    let (r1, r2) = (rows_of(&v1_doc), rows_of(&v2_doc));
    let (compared, mut bad) = match compare_inventory(&r1, &r2, &primary) {
        Ok(n) => (n, Vec::new()),
        Err(b) => (0, b),
    };
    let rest: Vec<&Row> = r2.iter().filter(|(id, _, _)| !primary.contains(id)).collect();
    let foreign: Vec<String> = rest
        .iter()
        .filter(|(id, _, _)| stage_of.get(id).map(String::as_str) != Some("4"))
        .map(|(id, _, _)| format!("{id} (stage {})", stage_of.get(id).map_or("none", String::as_str)))
        .collect();
    if !foreign.is_empty() {
        bad.push(format!("V2 lists classes outside stages 1, 2a-2c and 4: {}", foreign.join(", ")));
    }
    if !bad.is_empty() {
        return Err(at(E::F1InventoryMismatch(format!("{} (refused)", bad.join("; "))), &ev));
    }
    ev["inventory"] = json!({"primary_rows_equal": compared, "v2_stage4_rows": rest.len()});
    let f1_ev = ev.clone();
    read_and_close(
        inp,
        total,
        |ctx, core, mut rep| {
            rep["f1"] = f1_ev;
            // 2 (end). S2's space and lower chain: V2's run as admitted now
            let mut bad = Vec::new();
            if p2["external_space"][l.to_string()] != core.space.as_str() {
                bad.push(format!("S2's external space {}, V2's run {}", p2["external_space"][l.to_string()], core.space.as_str()));
            }
            if let Some(a) = core.lower {
                let lp = a.provenance();
                for f in ["lower_store_sha256", "producer_report_sha256", "producer_report_pin"] {
                    if p2[f] != lp[f] {
                        bad.push(format!("S2's {f} {}, the lower store admitted now {}", p2[f], lp[f]));
                    }
                }
            }
            if !bad.is_empty() {
                return Err(at(E::F1RunMismatch(format!("{} (refused)", bad.join("; "))), &rep));
            }
            // 4. the deferred classes, expected here on V2's plan and basis
            let mut narrow = core.scope.rescoped(s12).map_err(|e| at(e, &rep))?;
            narrow.settle_planless(ctx, core.space).map_err(|e| at(e, &rep))?;
            let expected = deferred_of(&narrow.planless_record(), "the expected list")
                .map_err(|e| at(E::F1DeferredMismatch(format!("{e} (refused)")), &rep))?;
            let stored = deferred_of(&p1[PLANLESS_DROPPED_FIELD], &format!("S1's {PLANLESS_DROPPED_FIELD}"))
                .map_err(|e| at(E::F1DeferredMismatch(format!("{e} (refused)")), &rep))?;
            compare_deferred(&expected, &stored)
                .map_err(|b| at(E::F1DeferredMismatch(format!("{} (refused)", b.join("; "))), &rep))?;
            let still: Vec<String> =
                core.scope.planless_dropped().map(|(c, r)| format!("{} ({:?})", c.join(" "), r.unretained)).collect();
            if !still.is_empty() || !p2[PLANLESS_DROPPED_FIELD].is_null() {
                return Err(at(
                    E::F1DeferredNotRestored(format!(
                        "under {ns5} the classes with no plan row [{}] are dropped; S2's {PLANLESS_DROPPED_FIELD} {} (refused)",
                        still.join("; "),
                        p2[PLANLESS_DROPPED_FIELD]
                    )),
                    &rep,
                ));
            }
            // 5. C2 and the residual from S2's own step, its pinned report
            let lines = s2_checked(&s2.report, l, &expected)
                .map_err(|b| at(E::F1S2NotChecked(format!("{} (refused)", b.join("; "))), &rep))?;
            // 6. the entries
            let entries = compare_entries(&s1.doc, &s2.doc, l)
                .map_err(|b| at(E::F1EntryMismatch(format!("{} (refused)", b.join("; "))), &rep))?;
            // step 15's release gate over the reading's and the admissions' decisions, as the admission-only step's
            let dec = Decider::new(ctx.model, &producer_scope_step(l, inp.target));
            let (gate, certificates, _) = release_with(core, &dec, [0, 0], false).map_err(|e| at(e, &rep))?;
            let source = format!("C2 and residual from S2's step report {}", s2.report_sha256);
            let mut verdict = json!({
                "format": F1_FORMAT,
                "order": l,
                "target": inp.target,
                crate::direct::OPTION_FIELD: inp.option.label(),
                "v1": {"sha256": f1.v1.pin, "stage_scope": s12.label(), "plan_sha256": plan1_sha},
                "v2": {"sha256": inp.binding.pin, "stage_scope": ns5.label(), "plan_sha256": plan2_sha},
                "plans_without_the_stamp_sha256": plan_form,
                "s1": {"store_sha256": s1.store_sha256, "producer_report_sha256": s1.report_sha256,
                       "status": "provisional: the standing lower admission refuses it (LowerStoreStage4Unchecked)"},
                "s2": {"store_sha256": s2.store_sha256, "producer_report_sha256": s2.report_sha256,
                       "status": "the lower store, through the standing lower admission"},
                "inventory": rep["f1"]["inventory"].clone(),
                "external_space": core.space.as_str(),
                "deferred_classes": {
                    "expected_by": "StepScope::settle_planless for stages_1_2 on V2's plan and basis, computed here",
                    "dropped_under_no_stage5": 0,
                    "classes": lines,
                },
                "evidence_source": source,
                "residual": format!("b DeltaS + X = 0 on stages 1, 2a-2c and 4 decided in S2's step (stage4_checked; its report {}); S1's DeltaS<{l}> is S2's byte for byte", s2.report_sha256),
                "entries": entries,
                "d4": "no credit",
                "gate": gate,
                "store_written": false,
                "pass": true,
            });
            verdict["seconds_total"] = json!(total.elapsed().as_secs_f64());
            Ok(F1Output { verdict, certificates })
        },
        |_, _, _, _, rep| Err(at(E::F1ScopeMismatch("the F1 comparison is admission only (refused)".to_owned()), &rep)),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(id: &str, status: &str, sha: &str) -> Row {
        (id.to_owned(), status.to_owned(), sha.to_owned())
    }

    /// V2's primary inventory equals V1's EXACTLY. One matching case; a changed record refused; missing, extra and
    /// duplicate rows as table rows, each named.
    #[test]
    fn the_primary_inventory_must_be_v1s_exactly() {
        let primary: BTreeSet<String> = ["A", "E", "B"].map(str::to_owned).into();
        let v1 = vec![row("A", "generated", "a1"), row("E", "proved empty", ""), row("B", "generated", "b1")];
        // the same rows plus a stage-4 row (outside the primary classes: not compared here)
        let mut v2 = v1.clone();
        v2.push(row("F", "generated", "f1"));
        assert_eq!(compare_inventory(&v1, &v2, &primary), Ok(3));
        // (V1, V2, the words of the refusal)
        let changed = vec![row("A", "generated", "a2"), row("E", "proved empty", ""), row("B", "generated", "b1")];
        let missing = vec![row("A", "generated", "a1"), row("E", "proved empty", "")];
        let extra_v2: BTreeSet<String> = ["A", "E", "B", "C"].map(str::to_owned).into();
        let twice = vec![row("A", "generated", "a1"), row("A", "generated", "a1"), row("E", "proved empty", ""), row("B", "generated", "b1")];
        let status = vec![row("A", "generated", "a1"), row("E", "generated", "e1"), row("B", "generated", "b1")];
        let cases: Vec<(Vec<Row>, Vec<Row>, &BTreeSet<String>, &str)> = vec![
            (v1.clone(), changed, &primary, "A: V1 generated \"a1\", V2 generated \"a2\" (changed)"),
            (v1.clone(), status, &primary, "E: V1 proved empty \"\", V2 generated \"e1\" (changed)"),
            (v1.clone(), missing, &primary, "B: in V1, missing from V2's primary inventory"),
            (v1.clone(), [v1.clone(), vec![row("C", "generated", "c1")]].concat(), &extra_v2, "C: in V2's primary inventory, not in V1 (extra)"),
            ([v1.clone(), vec![row("F", "generated", "f1")]].concat(), v2.clone(), &primary, "F: in V1, outside stages 1 and 2a-2c (extra)"),
            (twice.clone(), v2.clone(), &primary, "V1 lists the class A twice (duplicate)"),
            (v1.clone(), twice, &primary, "V2 lists the class A twice (duplicate)"),
        ];
        for (k, (a, b, p, words)) in cases.into_iter().enumerate() {
            let bad = compare_inventory(&a, &b, p).expect_err("refused");
            assert!(bad.iter().any(|x| x == words), "case {k}: {bad:?}");
        }
    }

    fn d(class: &str, els: &[&str]) -> Deferred {
        (class.to_owned(), els.iter().map(|e| (*e).to_owned()).collect())
    }

    /// S1's deferred list equals the one computed here, exactly; omissions, extras, duplicates and changed unretained
    /// elements named. The provenance's form is read with its fields sorted.
    #[test]
    fn the_deferred_list_must_be_the_expected_one_exactly() {
        let want = vec![d("P Q", &["E3"]), d("R", &["E5", "E6"])];
        let rec = json!([{"class": "Q P", "unretained_elements": ["E3"]}, {"class": "R", "unretained_elements": ["E6", "E5"]}]);
        let read = deferred_of(&rec, "S1's list").expect("a list");
        compare_deferred(&want, &read).expect("the same list");
        assert_eq!(deferred_of(&Value::Null, "S1's list"), Ok(vec![]));
        let cases: Vec<(Vec<Deferred>, &str)> = vec![
            (vec![d("P Q", &["E3"])], "R (unretained [\"E5\", \"E6\"]): expected, not in S1's list (omitted)"),
            (vec![], "P Q (unretained [\"E3\"]): expected, not in S1's list (omitted)"),
            ([want.clone(), vec![d("S", &["E9"])]].concat(), "S: in S1's list, not expected (extra)"),
            ([want.clone(), vec![d("R", &["E5", "E6"])]].concat(), "S1's list names the class R twice (duplicate)"),
            (vec![d("P Q", &["E4"]), d("R", &["E5", "E6"])], "P Q: unretained [\"E3\"] expected, S1's list [\"E4\"] (changed)"),
        ];
        for (k, (stored, words)) in cases.into_iter().enumerate() {
            let bad = compare_deferred(&want, &stored).expect_err("refused");
            assert!(bad.iter().any(|x| x == words), "case {k}: {bad:?}");
        }
    }

    /// C2 per deferred class from S2's report, at EVERY pole; a class missing at one `j` is refused, never read as
    /// zero; no residual or no `stage4_checked` refused.
    #[test]
    fn c2_of_each_deferred_class_is_read_from_s2s_report_at_every_pole() {
        let pole = |j: u32, classes: &[&str]| {
            json!({"j": j, "classes_decided_zero": 3, "planless_classes": classes.iter().map(|c| json!({"class": c,
                "c1_part": true, "tree_part": true, "c2": "decided zero by the module", "zero": true})).collect::<Vec<_>>()})
        };
        let report = |poles: Vec<Value>, residual: bool, stage4: bool| {
            let mut checks = vec![json!({"check": "C2 direct", "status": "passed", "detail": {"check": "C2 direct", "per_pole": poles}})];
            if residual {
                checks.push(json!({"check": "residual", "status": "passed", "detail": {}}));
            }
            json!({"pass": true, "stage_scope": {"stage4_checked": stage4}, "checks": checks})
        };
        let deferred = vec![d("P Q", &["E3"]), d("R", &["E5"])];
        let good = report(vec![pole(1, &["P Q", "R"][..]), pole(2, &["R", "P Q"][..])], true, true);
        let lines = s2_checked(&good, 2, &deferred).expect("every class at every pole");
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0]["c2"].as_array().map(Vec::len), Some(2));
        let cases: Vec<(Value, &str)> = vec![
            (report(vec![pole(1, &["P Q", "R"][..]), pole(2, &["P Q"][..])], true, true), "R: absent from S2's C2 record at j = 2 (refused, never read as zero)"),
            (report(vec![pole(1, &["P Q", "R"][..])], true, true), "P Q: absent from S2's C2 record at j = 2 (refused, never read as zero)"),
            (report(vec![pole(1, &["P Q", "R"][..]), pole(2, &["P Q", "R"][..])], false, true), "S2's report has no passed residual check (b DeltaS + X = 0)"),
            (report(vec![pole(1, &["P Q", "R"][..]), pole(2, &["P Q", "R"][..])], true, false), "S2's report does not state stage4_checked: true"),
        ];
        for (k, (r, words)) in cases.into_iter().enumerate() {
            let bad = s2_checked(&r, 2, &deferred).expect_err("refused");
            assert!(bad.iter().any(|x| x == words), "case {k}: {bad:?}");
        }
        let mut nonzero = good.clone();
        nonzero["checks"][0]["detail"]["per_pole"][1]["planless_classes"][1]["zero"] = json!(false);
        let bad = s2_checked(&nonzero, 2, &deferred).expect_err("refused");
        assert!(bad.iter().any(|x| x.starts_with("P Q: C2 at j = 2 not decided zero")), "{bad:?}");
    }

    /// The plans equal once ONLY the stamp is removed; the entries equal byte for byte, `deltaS<l>` and `DeltaS<l>`
    /// present.
    #[test]
    fn the_plans_and_the_entries_compare_exactly() {
        let p1 = json!({"format": "f", "stage_scope": "stages_1_2", "groups": [{"id": "A", "stage": "1"}]});
        let mut p2 = p1.clone();
        p2["stage_scope"] = json!("no_stage5");
        assert!(plans_equal_but_scope(&p1, &p2).is_ok());
        p2["generated_utc"] = json!("another time");
        let why = "the two plans differ beyond the stage_scope stamp, in [\"generated_utc\"]";
        assert_eq!(plans_equal_but_scope(&p1, &p2), Err(why.to_owned()));
        let (ds, dd) = (singular_name(2), restoring_name(2));
        let s1 = json!({"entries": [{"name": ds, "v": "1"}, {"name": dd, "v": "2"}]});
        assert_eq!(compare_entries(&s1, &s1.clone(), 2).map(|l| l.len()), Ok(2));
        let mut s2 = s1.clone();
        s2["entries"][1]["v"] = json!("2 ");
        let bad = compare_entries(&s1, &s2, 2).expect_err("refused");
        assert!(bad.iter().any(|x| x.starts_with(&format!("{dd}: S1 "))), "{bad:?}");
        let only = json!({"entries": [{"name": ds, "v": "1"}]});
        let bad = compare_entries(&only, &only.clone(), 2).expect_err("refused");
        assert!(bad.contains(&format!("S1 has no {dd}")) && bad.contains(&format!("S2 has no {dd}")), "{bad:?}");
    }
}
