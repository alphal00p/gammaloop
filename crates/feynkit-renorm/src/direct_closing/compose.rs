//! THE ONE composition of a direct insertion store and M13 of a direct run, which recomputes it; the publication
//! manifest (made by the publishing process, bound to the consuming run by [`bind_publication`]) and the ONE
//! [`layout_hash`].
//!
//! The composition of order `c` from an admitted order-`(c - 1)` store: `S0` and `Delta1` from the LOADED model;
//! `deltaS<j>`, `DeltaS<j>`, `j < c`, from the admitted store with their normalisation records; their images
//! `bd_deltaS<j>`, `bd_DeltaS<j>` by the writer's own construction ([`crate::writer::bd_images`], shared with
//! `writer::full_store`); each source `a<j>`, `j < c`, ONCE, at key `(0, 0)` with its loop factor, copied from the
//! admitted (already verified) store; nothing else. `writer::full_store` is NOT used (it copies every lower entry).
//!
//! Both public entries take the module's lock ONCE, check the token's binding (`AdmittedLowerMismatch`), install its
//! required producer fields and call their private `*_locked` helpers, which the step calls under its own lock.
//! `Delta1` comes from `Brst::breaking_certified` (its prune bound `exact_from_model`, source `brst_breaking`),
//! carried BY VALUE in [`Composed`]'s ONE prune list; the b_d images make no prune (`writer::bd_images` applies
//! `b_d` directly); the sources' structural refusals come first.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use serde_json::{Value, json};

use super::{
    AdmittedLower, DirectClosingError as E, PRODUCER, Res, VALUE_FORM, is_symbolic, layer,
    restoring_name, singular_name, source_name, symbolic_owed,
};
use crate::brst::Brst;
use crate::certificate::sha256_hex;
use crate::model_equivalence::{ModelEquivalence, ModelVerdict};
use crate::mu_ladder::binding::VerifiedBinding;
use crate::spec::Model;
use crate::store::{OrderStore, Role, StoreEntry};
use crate::writer::index_rules::IndexLayout;

/// The rule text of the direct model admission.
pub const DIRECT_M13_RULE: &str = "(A) the component model written from the ONE direct composition of the admitted lower store (direct_closing::composition: S0, Delta1 from the model, deltaS<j>, DeltaS<j> and their b_d images by writer::bd_images, the sources a<j> at (0, 0); writer::insertion_model with the publishing writer's options, layout component) against the run's component model by model_equivalence::compare_models, refusing ExactComparisonUnavailable when equal_by_vertex_value > 0 or a group is undecided; (B) the run's multiplet model against that component model by rung M1 (multiplet_check::m1); the bound publication manifest verified first (the original composition read and its sha256 verified, its predecessor report re-read and verified); the writer's decision certificates of both paths, bound to (composition_sha256, layout), consumed by the step's gate";

/// The publishing writer's options of the component model, as `feynkit-multiplet-writer write --as-is --layout
/// component` sets them and M13 (A) regenerates with them: `layout_options(model, "component")` with the
/// antighost rule `WriterOptions::antighost = Some(RemainderImages::default())`.
///
/// # Errors
///
/// The layout's.
pub(crate) fn publishing_options(model: &Model) -> Result<crate::writer::WriterOptions, String> {
    let mut opts = crate::writer::index_rules::layout_options(model, "component")?;
    opts.antighost = Some(std::sync::Arc::new(crate::antighost::RemainderImages::default()));
    Ok(opts)
}

/// What M13 (A) wrote its component model with, read off the writer options ACTUALLY passed to the writer: the layout
/// (the index layout's declared factors; none: `component`) and whether an antighost rule is set
/// ([`publishing_options`] sets `RemainderImages::default()`). Never a literal.
pub(crate) fn written_with(opts: &crate::writer::WriterOptions) -> Value {
    json!({
        "layout": opts.index_layout.as_ref().map_or_else(|| json!("component"), |l| json!({"declared": l.declared})),
        "antighost_rule": opts.antighost.is_some(),
    })
}

/// The highest consuming order whose composition is admitted.
pub(crate) const REVIEWED_COMPOSITION_ORDER: u32 = 3;

/// `DirectAdmissionBeyondOrderThree` at `c > REVIEWED_COMPOSITION_ORDER`: the FIRST check of every entry that
/// composes, before any lock, token or admission. The order-3 composition (`a2` in the model) is admitted; the
/// order-4 one (`a3` and loop-order-3 constants in the model) is not.
///
/// # Errors
///
/// `DirectAdmissionBeyondOrderThree`.
pub(crate) fn beyond_reviewed_order(c: u32, what: &str) -> Res<()> {
    if c > REVIEWED_COMPOSITION_ORDER {
        return Err(E::DirectAdmissionBeyondOrderThree(format!(
            "{what} of a direct step of order {c}: the order-{c} composition (a{} and loop-order-{} constants in the model) is not verified in this build (nothing admitted; refused)",
            c - 1,
            c - 1
        )));
    }
    Ok(())
}

/// THE composition of the insertion store of order `next_order` from `admitted`.
///
/// # Errors
///
/// `DirectAdmissionBeyondOrderThree` at `next_order > REVIEWED_COMPOSITION_ORDER` (3), first;
/// `AdmittedLowerMismatch` (the token was admitted for another order or model); `EpsTermInSource` (a non-zero slot
/// `(0, n)`, `1 <= n <= c - j`, of a source); `SourceOneLegClassOwed` (a source class with one leg);
/// `SymbolicModelAdmissionOwed` on a symbolic model; the store's, the writer's, the certified prunes' and the prune
/// list's.
pub fn composition(model: &Model, admitted: &AdmittedLower, next_order: u32) -> Res<Composed> {
    beyond_reviewed_order(next_order, "the composition")?;
    let _serial = super::serial();
    admitted.bound_to(model, next_order, "the composition")?;
    admitted.install_fields();
    composition_locked(model, admitted, next_order)
}

/// THE composition's result: the store and the certified prunes it made (`Delta1`'s; the b_d images make none),
/// private, made only by [`composition`]; no `Clone`.
#[derive(Debug)]
pub struct Composed {
    store: OrderStore,
    prunes: super::prunes::PruneList,
}

impl Composed {
    /// The composed store.
    #[must_use]
    pub fn store(&self) -> &OrderStore {
        &self.store
    }

    /// Its certified prunes, BY VALUE (the ONE list).
    pub(crate) fn prunes(&self) -> &super::prunes::PruneList {
        &self.prunes
    }

    /// The store, the prunes dropped AFTER they were listed and accounted by the caller.
    pub(crate) fn into_store(self) -> OrderStore {
        self.store
    }
}

/// [`composition`] under the caller's lock, binding check and fields.
pub(crate) fn composition_locked(model: &Model, admitted: &AdmittedLower, c: u32) -> Res<Composed> {
    let lower = admitted.store();
    let st = |what: &str, x: &dyn std::fmt::Display| layer(&format!("the composition: {what}"), x);
    // the sources first: their refusals are structural (no call of the BRST layer)
    let mut sources = Vec::new();
    for j in 1..c.min(admitted.target()) {
        sources.push(source_entry(lower, j, c)?);
    }
    // OrderStore::for_model(model, T) equals OrderStore::new(model name, T) on a numeric model; a symbolic model's
    // composition carries its multiplicity's symbol (`generations`)
    let mut out = OrderStore::new(lower.model(), admitted.target())
        .map_err(|x| st("store", &x))?
        .with_generations(model.multiplicity().symbol().map(str::to_owned));
    for b in lower.basis() {
        out.add_basis(b.clone(), model.fields())
            .map_err(|x| st("basis", &x))?;
    }
    let brst = Brst::new(model);
    let tree = brst.action().map_err(|x| st("S0", &x))?.clone();
    out.add(
        StoreEntry::new("S0", 0, Role::Tree, [((0u32, 0i32), tree)], "the model's tree action")
            .map_err(|x| st("S0", &x))?,
    )
    .map_err(|x| st("S0", &x))?;
    // Delta1: the certified prune, by value, bound exact_from_model / brst_breaking
    let mut prunes = super::prunes::PruneList::default();
    let certified = brst.breaking_certified().map_err(|x| st("Delta1", &x))?.clone();
    let breaking = certified.result.clone();
    prunes.merge(vec![
        crate::certificate::BoundPrune::exact(certified, "brst_breaking").map_err(|x| st("Delta1's prune", &x))?,
    ])?;
    out.add(
        StoreEntry::new("Delta1", 0, Role::Breaking, [((0u32, 0i32), breaking)], "the model's tree breaking")
            .map_err(|x| st("Delta1", &x))?,
    )
    .map_err(|x| st("Delta1", &x))?;
    for j in 1..c {
        for name in [singular_name(j), restoring_name(j)] {
            let e = lower
                .entry(&name)
                .ok_or_else(|| st(&name, &"missing from an admitted store"))?;
            out.add(e.clone()).map_err(|x| st(&name, &x))?;
            if let Some(n) = lower.restoring_normalisation(&name) {
                out.set_restoring_normalisation(&name, n.clone())
                    .map_err(|x| st(&name, &x))?;
            }
            if let Some(r) = lower.restoring_rule(&name) {
                out.set_restoring_rule(&name, r).map_err(|x| st(&name, &x))?;
            }
        }
    }
    let mut counts = Vec::new();
    for s in sources {
        counts.push(json!({"entry": s.name, "classes": s.laurent[&(0, 0)].by_class().map(|m| m.len()).unwrap_or(0)}));
        out.add(s).map_err(|x| st("source", &x))?;
    }
    // the b_d images: writer::bd_images applies b_d directly (Brst::b_d().apply, writer.rs:1009), no prune: nothing to
    // collect
    let images = crate::writer::bd_images(model, lower).map_err(|x| st("b_d images", &x))?;
    for img in images {
        out.add(img).map_err(|x| st("b_d image", &x))?;
    }
    out.set_provenance(json!({
        "producer": format!("{PRODUCER}::composition"), "order": c, "target": admitted.target(),
        "value_form": VALUE_FORM, "direct_option": admitted.option().label(),
        "lower_store_sha256": admitted.report()["lower_store_sha256"],
        "producer_report_sha256": admitted.report()["producer_report_sha256"],
        "model_identity": admitted.model_identity(),
        "sources": counts,
    }));
    Ok(Composed { store: out, prunes })
}

/// The source `a<j>` as order `c` takes it: key `(0, 0)` of the stored entry, unchanged (loop factor included).
pub(crate) fn source_entry(lower: &OrderStore, j: u32, c: u32) -> Res<StoreEntry> {
    let name = source_name(j);
    let e = lower
        .entry(&name)
        .ok_or_else(|| layer("the composition", format!("{name} missing from an admitted store")))?;
    for n in 1..=(c - j) {
        let f = e.laurent.get(&(0, n as i32)).cloned().unwrap_or_default();
        if !f.is_zero() {
            return Err(E::EpsTermInSource(format!(
                "{name} has a non-zero eps^{n} slot; order {c} needs it (n <= c - j = {}), and writing eps^n into the vertex numerator is not built in the writer (refused, never dropped)",
                c - j
            )));
        }
    }
    let v = e.laurent.get(&(0, 0)).cloned().unwrap_or_default();
    let one_leg: Vec<Vec<String>> = v
        .by_class()
        .map_err(|x| layer(&format!("{name} by class"), x))?
        .into_keys()
        .filter(|k| k.len() == 1)
        .collect();
    if !one_leg.is_empty() {
        return Err(E::SourceOneLegClassOwed(format!(
            "{name} has the one-leg classes {one_leg:?}; the writer's one-leg rules are not built (refused at the composition of order {c})"
        )));
    }
    StoreEntry::new(&name, j, Role::Breaking, [((0u32, 0i32), v)], "the source a<j> of the direct scheme (direct_closing::composition)")
        .map_err(|x| layer(&name, x))
}

/// THE canonical hash of an index layout, used by the publisher and the consumer: `None` (`index_layout: None`, a
/// component model) is the sha256 of the four UTF-8 bytes `null` (no newline); `Some(l)` the sha256 of
/// [`crate::index_model::canonical_json_bytes`] of `{"declared":[...]}`, `l.declared` in its order (the writer's
/// `multiplet` layout).
#[must_use]
pub fn layout_hash(layout: Option<&IndexLayout>) -> String {
    match layout {
        None => sha256_hex(b"null"),
        Some(l) => sha256_hex(&crate::index_model::canonical_json_bytes(&json!({"declared": l.declared}))),
    }
}

/// The ACTUAL index layout of a model text: `None` when it has no index-model block
/// (`extensions.hepkit_renorm.index_model`), otherwise the gauge factors its block declares (`groups[]` of kind `SU`,
/// not native: the factors [`crate::writer::index_rules`] writes as declared index spaces; abelian and native factors
/// are not declared).
///
/// # Errors
///
/// A block without a well-formed `groups` array.
pub fn actual_layout(model: &Value) -> Result<Option<IndexLayout>, String> {
    let Some(block) = model.pointer(crate::index_model::BLOCK_POINTER) else {
        return Ok(None);
    };
    let groups = block["groups"]
        .as_array()
        .ok_or("the index-model block has no groups array")?;
    let mut declared = BTreeSet::new();
    for g in groups {
        let name = g["name"]
            .as_str()
            .ok_or_else(|| format!("a group of the index-model block has no name: {g}"))?;
        if g["kind"] == "SU" && !g["native"].as_bool().unwrap_or(false) {
            declared.insert(name.to_owned());
        }
    }
    Ok(Some(IndexLayout { declared }))
}

/// One published model's files at publication (check 10), named relative to the manifest's directory: the layout it
/// was written with (a name of [`crate::writer::index_rules::layout_options`]), the model file and the writer's
/// `writer_decisions.jsonl` beside it.
#[derive(Clone, Copy, Debug)]
pub struct PublishedFiles<'a> {
    /// The layout's name.
    pub layout: &'a str,
    /// The published model file.
    pub model: &'a str,
    /// The writer's decision file of this model.
    pub writer_decisions: &'a str,
}

/// THE publication manifest (check 10), made by the PUBLISHING process from its VERIFIED lower input (the token
/// `admitted` of its own step): the original composition file (its sha256 and target), the accepted lower producer
/// report (its file, its pin and its output `store.sha256`), and per published model its layout, [`layout_hash`] of
/// its actual index layout, its sha256 and its decision file with its sha256. Files are named relative to `dir`, the
/// manifest's directory, and read from there. The manifest is JSON `{"composition": {"file", "sha256", "target"},
/// "lower": {"producer_report", "producer_report_sha256", "store_sha256"}, "models": [{"layout",
/// "index_layout_sha256", "model_sha256", "writer_decisions", "writer_decisions_sha256"}, ...]}`; it may be detached
/// (written after publication); its sha256 is pinned in every consuming run's settings and verdict
/// (`direct_run_evidence.publication_manifest_sha256`).
///
/// # Errors
///
/// `PublicationManifestMismatch` (a file unreadable, the report not the token's pin, the composition not made from the
/// token's store, a model's layout not its actual one, the component layout not exactly once).
pub fn publication_manifest(
    model: &Model,
    admitted: &AdmittedLower,
    dir: &Path,
    lower_report: &str,
    composition_file: &str,
    models: &[PublishedFiles<'_>],
) -> Res<Vec<u8>> {
    let bad = |what: String| E::PublicationManifestMismatch(format!("publication: {what} (refused)"));
    let read = |name: &str| {
        std::fs::read(dir.join(name)).map_err(|e| bad(format!("{name} cannot be read in {}: {e}", dir.display())))
    };
    let pin = admitted.report()["producer_report_sha256"].as_str().unwrap_or_default().to_owned();
    let store = admitted.report()["lower_store_sha256"].as_str().unwrap_or_default().to_owned();
    if sha256_hex(&read(lower_report)?) != pin {
        return Err(bad(format!("the lower producer report {lower_report} is not the verified one (pin {pin})")));
    }
    let comp = read(composition_file)?;
    let doc: Value = serde_json::from_slice(&comp).map_err(|e| bad(format!("the composition is not JSON: {e}")))?;
    let prov = &doc["header"]["provenance"];
    if prov["lower_store_sha256"] != store.as_str() || prov["target"].as_u64() != Some(u64::from(admitted.target())) {
        return Err(bad(format!(
            "the composition states the lower store {} and target {}; the verified lower input is {store}, target {}",
            prov["lower_store_sha256"],
            prov["target"],
            admitted.target()
        )));
    }
    let mut entries = Vec::new();
    for f in models {
        let opts = crate::writer::index_rules::layout_options(model, f.layout).map_err(|x| bad(format!("layout {}: {x}", f.layout)))?;
        let text = read(f.model)?;
        let v: Value = serde_json::from_slice(&text).map_err(|e| bad(format!("{} is not JSON: {e}", f.model)))?;
        let actual = actual_layout(&v).map_err(|x| bad(format!("{}: {x}", f.model)))?;
        if actual != opts.index_layout {
            return Err(bad(format!("{} has the index layout {actual:?}; layout {} is {:?}", f.model, f.layout, opts.index_layout)));
        }
        entries.push(json!({
            "layout": f.layout, "index_layout_sha256": layout_hash(actual.as_ref()),
            "model_sha256": sha256_hex(&text),
            "writer_decisions": f.writer_decisions, "writer_decisions_sha256": sha256_hex(&read(f.writer_decisions)?),
        }));
    }
    if models.iter().filter(|f| f.layout == "component").count() != 1 {
        return Err(bad("a publication publishes the component layout exactly once".into()));
    }
    let m = json!({
        "composition": {"file": composition_file, "sha256": sha256_hex(&comp), "target": admitted.target()},
        "lower": {"producer_report": lower_report, "producer_report_sha256": pin, "store_sha256": store},
        "models": entries,
    });
    serde_json::to_vec_pretty(&m).map_err(|e| bad(format!("the manifest: {e}")))
}

/// The publication manifest BOUND to the consuming run: its bytes and its sha256, which is the consuming verdict's
/// `direct_run_evidence.publication_manifest_sha256`. Private fields: made ONLY by [`bind_publication`]; `step` and
/// standalone callers use that constructor, and no path takes raw manifest bytes.
#[derive(Clone, Debug)]
pub struct BoundPublication {
    dir: PathBuf,
    bytes: Vec<u8>,
    sha256: String,
}

impl BoundPublication {
    /// The manifest's sha256 (the pin).
    #[must_use]
    pub fn sha256(&self) -> &str {
        &self.sha256
    }
}

/// THE one constructor of a [`BoundPublication`]: the manifest at `manifest`, read, against the consuming run's
/// verified verdict's `direct_run_evidence.publication_manifest_sha256` (a `/3` verdict; its frozen source is the
/// run settings' field of the same name, which the gate compares).
///
/// # Errors
///
/// `RunEvidenceMissing` (no direct run evidence in the verdict, or it is malformed, or it carries no
/// `publication_manifest_sha256`); `PublicationManifestMismatch` (the manifest unreadable or not the pinned one).
pub fn bind_publication(binding: &VerifiedBinding, manifest: &Path) -> Res<BoundPublication> {
    let ev = binding.run_evidence().map_err(|e| {
        E::RunEvidenceMissing(format!("the consuming verdict's direct run evidence: {e} (refused)"))
    })?;
    let pin = ev.publication_manifest_sha256.ok_or_else(|| {
        E::RunEvidenceMissing(
            "the consuming verdict's direct_run_evidence carries no publication_manifest_sha256 (a run that consumes a published direct model, c >= 2, carries it; refused)"
                .into(),
        )
    })?;
    let bytes = std::fs::read(manifest).map_err(|e| {
        E::PublicationManifestMismatch(format!("the publication manifest {} cannot be read: {e} (refused)", manifest.display()))
    })?;
    let sha256 = sha256_hex(&bytes);
    if sha256 != pin.as_str() {
        return Err(E::PublicationManifestMismatch(format!(
            "the publication manifest has sha256 {sha256}; the consuming verdict pins {pin} (refused)"
        )));
    }
    Ok(BoundPublication {
        dir: manifest.parent().map(Path::to_path_buf).unwrap_or_default(),
        bytes,
        sha256,
    })
}

/// The verified manifest: what M13 reads from it.
#[derive(Clone, Debug)]
pub struct VerifiedPublication {
    /// The manifest as read.
    pub manifest: Value,
    /// The original composition's sha256 (verified against the file read).
    pub composition_sha256: String,
    /// Per layout, the sha256 of its verified decision file.
    pub writer_decisions: Vec<(String, String)>,
}

/// Check 10's bound input: the BOUND manifest (its pin checked by [`bind_publication`]); the ORIGINAL composition file
/// it names READ and its sha256 verified, its target the manifest's; the publication's predecessor: (i) the
/// composition's own lower-store field equals the recorded `store_sha256`; (ii) the recorded producer report re-read,
/// its sha256 the recorded pin, its output `store.sha256` the recorded one, and it passes step 4b's report verification
/// (order `c - 1`, the composition's target and option). Never the lower-chain pins, the publishing run's own report or
/// the consumer's token. Then each published model's layout (known, `component` exactly once) and decision file against
/// the manifest; the component model and (when the run's model is another file) the run's model against the manifest's
/// model pins; each model's ACTUAL index layout ([`actual_layout`]) is its layout's, and its [`layout_hash`] the pinned
/// one. The publication serves the consuming order `c`: its target is `>= c` (`C_orig.target() >= c`) and its
/// composition's order is `c`.
///
/// # Errors
///
/// `PublicationManifestMismatch`.
pub fn verify_publication(
    model: &Model,
    p: &BoundPublication,
    consuming: u32,
    run_model_text: &str,
    component_model_text: &str,
) -> Res<VerifiedPublication> {
    let bad = |what: String| E::PublicationManifestMismatch(format!("{what} (refused)"));
    let m: Value =
        serde_json::from_slice(&p.bytes).map_err(|e| bad(format!("the publication manifest is not JSON: {e}")))?;
    let field = |v: &Value, k: &str, what: &str| {
        v[k].as_str()
            .map(str::to_owned)
            .ok_or_else(|| bad(format!("the manifest's {what} has no {k}")))
    };
    let read = |name: &str, what: &str| {
        std::fs::read(p.dir.join(name))
            .map_err(|e| bad(format!("{what} {name} cannot be read in {}: {e}", p.dir.display())))
    };
    // the original composition: read, its sha256 verified, its target the manifest's
    let c = &m["composition"];
    let composition = read(&field(c, "file", "composition")?, "the original composition")?;
    let composition_sha256 = sha256_hex(&composition);
    if composition_sha256 != field(c, "sha256", "composition")? {
        return Err(bad(format!(
            "the original composition has sha256 {composition_sha256}; the manifest pins {}",
            c["sha256"]
        )));
    }
    let doc: Value = serde_json::from_slice(&composition)
        .map_err(|e| bad(format!("the original composition is not JSON: {e}")))?;
    let prov = &doc["header"]["provenance"];
    if !c["target"].is_u64() || prov["target"] != c["target"] {
        return Err(bad(format!(
            "the manifest names the composition of target {}; the original composition states target {}",
            c["target"], prov["target"]
        )));
    }
    // the publication's predecessor; the recorded report's target is the PUBLICATION's, `C_orig.target() >= c`,
    // never the consumer's `T`
    let lower = &m["lower"];
    let store_sha256 = field(lower, "store_sha256", "lower")?;
    if prov["lower_store_sha256"] != store_sha256.as_str() {
        return Err(bad(format!(
            "(i) the original composition is made from the lower store {}; the manifest records the predecessor {store_sha256}",
            prov["lower_store_sha256"]
        )));
    }
    let report = read(&field(lower, "producer_report", "lower")?, "the recorded lower producer report")?;
    let (order, target) = (prov["order"].as_u64(), prov["target"].as_u64());
    let option = crate::direct::option_from_json(&prov["direct_option"]).ok();
    let (Some(order @ 2..), Some(target), Some(option)) = (order, target, option) else {
        return Err(bad(format!(
            "the original composition states order {}, target {}, option {}",
            prov["order"], prov["target"], prov["direct_option"]
        )));
    };
    if target < order {
        return Err(bad(format!("the original composition states order {order} above its target {target}")));
    }
    if target < u64::from(consuming) {
        return Err(bad(format!(
            "the publication's target {target} is below the consuming order {consuming} (C_orig.target() >= c)"
        )));
    }
    // The composition is the one of the consuming order
    if order != u64::from(consuming) {
        return Err(bad(format!(
            "the original composition is of order {order}; the consuming order is {consuming} (the publication of another order)"
        )));
    }
    let r = super::admission::verify_report(
        &report,
        &field(lower, "producer_report_sha256", "lower")?,
        u32::try_from(order - 1).unwrap_or(u32::MAX),
        u32::try_from(target).unwrap_or(u32::MAX),
        option,
    )
    .map_err(|e| bad(format!("(ii) the recorded lower producer report fails step 4b's report verification: {e}")))?;
    if r["store"]["sha256"] != store_sha256.as_str() {
        return Err(bad(format!(
            "(ii) the recorded lower producer report outputs the store {}; the manifest records {store_sha256}",
            r["store"]["sha256"]
        )));
    }
    // the published models: each with its layout and decision file
    let entries = m["models"]
        .as_array()
        .filter(|a| !a.is_empty())
        .ok_or_else(|| bad("the manifest pins no models".into()))?;
    let two = run_model_text != component_model_text;
    if entries.len() != 1 + usize::from(two) {
        return Err(bad(format!(
            "the manifest pins {} models; a {} run publishes {}",
            entries.len(),
            if two { "multiplet" } else { "component" },
            1 + usize::from(two)
        )));
    }
    let mut writer_decisions = Vec::new();
    let mut component = 0;
    for e in entries {
        let layout = field(e, "layout", "model")?;
        let opts = crate::writer::index_rules::layout_options(model, &layout)
            .map_err(|x| bad(format!("layout {layout}: {x}")))?;
        let decisions = read(&field(e, "writer_decisions", "model")?, &format!("writer_decisions.jsonl of {layout}"))?;
        if sha256_hex(&decisions) != field(e, "writer_decisions_sha256", "model")? {
            return Err(bad(format!(
                "writer_decisions.jsonl of {layout} has sha256 {}; the manifest pins {}",
                sha256_hex(&decisions),
                e["writer_decisions_sha256"]
            )));
        }
        let (text, which) = if layout == "component" {
            component += 1;
            (component_model_text, "component")
        } else {
            (run_model_text, "run's")
        };
        if sha256_hex(text.as_bytes()) != field(e, "model_sha256", "model")? {
            return Err(bad(format!(
                "the {which} model has sha256 {}; the manifest pins {} for layout {layout}",
                sha256_hex(text.as_bytes()),
                e["model_sha256"]
            )));
        }
        let v: Value =
            serde_json::from_str(text).map_err(|x| bad(format!("the {which} model is not JSON: {x}")))?;
        let actual = actual_layout(&v).map_err(|x| bad(format!("the {which} model: {x}")))?;
        let hash = layout_hash(actual.as_ref());
        if actual != opts.index_layout || hash != field(e, "index_layout_sha256", "model")? {
            return Err(bad(format!(
                "the {which} model's actual index layout is {actual:?} (hash {hash}); layout {layout} is {:?} and the manifest pins {}",
                opts.index_layout, e["index_layout_sha256"]
            )));
        }
        writer_decisions.push((layout, sha256_hex(&decisions)));
    }
    if component != 1 {
        return Err(bad(format!("the manifest pins the component layout {component} times (once wanted)")));
    }
    Ok(VerifiedPublication {
        manifest: m,
        composition_sha256,
        writer_decisions,
    })
}

/// THE gate of the writer's decision certificates at M13 (check 10): the published decisions verified against the
/// ORIGINAL composition (after the manifest), the regenerated ones against the consumer's own, each bound to
/// `(composition_sha256, layout)`. The model writer's emitters (the inventory: `WriterGroupZero`, `WriterNonzero`,
/// `WriterCoordinates` discard, `WriterIndexProduct` check) are owed; until they exist M13 refuses
/// `WriterCertificatesOwed` on real runs. Under `#[cfg(test)]` only, a double lets a unit-test fixture through.
fn writer_certificates(what: &str) -> Res<()> {
    #[cfg(test)]
    if super::decide::test_double::writer_is_on() {
        return Ok(());
    }
    Err(E::WriterCertificatesOwed(format!(
        "{what}: the model writer's decision certificates (group zero, non-zero, index product, coordinates), bound to (composition_sha256, layout), are not emitted yet; refused on a real run"
    )))
}

/// EVERY refusal of the readers in the exact model admission is a STOP carrying its kind's name, never a foreign
/// model (`ModelAdmission` comes ONLY from `ModelVerdict::Differ`). `NotComparedByValue` (the single-prime
/// fallback could not compare) is `ExactComparisonUnavailable`; every other kind, `DanglingDummy` included, is
/// `Layer`. Matches the kind, never the text.
pub(crate) fn reader_stop(r: &crate::closed_list::ReaderRefusal) -> E {
    use crate::closed_list::ReaderRefusalKind;
    let (kind, name) = (r.kind.name(), r.name.as_str());
    if r.kind == ReaderRefusalKind::NotComparedByValue {
        E::ExactComparisonUnavailable(format!(
            "M13 (A): the reader refused {kind} ({name:?}): {r}; the single-prime fallback is no exact comparison (a STOP)"
        ))
    } else {
        E::Layer(format!(
            "M13 (A): model_equivalence::compare_models refused {kind} ({name:?}): {r} (a STOP, never a foreign model)"
        ))
    }
}

/// M13 (A) by THE exact comparison: [`crate::model_equivalence::compare_models`] of the model written from THE
/// composition (the loop's own) against the run's component model (the records'). A reader's refusal, matched by type,
/// never by a text:
/// - [`ModelVerdict::Equal`] passes, unless a group was decided by the single-prime fallback
///   (`equal_by_vertex_value > 0`): `ExactComparisonUnavailable`;
/// - [`ModelVerdict::Differ`], the comparison's DECIDED difference, is the ONLY source of `ModelAdmission`'s
///   "ForeignModel (A)";
/// - every `Err`, a [`crate::closed_list::ReaderRefusal`] of any of its kinds, is a STOP carrying the refusal's kind
///   name ([`crate::closed_list::ReaderRefusalKind::name`]) and the name it refuses: the fallback's
///   `NotComparedByValue` as `ExactComparisonUnavailable` (check 10's fallback, a stop), every other kind as `Layer`
///   (the reader's own refusal); never a foreign model.
///
/// A name repeated within a record kind is refused by the reader (`RepeatedName`): a STOP as every other refusal. The
/// returned [`ModelEquivalence`] (`equal_by_vertex_value == 0`, its group count) is the evidence step 15 consumes in
/// process.
pub(crate) fn exact_comparison(written: &str, published: &str) -> Res<ModelEquivalence> {
    let verdict = crate::model_equivalence::compare_models(written, published).map_err(|r| reader_stop(&r))?;
    let eq = match verdict {
        ModelVerdict::Equal(eq) => eq,
        ModelVerdict::Differ(d) => {
            return Err(E::ModelAdmission(format!(
                "ForeignModel (A): model_equivalence::compare_models DECIDED the models differ: {}",
                d.text
            )));
        }
    };
    if eq.equal_by_vertex_value > 0 {
        return Err(E::ExactComparisonUnavailable(format!(
            "M13 (A): equal_by_vertex_value = {} (groups decided by the single-prime fallback of model_equivalence); the exact comparison is unavailable until a multi-field model_values::compare exists (refused, never passed)",
            eq.equal_by_vertex_value
        )));
    }
    Ok(eq)
}

/// What M13 hands the step: its report and, for step 15, the exact comparison's evidence in process.
#[derive(Clone, Debug)]
pub struct RunModelAdmission {
    /// The report (for the step's report).
    pub report: Value,
    /// M13 (A)'s [`ModelEquivalence`]: `equal_by_vertex_value == 0`, with its group count; `None` on a symbolic
    /// model, whose run model is admitted by M13-ng's stages instead (no component writing, no (A), no (B)).
    pub equivalence: Option<ModelEquivalence>,
}

/// M13 of a direct run: the BOUND publication verified (the original composition read and its sha256 verified first,
/// then its predecessor); the writer's decision certificates (owed); (A) the run's component model against the model
/// written from THE composition of the admitted store by [`crate::model_equivalence::compare_models`] (the publishing
/// writer's options: `layout_options(model, "component")`, as `feynkit-multiplet-writer write --as-is --layout
/// component`), refusing `ExactComparisonUnavailable` when that comparison is not exact; (B) the run's multiplet model
/// against that component model by rung M1 ([`crate::mu_ladder::order_l::admit_multiplet_by_m1`], as
/// `order_l::admit_written` does today), or a component run's model is the component model itself. Takes the module's
/// lock once, checks the token's binding and installs its fields, then runs
/// [`admit_run_model_locked`].
///
/// # Errors
///
/// `DirectAdmissionBeyondOrderThree` at `c > REVIEWED_COMPOSITION_ORDER` (3), first; `AdmittedLowerMismatch`;
/// `SymbolicModelAdmissionOwed`; `PublicationManifestMismatch`; `WriterCertificatesOwed` (real runs, until the emitters
/// exist); `ExactComparisonUnavailable`; `ModelAdmission` (the comparisons' failures and the writer's refusals); the
/// composition's.
pub fn admit_run_model(
    model: &Model,
    admitted: &AdmittedLower,
    c: u32,
    run_model_text: &str,
    component_model_text: &str,
    publication: &BoundPublication,
) -> Res<RunModelAdmission> {
    beyond_reviewed_order(c, "M13")?;
    let _serial = super::serial();
    admitted.bound_to(model, c, "M13")?;
    admitted.install_fields();
    admit_run_model_locked(model, admitted, c, run_model_text, component_model_text, Some(publication), None)
}

/// [`admit_run_model`] under the caller's lock, binding check and fields: the step holds them and keeps its FULL
/// producer fields (the ones step 4b declared), never a token's narrower list.
pub(crate) fn admit_run_model_locked(
    model: &Model,
    admitted: &AdmittedLower,
    c: u32,
    run_model_text: &str,
    component_model_text: &str,
    publication: Option<&BoundPublication>,
    binding: Option<&crate::mu_ladder::binding::VerifiedBinding>,
) -> Res<RunModelAdmission> {
    beyond_reviewed_order(c, "M13")?;
    // A symbolic model is admitted by M13-ng against the step's own composition, which needs the step's binding;
    // without it (the public entry) the arm stays owed
    let symbolic = is_symbolic(model);
    if symbolic && binding.is_none() {
        return Err(symbolic_owed(E::SymbolicModelAdmissionOwed, "M13-ng without the step's binding"));
    }
    // `None` only under `--provisional-direct` (the step's `provisional`): the publication is not bound or verified
    // and the writer's certificates are not asked for; the step names both in its ONE `documented_limits` array. The
    // physics (the composition, (A) and (B), M13-ng) is unchanged.
    let published = match publication {
        Some(p) => {
            let v = verify_publication(model, p, c, run_model_text, component_model_text)?;
            writer_certificates("M13")?;
            Some(v)
        }
        None => None,
    };
    let publication_report = match (publication, &published) {
        (Some(p), Some(v)) => json!({
            "manifest_sha256": p.sha256(),
            "composition": v.manifest["composition"],
            "lower": v.manifest["lower"],
            "models": v.manifest["models"],
        }),
        _ => Value::Null,
    };
    let t0 = std::time::Instant::now();
    let composed = composition_locked(model, admitted, c)?;
    let composition_prunes = composed.prunes().report();
    let sub = composed.into_store();
    let sub_sha256 = sha256_hex(
        sub.to_json()
            .map_err(|x| layer("M13: the composition's text", x))?
            .as_bytes(),
    );
    if let (true, Some(binding)) = (symbolic, binding) {
        let adm = crate::m13_ng::admit_composed(model, run_model_text, &sub, binding, c)
            .map_err(|r| E::ModelAdmission(format!("M13-ng [{}]: {}", r.name, r.detail)))?;
        let report = json!({
            "rule": DIRECT_M13_RULE,
            "m13_ng": {
                "model_sha256": adm.model_sha256(), "store_sha256": adm.store_sha256(), "port_model": adm.port_model(),
                "operators": adm.operators(), "expected_groups": adm.expected_groups(),
                "written_groups": adm.written_groups(), "statement": adm.statement(),
            },
            "composition": {"regenerated_sha256": sub_sha256,
                "published_sha256": published.as_ref().map(|v| v.composition_sha256.clone())},
            "composition_prunes": composition_prunes,
            "run_model_sha256": sha256_hex(run_model_text.as_bytes()),
            "publication": publication_report,
            "not_done": "the component writing, (A) and (B): the component expansion is exact for one numeric generation only",
            "seconds": {"total": t0.elapsed().as_secs_f64()},
        });
        return Ok(RunModelAdmission { report, equivalence: None });
    }
    let opts = publishing_options(model).map_err(|x| E::ModelAdmission(format!("(A): {x}")))?;
    let text = crate::writer::insertion_model(model, &sub, &opts)
        .map_err(|x| E::ModelAdmission(format!("(A): writer: {x}")))?
        .json_text();
    let written_seconds = t0.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let equivalence = exact_comparison(&text, component_model_text)?;
    let a_seconds = t.elapsed().as_secs_f64();
    let t = std::time::Instant::now();
    let run: Value = serde_json::from_str(run_model_text)
        .map_err(|x| E::ModelAdmission(format!("the run's model is not JSON: {x}")))?;
    let b = if crate::index_model::model_fingerprint(&run).is_some() {
        let mj: Value = serde_json::from_str(component_model_text)
            .map_err(|x| E::ModelAdmission(format!("the run's component model is not JSON: {x}")))?;
        crate::mu_ladder::order_l::admit_multiplet_by_m1(model, &run, &mj).map_err(E::ModelAdmission)?
    } else if run_model_text == component_model_text {
        json!("the run's model is the component model itself (same bytes)")
    } else {
        return Err(E::ModelAdmission(
            "ForeignModel (B): a component run's model must be the component model given (refused)".into(),
        ));
    };
    let report = json!({
        "rule": DIRECT_M13_RULE,
        "written_component_sha256": sha256_hex(text.as_bytes()),
        "written_with": written_with(&opts),
        "composition_prunes": composition_prunes,
        "component_model_sha256": sha256_hex(component_model_text.as_bytes()),
        "run_model_sha256": sha256_hex(run_model_text.as_bytes()),
        "A": equivalence.to_json(),
        "B": b,
        "publication": publication_report,
        "writer_decisions": {
            "published": published.as_ref().map(|v| json!({"composition_sha256": v.composition_sha256, "by_layout": v.writer_decisions})),
            "regenerated": {"composition_sha256": sub_sha256, "layout": "component"},
        },
        "seconds": {"written": written_seconds, "A": a_seconds, "B": t.elapsed().as_secs_f64(), "total": t0.elapsed().as_secs_f64()},
    });
    Ok(RunModelAdmission { report, equivalence: Some(equivalence) })
}
