//! The order step of the loop as ONE library call for the driver
//! ([`order_step`]): from paths and values (the model, the store of the
//! orders below, the directories of the engine's record sets, the loop's own
//! insertion model of the order, the run's plan (its recorded generator) and
//! this build's generator commit, the bases of the context, the class selection per ghost number, the
//! target) to a typed report ([`OrderStepReport`]) the driver stores and
//! compares, or a refusal by name ([`OrderStepRefusal`]).
//!
//! No environment variable is read here: every input is an argument.
//!
//! The step runs the last order `L = T` (the closing of the order on the
//! classes taken, [`super::partial_closing`]):
//!
//! 1. the hand-over, fail closed: the lower store admitted
//!    ([`super::admit_lower_store`]), the records' model admitted against the
//!    loop's own ([`EngineSets::admission`]);
//! 2. the completeness of every class of the sets against the NATIVE generator,
//!    in process, from the records' own model, after the generator identity
//!    against the run's plan ([`EngineSets::check_completeness`],
//!    [`crate::native_enumeration`]; an empty tuple with its proof re-run,
//!    [`crate::empty_groups`]);
//! 3. the classes: a NAMED subset ([`ClassSelection::Subset`], each class a
//!    class of the model's enumeration of its ghost number and in the sets),
//!    or the whole enumeration ([`ClassSelection::Enumeration`]: every class
//!    in the sets, else refused with the classes it lacks);
//! 4. the fits ([`super::fit_order`]) with the bound from the key text
//!    ([`forest_key_text_bound`]), whose counts by bound are reported;
//! 5. the `b_d` couplings ([`super::bd_couplings`]) and the ghost-number-0
//!    classes coupled to a ghost-number-1 class taken that are proven zero
//!    from the vertex rules of the records' model ([`proven_zero_claims`]; the
//!    closing re-runs each on the loop's own model);
//! 6. the closing ([`super::partial_closing`]) and the rank of the order's
//!    restoring solve on the ghost-number-1 classes taken
//!    ([`crate::st_solve::restoring_rank_on_classes`]).
//!
//! An order below the target is refused by name: its step is
//! `super::loop_order_step_solving` (crate-private) (not provided as one call).

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt,
    path::{Path, PathBuf},
};

use sha2::{Digest, Sha256};

use super::{
    LocalMatch, MissingInput, PartialClosing, bd_couplings, d24_default_rule, fit_order,
    partial_closing, recheck_proven_zeros,
};
use crate::{
    engine_sets::{EngineSets, read_engine_sets},
    functional::LocalFunctional,
    laurent_data::LaurentData,
    matching::{Basis, Element, OrderContext},
    native_enumeration::{GeneratorIdentity, NativeCompleteness, NativeContext, RunGenerator},
    orders::{ClassSelection, FitOptions, KeyTextData, TermBound, needed_dimension},
    remainders::ClassKey,
    spec::Model,
    store::OrderStore,
    tree_side::forest_key_text_bound,
};

/// The bases of the order's context: `Q` (counterterm), `N` (breaking) and
/// the singular basis (continued elements, then the evanescent ones), each a
/// JSON file (`.gz` read decompressed) in the export format of
/// `tests/fixtures/bases` (`elements`: `name`, `classes`, `degree` (`-1`:
/// mixed), `density`; the singular file: `continued_elements` (empty: the
/// continuation of `Q`) and `evanescent`).
#[derive(Clone, Debug)]
pub struct BasesPaths {
    /// `Q`.
    pub counterterm: PathBuf,
    /// `N`.
    pub breaking: PathBuf,
    /// The singular basis.
    pub singular: PathBuf,
}

impl BasesPaths {
    /// The three files of a model under a bases directory, in the layout `feynkit-bases write` and
    /// `bases::native::OrderBases::write` produce: `bases/<model>_counterterm_Q.json.gz`,
    /// `bases/<model>_breaking_N.json.gz`, `bases_rows/singular<multiplicity>.json.gz` (the multiplicity as the model
    /// declares it: `singular1` for `sm_one_family`, exactly the three names the step read before; `singularN_g` for
    /// `sm_ng`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{order_loop::BasesPaths, spec::Model};
    ///
    /// let p = BasesPaths::under(std::path::Path::new("d"), &Model::builtin("sm_one_family")?);
    /// assert_eq!(p.counterterm, std::path::Path::new("d/bases/sm_one_family_counterterm_Q.json.gz"));
    /// assert_eq!(p.breaking, std::path::Path::new("d/bases/sm_one_family_breaking_N.json.gz"));
    /// assert_eq!(p.singular, std::path::Path::new("d/bases_rows/singular1.json.gz"));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    #[must_use]
    pub fn under(dir: &Path, model: &Model) -> Self {
        let name = model.name();
        Self {
            counterterm: dir.join(format!("bases/{name}_counterterm_Q.json.gz")),
            breaking: dir.join(format!("bases/{name}_breaking_N.json.gz")),
            singular: dir.join(format!("bases_rows/singular{}.json.gz", model.spec().generations)),
        }
    }
}

/// The refusal name of [`check_bases_sampling`].
pub const BASES_SAMPLING: &str = "BasesSampling";

/// The admission of the bases of a SYMBOLIC port model against the step's sampling: the bases directory's
/// `manifest.json` (written by `feynkit-bases write --order L`) must name the step's port model and loop order,
/// record the step's sampling size (`sampling`: `minimum`, `margin`, `size`, `loop_order` equal to `step`'s), and
/// name each of the three files the step reads (`bases`, by their path under `dir`) with the sha256 of its bytes.
/// Returns the facts compared (for the step's header).
///
/// # Errors
///
/// `BasesSampling: ...` naming what differs or is missing (no manifest, another model, order, sampling size or
/// margin, a file not named or with another digest).
pub fn check_bases_sampling(
    dir: &Path,
    bases: &BasesPaths,
    model_name: &str,
    order: u32,
    step: &serde_json::Value,
) -> std::result::Result<serde_json::Value, String> {
    let bad = |d: String| format!("{BASES_SAMPLING}: {d} (refused)");
    let mpath = dir.join("manifest.json");
    let text = std::fs::read_to_string(&mpath).map_err(|e| bad(format!("{}: {e}", mpath.display())))?;
    let m: serde_json::Value =
        serde_json::from_str(&text).map_err(|e| bad(format!("{}: {e}", mpath.display())))?;
    if m["port_model"].as_str() != Some(model_name) {
        return Err(bad(format!("the bases are of port model {}, the step's is {model_name}", m["port_model"])));
    }
    if m["order"].as_u64() != Some(u64::from(order)) {
        return Err(bad(format!("the bases are of loop order {}, the step's is {order}", m["order"])));
    }
    for k in ["loop_order", "minimum", "margin", "size"] {
        if m["sampling"][k].is_null() || m["sampling"][k] != step[k] {
            return Err(bad(format!(
                "the bases were generated with sampling {k} = {}, the step samples with {k} = {}",
                m["sampling"][k], step[k]
            )));
        }
    }
    let files = m["files"].as_array().ok_or_else(|| bad("the manifest names no files".into()))?;
    let mut digests = serde_json::Map::new();
    for (role, path) in [("counterterm", &bases.counterterm), ("breaking", &bases.breaking), ("singular", &bases.singular)] {
        let rel = path.strip_prefix(dir).map_err(|_| bad(format!("{} is not under {}", path.display(), dir.display())))?;
        let rel = rel.to_str().ok_or_else(|| bad(format!("{} is not UTF-8", rel.display())))?;
        let named = files
            .iter()
            .find(|f| f["path"].as_str() == Some(rel))
            .ok_or_else(|| bad(format!("the manifest does not name {rel}")))?;
        let bytes = std::fs::read(path).map_err(|e| bad(format!("{}: {e}", path.display())))?;
        let sha = format!("{:x}", Sha256::digest(&bytes));
        if named["sha256"].as_str() != Some(sha.as_str()) {
            return Err(bad(format!("{rel} has sha256 {sha}; the manifest names {}", named["sha256"])));
        }
        digests.insert(role.to_owned(), serde_json::Value::String(sha));
    }
    Ok(serde_json::json!({
        "manifest_sha256": format!("{:x}", Sha256::digest(text.as_bytes())),
        "sampling": m["sampling"].clone(), "files": digests,
        "compared": "port_model, order, sampling loop_order/minimum/margin/size, the three files' sha256",
    }))
}

/// The digests of the basis files a step DECODED ([`read_context_digested`]: the sha256 of the very bytes it parsed, by
/// role) against those its admission read and found in the manifest ([`check_bases_sampling`]'s record, `files`): the
/// same three roles, each digest equal (a file replaced between the two reads is refused).
///
/// # Errors
///
/// `BasesSampling: ...` naming the role and both digests.
pub fn bind_bases_digests(
    record: &serde_json::Value,
    decoded: &std::collections::BTreeMap<String, String>,
) -> std::result::Result<(), String> {
    let bad = |d: String| format!("{BASES_SAMPLING}: {d} (refused)");
    let files = record["files"].as_object().ok_or_else(|| bad("the admission's record names no files".into()))?;
    let roles = ["counterterm", "breaking", "singular"];
    if files.len() != roles.len() || decoded.len() != roles.len() {
        return Err(bad(format!(
            "the admission read {:?} and the step decoded {:?}; both are the three files {roles:?}",
            files.keys().collect::<Vec<_>>(),
            decoded.keys().collect::<Vec<_>>()
        )));
    }
    for role in roles {
        let named = files.get(role).and_then(serde_json::Value::as_str);
        let read = decoded.get(role).map(String::as_str);
        if named.is_none() || named != read {
            return Err(bad(format!(
                "the step decoded the {role} basis with sha256 {read:?}; its manifest and admission name {named:?}"
            )));
        }
    }
    Ok(())
}

/// The inputs of one order step ([`order_step`]), as paths and values.
#[derive(Clone, Debug)]
pub struct OrderStepInputs<'m> {
    /// The model.
    pub model: &'m Model,
    /// The order `L` (the step runs `L = T` only).
    pub order: u32,
    /// The target `T`.
    pub target: u32,
    /// The store the loop wrote at order `L - 1` (JSON; `.gz` read decompressed).
    pub lower_store: PathBuf,
    /// The directories of the engine's record sets of order `L`.
    pub sets_dirs: Vec<PathBuf>,
    /// The loop's own insertion model of order `L` (the file the driver
    /// recorded with its sha256; `.gz` read decompressed).
    pub own_model: PathBuf,
    /// The run's plan (`gamma5-twoloop-plan/N`): the generator the run recorded
    /// (its tool commit, selection and model), compared with this build's
    /// before any set ([`crate::native_enumeration::check_generator`]).
    pub plan: PathBuf,
    /// The commit this port was built from (its generator's identity, stated
    /// by the caller as the plan states its tool commit).
    pub generator_commit: String,
    /// The bases of the context.
    pub bases: BasesPaths,
    /// The classes per ghost number (0, 1).
    pub selection: [ClassSelection; 2],
}

/// Where an order step refused.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum RefusalStage {
    /// An input could not be read (a missing or unreadable file, a format).
    Inputs,
    /// The lower store or the records' model is not admitted.
    HandOver,
    /// A class of the sets is not complete against its enumeration.
    Completeness,
    /// The class selection is not a named subset of the enumeration, nor the
    /// enumeration, or a class taken has no data.
    Selection,
    /// The fits refused (bound from the key text, an undecided key).
    Fits,
    /// The closing refused (a failed identity, an unproven zero claim).
    Closing,
    /// The step is not provided for these inputs (an order below the target).
    NotProvided,
}

impl RefusalStage {
    /// The stage's name.
    pub fn name(self) -> &'static str {
        match self {
            RefusalStage::Inputs => "inputs",
            RefusalStage::HandOver => "hand-over",
            RefusalStage::Completeness => "completeness",
            RefusalStage::Selection => "selection",
            RefusalStage::Fits => "fits",
            RefusalStage::Closing => "closing",
            RefusalStage::NotProvided => "not provided",
        }
    }
}

/// A refusal of the order step, by name: the stage, the input it concerns,
/// and the reason.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrderStepRefusal {
    /// The stage.
    pub stage: RefusalStage,
    /// The input by name (`zero_proofs`, `selection[0]`, `sets_dirs`, ...).
    pub input: String,
    /// The reason.
    pub reason: String,
}

impl fmt::Display for OrderStepRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "order step refused at the {} (input {}): {}",
            self.stage.name(),
            self.input,
            self.reason
        )
    }
}

impl std::error::Error for OrderStepRefusal {}

impl OrderStepRefusal {
    /// The refusal as JSON.
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({"stage": self.stage.name(), "input": self.input, "reason": self.reason})
    }
}

fn refuse(stage: RefusalStage, input: &str, reason: impl fmt::Display) -> OrderStepRefusal {
    OrderStepRefusal {
        stage,
        input: input.to_owned(),
        reason: reason.to_string(),
    }
}

type Step<T> = std::result::Result<T, OrderStepRefusal>;

/// Classes (field names per class).
type Classes = Vec<Vec<String>>;

/// A file as text (`.gz` decompressed); the input's name in the refusal.
///
/// # Errors
///
/// A missing or unreadable file, a broken gzip, a text that is not UTF-8.
pub fn read_input_text(path: &Path, input: &str) -> Step<String> {
    let raw = std::fs::read(path).map_err(|e| {
        refuse(
            RefusalStage::Inputs,
            input,
            format!("{}: {e}", path.display()),
        )
    })?;
    decode_input_text(path, raw, input)
}

/// [`read_input_text`] on bytes already read (`path` names the file: a `.gz` is decompressed).
///
/// # Errors
///
/// A broken gzip, a text that is not UTF-8.
fn decode_input_text(path: &Path, raw: Vec<u8>, input: &str) -> Step<String> {
    if path.extension().is_some_and(|e| e == "gz") {
        let mut t = String::new();
        std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut t)
            .map_err(|e| {
                refuse(
                    RefusalStage::Inputs,
                    input,
                    format!("{}: {e}", path.display()),
                )
            })?;
        Ok(t)
    } else {
        String::from_utf8(raw).map_err(|e| {
            refuse(
                RefusalStage::Inputs,
                input,
                format!("{}: {e}", path.display()),
            )
        })
    }
}

fn sha256_hex(text: &str) -> String {
    Sha256::digest(text.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

// ---------------------------------------------------------------- the bases

fn classes_of(v: &serde_json::Value, what: &str) -> std::result::Result<Vec<Vec<String>>, String> {
    v.as_array()
        .ok_or_else(|| format!("{what}: classes not a list"))?
        .iter()
        .map(|c| {
            c.as_array()
                .ok_or_else(|| format!("{what}: a class not a list"))?
                .iter()
                .map(|n| {
                    n.as_str()
                        .map(str::to_owned)
                        .ok_or_else(|| format!("{what}: a field name not a string"))
                })
                .collect()
        })
        .collect()
}

/// One exported element (`name`, `classes`, `degree` (`-1`: mixed), `density`,
/// and `flavour`: the print form of its flavour structure, [`element_flavour`]).
///
/// # Errors
///
/// A missing field, a density the model's fields do not parse, a flavour
/// structure [`element_flavour`] refuses.
pub fn basis_element(
    model: &Model,
    e: &serde_json::Value,
    evanescent: bool,
) -> std::result::Result<Element, String> {
    let name = e["name"].as_str().ok_or("an element without its name")?;
    let degree = e["degree"]
        .as_i64()
        .ok_or_else(|| format!("{name}: no degree"))?;
    let classes = classes_of(&e["classes"], name)?;
    let lead = match e.get("class") {
        Some(c) => classes_of(&serde_json::Value::Array(vec![c.clone()]), name)?.remove(0),
        None => classes
            .first()
            .cloned()
            .ok_or_else(|| format!("{name}: no class"))?,
    };
    let flavour = element_flavour(model, e, name, &lead)?;
    let functional = LocalFunctional::from_oracle(
        model.fields(),
        e["density"]
            .as_str()
            .ok_or_else(|| format!("{name}: no density"))?,
    )
    .map_err(|x| format!("{name}: {x}"))?;
    if model.is_symbolic()
        && let Some(st) = &flavour
    {
        label_agrees_with_density(model, name, st, &functional)?;
    }
    Ok(Element {
        name: name.to_owned(),
        functional,
        classes,
        degree: usize::try_from(degree).ok(),
        evanescent,
        flavour,
    })
}

/// The `flavour` label of an imported row of a model with a symbolic
/// multiplicity against the row's own density: every canonical flavour factor
/// of the density ([`crate::matching::density_flavour`]) is the label or its
/// hermitian conjugate, without a power of a dimension symbol, and the label
/// (or its conjugate) occurs. The `N_g` bound of the fit is the density's
/// ([`crate::matching::OrderContext::element_support`]); this check refuses a
/// label that would misstate it.
///
/// # Errors
///
/// `FlavourLabelMismatch` naming the row, the label and the density's factors;
/// the refusals of the flavour split.
pub fn label_agrees_with_density(
    model: &Model,
    name: &str,
    label: &crate::flavour::Structure,
    functional: &LocalFunctional,
) -> std::result::Result<(), String> {
    use crate::flavour_words::FlavourFactor;
    let found = crate::matching::density_flavour(model, functional).map_err(|x| {
        format!("FlavourLabelMismatch: {name}: the density's flavour split is refused: {x}")
    })?;
    let canonical = |st: crate::flavour::Structure| {
        FlavourFactor {
            powers: Default::default(),
            structure: st,
        }
        .canonical()
        .map_err(|x| format!("FlavourStructureType: {name}: {x}"))
    };
    let allowed = [canonical(label.clone())?, canonical(label.conjugate())?];
    let agrees = !found.is_empty()
        && found.iter().all(|f| allowed.contains(f))
        && found.iter().any(|f| allowed.contains(f));
    if !agrees {
        return Err(format!(
            "FlavourLabelMismatch: {name}: the flavour label {label} disagrees with the flavour factors of its own density {:?} (refused; the N_g bound is the density's)",
            found.iter().map(ToString::to_string).collect::<Vec<_>>()
        ));
    }
    Ok(())
}

/// The flavour structure of an exported element: its `flavour` field, the
/// print form of the word ([`crate::flavour::Structure`]'s, read by the one
/// parser of the crate, [`crate::flavour_words::FlavourFactor::parse`]; `1` the
/// trivial structure), on the start and end legs of its class `lead`. Absent
/// or `null`: no structure (the oracle's exports name it in the suffix of the
/// name only), refused for a model with a SYMBOLIC multiplicity, whose every
/// element carries its word.
///
/// # Errors
///
/// Refused by name: an absent structure of a symbolic model
/// (`FlavourStructureMissing`), a structure on a model without flavour
/// matrices, a text that is not the canonical print of a structure, a power
/// of a dimension symbol (a basis element carries none), an unknown letter, a
/// chain on labels the class does not have or of the wrong type, a trace that
/// does not close (`FlavourStructureType`).
pub fn element_flavour(
    model: &Model,
    e: &serde_json::Value,
    name: &str,
    lead: &[String],
) -> std::result::Result<Option<crate::flavour::Structure>, String> {
    let text = match e.get("flavour") {
        None | Some(serde_json::Value::Null) => {
            if model.is_symbolic() {
                return Err(format!(
                    "FlavourStructureMissing: {name}: an element of {} (a symbolic multiplicity) without its flavour structure (refused)",
                    model.name()
                ));
            }
            return Ok(None);
        }
        Some(serde_json::Value::String(t)) => t,
        Some(_) => return Err(format!("{name}: the flavour structure is not a string")),
    };
    let algebra = crate::flavour::FlavourAlgebra::new(model);
    if !algebra.active() {
        return Err(format!(
            "FlavourStructureType: {name}: the flavour structure {text:?} on {}, a model without flavour matrices (refused)",
            model.name()
        ));
    }
    let f = crate::flavour_words::FlavourFactor::parse(text)
        .map_err(|x| format!("FlavourStructureType: {name}: {x}"))?;
    if !f.powers.is_empty() {
        return Err(format!(
            "FlavourStructureType: {name}: the flavour structure {text:?} holds a power of a dimension symbol, which a basis element never carries (refused)"
        ));
    }
    let st = f.structure;
    let known: BTreeSet<String> = algebra.matrices().into_iter().map(|m| m.0).collect();
    if let Some(l) = st
        .chains
        .iter()
        .flat_map(|c| c.1.iter())
        .chain(st.traces.iter().flatten())
        .find(|l| !known.contains(&l.name))
    {
        return Err(format!(
            "FlavourStructureType: {name}: the letter {} of {text:?} is no flavour matrix of {} (refused)",
            l.name,
            model.name()
        ));
    }
    let (starts, ends) = crate::flavour::class_multiplets(model, lead);
    for (i, w, j) in &st.chains {
        if *i >= starts.len() || *j >= ends.len() || !algebra.valid(w, &starts[*i], &ends[*j]) {
            return Err(format!(
                "FlavourStructureType: {name}: the chain [{}]_({i},{j}) of {text:?} does not type on the class {} (refused)",
                w.iter()
                    .map(|l| format!("{}{}", l.name, if l.dagger { "^dag" } else { "" }))
                    .collect::<Vec<_>>()
                    .join(" "),
                lead.join(" ")
            ));
        }
    }
    if st.chains.len() != starts.len() || starts.len() != ends.len() {
        return Err(format!(
            "FlavourStructureType: {name}: {text:?} has {} chains on a class with {} start and {} end legs (refused)",
            st.chains.len(),
            starts.len(),
            ends.len()
        ));
    }
    for t in &st.traces {
        let closes = t
            .first()
            .is_some_and(|l| algebra.valid(t, &algebra.source(l), &algebra.source(l)));
        if !closes {
            return Err(format!(
                "FlavourStructureType: {name}: a trace of {text:?} does not close (refused)"
            ));
        }
    }
    Ok(Some(st))
}

/// An exported basis (`elements`).
///
/// # Errors
///
/// [`basis_element`]; repeated names.
pub fn basis_from_json(
    model: &Model,
    doc: &serde_json::Value,
) -> std::result::Result<Basis, String> {
    let els = doc["elements"]
        .as_array()
        .ok_or("a basis without its elements")?
        .iter()
        .map(|e| basis_element(model, e, false))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    Basis::new(els).map_err(|e| e.to_string())
}

/// The exported singular basis: the continued elements (exported, or the
/// continuation of `q` when the export lists none), then the evanescent ones.
///
/// # Errors
///
/// [`basis_element`]; an element of `q` without a continuation; repeated names.
pub fn singular_basis_from_json(
    model: &Model,
    doc: &serde_json::Value,
    q: &Basis,
) -> std::result::Result<Basis, String> {
    let cont = doc["continued_elements"]
        .as_array()
        .ok_or("a singular basis without continued_elements")?;
    let mut elements: Vec<Element> = if cont.is_empty() {
        q.elements
            .iter()
            .map(|e| {
                let be = crate::bases::BasisElement {
                    name: e.name.clone(),
                    functional: e.functional.clone(),
                    leg_class: e.classes[0].clone(),
                    classes: e.classes.clone(),
                    degree: e.degree.unwrap_or(usize::MAX),
                    kind: "continued".into(),
                    origin: e.name.clone(),
                    flavour: e.flavour.clone(),
                };
                let c = crate::bases::continuation(model, &be)
                    .map_err(|x| format!("{}: continuation: {x}", e.name))?;
                Ok(Element {
                    functional: c.functional,
                    ..e.clone()
                })
            })
            .collect::<std::result::Result<_, String>>()?
    } else {
        cont.iter()
            .map(|e| basis_element(model, e, false))
            .collect::<std::result::Result<_, _>>()?
    };
    for e in doc["evanescent"]
        .as_array()
        .ok_or("a singular basis without evanescent")?
    {
        elements.push(basis_element(model, e, true)?);
    }
    Basis::new(elements).map_err(|e| e.to_string())
}

/// The context of order `l` from the bases' files.
///
/// # Errors
///
/// A file that does not read, a basis that does not parse, the context's refusal.
pub fn read_context<'m>(model: &'m Model, l: u32, bases: &BasesPaths) -> Step<OrderContext<'m>> {
    read_context_digested(model, l, bases).map(|(ctx, _)| ctx)
}

/// [`read_context`], and the sha256 of each basis file computed on the very bytes that feed its decoder (the
/// compressed bytes of a `.gz`): `counterterm`, `breaking`, `singular` (a step report states them).
///
/// # Errors
///
/// As [`read_context`].
pub fn read_context_digested<'m>(
    model: &'m Model,
    l: u32,
    bases: &BasesPaths,
) -> Step<(OrderContext<'m>, std::collections::BTreeMap<String, String>)> {
    let mut digests = std::collections::BTreeMap::new();
    let mut doc = |p: &Path, input: &str, key: &str| -> Step<serde_json::Value> {
        let raw = std::fs::read(p)
            .map_err(|e| refuse(RefusalStage::Inputs, input, format!("{}: {e}", p.display())))?;
        digests.insert(key.to_owned(), crate::group_graphs::sha256_hex(&raw));
        serde_json::from_str(&decode_input_text(p, raw, input)?)
            .map_err(|e| refuse(RefusalStage::Inputs, input, format!("{}: {e}", p.display())))
    };
    let q = basis_from_json(
        model,
        &doc(&bases.counterterm, "bases.counterterm", "counterterm")?,
    )
    .map_err(|e| refuse(RefusalStage::Inputs, "bases.counterterm", e))?;
    let n = basis_from_json(model, &doc(&bases.breaking, "bases.breaking", "breaking")?)
        .map_err(|e| refuse(RefusalStage::Inputs, "bases.breaking", e))?;
    let s = singular_basis_from_json(
        model,
        &doc(&bases.singular, "bases.singular", "singular")?,
        &q,
    )
    .map_err(|e| refuse(RefusalStage::Inputs, "bases.singular", e))?;
    let ctx = OrderContext::new(model, l, q, Some(n), Some(s))
        .map_err(|e| refuse(RefusalStage::Inputs, "bases", e))?;
    Ok((ctx, digests))
}

// ---------------------------------------------------------- the zero claims

/// The ghost-number-0 classes in `candidates` (sorted field names) proven
/// zero from the vertex rules of `model_json` (its `vertex_rules` and the
/// field of every particle from its reverse map): a class is claimed zero when
/// one of its leg fields (in the class's order) occurs only in vertex rules of
/// fewer than three legs (no 1PI loop graph at any loop count). The texts are
/// claims: [`super::partial_closing`] re-runs each on the loop's own model
/// ([`recheck_proven_zeros`]).
///
/// # Errors
///
/// A model that is not JSON or has no vertex rules.
pub fn proven_zero_claims(
    model_json: &str,
    candidates: &BTreeSet<Vec<String>>,
) -> std::result::Result<BTreeMap<Vec<String>, String>, String> {
    let doc: serde_json::Value =
        serde_json::from_str(model_json).map_err(|e| format!("the records' model: {e}"))?;
    let sha = sha256_hex(model_json);
    let rmap = &doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"];
    let field_of = |p: &str| rmap[p]["field"].as_str().unwrap_or(p).to_owned();
    let rules: Vec<Vec<String>> = doc["vertex_rules"]
        .as_array()
        .ok_or("the records' model has no vertex rules")?
        .iter()
        .map(|v| {
            v["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|p| field_of(p.as_str().unwrap_or_default()))
                .collect()
        })
        .collect();
    let mut out = BTreeMap::new();
    for k0 in candidates {
        for f in k0 {
            let in_vertices: Vec<usize> = rules
                .iter()
                .filter(|ps| ps.contains(f))
                .map(Vec::len)
                .collect();
            if in_vertices.iter().all(|n| *n < 3) {
                out.insert(
                    k0.clone(),
                    format!(
                        "the leg field {f} occurs only in vertex rules of {in_vertices:?} legs of the insertion model (sha256 {}): no 1PI loop graph",
                        &sha[..16]
                    ),
                );
                break;
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------- the step

/// The hand-over of the order: the admissions of the lower store and of the
/// records' model.
#[derive(Clone, Debug)]
pub struct HandOver {
    /// sha256 of the lower store's text.
    pub lower_store_sha256: String,
    /// The records' model's sha256.
    pub records_model_sha256: String,
    /// The loop's own model's sha256.
    pub own_model_sha256: String,
    /// The number of records in the sets.
    pub records: usize,
    /// The records' model's admission ([`crate::model_equivalence::ModelAdmission::to_json`]).
    pub records_model_admission: serde_json::Value,
}

/// The order's inputs read and admitted: the context, the store, the sets
/// (completeness checked), the loop's own model. Built once
/// ([`load_order_step`]) and stepped on several selections
/// ([`order_step_on`]).
pub struct LoadedOrder<'m> {
    /// The model.
    pub model: &'m Model,
    /// The order.
    pub order: u32,
    /// The target.
    pub target: u32,
    /// The context of the order.
    pub ctx: OrderContext<'m>,
    /// The store of the orders below (admitted).
    pub store: OrderStore,
    /// The record sets (admitted, completeness checked).
    pub sets: EngineSets,
    /// The loop's own insertion model (text).
    pub own_model_json: String,
    /// The hand-over.
    pub hand_over: HandOver,
    /// The completeness records of every class of the sets.
    pub completeness: Vec<NativeCompleteness>,
    /// The classes of the run's plan without records whose zero is shown here, each with its explicit
    /// record "computed zero" and the reason ([`crate::native_enumeration::computed_zero_classes`]).
    pub computed_zero: Vec<serde_json::Value>,
    /// The classes of the run's plan without records and without a graph whose zero is NOT shown
    /// (refused wherever they are taken), with the reason.
    pub zero_undecided: Vec<String>,
    /// The `b_d` couplings (ghost-1 class -> ghost-0 classes), sorted names:
    /// computed once, at the first selection ([`LoadedOrder::couplings`]).
    couplings: std::sync::OnceLock<std::result::Result<(Couplings, f64), String>>,
    /// Seconds per stage (reading).
    pub seconds: BTreeMap<String, f64>,
}

/// The `b_d` couplings: ghost-1 class -> the ghost-0 classes (sorted names).
pub type Couplings = BTreeMap<Vec<String>, BTreeSet<Vec<String>>>;

impl LoadedOrder<'_> {
    /// The `b_d` couplings ([`bd_couplings`]), computed at the first call.
    ///
    /// # Errors
    ///
    /// [`bd_couplings`]'s refusal (at the stage `inputs`, input `bases`).
    pub fn couplings(&self) -> Step<&Couplings> {
        match self.couplings.get_or_init(|| {
            let t = std::time::Instant::now();
            bd_couplings(&self.ctx)
                .map(|c| (c, t.elapsed().as_secs_f64()))
                .map_err(|e| e.to_string())
        }) {
            Ok((c, _)) => Ok(c),
            Err(e) => Err(refuse(RefusalStage::Inputs, "bases", e)),
        }
    }

    fn couplings_seconds(&self) -> f64 {
        match self.couplings.get() {
            Some(Ok((_, s))) => *s,
            _ => 0.0,
        }
    }
}

/// The fits and the claims of one selection of a [`LoadedOrder`].
pub struct FittedOrder {
    /// The classes taken per ghost number (the run's field order).
    pub classes: [Vec<Vec<String>>; 2],
    /// The selections the fits were made with (the run's field order).
    pub selection: [ClassSelection; 2],
    /// The fits per ghost number.
    pub fits: [BTreeMap<ClassKey, LocalMatch>; 2],
    /// The keys of the classes taken counted by their key-text bound.
    pub keys_by_bound: BTreeMap<TermBound, usize>,
    /// The ghost-number-0 classes claimed proven zero (sorted names -> claim).
    pub proven_zero: BTreeMap<Vec<String>, String>,
    /// Seconds of the fits.
    pub fit_seconds: f64,
    /// The C9 admissions the fits made (records flagged `auxiliary_mass`,
    /// one admission record each, condition (4)).
    pub c9_admissions: Vec<crate::forest_keys::C9Admission>,
    /// The classes of the model's enumeration the selection omits, with the
    /// reason recorded for each, per ghost number ([`check_selection`]).
    pub omitted: Omitted,
}

/// One check of the order and its outcome.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CheckOutcome {
    /// The check by name.
    pub check: String,
    /// `closed`, or `not run: inputs missing`.
    pub outcome: String,
    /// The missing inputs (`class [object]`), empty when closed.
    pub missing: Vec<String>,
}

/// The keys counted by one key-text bound and the dimensions a decision needs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KeyBoundCount {
    /// The bound.
    pub bound: TermBound,
    /// The keys.
    pub keys: usize,
    /// The largest dimension a zero decision needs (from `D = 4`, 6, 8).
    pub zero_decision_needs_d: usize,
    /// The largest dimension a fit needs (fit dimensions 6, 8).
    pub fit_needs_d: usize,
}

/// The restoring solve's rank on the ghost-number-1 classes taken.
#[derive(Clone, Debug)]
pub struct RestoringRankSummary {
    /// The normalisation rule.
    pub normalisation: String,
    /// The report (JSON: unknowns, ranks, per class, unfixed unknowns).
    pub json: serde_json::Value,
    /// The unknowns the classes taken leave free, with the classes that fix
    /// them (TSV).
    pub needs_tsv: String,
    /// Rank with every ghost-number-1 class.
    pub rank_all: usize,
    /// The unknowns.
    pub unknowns: usize,
}

/// The report of one order step: what the driver stores and compares.
#[derive(Clone, Debug)]
pub struct OrderStepReport {
    /// The order and the target.
    pub order: u32,
    /// The target.
    pub target: u32,
    /// The hand-over (admissions).
    pub hand_over: HandOver,
    /// The completeness records (JSON per class).
    pub completeness: Vec<serde_json::Value>,
    /// The classes without records computed zero, with the reason (an explicit record each).
    pub computed_zero: Vec<serde_json::Value>,
    /// The classes without records and graphs whose zero is not shown, with the reason.
    pub zero_undecided: Vec<String>,
    /// The classes taken per ghost number (field names, space-separated).
    pub classes: [Vec<String>; 2],
    /// The selection's record per ghost number (`None`: the enumeration).
    pub selection: [Option<String>; 2],
    /// The classes of the model's enumeration the selection omits, each with its recorded reason,
    /// per ghost number (the class-list guard).
    pub omitted: Omitted,
    /// The marks of the fits made from a named subset (a partial step says
    /// on which subset it ran; empty for the enumeration).
    pub subsets: Vec<String>,
    /// The keys by bound (the dimensions the zero decisions need).
    pub keys_by_bound: Vec<KeyBoundCount>,
    /// The `b_d` couplings into the ghost-1 classes taken.
    pub couplings_into_taken: BTreeMap<String, Vec<String>>,
    /// Every `b_d` coupling.
    pub couplings: BTreeMap<String, Vec<String>>,
    /// The ghost-0 classes claimed proven zero (class -> claim).
    pub proven_zero_claims: BTreeMap<String, String>,
    /// The same, as re-run on the loop's own model.
    pub proven_zero: BTreeMap<String, String>,
    /// The checks that closed, by name.
    pub closed: Vec<String>,
    /// The rules that were applied, by name (not checks: the (N1)-(N4)
    /// normalisation of `DeltaS^(L)`).
    pub defaults: Vec<String>,
    /// Every check with its outcome (closed, or the inputs it misses).
    pub checks: Vec<CheckOutcome>,
    /// The missing inputs by name.
    pub missing: Vec<MissingInput>,
    /// `deltaS^(L)` per pole order on the ghost-0 classes taken.
    pub singular: BTreeMap<u32, LocalFunctional>,
    /// Whether `[S_q(C)]^(L)` is non-zero per ghost-1 class and power of eps.
    pub quadratic: BTreeMap<String, bool>,
    /// `X_L` per ghost-1 class taken.
    pub breaking: BTreeMap<String, LocalFunctional>,
    /// The restoring solve's rank.
    pub restoring: RestoringRankSummary,
    /// The C9 admissions of the classes taken (one record per record flagged
    /// `auxiliary_mass`).
    pub c9_admissions: Vec<crate::forest_keys::C9Admission>,
    /// Seconds per stage (not compared).
    pub seconds: BTreeMap<String, f64>,
}

impl OrderStepReport {
    /// The report as JSON. Everything but `seconds` is compared by value
    /// ([`OrderStepReport::comparable`]).
    ///
    /// # Panics
    ///
    /// Never for a report of [`order_step`] (the four-dimensional limit of a
    /// functional the step formed).
    pub fn to_json(&self, model: &Model) -> serde_json::Value {
        let fields = model.fields();
        let text = |f: &LocalFunctional| {
            symbolica::atom::AtomCore::to_canonical_string(f.density().expression())
        };
        let x: BTreeMap<String, serde_json::Value> = self
            .breaking
            .iter()
            .map(|(c, x)| {
                let d4 = x
                    .density()
                    .four_dimensional_limit(fields)
                    .map(|d| d.is_zero());
                (
                    c.clone(),
                    serde_json::json!({
                        "zero": x.is_zero(),
                        "monomials": x.density().len(),
                        "four-dimensional limit is zero": d4.ok(),
                        "text": text(x),
                    }),
                )
            })
            .collect();
        let mut by_check: BTreeMap<String, Vec<String>> = BTreeMap::new();
        let mut by_class: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for m in &self.missing {
            by_check
                .entry(m.check.clone())
                .or_default()
                .push(format!("{} [{}]", m.class, m.object));
            by_class
                .entry(m.class.clone())
                .or_default()
                .push(m.check.clone());
        }
        serde_json::json!({
            "format": "feynkit-renorm-order-step/1",
            "order": self.order,
            "target": self.target,
            "hand-over": {
                "lower_store_sha256": self.hand_over.lower_store_sha256,
                "records_model_sha256": self.hand_over.records_model_sha256,
                "own_model_sha256": self.hand_over.own_model_sha256,
                "records": self.hand_over.records,
                "records_model_admission": self.hand_over.records_model_admission,
            },
            "completeness": self.completeness,
            "classes computed zero (no record; the reason)": self.computed_zero,
            "classes without records and graphs, zero not shown": self.zero_undecided,
            "classes": {"ghost 0": self.classes[0], "ghost 1": self.classes[1]},
            "selection": {"ghost 0": self.selection[0], "ghost 1": self.selection[1]},
            "classes omitted (with the reason)": {
                "ghost 0": self.omitted[0].iter().map(|(c, r)| serde_json::json!([c, r])).collect::<Vec<_>>(),
                "ghost 1": self.omitted[1].iter().map(|(c, r)| serde_json::json!([c, r])).collect::<Vec<_>>(),
            },
            "subsets": self.subsets,
            "keys by bound": self.keys_by_bound.iter().map(|k| serde_json::json!({
                "h": k.bound.h, "t": k.bound.t, "hatted": k.bound.hatted, "keys": k.keys,
                "zero decision needs D up to": k.zero_decision_needs_d,
                "fit needs D up to": k.fit_needs_d,
            })).collect::<Vec<_>>(),
            "b_d couplings into the ghost-1 classes taken": self.couplings_into_taken,
            "b_d couplings": self.couplings,
            "proven zero (claims)": self.proven_zero_claims,
            "proven zero (re-run on the own model)": self.proven_zero,
            "closed": self.closed,
            "defaults applied": self.defaults,
            "checks": self.checks.iter().map(|c| serde_json::json!({"check": c.check, "outcome": c.outcome, "missing": c.missing})).collect::<Vec<_>>(),
            "missing (by check)": by_check,
            "missing (by class)": by_class,
            "missing": self.missing.iter().map(|m| serde_json::json!({"check": m.check, "class": m.class, "order": m.order, "object": m.object})).collect::<Vec<_>>(),
            "deltaS^(L) per pole": self.singular.iter().map(|(j, f)| (format!("eps^-{j}"), text(f))).collect::<BTreeMap<_, _>>(),
            "quadratic piece non-zero": self.quadratic,
            "X_L on the ghost-1 classes taken": x,
            "X_L on the ghost-1 classes taken is zero": self.breaking.values().all(LocalFunctional::is_zero),
            "restoring solve": self.restoring.json,
            "C9 admissions": self.c9_admissions.iter().map(crate::forest_keys::C9Admission::to_json).collect::<Vec<_>>(),
            "seconds": self.seconds,
        })
    }

    /// [`OrderStepReport::to_json`] without the timings (the restoring
    /// solve's `seconds` included): what two runs of the same inputs share.
    pub fn comparable(&self, model: &Model) -> serde_json::Value {
        let mut v = self.to_json(model);
        if let Some(o) = v.as_object_mut() {
            o.remove("seconds");
        }
        if let Some(o) = v["restoring solve"].as_object_mut() {
            o.remove("seconds");
        }
        v
    }
}

/// The native context of the sets' model (the generator of this build at
/// `generator_commit`, the run's generator read from its plan `plan`).
///
/// # Errors
///
/// A plan that does not read; a model the generator refuses (input `plan`,
/// `sets_dirs`).
pub fn native_context(
    sets: &EngineSets,
    plan: &Path,
    generator_commit: &str,
    port_model: &str,
) -> Step<NativeContext> {
    let run = RunGenerator::from_plan(&read_input_text(plan, "plan")?)
        .map_err(|e| refuse(RefusalStage::Inputs, "plan", e))?;
    NativeContext::new(
        &sets.model_json,
        sets.order,
        GeneratorIdentity::of_build(generator_commit),
        run,
        port_model,
    )
    .map_err(|e| refuse(RefusalStage::Inputs, "sets_dirs", e))
}

/// The completeness of every class of `sets` against the native generator
/// ([`EngineSets::check_completeness`]), the run's generator read from its
/// plan `plan`.
///
/// # Errors
///
/// [`native_context`]; every refused class (stage `completeness`).
pub fn check_sets_completeness(
    sets: &mut EngineSets,
    plan: &Path,
    generator_commit: &str,
    port_model: &str,
) -> Step<Vec<NativeCompleteness>> {
    let ctx = native_context(sets, plan, generator_commit, port_model)?;
    sets.check_completeness(&ctx)
        .map_err(|e| refuse(RefusalStage::Completeness, "sets_dirs", e))
}

fn read_sets_text(inputs: &OrderStepInputs<'_>) -> Step<(OrderStore, String, String, EngineSets)> {
    let store_text = read_input_text(&inputs.lower_store, "lower_store")?;
    let store = OrderStore::from_json(inputs.model, &store_text)
        .map_err(|e| refuse(RefusalStage::Inputs, "lower_store", e))?;
    let own = read_input_text(&inputs.own_model, "own_model")?;
    let sets = read_engine_sets(&inputs.sets_dirs, inputs.order)
        .map_err(|e| refuse(RefusalStage::Inputs, "sets_dirs", e))?;
    Ok((store, store_text, own, sets))
}

/// Reads and admits the order's inputs ([`LoadedOrder`]): the hand-over
/// (lower store, records' model), the completeness of every class of the
/// sets, the context, the `b_d` couplings.
///
/// # Errors
///
/// By stage and input name ([`OrderStepRefusal`]); an order below the target
/// is not provided.
pub fn load_order_step<'m>(inputs: &OrderStepInputs<'m>) -> Step<LoadedOrder<'m>> {
    let (l, t) = (inputs.order, inputs.target);
    if l != t {
        return Err(refuse(
            RefusalStage::NotProvided,
            "order",
            format!(
                "order {l} below the target {t}: the step of an order below the target is loop_order_step_solving (not provided as one call); this entry runs L = T"
            ),
        ));
    }
    let t0 = std::time::Instant::now();
    // every file input is read before anything is computed: a missing one is named first
    read_input_text(&inputs.plan, "plan")?;
    let (store, store_text, own, mut sets) = read_sets_text(inputs)?;
    // the hand-over, fail closed
    super::admit_lower_store(inputs.model, &store, l, t)
        .map_err(|e| refuse(RefusalStage::HandOver, "lower_store", e))?;
    let admission = sets
        .admission(&own)
        .map_err(|e| refuse(RefusalStage::HandOver, "own_model", e))?;
    let mut records_model_admission = admission.to_json();
    // coupling orders that differ on groups equal by vertex value: the generated graphs of every class
    // of the run's plan compared (crate::generation_equivalence)
    if !admission.equivalence.orders_differ_rules.is_empty() {
        let plan = crate::group_plan::vertex_cut::whole_order_plan(&read_input_text(&inputs.plan, "plan")?, "the plan")
            .map_err(|e| refuse(RefusalStage::Inputs, "plan", e))?;
        let classes: Vec<Vec<String>> = plan["groups"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|g| g["class_id"].as_str())
            .collect::<BTreeSet<_>>()
            .into_iter()
            .map(|c| c.split_whitespace().map(str::to_owned).collect())
            .collect();
        let rules: BTreeSet<String> = admission
            .equivalence
            .orders_differ_rules
            .iter()
            .cloned()
            .collect();
        let cmp = crate::generation_equivalence::compare_generation(
            &own,
            &sets.model_json,
            &classes,
            l as usize,
            &rules,
        )
        .map_err(|e| refuse(RefusalStage::HandOver, "own_model", e))?;
        records_model_admission["generated graphs compared (coupling orders differ)"] =
            cmp.to_json();
    }
    let hand_over = HandOver {
        lower_store_sha256: sha256_hex(&store_text),
        records_model_sha256: sets.model_sha256.clone(),
        own_model_sha256: sha256_hex(&own),
        records: sets.records(),
        records_model_admission,
    };
    let ctx = native_context(
        &sets,
        &inputs.plan,
        &inputs.generator_commit,
        inputs.model.name(),
    )?;
    let completeness = sets
        .check_completeness(&ctx)
        .map_err(|e| refuse(RefusalStage::Completeness, "sets_dirs", e))?;
    let in_sets: BTreeSet<Vec<String>> = sets.classes.keys().cloned().collect();
    let (computed_zero, zero_undecided) = crate::native_enumeration::computed_zero_classes(
        &ctx,
        inputs.model,
        &read_input_text(&inputs.plan, "plan")?,
        &in_sets,
    )
    .map_err(|e| refuse(RefusalStage::Completeness, "plan", e))?;
    let read_seconds = t0.elapsed().as_secs_f64();
    let ctx = read_context(inputs.model, l, &inputs.bases)?;
    let mut seconds = BTreeMap::new();
    seconds.insert("read".to_owned(), read_seconds);
    Ok(LoadedOrder {
        model: inputs.model,
        order: l,
        target: t,
        ctx,
        store,
        sets,
        own_model_json: own,
        hand_over,
        completeness,
        computed_zero,
        zero_undecided,
        couplings: std::sync::OnceLock::new(),
        seconds,
    })
}

/// The classes of a model's enumeration a selection omits, per ghost number,
/// each with the reason recorded for it (the subset's reason).
pub type Omitted = [Vec<(String, String)>; 2];

/// The selection checked against the model alone (before any file is read), by
/// the class-list guard of the run entry point
/// ([`crate::orders::run_classes_of_model`]): per ghost number the enumeration
/// derived from the model, or a named subset (its reason given, no class twice,
/// every class one of the enumeration), whose classes together with the classes
/// it omits must be exactly the model's enumeration; every omitted class is
/// returned with its reason (the report records it).
///
/// # Errors
///
/// At the stage `selection`, input `selection[g]`.
pub fn check_selection(model: &Model, selection: &[ClassSelection; 2]) -> Step<Omitted> {
    let mut omitted: Omitted = [Vec::new(), Vec::new()];
    for (g, sel) in [0i32, 1].into_iter().zip(selection) {
        let input = format!("selection[{g}]");
        let guard = |given: Option<&[Vec<String>]>| {
            crate::orders::run_classes_of_model(model, g, given)
                .map_err(|e| refuse(RefusalStage::Selection, &input, e))
        };
        let ClassSelection::Subset { classes, reason } = sel else {
            guard(None)?;
            continue;
        };
        if reason.trim().is_empty() {
            return Err(refuse(
                RefusalStage::Selection,
                &input,
                "a subset of the classes needs its reason: not a named subset (refused)",
            ));
        }
        let enumeration = crate::orders::model_fit_classes(model, g)
            .map_err(|e| refuse(RefusalStage::Selection, &input, e))?;
        let all: BTreeSet<Vec<String>> = enumeration.iter().map(|c| sorted(c)).collect();
        let foreign: Vec<String> = classes
            .iter()
            .filter(|c| !all.contains(&sorted(c)))
            .map(|c| c.join(" "))
            .collect();
        if !foreign.is_empty() {
            return Err(refuse(
                RefusalStage::Selection,
                &input,
                format!(
                    "not a named subset of the model's enumeration of ghost number {g}, nor the enumeration: class(es) {} not in the enumeration ({} classes)",
                    foreign.join(", "),
                    all.len()
                ),
            ));
        }
        let mut seen = BTreeSet::new();
        if let Some(c) = classes.iter().find(|c| !seen.insert(sorted(c))) {
            return Err(refuse(
                RefusalStage::Selection,
                &input,
                format!("class {} listed twice", c.join(" ")),
            ));
        }
        // the guard: the subset and the classes it omits (each with its recorded reason) are
        // the model's enumeration, nothing missing, nothing extra, nothing twice
        let left: Vec<Vec<String>> = enumeration
            .iter()
            .filter(|c| !seen.contains(&sorted(c)))
            .cloned()
            .collect();
        let whole: Vec<Vec<String>> = classes.iter().chain(&left).cloned().collect();
        guard(Some(&whole))?;
        omitted[usize::from(g == 1)] = left.iter().map(|c| (c.join(" "), reason.clone())).collect();
    }
    Ok(omitted)
}

/// The classes taken, the classes without records, the omitted classes with
/// their reasons ([`taken_classes`]).
type Taken = (Classes, Classes, Vec<(String, String)>);

/// The classes a selection takes at ghost number `g`, checked: a named
/// subset of the model's enumeration of that ghost number, or the
/// enumeration; each class in the sets (the enumeration's ghost-0 classes
/// without data that are proven zero ([`proven_zero_claims`]) excepted).
fn taken_classes(
    lo: &LoadedOrder<'_>,
    src: &crate::forest_keys::RecordSource<'_>,
    g: i32,
    sel: &ClassSelection,
) -> Step<Taken> {
    let input = format!("selection[{g}]");
    let mut both = [ClassSelection::Enumeration, ClassSelection::Enumeration];
    both[usize::from(g == 1)] = sel.clone();
    let omitted = check_selection(lo.model, &both)?;
    let listed = sel
        .classes(&lo.ctx, g)
        .map_err(|e| refuse(RefusalStage::Selection, &input, e))?;
    let mut taken = Vec::new();
    let mut absent = Vec::new();
    for c in &listed {
        match src.run_fields(c) {
            Ok(f) => taken.push(f),
            Err(_) => absent.push(c.clone()),
        }
    }
    let omitted = omitted[usize::from(g == 1)].clone();
    Ok((taken, absent, omitted))
}

/// The fits of a selection on `sets` (the sets of `lo`, or a control's).
///
/// # Errors
///
/// [`OrderStepRefusal`] at the selection or the fits.
pub fn fit_selection(
    lo: &LoadedOrder<'_>,
    sets: &EngineSets,
    selection: &[ClassSelection; 2],
) -> Step<FittedOrder> {
    let src = sets
        .source(lo.model, &lo.own_model_json)
        .map_err(|e| refuse(RefusalStage::Inputs, "sets_dirs", e))?;
    let (c0, absent0, omitted0) = taken_classes(lo, &src, 0, &selection[0])?;
    let (c1, absent1, omitted1) = taken_classes(lo, &src, 1, &selection[1])?;
    if !absent1.is_empty() {
        return Err(refuse(
            RefusalStage::Selection,
            "selection[1]",
            format!(
                "ghost-number-1 class(es) taken without records in the sets: {}",
                absent1
                    .iter()
                    .map(|c| c.join(" "))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        ));
    }
    // ghost-0 classes coupled by b_d to a ghost-1 class taken, not taken themselves: claimed
    // zero from the records' model's vertex rules (the closing re-runs each claim)
    let couplings = lo.couplings()?;
    let taken0: BTreeSet<Vec<String>> = c0.iter().map(|c| sorted(c)).collect();
    let mut candidates: BTreeSet<Vec<String>> = BTreeSet::new();
    for k1 in &c1 {
        for k0 in couplings.get(&sorted(k1)).into_iter().flatten() {
            if !taken0.contains(k0) {
                candidates.insert(k0.clone());
            }
        }
    }
    candidates.extend(absent0.iter().map(|c| sorted(c)));
    let proven = proven_zero_claims(&sets.model_json, &candidates)
        .map_err(|e| refuse(RefusalStage::Inputs, "sets_dirs", e))?;
    let unproven: Vec<String> = absent0
        .iter()
        .filter(|c| !proven.contains_key(&sorted(c)))
        .map(|c| c.join(" "))
        .collect();
    if !unproven.is_empty() {
        return Err(refuse(
            RefusalStage::Selection,
            "selection[0]",
            format!(
                "ghost-number-0 class(es) taken without records in the sets and not proven zero: {}",
                unproven.join(", ")
            ),
        ));
    }
    if matches!(selection[0], ClassSelection::Enumeration) && !absent0.is_empty() {
        return Err(refuse(
            RefusalStage::NotProvided,
            "selection[0]",
            format!(
                "the enumeration with classes proven zero and without records ({}): the fit over the enumeration needs data on every class (not provided as one call; take the other classes as a named subset)",
                absent0
                    .iter()
                    .map(|c| c.join(" "))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        ));
    }
    if c0.is_empty() {
        return Err(refuse(
            RefusalStage::Selection,
            "selection[0]",
            "no ghost-number-0 class taken: deltaS^(L) has no data (refused, never zero)",
        ));
    }
    let resel = |g: usize, taken: &[Vec<String>]| match &selection[g] {
        ClassSelection::Enumeration => ClassSelection::Enumeration,
        ClassSelection::Subset { reason, .. } => ClassSelection::subset(taken, reason),
    };
    let fit_sel = [resel(0, &c0), resel(1, &c1)];
    let both: Vec<Vec<String>> = c0.iter().chain(&c1).cloned().collect();
    let (kt, by) =
        forest_key_text_bound(lo.model, &src, &both, "the engine's record sets (key text)")
            .map_err(|e| refuse(RefusalStage::Fits, "sets_dirs", e))?;
    let bare = LaurentData::new(&src, lo.order, &lo.ctx.space)
        .map_err(|e| refuse(RefusalStage::Fits, "sets_dirs", e))?;
    let data = KeyTextData {
        data: &bare,
        bound: kt,
    };
    let t0 = std::time::Instant::now();
    let fits = if c1.is_empty() {
        // no ghost-number-1 class taken: the ghost-0 fits alone (fit_order's ghost-0 half); the
        // closing names every check that needs a ghost-1 class
        let g0 = crate::tree_side::fit_keys(
            &lo.ctx,
            &data,
            0,
            &super::order_keys(lo.order, lo.target)
                .map_err(|e| refuse(RefusalStage::Fits, "order", e))?,
            &fit_sel[0],
            &FitOptions::default(),
        )
        .map_err(|e| refuse(RefusalStage::Fits, "sets_dirs", e))?;
        [g0, BTreeMap::new()]
    } else {
        fit_order(
            &lo.ctx,
            &data,
            [&fit_sel[0], &fit_sel[1]],
            lo.target,
            &FitOptions::default(),
        )
        .map_err(|e| refuse(RefusalStage::Fits, "sets_dirs", e))?
    };
    Ok(FittedOrder {
        classes: [c0, c1],
        selection: fit_sel,
        fits,
        keys_by_bound: by,
        proven_zero: proven,
        fit_seconds: t0.elapsed().as_secs_f64(),
        c9_admissions: src.c9_admissions(),
        omitted: [omitted0, omitted1],
    })
}

/// The closing of a fitted selection ([`partial_closing`]) on the fits `g0`
/// (ghost number 0; a control passes its own) and the restoring rank: the
/// report.
///
/// # Errors
///
/// [`OrderStepRefusal`] at the closing (a failed identity, an unproven zero
/// claim, the restoring rank).
pub fn close_selection(lo: &LoadedOrder<'_>, fitted: &FittedOrder) -> Step<OrderStepReport> {
    let couplings = lo.couplings()?;
    let t0 = std::time::Instant::now();
    let pc: PartialClosing = partial_closing(
        &lo.ctx,
        &lo.store,
        &fitted.fits[0],
        &fitted.fits[1],
        &fitted.classes[0],
        &fitted.classes[1],
        &fitted.proven_zero,
        Some(lo.own_model_json.as_str()),
        couplings,
        lo.target,
    )
    .map_err(|e| refuse(RefusalStage::Closing, "sets_dirs", e))?;
    let closing_seconds = t0.elapsed().as_secs_f64();
    let rerun = if fitted.proven_zero.is_empty() {
        BTreeMap::new()
    } else {
        recheck_proven_zeros(&lo.own_model_json, &fitted.proven_zero)
            .map_err(|e| refuse(RefusalStage::Closing, "own_model", e))?
    };
    let restoring = restoring_rank(lo, &pc)?;
    let mut checks: Vec<CheckOutcome> = pc
        .closed
        .iter()
        .map(|c| CheckOutcome {
            check: c.clone(),
            outcome: "closed".into(),
            missing: Vec::new(),
        })
        .collect();
    let mut by_check: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for m in &pc.missing {
        by_check
            .entry(m.check.clone())
            .or_default()
            .push(format!("{} [{}]", m.class, m.object));
    }
    checks.extend(by_check.into_iter().map(|(check, missing)| CheckOutcome {
        check,
        outcome: "not run: inputs missing".into(),
        missing,
    }));
    let names = |m: &BTreeMap<Vec<String>, String>| -> BTreeMap<String, String> {
        m.iter().map(|(k, v)| (k.join(" "), v.clone())).collect()
    };
    let into = |k1: &Vec<String>| {
        couplings
            .get(&sorted(k1))
            .map(|s| s.iter().map(|c| c.join(" ")).collect::<Vec<_>>())
            .unwrap_or_default()
    };
    let mut seconds = lo.seconds.clone();
    seconds.insert("couplings".into(), lo.couplings_seconds());
    seconds.insert("fits".into(), fitted.fit_seconds);
    seconds.insert("closing".into(), closing_seconds);
    seconds.insert(
        "restoring rank".into(),
        restoring.json["seconds"].as_f64().unwrap_or(0.0),
    );
    Ok(OrderStepReport {
        order: lo.order,
        target: lo.target,
        hand_over: lo.hand_over.clone(),
        completeness: lo
            .completeness
            .iter()
            .map(NativeCompleteness::to_json)
            .collect(),
        computed_zero: lo.computed_zero.clone(),
        zero_undecided: lo.zero_undecided.clone(),
        classes: [
            fitted.classes[0].iter().map(|c| c.join(" ")).collect(),
            fitted.classes[1].iter().map(|c| c.join(" ")).collect(),
        ],
        selection: [fitted.selection[0].record(), fitted.selection[1].record()],
        omitted: fitted.omitted.clone(),
        subsets: pc.subsets.clone(),
        keys_by_bound: fitted
            .keys_by_bound
            .iter()
            .map(|(b, n)| KeyBoundCount {
                bound: *b,
                keys: *n,
                zero_decision_needs_d: needed_dimension(&[4, 6, 8], *b),
                fit_needs_d: needed_dimension(&[6, 8], *b),
            })
            .collect(),
        couplings_into_taken: fitted.classes[1]
            .iter()
            .map(|k1| (k1.join(" "), into(k1)))
            .collect(),
        couplings: couplings
            .iter()
            .map(|(k, v)| (k.join(" "), v.iter().map(|c| c.join(" ")).collect()))
            .collect(),
        proven_zero_claims: names(&fitted.proven_zero),
        proven_zero: names(&rerun),
        closed: pc.closed.clone(),
        defaults: pc.defaults.clone(),
        checks,
        missing: pc.missing.clone(),
        singular: pc.singular.clone(),
        quadratic: pc
            .quadratic
            .iter()
            .map(|((c, e), nz)| (format!("{} eps^{e}", c.join(" ")), *nz))
            .collect(),
        breaking: pc
            .breaking
            .iter()
            .map(|(c, x)| (c.join(" "), x.clone()))
            .collect(),
        restoring,
        c9_admissions: fitted.c9_admissions.clone(),
        seconds,
    })
}

fn restoring_rank(lo: &LoadedOrder<'_>, pc: &PartialClosing) -> Step<RestoringRankSummary> {
    let rerr = |e: &dyn fmt::Display| refuse(RefusalStage::Closing, "bases", e);
    let norm = crate::st_solve::standard_normalisation(lo.model, crate::st_solve::Mode::Full, true)
        .map_err(|e| rerr(&e))?;
    let admitted1: Vec<Vec<String>> = pc.breaking.keys().cloned().collect();
    let t = std::time::Instant::now();
    let rank = crate::st_solve::restoring_rank_on_classes(&lo.ctx, &admitted1, &norm, None)
        .map_err(|e| rerr(&e))?;
    let seconds = t.elapsed().as_secs_f64();
    let four_d: BTreeMap<Vec<String>, bool> = rank
        .classes
        .iter()
        .map(|c| (c.class.clone(), c.rank > 0))
        .collect();
    let yes = |c: &Vec<String>| match four_d.get(c) {
        Some(true) => "yes",
        Some(false) => "no",
        None => "unknown",
    };
    let l = lo.order;
    let mut tsv = format!(
        "# order-{l} restoring solve b DeltaS^({l}) = -P X_{l} (D = 4), normalisation: (N1)-(N4) unchanged\n"
    );
    tsv.push_str(&format!(
        "# unknowns {}; rank: normalisation alone {}, with the admitted ghost-1 classes {:?} {}, with every ghost-1 class {}\n",
        rank.names.len(),
        rank.rank_normalisation,
        admitted1.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
        rank.rank_admitted,
        rank.rank_all
    ));
    tsv.push_str("# column 2: the classes each of which alone fixes the unknown (else 'jointly:' and the classes whose rows involve it); column 3: per class of column 2, whether b(span Q) has a four-dimensional local structure there (rows of rank > 0 on D = 4 physical samples)\n");
    tsv.push_str("unknown\tclasses that fix it\tfour-dimensional local structure\tfixed by every class together\n");
    for u in &rank.unfixed {
        let (cls, tag) = if u.fixed_by_one.is_empty() {
            (&u.involved, "jointly: ")
        } else {
            (&u.fixed_by_one, "")
        };
        tsv.push_str(&format!(
            "{}\t{tag}{}\t{}\t{}\n",
            u.name,
            cls.iter()
                .map(|c| c.join(" "))
                .collect::<Vec<_>>()
                .join("; "),
            cls.iter().map(&yes).collect::<Vec<_>>().join("; "),
            u.fixed_with_all
        ));
    }
    let needed: BTreeSet<Vec<String>> = rank
        .unfixed
        .iter()
        .flat_map(|u| u.fixed_by_one.iter().chain(&u.involved).cloned())
        .collect();
    let json = serde_json::json!({
        "normalisation": d24_default_rule(l),
        "unknowns": rank.names.len(),
        "normalisation rows": rank.normalisation_rows,
        "rank of the normalisation": rank.rank_normalisation,
        "rank with the admitted classes": rank.rank_admitted,
        "rank with every ghost-1 class": rank.rank_all,
        "ghost-1 classes": rank.classes.len(),
        "ghost-1 classes with a four-dimensional local structure": rank.classes.iter().filter(|c| c.rank > 0).count(),
        "indispensable classes": rank.classes.iter().filter(|c| c.indispensable).map(|c| c.class.join(" ")).collect::<Vec<_>>(),
        "sufficient set (admitted first, then greedy by legs)": rank.sufficient.iter().map(|c| c.join(" ")).collect::<Vec<_>>(),
        "ghost-1 classes in the sufficient set (sufficient for the full rank, greedy, not minimal; the necessary ones are the indispensable classes)": rank.sufficient.len(),
        "unfixed unknowns": rank.unfixed.len(),
        "classes named for an unfixed unknown": needed.len(),
        "per class": rank.classes.iter().map(|c| serde_json::json!({"class": c.class.join(" "), "rows": c.rows, "rank": c.rank, "admitted": c.admitted, "gain": c.gain, "indispensable": c.indispensable})).collect::<Vec<_>>(),
        "seconds": seconds,
    });
    Ok(RestoringRankSummary {
        normalisation: d24_default_rule(l),
        json,
        needs_tsv: tsv,
        rank_all: rank.rank_all,
        unknowns: rank.names.len(),
    })
}

/// One selection of a loaded order: the fits ([`fit_selection`]) and the
/// closing ([`close_selection`]).
///
/// # Errors
///
/// [`OrderStepRefusal`] by stage and input.
pub fn order_step_on(
    lo: &LoadedOrder<'_>,
    selection: &[ClassSelection; 2],
) -> Step<OrderStepReport> {
    let fitted = fit_selection(lo, &lo.sets, selection)?;
    close_selection(lo, &fitted)
}

/// The order step of the loop as one call: [`load_order_step`], then
/// [`order_step_on`] with `inputs.selection`. A named subset of the classes
/// is the partial step (every fit carries the subset's mark; the report's
/// `subsets` says on which subset it ran); the enumeration of both ghost
/// numbers is the full step, which refuses by name every class it lacks.
///
/// # Errors
///
/// [`OrderStepRefusal`]: the stage, the input by name, the reason.
pub fn order_step(inputs: &OrderStepInputs<'_>) -> Step<OrderStepReport> {
    // A library entry of a non-closing path; its bd prunes (`LoadedOrder::couplings`, cached at its first call,
    // and the partial closing) are NOT carried
    crate::certificate::bd_prunes_not_carried("order_loop/order_step.rs:order_step", || {
        check_selection(inputs.model, &inputs.selection)?;
        let lo = load_order_step(inputs)?;
        order_step_on(&lo, &inputs.selection)
    })
}
