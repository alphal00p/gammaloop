//! A run of the direct (coloured-vertex) method COMPARED with a run of the tagged method (B\*). The binary is
//! `feynkit-direct-qual`.
//!
//! # What is compared, and how a comparison is decided
//!
//! Every comparison is of two VALUES (local functionals of the port, without the loop factor), decided in this order
//! ([`compare`]): (1) their canonical texts are the same bytes; (2) their difference vanishes on expansion with the
//! canonical renaming of dummy labels (the functional layer's canonical form); (3) otherwise BOTH deciders of the
//! crate's one zero decision (`orders::recorded_zero_decision`: the dimension rule on fingerprints AND the exact
//! reduction onto `gammabar^[a] gammahat^[b]`) must agree. A value that only one decider calls equal (or zero) is
//! UNDECIDED and fails its check by name (the two-decider rule). "Different" is reserved for both deciders finding a
//! non-zero witness.
//!
//! **Prime fields.** Every non-exact decision of the tool's deciders ([`CrateDecider`] on functionals,
//! [`keytext::CrateTextDecider`] on key texts) evaluates its dimension rule in the FOUR fields of
//! `exact::decision_fields` (the standard pair and an independent pair the engine's reconstruction cannot have used),
//! combined by `exact::fields_verdict`; a disagreement (`FieldsDisagree`, `StandardPairDisagree`,
//! `IndependentPairDisagree`) is refused by name ([`QualError::FieldsDisagree`]). Each decision writes one certificate
//! line in the format `gamma5-zero-cert/2` ([`Comparison::certificate`]). What stays in the standard pair is named
//! ([`D18_SCOPE`]); a report whose decisions are not in the independent fields carries [`D18_GAP`] and its verdict is
//! never `qualified` ([`Verdict`]). The decider is a parameter ([`Decider`]) so that the tests plant disagreements.
//!
//! # The checks
//!
//! Per class `C` and graph `G` (the graph's contracted line, bound to the class record by the sum identity):
//! - **the per-graph gate on KEY TEXTS** in place of C3 (its key-text form), REQUIRED ([`keytext`]): on every paired
//!   graph with unchanged input (not flagged by the census rule, [`census_flagged`]; the fermion source pairs
//!   `a^(1)`/`hatDelta1` included), the direct `(0, 0)` against the ONE function `P` ([`keytext::project`]) of B\*'s
//!   diagonal `sum_{r = k >= 1} c[r, k]` and each direct `(0, j)` against `sum_{k - r = j} c[r, k]`, invariant by
//!   invariant of the class basis, by bytes, expansion and renaming, or both deciders; three counts: graphs compared,
//!   graphs equal, graphs with no B\* partner (listed by id);
//! - **flagged constants**: a direct graph whose constant keeps a retained flagged group is refused by name (the fields
//!   [`CONSTANT_STATUS_FIELD`], [`RETAINED_GROUPS_FIELD`]); three counts (no flagged group, all resolved by both
//!   deciders, an unresolved group); the groups are written to a file per run;
//! - **the share identity** `F + D = B` per ghost-one class, on the projected constant and on each open pole, read on
//!   the CLASS sums (class-level fits; with `U = A = 0` graph by graph from the gate, the direct class readout equals
//!   B\*'s iff the flagged graphs' change `F` plus the direct-only graphs `D` equals B\*'s B\*-only graphs `B`);
//! - **rows** per ghost-one class: `P X_dir(C) = P X_B*(C)` (also the loop parts and the tree parts apart) and the
//!   closure `P X_dir(C) + b DeltaS2_ref|_C = 0` with the `DeltaS2` of the store given as reference (`--accepted-store`);
//! - **stores** by value ([`compare_order_store`]) with `deltaS2` and `DeltaS2` required on both sides;
//! - C3, C4, C6, C10, C11 are `not_applicable` BY NAME ([`not_applicable`]), never credited.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use thiserror::Error;

pub mod graphs;
pub mod keytext;
// run control's readers of a run (`gammaloop-renorm`): native builds only
#[cfg(feature = "native")]
pub mod run;

use crate::functional::{Density, LocalFunctional};
use crate::remainders::ClassKey;
use crate::spec::Model;
use crate::store::OrderStore;

/// The tool's name.
pub const TOOL: &str = "feynkit-direct-qual";

/// The schema of every report the tool writes (the kind is the member `kind`).
pub const REPORT_SCHEMA: &str = "gamma5.direct-qual/1";

/// The gap, by name (the fields function is not on this base).
pub const D18_GAP: &str = "D18FieldsNotIndependent: a report whose decisions were not taken in the independent fields of exact::decision_fields; no verdict on it is qualified";

/// What the tool's zero decisions cover and what they do not (stated in every report of a decider in the fields).
pub const D18_SCOPE: &str = "the dimension rule of every non-exact decision of this tool evaluates in the four fields of exact::decision_fields and is combined by exact::fields_verdict. NOT in them: the group step inside the exact reduction (dirac_basis, an inner step without a boundary of its own), the stores comparison (mu_ladder::order1::compare_stores), the producers' own primes (the engine's reconstruction and the class fits, in the first RECONSTRUCTION_PRIMES primes by construction; their provenance per projection is not recorded, and the consumer's checks FieldsOverlap / ProducerFieldsMissing are not built)";

/// The stores comparison's gap: it is the crate's `mu_ladder::order1::compare_stores`, in the standard pair.
pub const STORES_GAP: &str = "StoresInStandardPair: the stores comparison is mu_ladder::order1::compare_stores, which decides in the standard pair; its decisions are not in the independent fields of exact::decision_fields";

/// The certificate format of the decision.
pub const CERTIFICATE_SCHEMA: &str = "gamma5-zero-cert/2";

/// The producers' fields of the operands this tool decides (stated, not recorded per projection: [`D18_SCOPE`]).
pub const PRODUCER_FIELDS: &str = "engine reconstruction, class projection and class fits: the first RECONSTRUCTION_PRIMES (8) primes of PrimeSequence::standard by construction; not recorded per projection in the records (ProducerFieldsMissing is the consumer gate's)";


/// The first decider of the crate's zero decision.
pub const DIMENSION_RULE: &str = "dimension rule (fingerprints)";

/// The second decider of the crate's zero decision.
pub const EXACT_REDUCTION: &str = "exact reduction (gammabar^[a] gammahat^[b])";

// ============================================================================================ errors

/// A refusal of the qualification, by name ([`QualError::name`]).
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum QualError {
    /// An input file whose sha256 is not its pin.
    #[error("PinMismatch: {what} {path} has sha256 {got}; its pin is {pin} (refused)")]
    PinMismatch {
        /// The input.
        what: String,
        /// The file.
        path: String,
        /// Its digest.
        got: String,
        /// The pin.
        pin: String,
    },
    /// An input that cannot be read or decoded.
    #[error("InputUnreadable: {what}: {detail} (refused)")]
    InputUnreadable {
        /// The input.
        what: String,
        /// Why.
        detail: String,
    },
    /// Two prime fields of one decision disagree.
    #[error("FieldsDisagree: {what}: the prime fields disagree: {fields} (a wrong reconstruction or evaluation; refused)")]
    FieldsDisagree {
        /// The decision.
        what: String,
        /// The fields and their answers.
        fields: String,
    },
    /// A key a readout needs is not in the fitted data.
    #[error("MissingKey: {what}: no fitted key {key:?} (refused, never zero)")]
    MissingKey {
        /// Where.
        what: String,
        /// The key.
        key: ClassKey,
    },
    /// A graph that is neither paired nor listed as one-sided.
    #[error("UnaccountedGraph: class {class}: the {side} graph {id} is neither paired nor listed as {side}-only (refused)")]
    UnaccountedGraph {
        /// The class.
        class: String,
        /// `direct` or `B*`.
        side: String,
        /// The graph.
        id: String,
    },
    /// A graph of the pairing without data.
    #[error("GraphWithoutData: class {class}: the {side} graph {id} is named by the pairing and has no data (refused)")]
    GraphWithoutData {
        /// The class.
        class: String,
        /// `direct` or `B*`.
        side: String,
        /// The graph.
        id: String,
    },
    /// A record whose locality flag is raised without its named constant groups.
    #[error("FlaggedWithoutGroups: graph {graph}: the record's locality flag is raised and it names no flagged group of its constant (every retained group is named; refused)")]
    FlaggedWithoutGroups {
        /// The graph.
        graph: String,
    },
    /// A malformed record field.
    #[error("RecordMalformed: {what}: {detail} (refused)")]
    RecordMalformed {
        /// Where.
        what: String,
        /// Why.
        detail: String,
    },
    /// A store entry required on both sides is missing on one.
    #[error("MissingStoreEntry: the {side} store has no entry {name} (required on both sides; refused)")]
    MissingStoreEntry {
        /// `direct` or `accepted`.
        side: String,
        /// The entry.
        name: String,
    },
    /// The function `P` on building-block text refused a monomial ([`keytext::project`]).
    #[error("ProjectionRefused: {reason}: {detail} (refused, never dropped)")]
    ProjectionRefused {
        /// The reason, by name (`UnknownHead`, `FullSlotOutsideABlock`, `SummedHattedIndex`, ...).
        reason: String,
        /// The object.
        detail: String,
    },
    /// A direct graph whose constant certificate does not admit its readout.
    #[error("ConstantNotCertified: graph {graph}: certificate {certificate:?} on a ghost-number-{} graph (refused)", u8::from(*ghost_one))]
    ConstantNotCertified {
        /// The graph.
        graph: String,
        /// Its certificate.
        certificate: String,
        /// Ghost number one.
        ghost_one: bool,
    },
    /// An entry of a run's class directory that is not a class directory.
    #[error("UnexpectedEntry: {dir}: the entry {entry:?} is not a class directory (a class directory holds class directories only; refused, never ignored)")]
    UnexpectedEntry {
        /// The directory.
        dir: String,
        /// The entry.
        entry: String,
    },
    /// The crate's layers refused.
    #[error("Layer: {0}")]
    Layer(String),
}

impl QualError {
    /// The refusal's name (the first word of its text).
    #[must_use]
    pub fn name(&self) -> &'static str {
        match self {
            Self::PinMismatch { .. } => "PinMismatch",
            Self::InputUnreadable { .. } => "InputUnreadable",
            Self::FieldsDisagree { .. } => "FieldsDisagree",
            Self::MissingKey { .. } => "MissingKey",
            Self::UnaccountedGraph { .. } => "UnaccountedGraph",
            Self::GraphWithoutData { .. } => "GraphWithoutData",
            Self::FlaggedWithoutGroups { .. } => "FlaggedWithoutGroups",
            Self::RecordMalformed { .. } => "RecordMalformed",
            Self::MissingStoreEntry { .. } => "MissingStoreEntry",
            Self::ProjectionRefused { .. } => "ProjectionRefused",
            Self::ConstantNotCertified { .. } => "ConstantNotCertified",
            Self::UnexpectedEntry { .. } => "UnexpectedEntry",
            Self::Layer(_) => "Layer",
        }
    }
}

type Res<T> = Result<T, QualError>;

fn layer(e: impl std::fmt::Display) -> QualError {
    QualError::Layer(e.to_string())
}

// ============================================================================================ pins

/// The bytes of `path` checked against `pin` (64 hexadecimal digits) BEFORE anything of them is decoded
/// (`mu_ladder::binding::read_verified`).
///
/// # Errors
///
/// `InputUnreadable` (no pin, unreadable), `PinMismatch`.
pub fn read_pinned(path: &std::path::Path, pin: &str, what: &str) -> Res<Vec<u8>> {
    if pin.len() != 64 || !pin.bytes().all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)) {
        return Err(QualError::InputUnreadable {
            what: what.to_owned(),
            detail: format!("its pin {pin:?} is no sha256 (every input is read only by its pin)"),
        });
    }
    let bytes = std::fs::read(path).map_err(|e| QualError::InputUnreadable {
        what: what.to_owned(),
        detail: format!("{}: {e}", path.display()),
    })?;
    let got = crate::group_graphs::sha256_hex(&bytes);
    if got != pin {
        return Err(QualError::PinMismatch {
            what: what.to_owned(),
            path: path.display().to_string(),
            got,
            pin: pin.to_owned(),
        });
    }
    Ok(bytes)
}

/// The class directory of a run (`.../outputs/classes`): every entry is a directory (a class's); a file or any other
/// entry is refused by name, never ignored. Returns the number of class directories.
///
/// # Errors
///
/// `InputUnreadable`, `UnexpectedEntry`.
pub fn admit_classes_dir(dir: &std::path::Path) -> Res<usize> {
    let unreadable = |e: std::io::Error| QualError::InputUnreadable { what: dir.display().to_string(), detail: e.to_string() };
    let mut n = 0;
    for e in std::fs::read_dir(dir).map_err(unreadable)? {
        let e = e.map_err(unreadable)?;
        let t = e.file_type().map_err(unreadable)?;
        if !t.is_dir() {
            return Err(QualError::UnexpectedEntry { dir: dir.display().to_string(), entry: e.file_name().to_string_lossy().into_owned() });
        }
        n += 1;
    }
    Ok(n)
}

// ============================================================================================ decisions

/// What one decider and one prime field answered on a difference.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DeciderAnswer {
    /// Per decider (two-decider rule): its name and its answer (`Some(true)` zero; `None` refused or not run).
    pub deciders: Vec<(String, Option<bool>)>,
    /// Per prime field: its name and its answer.
    pub fields: Vec<(String, Option<bool>)>,
    /// The refusal of the fields' combination, by name (`FieldsDisagree`, `StandardPairDisagree`,
    /// `IndependentPairDisagree`), when the fields did not agree.
    pub fields_refusal: Option<String>,
    /// The decision's own record.
    pub record: String,
}

/// The zero decision a qualification uses ([`CrateDecider`] in production; planted ones in the tests).
pub trait Decider: Sync {
    /// The answers on `difference` (`what` names it).
    fn answer(&self, model: &Model, difference: &LocalFunctional, what: &str) -> DeciderAnswer;
    /// True when the decider's prime fields are independent of the values' reconstruction.
    fn independent_fields(&self) -> bool;
    /// The gap when they are not ([`D18_GAP`]).
    fn fields_gap(&self) -> Option<&'static str>;
}

/// The crate's one zero decision (`orders::recorded_zero_decision` under the interim rule: the dimension rule
/// decides, the exact reduction cross-checks; [`crate::dirac_basis::ZeroDecision::agreed`] is `Some` only when both
/// took it), in the four fields of `exact::decision_fields` (`exact::ZeroFields::standard()`).
pub struct CrateDecider;

impl Decider for CrateDecider {
    fn answer(&self, model: &Model, difference: &LocalFunctional, what: &str) -> DeciderAnswer {
        use crate::dirac_basis::ZeroDecision as Z;
        let fields = crate::exact::decision_fields_text();
        match crate::orders::recorded_zero_decision(
            model,
            difference,
            &[],
            &crate::dirac_basis::DecisionRule::interim(),
            None,
            &crate::exact::ZeroFields::standard(),
        ) {
            Ok(z) => {
                let (dim, exact) = match &z {
                    Z::Dimensions { zero, .. } | Z::Exact { zero, .. } => (Some(*zero), Some(*zero)),
                    Z::Numbers { zero, .. } | Z::DimensionsAfterRefusal { zero, .. } => (Some(*zero), None),
                };
                // the four fields agreed (a disagreement is OrderError::Fields): one answer per field
                let _ = fields;
                DeciderAnswer {
                    deciders: vec![(DIMENSION_RULE.into(), dim), (EXACT_REDUCTION.into(), exact)],
                    fields: per_field(Some(z.zero())),
                    fields_refusal: None,
                    record: format!("{what}: {}", z.rule()),
                }
            }
            Err(crate::orders::OrderError::Fields { what: w, refusal }) => DeciderAnswer {
                deciders: vec![(DIMENSION_RULE.into(), None), (EXACT_REDUCTION.into(), None)],
                fields: vec![(fields, None)],
                fields_refusal: Some(format!("{refusal} ({w})")),
                record: format!("{what}: the fields disagree: {refusal}"),
            },
            Err(e) => DeciderAnswer {
                deciders: vec![(DIMENSION_RULE.into(), None), (EXACT_REDUCTION.into(), None)],
                fields: vec![(fields, None)],
                fields_refusal: None,
                record: format!("{what}: the decision refused: {e}"),
            },
        }
    }

    fn independent_fields(&self) -> bool {
        true
    }

    fn fields_gap(&self) -> Option<&'static str> {
        None
    }
}

/// The outcome of one comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Equal: by bytes, by expansion and renaming, or by BOTH deciders.
    Equal,
    /// Different: both deciders found a non-zero witness.
    Different,
    /// Neither: one decider only, a disagreement of the deciders, or a refusal.
    Undecided,
}

impl Outcome {
    /// The spelling in reports.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Equal => "equal",
            Self::Different => "different",
            Self::Undecided => "undecided",
        }
    }
}

/// One comparison and how it was decided.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Comparison {
    /// What was compared.
    pub what: String,
    /// The outcome.
    pub outcome: Outcome,
    /// `bytes`, `expansion and renaming`, `both deciders`, or the reason of an undecided outcome.
    pub route: String,
    /// The prime fields and their answers (empty when no decider ran).
    pub fields: Vec<(String, Option<bool>)>,
    /// The sha256 of the canonical text of the decided operand (the difference), when a decider ran.
    pub operand: Option<String>,
}

impl Comparison {
    /// `exact` (bytes, expansion and renaming: the canonical form is the witness) or `modular` (the deciders).
    #[must_use]
    pub fn kind(&self) -> &'static str {
        if self.fields.is_empty() && self.outcome == Outcome::Equal { "exact" } else { "modular" }
    }

    /// The JSON of the comparison.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"what": self.what, "outcome": self.outcome.as_str(), "route": self.route, "kind": self.kind(),
               "operand_sha256": self.operand,
               "fields": self.fields.iter().map(|(f, a)| json!({"field": f, "zero": a})).collect::<Vec<_>>()})
    }

    /// The decision's certificate line in the format [`CERTIFICATE_SCHEMA`]: the boundary (this tool's site:
    /// `direct_qual::gate`, `::share`, `::rows`, `::options`; new sites, to be added to the closed list), the
    /// identity of the decided proposition, the kind and witness, the operand's digest, the producers' fields
    /// ([`PRODUCER_FIELDS`]), the decision fields (`exact::decision_fields`), the outcome and the refusal
    /// (`Undecided` for an undecided comparison).
    #[must_use]
    pub fn certificate(&self, boundary: &str, identity: Value) -> Value {
        let fields = crate::exact::decision_fields();
        let pair = |role: crate::exact::FieldRole| -> Vec<Value> {
            fields.iter().filter(|f| f.role == role).map(|f| json!({"name": f.name, "p": f.field.p()})).collect()
        };
        let verdict = match self.outcome {
            Outcome::Equal => "zero",
            Outcome::Different => "non-zero",
            Outcome::Undecided => "undecided",
        };
        json!({
            "schema": CERTIFICATE_SCHEMA, "boundary": boundary, "identity": identity,
            "proposition": "the two sides are equal (their difference is zero)",
            "kind": self.kind(), "witness": if self.kind() == "exact" { json!(self.route) } else { Value::Null },
            "operand": {"sha256": self.operand},
            "producer_fields": PRODUCER_FIELDS,
            "fields": if self.kind() == "modular" {
                json!({"standard_pair": pair(crate::exact::FieldRole::Standard), "independent_pair": pair(crate::exact::FieldRole::Independent),
                       "dimensions": self.route.clone(), "answers": self.fields.iter().map(|(f, a)| json!({"field": f, "zero": a})).collect::<Vec<_>>(),
                       "verdict": self.outcome.as_str()})
            } else { Value::Null },
            "outcome": {"verdict": verdict, "route": self.route},
            "refusal": if self.outcome == Outcome::Undecided { json!("Undecided") } else { Value::Null },
        })
    }
}

/// One answer per field of `exact::decision_fields` (`name prime`), each `zero` (the fields agree when an answer is
/// given; a disagreement is refused before).
#[must_use]
pub fn per_field(zero: Option<bool>) -> Vec<(String, Option<bool>)> {
    crate::exact::decision_fields().iter().map(|f| (format!("{} {}", f.name, f.field.p()), zero)).collect()
}

/// The sha256 of an atom's canonical text (an operand's digest).
#[must_use]
pub fn operand_sha256(a: &symbolica::atom::Atom) -> String {
    use symbolica::atom::AtomCore;
    crate::group_graphs::sha256_hex(a.to_canonical_string().as_bytes())
}

fn integrate(d: Density) -> Res<LocalFunctional> {
    LocalFunctional::integrate(d).map_err(layer)
}

/// `a - b`.
///
/// # Errors
///
/// The functional layer's.
pub fn difference(a: &LocalFunctional, b: &LocalFunctional) -> Res<LocalFunctional> {
    integrate(a.density() - b.density())
}

/// `sum parts`.
///
/// # Errors
///
/// The functional layer's.
pub fn sum(parts: &[&LocalFunctional]) -> Res<LocalFunctional> {
    let mut d = Density::zero();
    for p in parts {
        d = &d + p.density();
    }
    integrate(d)
}

/// The comparison of `a` with `b` (module docs): bytes, then expansion and renaming, then BOTH deciders.
///
/// # Errors
///
/// `FieldsDisagree` (two prime fields answer differently); the functional layer's.
pub fn compare(model: &Model, decider: &dyn Decider, a: &LocalFunctional, b: &LocalFunctional, what: &str) -> Res<Comparison> {
    use symbolica::atom::AtomCore;
    let mut out = Comparison {
        what: what.to_owned(),
        outcome: Outcome::Equal,
        route: String::new(),
        fields: Vec::new(),
        operand: None,
    };
    let (ta, tb) = (a.density().expression().to_canonical_string(), b.density().expression().to_canonical_string());
    // the operand of every decision, exact ones too: the digest of the two sides' canonical texts
    out.operand = Some(crate::group_graphs::sha256_hex(format!("{ta}\n{tb}").as_bytes()));
    if ta == tb {
        out.route = "bytes".into();
        return Ok(out);
    }
    let d = difference(a, b)?;
    if d.is_zero() {
        out.route = "expansion and renaming".into();
        return Ok(out);
    }
    let ans = decider.answer(model, &d, what);
    out.operand = Some(operand_sha256(d.density().expression()));
    if let Some(r) = &ans.fields_refusal {
        return Err(QualError::FieldsDisagree { what: what.to_owned(), fields: r.clone() });
    }
    let answered: BTreeSet<bool> = ans.fields.iter().filter_map(|(_, z)| *z).collect();
    if answered.len() > 1 {
        return Err(QualError::FieldsDisagree {
            what: what.to_owned(),
            fields: ans
                .fields
                .iter()
                .map(|(f, z)| format!("{f}: {z:?}"))
                .collect::<Vec<_>>()
                .join("; "),
        });
    }
    out.fields = ans.fields.clone();
    let said: Vec<Option<bool>> = ans.deciders.iter().map(|(_, z)| *z).collect();
    if said.len() >= 2 && said.iter().all(|z| *z == Some(true)) {
        out.route = "both deciders".into();
    } else if said.len() >= 2 && said.iter().all(|z| *z == Some(false)) {
        out.outcome = Outcome::Different;
        out.route = format!("both deciders: a non-zero witness ({})", ans.record);
    } else {
        out.outcome = Outcome::Undecided;
        out.route = format!(
            "UndecidedOneDecider: {} ({})",
            ans.deciders
                .iter()
                .map(|(n, z)| format!("{n}: {}", z.map_or("no answer", |z| if z { "zero" } else { "non-zero" })))
                .collect::<Vec<_>>()
                .join(", "),
            ans.record
        );
    }
    Ok(out)
}

// ============================================================================================ readouts

/// The readouts of one graph's (or one class's) data that the comparison reads.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Readouts {
    /// The projected constant (ghost-number-one data only): direct `c[0, 0]`; B\* `P finite() = P sum_(k>=1) c[k, k]`.
    pub constant: Option<LocalFunctional>,
    /// The open poles, `j = 1..=order`: direct `c[0, j]`; B\* `pole(j) = sum_(k - r = j) c[r, k]`.
    pub poles: BTreeMap<u32, LocalFunctional>,
}

impl Readouts {
    /// The readouts' names and values, the constant first.
    #[must_use]
    pub fn named(&self) -> Vec<(String, &LocalFunctional)> {
        let mut out = Vec::new();
        if let Some(c) = &self.constant {
            out.push(("constant".to_owned(), c));
        }
        for (j, p) in &self.poles {
            out.push((format!("pole {j}"), p));
        }
        out
    }
}

/// `P f`: the four-dimensional limit (`Density::four_dimensional_limit`, the projection the restoring solve and C3
/// apply).
///
/// # Errors
///
/// The functional layer's.
pub fn projected(model: &Model, f: &LocalFunctional) -> Res<LocalFunctional> {
    integrate(f.density().four_dimensional_limit(model.fields()).map_err(layer)?)
}

fn key<'a>(keys: &'a BTreeMap<ClassKey, LocalFunctional>, k: ClassKey, what: &str) -> Res<&'a LocalFunctional> {
    keys.get(&k).ok_or_else(|| QualError::MissingKey {
        what: what.to_owned(),
        key: k,
    })
}

/// B\*'s readouts of fitted tagged keys of order `order` (module docs).
///
/// # Errors
///
/// `MissingKey`; the functional layer's.
pub fn bstar_readouts(
    model: &Model,
    keys: &BTreeMap<ClassKey, LocalFunctional>,
    order: u32,
    ghost_one: bool,
    what: &str,
) -> Res<Readouts> {
    let mut out = Readouts::default();
    for j in 1..=order {
        let parts: Vec<&LocalFunctional> =
            (j..=order).map(|k| key(keys, (k - j, k), what)).collect::<Res<_>>()?;
        out.poles.insert(j, sum(&parts)?);
    }
    if ghost_one {
        let parts: Vec<&LocalFunctional> = (1..=order).map(|k| key(keys, (k, k), what)).collect::<Res<_>>()?;
        out.constant = Some(projected(model, &sum(&parts)?)?);
    }
    Ok(out)
}

/// The direct readouts of fitted direct keys of order `order`: `pole(j) = c[0, j]`, `constant() = c[0, 0]`.
///
/// # Errors
///
/// `MissingKey`.
pub fn direct_readouts(keys: &BTreeMap<ClassKey, LocalFunctional>, order: u32, ghost_one: bool, what: &str) -> Res<Readouts> {
    let mut out = Readouts::default();
    for j in 1..=order {
        out.poles.insert(j, key(keys, (0, j), what)?.clone());
    }
    if ghost_one {
        out.constant = Some(key(keys, (0, 0), what)?.clone());
    }
    Ok(out)
}

// ============================================================================================ graph kinds

/// The heads of a hatted object in a value text.
pub const HATTED_HEADS: [&str; 6] = ["PiHat", "phat", "mink(dh", "mink(UFO::{}::dh", "ghat", "gammahat"];

/// The census rule on a RAW B\* engine record (the field `elements`): the root is an element with the largest loop
/// count; a source child is an element with fewer loops and ghost number 1; it is FLAGGED if one of its keys has
/// `r > k`, or `r == k` with a value text holding a hatted head ([`HATTED_HEADS`]). True if some source child is
/// flagged (kind (a): its input differs between the schemes).
///
/// # Errors
///
/// `RecordMalformed` (no elements, a key without `r`, `k`, `value`).
pub fn census_flagged(raw: &Value) -> Res<bool> {
    let id = raw["id"].as_str().unwrap_or("?").to_owned();
    let bad = |d: &str| QualError::RecordMalformed {
        what: format!("record {id}"),
        detail: d.to_owned(),
    };
    let els = raw["elements"].as_array().ok_or_else(|| bad("no elements"))?;
    let loops = |e: &Value| e["loops"].as_u64();
    let top = els.iter().filter_map(loops).max().ok_or_else(|| bad("no element with loops"))?;
    for e in els {
        let l = loops(e).ok_or_else(|| bad("an element without loops"))?;
        if l == top || e["ghost_number"].as_i64() != Some(1) {
            continue;
        }
        for kv in e["value"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
            let (r, k) = (kv["r"].as_i64(), kv["k"].as_i64());
            let (Some(r), Some(k)) = (r, k) else { return Err(bad("a key without r or k")) };
            let text = kv["value"].as_str().ok_or_else(|| bad("a key without its value text"))?;
            if r > k || (r == k && HATTED_HEADS.iter().any(|h| text.contains(h))) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The kind of a graph in the comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// A paired two-loop graph with a flagged source child (its input differs): enters `F`.
    Flagged,
    /// Every other paired graph but the source pairs (the one-loop `Delta1` family included): the gate, `U`.
    Unchanged,
    /// A paired fermion source graph (`a^(1)` against B\*'s fermion `hatDelta1`): the gate, `A`.
    SourcePair,
}

impl Kind {
    /// The spelling in reports.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Flagged => "flagged",
            Self::Unchanged => "unchanged",
            Self::SourcePair => "source_pair",
        }
    }

    /// True for the graphs of the per-graph gate (unchanged input).
    #[must_use]
    pub fn gated(self) -> bool {
        matches!(self, Self::Unchanged | Self::SourcePair)
    }
}

// ============================================================================================ flagged constants

/// The field of a DIRECT raw record stating the status of its projected constant's flagged groups: the
/// [`crate::direct_admission::FLAGGED_GROUPS_FIELD`], its statuses [`crate::direct_admission::FlaggedGroups`]
/// (`no_flagged_group`, `flagged_all_resolved`: the READER found every group zero, information only, one decider;
/// `unresolved`). The field of the retained flagged groups is the
/// [`crate::direct_admission::RETAINED_GROUPS_FIELD`] (entries `graph`, `r`, `k`, `factor`, `terms`,
/// `reader_outcome`). one definition each, in the module.
pub use crate::direct_admission::{FLAGGED_GROUPS_FIELD as CONSTANT_STATUS_FIELD, RETAINED_GROUPS_FIELD};

/// One retained flagged group of a direct constant.
#[derive(Clone, Debug, PartialEq)]
pub struct FlaggedGroup {
    /// The graph.
    pub graph: String,
    /// The coordinate: the key `(r, k)` and the group's non-local factor (as written).
    pub coordinate: Value,
    /// The terms' text (as written).
    pub terms: Value,
    /// The reader's outcome, information only (as written).
    pub reader: Value,
    /// Resolved: BOTH deciders of the gate (`zero-reader-gate`) returned zero. That gate is not on this base, so no
    /// group is resolved here (the reader's own `zero` is one decider).
    pub resolved: bool,
}

impl FlaggedGroup {
    /// The line of the run's file of retained groups.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"graph": self.graph, "coordinate": self.coordinate, "terms": self.terms,
               "reader_outcome": self.reader, "resolved": self.resolved})
    }
}

/// The retained flagged groups of a direct raw record's constant (the fields [`CONSTANT_STATUS_FIELD`] and
/// [`RETAINED_GROUPS_FIELD`]): both fields required; every entry of the constant `(0, 0)` and of this graph, with its
/// factor, terms and reader's outcome; the status the one the groups imply (none: `no_flagged_group`; every reader's
/// outcome `zero`: `flagged_all_resolved`; else `unresolved`). A record whose locality flag is raised (a flag of
/// `engine_sets::CHECK_FLAGS` true in `checks`) and that names no group is refused. No group is `resolved` (see
/// [`FlaggedGroup::resolved`]).
///
/// # Errors
///
/// `FlaggedWithoutGroups`, `RecordMalformed`.
pub fn flagged_constant_groups(raw: &Value) -> Res<Vec<FlaggedGroup>> {
    let graph = raw["id"].as_str().unwrap_or("?").to_owned();
    let bad = |d: String| QualError::RecordMalformed { what: format!("record {graph}"), detail: d };
    // every flag a boolean: a missing or non-boolean flag is no "not raised"
    let mut raised = false;
    for f in crate::engine_sets::CHECK_FLAGS {
        match raw["checks"][f].as_bool() {
            Some(b) => raised |= b,
            None => return Err(bad(format!("checks.{f} is missing or not a boolean"))),
        }
    }
    let status = raw
        .get(CONSTANT_STATUS_FIELD)
        .and_then(Value::as_str)
        .ok_or_else(|| bad(format!("no {CONSTANT_STATUS_FIELD} (a direct record states its constant's flagged groups)")))?;
    if crate::direct_admission::FlaggedGroups::from_label(status).is_none() {
        let all = crate::direct_admission::FlaggedGroups::ALL.map(crate::direct_admission::FlaggedGroups::label);
        return Err(bad(format!("{CONSTANT_STATUS_FIELD} {status:?} is not one of {all:?}")));
    }
    let list = raw
        .get(RETAINED_GROUPS_FIELD)
        .and_then(Value::as_array)
        .ok_or_else(|| bad(format!("no {RETAINED_GROUPS_FIELD} list")))?;
    let mut out = Vec::new();
    for (n, g) in list.iter().enumerate() {
        let need = |k: &str| g.get(k).cloned().ok_or_else(|| bad(format!("{RETAINED_GROUPS_FIELD}[{n}]: no {k}")));
        let (r, k) = (need("r")?, need("k")?);
        if r != json!(0) || k != json!(0) {
            return Err(bad(format!("{RETAINED_GROUPS_FIELD}[{n}]: a group of the key ({r}, {k}), not of the constant (0, 0)")));
        }
        if need("graph")? != json!(graph) {
            return Err(bad(format!("{RETAINED_GROUPS_FIELD}[{n}]: a group of another graph")));
        }
        out.push(FlaggedGroup {
            graph: graph.clone(),
            coordinate: json!({"r": r, "k": k, "factor": need("factor")?}),
            terms: need("terms")?,
            reader: need("reader_outcome")?,
            resolved: false,
        });
    }
    let implied = if out.is_empty() {
        "no_flagged_group"
    } else if out.iter().all(|g| g.reader == json!("zero")) {
        "flagged_all_resolved"
    } else {
        "unresolved"
    };
    if implied != status {
        return Err(bad(format!("FlaggedStatusInconsistent: {CONSTANT_STATUS_FIELD} {status:?}, its groups imply {implied:?}")));
    }
    if raised && out.is_empty() {
        return Err(QualError::FlaggedWithoutGroups { graph });
    }
    Ok(out)
}

/// The three flagged-group counts over the constants of a run's ghost-one graphs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ConstantCounts {
    /// Constants with no flagged group.
    pub no_flagged_group: u64,
    /// Constants whose flagged groups are all resolved.
    pub all_resolved: u64,
    /// Constants with an unresolved group (each refused by the gate).
    pub unresolved: u64,
    /// Ghost-one graphs certified `zero_convergent_root` (no computed constant; counted apart).
    pub zero_convergent_root: u64,
    /// Ghost-one graphs neither `ok` with a `complete` constant of the direct key form nor `zero_convergent_root`.
    pub not_counted: u64,
}

impl ConstantCounts {
    /// Counts one constant's groups.
    pub fn count(&mut self, groups: &[FlaggedGroup]) {
        if groups.is_empty() {
            self.no_flagged_group += 1;
        } else if groups.iter().all(|g| g.resolved) {
            self.all_resolved += 1;
        } else {
            self.unresolved += 1;
        }
    }

    /// The JSON.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"constants_with_no_flagged_group": self.no_flagged_group,
               "constants_with_flagged_groups_all_resolved": self.all_resolved,
               "constants_with_an_unresolved_group": self.unresolved,
               "zero_convergent_roots": self.zero_convergent_root,
               "graphs_not_counted": self.not_counted,
               "rule": "a constant is counted only on a record with status ok, certificate complete and key form bmhv_direct/1"})
    }
}

// ============================================================================================ writer receipts

/// The receipts file of one engine process in a chunk directory.
pub const WRITER_RECEIPTS_FILE: &str = "writer_receipts.jsonl";

/// Its seal, written by the chunk wrapper after the process exited.
pub const WRITER_RECEIPT_SEAL: &str = "writer_receipts.receipt.json";

/// The receipt format.
pub const WRITER_RECEIPT_FORMAT: &str = "writer-receipt/1";

/// The verdict on one erased term.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ErasureVerdict {
    /// Both deciders of the checker say ZERO.
    Zero,
    /// Anything else: undecided by either, a disagreement, no checker (the reason).
    Undecided(String),
}

/// One term the key writer erased.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Erasure {
    /// The graph (the call's `graph`).
    pub graph: String,
    /// The key.
    pub key: (i64, i64),
    /// `symbolic` or `numeric`.
    pub test: String,
    /// The original atom handed to the writer.
    pub input: String,
    /// The verdict.
    pub verdict: ErasureVerdict,
}

/// The decider of erased terms: the two-decider checker (`wz2` and `wzb`) behind ONE function;
/// [`NoErasureChecker`] until it is merged.
pub trait ErasureChecker: Sync {
    /// The verdict on the erased `input` of key `key`.
    fn verdict(&self, key: (i64, i64), input: &str) -> ErasureVerdict;
}

/// No checker on this base: every erased term is undecided (never "undecided = zero").
pub struct NoErasureChecker;

impl ErasureChecker for NoErasureChecker {
    fn verdict(&self, _: (i64, i64), _: &str) -> ErasureVerdict {
        ErasureVerdict::Undecided("WriterCheckerNotOnBase: the checker of the writer's receipts is not built".into())
    }
}

/// The receipts of one class of a direct run: what is missing or broken (by name) and every erased term with its verdict.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct WriterCheck {
    /// Missing or broken receipts (named: chunk and reason, or a graph without its graph-key call).
    pub missing: Vec<String>,
    /// Every erased term.
    pub erasures: Vec<Erasure>,
    /// Calls read.
    pub calls: u64,
}

impl WriterCheck {
    /// The JSON.
    #[must_use]
    pub fn to_json(&self) -> Value {
        let zero = self.erasures.iter().filter(|e| e.verdict == ErasureVerdict::Zero).count();
        json!({"checked": true, "calls": self.calls, "missing_or_broken": self.missing,
               "erased": self.erasures.len(), "erased_at_00": self.erasures.iter().filter(|e| e.key == (0, 0)).count(),
               "erased_zero_by_both": zero,
               "undecided": self.erasures.iter().filter(|e| e.verdict != ErasureVerdict::Zero)
                   .map(|e| json!({"graph": e.graph, "key": [e.key.0, e.key.1], "test": e.test, "input": e.input,
                                   "verdict": match &e.verdict { ErasureVerdict::Zero => String::new(), ErasureVerdict::Undecided(r) => r.clone() }}))
                   .collect::<Vec<_>>()})
    }
}

/// The production sites of the key writer (`writer_receipts::sites::ALL`): a call at another site, the untagged
/// one among them, is refused by name.
pub const WRITER_SITES: [&str; 13] = [
    "graph_keys", "element_value", "element_before_mass_id", "root_before_mass_id", "root_identified", "checks_c1",
    "checks_tagged", "blocks_canonical_keys", "relabel", "group_sum", "class_sum", "class_sum_empty", "compare_records",
];

/// The engine's output beside its receipts (the wrapper's seal binds it: `output_bytes`, `output_sha256`).
pub const ENGINE_OUTPUT: &str = "records.jsonl";

/// A class sum's output beside its receipts at the barrier.
pub const CLASS_SUM_OUTPUT: &str = "class_record.json";

/// The size and sha256 of a file, streamed.
fn file_digest(p: &std::path::Path) -> std::io::Result<(u64, String)> {
    use sha2::Digest;
    let mut f = std::io::BufReader::new(std::fs::File::open(p)?);
    let mut h = sha2::Sha256::new();
    let n = std::io::copy(&mut f, &mut h)?;
    Ok((n, h.finalize().iter().map(|b| format!("{b:02x}")).collect()))
}

/// Reads the receipts of one chunk directory: the seal (`rc` 0, the file's size and sha256, the engine's output
/// `records.jsonl` by its size and sha256), the `end` line (the sha256 of all bytes before it, the counts), the
/// calls `0..N` without a gap, each opened once at a production site and closed (an `abort` is broken), every
/// `erased` line within its call; the graphs (the `parent` of a closed call at the site `graph_keys`) and the erased
/// terms (each given its verdict by `checker`). A problem is a named entry of `missing`, never an error.
#[must_use]
pub fn read_writer_receipts(chunk: &std::path::Path, checker: &dyn ErasureChecker) -> (WriterCheck, BTreeSet<String>) {
    let (w, closed) = read_receipts(chunk, WRITER_RECEIPTS_FILE, WRITER_RECEIPT_SEAL, ENGINE_OUTPUT, checker);
    (w, closed.into_iter().filter(|(s, _)| s == "graph_keys").map(|(_, g)| g).collect())
}

/// The receipts file of a class sum, beside its class record.
pub const CLASS_SUM_RECEIPTS_FILE: &str = "class_sum.writer_receipts.jsonl";

/// Its seal, written by the class sum's wrapper.
pub const CLASS_SUM_RECEIPT_SEAL: &str = "class_sum.writer_receipts.receipt.json";

/// The receipts of the class sum of one class (its class directory `class_dir`, named by the class): required, sealed
/// and complete as an engine's ([`read_writer_receipts`]), its output the class record; at least one closed call at the
/// site `class_sum` or `class_sum_empty` of the class itself (an empty sealed file does not pass); an erased term
/// counts only when both deciders of `checker` say zero.
#[must_use]
pub fn class_sum_receipts(class_dir: &std::path::Path, checker: &dyn ErasureChecker) -> WriterCheck {
    let (mut w, closed) = read_receipts(class_dir, CLASS_SUM_RECEIPTS_FILE, CLASS_SUM_RECEIPT_SEAL, CLASS_SUM_OUTPUT, checker);
    let class = class_dir.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    if !closed.iter().any(|(s, g)| (s == "class_sum" || s == "class_sum_empty") && *g == class) {
        w.missing.push(format!("{}: no closed call of the class sum (site class_sum or class_sum_empty, graph {class})", class_dir.display()));
    }
    w
}

/// A receipts file `file` with its seal `seal_name` in directory `dir`, the seal bound to the process's output `output`
/// in `dir`; the closed calls `(site, name)` whose close reconciles (`keys_in` = `keys_written` + `keys_erased`, every
/// list explicit; `keys_erased` = the call's erased keys, each erased by one or two events, `symbolic` before
/// `numeric`, as the writer omits a key whose display value is zero at both tests); `name` the `parent` at the site
/// `graph_keys` (the record a decoration-qualified graph belongs to), else the graph.
#[allow(clippy::too_many_lines)]
fn read_receipts(dir: &std::path::Path, file: &str, seal_name: &str, output: &str, checker: &dyn ErasureChecker) -> (WriterCheck, BTreeSet<(String, String)>) {
    let mut out = WriterCheck::default();
    let mut closed_calls = BTreeSet::new();
    let name = dir.display().to_string();
    let mut missing: Vec<String> = Vec::new();
    let Ok(bytes) = std::fs::read(dir.join(file)) else {
        missing.push(format!("no {file}"));
        out.missing = missing.iter().map(|m| format!("{name}: {m}")).collect();
        return (out, closed_calls);
    };
    let seal: Option<Value> = std::fs::read(dir.join(seal_name)).ok().and_then(|b| serde_json::from_slice(&b).ok());
    match &seal {
        None => missing.push(format!("no readable {seal_name}")),
        Some(s) => {
            if s["rc"] != json!(0) {
                missing.push(format!("the process's rc is {}", s["rc"]));
            }
            if s["bytes"].as_u64() != Some(bytes.len() as u64) || s["sha256"].as_str() != Some(crate::group_graphs::sha256_hex(&bytes).as_str()) {
                missing.push("the seal's size or sha256 is not the file's".into());
            }
            // the seal binds the process's output (no receipt transplanted across chunks)
            match file_digest(&dir.join(output)) {
                Ok((n, h)) => {
                    if s["output_bytes"].as_u64() != Some(n) || s["output_sha256"].as_str() != Some(h.as_str()) {
                        missing.push(format!("the seal's output_bytes or output_sha256 is not that of {output}"));
                    }
                }
                Err(e) => missing.push(format!("the output {output} is not readable: {e}")),
            }
        }
    }
    let Ok(text) = std::str::from_utf8(&bytes) else {
        missing.push("not UTF-8".into());
        out.missing = missing.iter().map(|m| format!("{name}: {m}")).collect();
        return (out, closed_calls);
    };
    let mut offset = 0usize;
    let mut next_call = 0u64;
    // per open call: its site, its graph (the parent at graph_keys), its keys_in, its erased events (key, test)
    #[allow(clippy::type_complexity)]
    let mut calls: BTreeMap<u64, (String, String, Vec<Value>, Vec<(Value, String)>)> = BTreeMap::new();
    let mut erasures = 0u64;
    let mut end: Option<(Value, usize)> = None;
    for line in text.split_inclusive('\n') {
        let start = offset;
        offset += line.len();
        if end.is_some() {
            missing.push("a line after the end line".into());
            break;
        }
        let Ok(v) = serde_json::from_str::<Value>(line.trim_end()) else {
            missing.push(format!("an unreadable line at byte {start}"));
            continue;
        };
        let call = v["call"].as_u64();
        match v["event"].as_str() {
            Some("open") => {
                if v["v"] != WRITER_RECEIPT_FORMAT {
                    missing.push(format!("an open line not of {WRITER_RECEIPT_FORMAT}"));
                }
                if call != Some(next_call) {
                    missing.push(format!("call {call:?} opened where {next_call} was due (a gap)"));
                }
                next_call += 1;
                let site = v["site"].as_str().unwrap_or("").to_owned();
                if !WRITER_SITES.contains(&site.as_str()) {
                    missing.push(format!("call {call:?} at the site {:?}, not a production site of the writer (an untagged call is refused)", v["site"]));
                }
                let g = v["graph"].as_str().unwrap_or("").to_owned();
                let mut who = g.clone();
                if site == "graph_keys" {
                    // the record of the graph: `parent` (G before `/decoration`)
                    match v["parent"].as_str() {
                        Some(p) if g == p || g.starts_with(&format!("{p}/")) => who = p.to_owned(),
                        _ => missing.push(format!("call {call:?} (graph {g}): no parent of which the graph is the record or a decoration")),
                    }
                }
                let Some(keys_in) = v["keys_in"].as_array().cloned() else {
                    missing.push(format!("call {call:?}: no explicit keys_in list"));
                    continue;
                };
                if let Some(c) = call {
                    if calls.contains_key(&c) {
                        missing.push(format!("call {c} opened twice"));
                    }
                    calls.insert(c, (site, who, keys_in, Vec::new()));
                }
            }
            Some("erased") => {
                erasures += 1;
                let key = (v["key"][0].as_i64(), v["key"][1].as_i64());
                let test = v["test"].as_str().unwrap_or("").to_owned();
                match (call.and_then(|c| calls.get_mut(&c)), key, v["input"].as_str()) {
                    (Some(c), (Some(r), Some(k)), Some(input)) if test == "symbolic" || test == "numeric" => {
                        c.3.push((json!([r, k]), test.clone()));
                        let verdict = checker.verdict((r, k), input);
                        out.erasures.push(Erasure { graph: c.1.clone(), key: (r, k), test, input: input.to_owned(), verdict });
                    }
                    _ => missing.push(format!("an erased line outside an open call, without key and input, or of a test other than symbolic or numeric (call {call:?})")),
                }
            }
            Some("close") => match call.and_then(|c| calls.remove(&c).map(|x| (c, x))) {
                None => missing.push(format!("call {call:?} closed and not open")),
                Some((c, (site, who, keys_in, erased))) => {
                    let sorted = |mut x: Vec<Value>| {
                        x.sort_by_key(|k| k.to_string());
                        x
                    };
                    let (Some(written), Some(erased_listed)) = (v["keys_written"].as_array().cloned(), v["keys_erased"].as_array().cloned()) else {
                        missing.push(format!("call {c} ({who}, site {site}): no explicit keys_written and keys_erased lists"));
                        continue;
                    };
                    // the erased keys, each by one or two events (symbolic, then numeric; never twice the same test)
                    let mut by_key: BTreeMap<String, (Value, Vec<String>)> = BTreeMap::new();
                    for (k, t) in erased {
                        by_key.entry(k.to_string()).or_insert_with(|| (k.clone(), Vec::new())).1.push(t);
                    }
                    let tests_ok = by_key.values().all(|(_, t)| {
                        let t: Vec<&str> = t.iter().map(String::as_str).collect();
                        matches!(t.as_slice(), ["symbolic"] | ["numeric"] | ["symbolic", "numeric"])
                    });
                    let erased_keys: Vec<Value> = by_key.into_values().map(|(k, _)| k).collect();
                    let mut out_keys = written.clone();
                    out_keys.extend(erased_listed.iter().cloned());
                    if !tests_ok {
                        missing.push(format!("call {c} ({who}, site {site}): a key erased by two events of one test, or numeric before symbolic"));
                    } else if sorted(out_keys) != sorted(keys_in) || sorted(erased_listed) != sorted(erased_keys) {
                        missing.push(format!("call {c} ({who}, site {site}): the close's keys_written and keys_erased do not reconcile with keys_in and the call's erased keys"));
                    } else {
                        closed_calls.insert((site, who));
                    }
                }
            },
            Some("abort") => missing.push(format!("call {call:?} aborted: {}", v["error"])),
            Some("end") => end = Some((v, start)),
            other => missing.push(format!("an unknown event {other:?}")),
        }
    }
    out.calls = next_call;
    if !calls.is_empty() {
        missing.push(format!("{} call(s) never closed", calls.len()));
    }
    match end {
        None => missing.push("no end line (a truncated file)".into()),
        Some((e, at)) => {
            if e["bytes_before"].as_u64() != Some(at as u64) || e["sha256_before"].as_str() != Some(crate::group_graphs::sha256_hex(&bytes[..at]).as_str()) {
                missing.push("the end line's digest is not that of the bytes before it".into());
            }
            if e["calls"].as_u64() != Some(next_call) || e["erasures"].as_u64() != Some(erasures) {
                missing.push("the end line's counts are not the file's".into());
            }
            if let Some(s) = &seal
                && (s["calls"].as_u64() != Some(next_call) || s["erasures"].as_u64() != Some(erasures))
            {
                missing.push("the seal's counts are not the file's".into());
            }
        }
    }
    out.missing = missing.iter().map(|m| format!("{name}: {m}")).collect();
    (out, closed_calls)
}

/// The receipts of a class of a direct run: every chunk directory read ([`read_writer_receipts`]) and every graph of the
/// class with a call of the writer (its graph key), else a named entry of `missing`.
#[must_use]
pub fn class_writer_check(chunks: &[std::path::PathBuf], graphs: &BTreeSet<String>, checker: &dyn ErasureChecker) -> WriterCheck {
    let mut out = WriterCheck::default();
    let mut seen = BTreeSet::new();
    for c in chunks {
        let (w, g) = read_writer_receipts(c, checker);
        out.missing.extend(w.missing);
        out.erasures.extend(w.erasures);
        out.calls += w.calls;
        seen.extend(g);
    }
    let without: Vec<&String> = graphs.iter().filter(|g| !seen.contains(*g)).collect();
    if !without.is_empty() {
        out.missing.push(format!("{} graph(s) without a closed call of the writer at the site graph_keys: {:?}", without.len(), without.iter().take(5).collect::<Vec<_>>()));
    }
    out
}

// ============================================================================================ class bases (Qb-1)

/// The comparison of the direct run's class bases with B\*'s, class by class: every class of either file on both
/// sides; per class the status, legs, heads, conventions and concrete model equal, the basis equal BY VALUE (the parsed
/// basis and its content digest) and the direct line bound to the direct model (its file's sha256, FeynKit fingerprint
/// and index-model fingerprint, which covers the rules and so differs from B\*'s as the file does); the graph counts on
/// both sides, the difference listed (the dropped B\*-only graphs). `pass`: no difference beyond the graph counts and
/// the model binding.
///
/// # Errors
///
/// A line the strict reader refuses.
pub fn compare_bases(
    direct: &str,
    bstar: &str,
    direct_model_sha256: &str,
    direct_fingerprint: &str,
    direct_index_model_sha256: &str,
) -> Res<Value> {
    use crate::networks::formats::ClassBasisLine;
    let read = |text: &str, what: &str| -> Res<BTreeMap<String, (ClassBasisLine, Value)>> {
        let mut out = BTreeMap::new();
        for (n, l) in text.lines().filter(|l| !l.trim().is_empty()).enumerate() {
            let v: Value = serde_json::from_str(l).map_err(|e| QualError::InputUnreadable {
                what: format!("{what} line {}", n + 1),
                detail: e.to_string(),
            })?;
            let line = ClassBasisLine::read(&v).map_err(|e| QualError::InputUnreadable {
                what: format!("{what} line {}", n + 1),
                detail: e.0,
            })?;
            if out.insert(line.class.clone(), (line, v)).is_some() {
                return Err(QualError::RecordMalformed { what: what.to_owned(), detail: format!("class line {} twice", n + 1) });
            }
        }
        Ok(out)
    };
    let d = read(direct, "the direct class bases")?;
    let b = read(bstar, "B*'s class bases")?;
    let classes: BTreeSet<&String> = d.keys().chain(b.keys()).collect();
    let (mut same, mut differ, mut one_sided) = (Vec::new(), Vec::new(), Vec::new());
    let (mut count_differs, mut binding) = (Vec::new(), Vec::new());
    let mut with_primes = 0usize;
    for c in classes {
        let (Some((ld, vd)), Some((lb, _))) = (d.get(c), b.get(c)) else {
            one_sided.push(json!({"class": c, "direct": d.contains_key(c), "bstar": b.contains_key(c)}));
            continue;
        };
        if vd.get(crate::networks::formats::CLASS_LINE_PRIMES_KEY).is_some() {
            with_primes += 1;
        }
        let mut why = Vec::new();
        if ld.status != lb.status {
            why.push(format!("status {} vs {}", ld.status, lb.status));
        }
        if ld.legs != lb.legs {
            why.push("legs".to_owned());
        }
        if ld.heads != lb.heads {
            why.push("heads".to_owned());
        }
        if ld.conventions != lb.conventions {
            why.push("conventions".to_owned());
        }
        if ld.concrete_model != lb.concrete_model {
            why.push("concrete model".to_owned());
        }
        if ld.networks_only != lb.networks_only {
            why.push("networks-only mode".to_owned());
        }
        match (&ld.basis, &lb.basis) {
            (None, None) => {}
            (Some(x), Some(y)) => {
                if x != y || x.content_sha256() != y.content_sha256() {
                    why.push("basis".to_owned());
                }
            }
            _ => why.push("basis on one side only".to_owned()),
        }
        // the model binding (the index model's fingerprint covers the model's rules, so it differs from B*'s exactly as
        // the model file does: bound to the direct model's own, never compared with B*'s)
        if ld.model_file_sha256 != direct_model_sha256
            || ld.model_fingerprint != direct_fingerprint
            || ld.index_model_sha256 != direct_index_model_sha256
        {
            binding.push(json!({"class": c, "model_file_sha256": ld.model_file_sha256, "model_fingerprint": ld.model_fingerprint,
                "index_model_sha256": ld.index_model_sha256}));
        }
        if ld.counts.graphs != lb.counts.graphs {
            count_differs.push(json!({"class": c, "bstar_graphs": lb.counts.graphs, "direct_graphs": ld.counts.graphs,
                "difference": i128::from(lb.counts.graphs) - i128::from(ld.counts.graphs)}));
        }
        if why.is_empty() {
            same.push(c.clone());
        } else {
            differ.push(json!({"class": c, "differs_in": why, "graph_counts_equal": ld.counts.graphs == lb.counts.graphs}));
        }
    }
    let pass = differ.is_empty() && one_sided.is_empty() && binding.is_empty();
    Ok(json!({
        "schema": REPORT_SCHEMA, "kind": "bases",
        "classes": {"direct": d.len(), "bstar": b.len(), "equal_bases": same.len(), "differ": differ, "one_sided": one_sided},
        "graph_counts_differ": count_differs,
        "graph_counts_equal_and_bases_equal": same.iter().filter(|c| d[*c].0.counts.graphs == b[*c].0.counts.graphs).count(),
        "direct_lines_not_bound_to_the_direct_model": binding,
        "direct_lines_with_basis_primes": with_primes,
        "pass": pass,
    }))
}

// ============================================================================================ stores

/// The entries a direct store of order `order` must share with the accepted store.
#[must_use]
pub fn required_entries(order: u32) -> Vec<String> {
    (1..=order).flat_map(|l| [format!("deltaS{l}"), format!("DeltaS{l}")]).collect()
}

/// The B\*-only entries of an accepted store (bookkeeping B\*: never in a direct store), by prefix.
pub const BSTAR_ONLY_PREFIXES: [&str; 4] = ["hatDelta", "E", "Lambda", "deltaS1_eta"];

fn bstar_only_entry(name: &str) -> bool {
    // the tag's own entries of every order (`deltaS<l>_eta`), besides the named prefixes
    if name.starts_with("deltaS") && name.ends_with("_eta") {
        return true;
    }
    BSTAR_ONLY_PREFIXES.iter().any(|p| {
        if *p == "E" {
            name.len() > 1 && name.starts_with('E') && name[1..].bytes().all(|b| b.is_ascii_digit())
        } else {
            name.starts_with(p)
        }
    })
}

/// The terms of the direct store (every entry) and of the accepted store (the entries the direct store shares, B\*-only
/// ones apart) in a class outside the model's fit list of the entry's ghost number (`hatDelta`, `Lambda`: 1, else 0),
/// as `side entry key class`.
///
/// # Errors
///
/// The enumeration's and the loop factor's refusals.
pub fn classes_outside_fit_list(model: &Model, direct: &OrderStore, accepted: &OrderStore) -> Res<Vec<String>> {
    let every = [
        crate::orders::model_fit_classes(model, 0).map_err(|e| QualError::Layer(e.to_string()))?,
        crate::orders::model_fit_classes(model, 1).map_err(|e| QualError::Layer(e.to_string()))?,
    ];
    let canon = |mut c: Vec<String>| {
        c.sort();
        c
    };
    let mut out = Vec::new();
    for (side, store) in [("direct", direct), ("accepted", accepted)] {
        for e in store.entries() {
            if side == "accepted" && (bstar_only_entry(&e.name) || direct.entry(&e.name).is_none()) {
                continue;
            }
            let g = usize::from(e.name.starts_with("hatDelta") || e.name.starts_with("Lambda"));
            let mine: BTreeSet<Vec<String>> = every[g].iter().cloned().map(canon).collect();
            for key in e.laurent.keys() {
                let f = crate::brst::without_loop_factor(model.fields(), &e.coefficient(*key), e.loop_order.max(1))
                    .map_err(|x| QualError::Layer(format!("{side} {} {key:?}: {x}", e.name)))?;
                for (c, v) in f.by_class().map_err(|x| QualError::Layer(x.to_string()))? {
                    let c = canon(c);
                    if !v.is_zero() && !mine.contains(&c) {
                        out.push(format!("{side} {} {key:?} {}", e.name, c.join(" ")));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The direct store of order `order` against the accepted store BY VALUE (`mu_ladder::order1::compare_stores`: per
/// entry, key and class by the crate's one zero decision, equal only when both deciders agree), with the rule of the
/// qualification: every entry of [`required_entries`] present on BOTH sides; the accepted store's one-sided entries
/// only B\*-only ones (listed by name), the direct store's none; nothing differs, nothing undecided.
///
/// # Errors
///
/// `MissingStoreEntry`; the comparison's refusals.
pub fn compare_order_store(model: &Model, direct: &OrderStore, accepted: &OrderStore, order: u32) -> Res<Value> {
    for name in required_entries(order) {
        if direct.entry(&name).is_none() {
            return Err(QualError::MissingStoreEntry { side: "direct".into(), name });
        }
        if accepted.entry(&name).is_none() {
            return Err(QualError::MissingStoreEntry { side: "accepted".into(), name });
        }
    }
    // every Laurent coefficient of a shared entry on BOTH sides: `compare_stores` walks the first store's keys only,
    // so an accepted coefficient the direct entry lacks (a dropped double pole, an empty DeltaS2) is named here; a
    // required entry without any coefficient is refused too
    let mut key_missing: Vec<String> = Vec::new();
    for a in accepted.entries() {
        let Some(d) = direct.entry(&a.name) else { continue };
        for (k, f) in &a.laurent {
            if !d.laurent.contains_key(k) && !f.is_zero() {
                key_missing.push(format!("{} {k:?}", a.name));
            }
        }
    }
    for name in required_entries(order) {
        if direct.entry(&name).is_some_and(|e| e.laurent.is_empty()) {
            key_missing.push(format!("{name}: no coefficient at all"));
        }
    }
    // every class of a term outside the model's fit list, per side, entry and key: `compare_stores` compares the
    // classes of the list only, so such a term would be neither compared nor reported
    let outside = classes_outside_fit_list(model, direct, accepted)?;
    let r = crate::mu_ladder::order1::compare_stores(model, direct, accepted).map_err(QualError::Layer)?;
    let only_direct: Vec<String> = r["only_in_the_first_store"]
        .as_array()
        .map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_owned)).collect())
        .unwrap_or_default();
    let only_accepted: Vec<String> = r["only_in_the_second_store"]
        .as_array()
        .map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_owned)).collect())
        .unwrap_or_default();
    let unexpected_accepted: Vec<&String> = only_accepted.iter().filter(|n| !bstar_only_entry(n)).collect();
    let mut refusals = Vec::new();
    if !only_direct.is_empty() {
        refusals.push(format!("StoreEntryOneSided: in the direct store only: {only_direct:?}"));
    }
    if !unexpected_accepted.is_empty() {
        refusals.push(format!("StoreEntryOneSided: in the accepted store only, not B*-only: {unexpected_accepted:?}"));
    }
    if r["differ"].as_array().is_some_and(|a| !a.is_empty()) {
        refusals.push("StoresDiffer: an entry, key and class differs by value".to_owned());
    }
    if r["undecided"].as_array().is_some_and(|a| !a.is_empty()) {
        refusals.push("StoresUndecided: an entry, key and class is not decided by both deciders".to_owned());
    }
    if !key_missing.is_empty() {
        refusals.push(format!("StoreKeyMissing: accepted coefficients the direct store lacks: {key_missing:?}"));
    }
    if !outside.is_empty() {
        refusals.push(format!("StoreClassOutsideFitList: {} term(s) in classes the model's fit list does not hold: {:?}", outside.len(), outside.iter().take(10).collect::<Vec<_>>()));
    }
    Ok(json!({
        "schema": REPORT_SCHEMA, "kind": "store", "order": order,
        "required_on_both_sides": required_entries(order),
        "bstar_only_in_the_accepted_store": only_accepted.iter().filter(|n| bstar_only_entry(n)).collect::<Vec<_>>(),
        "comparison": r, "refusals": refusals, "pass": refusals.is_empty(),
    }))
}

// ============================================================================================ verdict

/// The tagged-only checks a direct report credits as `not_applicable`, by name, with the reason (the reasons
/// of `order_loop`).
#[must_use]
pub fn not_applicable() -> Vec<Value> {
    let mut out = vec![json!({"check": "C3", "status": "not_applicable", "reason": crate::order_loop::C3_DIRECT_REASON,
        "replaced_by": "the per-graph gate against B*'s converted readout (required, kind class: gate)"})];
    for c in ["C4", "C6", "C10", "C11"] {
        out.push(json!({"check": c, "status": "not_applicable", "reason": crate::order_loop::TAGGED_ONLY_REASON}));
    }
    out
}

/// The verdict over the parts' reports.
#[derive(Clone, Debug, Default)]
pub struct Verdict {
    /// The class reports (kind `class`).
    pub classes: Vec<Value>,
    /// The rows report (kind `rows`), when computed.
    pub rows: Option<Value>,
    /// The store reports (kind `store`).
    pub stores: Vec<Value>,
    /// The classes the verdict requires (the restoring classes, or a named selection).
    pub required_classes: Vec<String>,
    /// The option-C-against-A report (kind `options`), when computed.
    pub options: Option<Value>,
    /// The decider's prime fields are independent.
    pub independent_fields: bool,
    /// The named gaps of the reports whose decisions were not in the independent fields (their `decider.gap`).
    pub fields_gaps: Vec<String>,
    /// The run's order (every store order `1..=order` is required); 0: the largest order of the class reports.
    pub order: u32,
    /// The full-scope graph-set summary (kind `graph_set`), required.
    pub graph_set: Option<Value>,
    /// Reports the caller saw twice (a kind and class or order given twice): refused by name.
    pub duplicates: Vec<String>,
    /// Why the model file was not compared by value (a gap by name), if so.
    pub model_file_gap: Option<String>,
    /// The pin (sha256 of the bytes read) of the graph-set report: every class report must name it.
    pub graph_set_sha256: Option<String>,
}

/// The provenance pins of one report by name: the models, the runs' gate verdicts, the bases, the plan, the
/// graph set and the order, read from the report's `inputs` by its kind. Two reports of one verdict naming one
/// pin differently are refused (`ProvenanceDiffers`).
#[must_use]
pub fn report_pins(r: &Value) -> BTreeMap<&'static str, String> {
    let mut out = BTreeMap::new();
    let i = &r["inputs"];
    let mut put = |name: &'static str, v: &Value| {
        if !v.is_null() {
            out.insert(name, v.as_str().map_or_else(|| v.to_string(), str::to_owned));
        }
    };
    match r["kind"].as_str() {
        Some("class" | "rows") => {
            put("bstar_model", &i["bstar"]["model"]["sha256"]);
            put("bstar_verdict", &i["bstar"]["verdict"]["sha256"]);
            put("direct_model", &i["direct"]["model"]["sha256"]);
            put("direct_verdict", &i["direct"]["verdict"]["sha256"]);
            put("bases", &i["bases"]);
            put("graph_set", &i["graph_set"]["sha256"]);
            put("plan", &i["plan_sha256"]);
        }
        Some("options") => {
            put("direct_model", &i["model_sha256"]);
            put("bases", &i["bases"]);
        }
        Some("graph_set") => {
            put("bstar_model", &i["bstar_model"]["sha256"]);
            put("direct_model", &i["direct_model"]["sha256"]);
            put("plan", &i["plan"]["sha256"]);
        }
        _ => {}
    }
    // a store report's order is the order of ITS store (1..=L), not the run's
    if r["kind"] != "store" {
        put("order", &r["order"]);
    }
    out
}

/// The direct store's producer is not checked: a named gap of every store report until `direct_closing`'s (N4)
/// provenance is read.
pub const STORE_PROVENANCE_GAP: &str = "DirectStoreProvenanceNotChecked: the direct store's producer provenance (direct_closing, (N4) normalisation) is not checked by this tool; the store is compared by value only";

/// The physical-only qualification is not on this base: a named gap of every verdict.
pub const PHYSICAL_ONLY_GAP: &str = "PhysicalOnlyFormNotOnBase: the qualification in the physical-only form (ExternalSpace::FourDimensional against P_ext of the full direct run, per graph and key, the same DeltaS2 by value) is not built; this verdict is of the full form only";

/// The report kinds whose comparisons take zero decisions (and carry `decider`); the graph set takes none.
pub const DECIDER_KINDS: [&str; 4] = ["class", "rows", "options", "store"];

impl Verdict {
    /// The verdict's JSON: per class the gate, the share and the row; the stores; the counts; `checks_pass` (every
    /// value check passed); `qualified` (`checks_pass`, every required class present, independent fields, the model
    /// file compared, the rows and C's readouts present).
    #[must_use]
    pub fn to_json(&self) -> Value {
        let mut refusals: Vec<String> = Vec::new();
        let mut counts = ConstantCounts::default();
        let mut per_class = BTreeMap::new();
        let (mut compared, mut equal, mut no_partner) = (0u64, 0u64, 0u64);
        for d in &self.duplicates {
            refusals.push(format!("DuplicateReport: {d} (each obligation has exactly one result)"));
        }
        let mut ghost_one: BTreeSet<String> = BTreeSet::new();
        let mut order = self.order;
        for c in &self.classes {
            let id = c["class"].as_str().unwrap_or("?").to_owned();
            if per_class.contains_key(&id) {
                // refused and NOT counted again
                refusals.push(format!("DuplicateReport: class {id} twice"));
                continue;
            }
            if c["ghost_number"] == json!(1) {
                ghost_one.insert(id.clone());
            }
            if self.order == 0 {
                order = order.max(c["order"].as_u64().unwrap_or(0) as u32);
            }
            if c["gate"]["pass"] != json!(true) {
                refusals.push(format!("ClassGateFails: class {id}: the per-graph gate did not pass"));
            }
            if c["ghost_number"] == json!(1) && c["share"]["pass"] != json!(true) {
                refusals.push(format!("ClassShareFails: class {id}: the share identity on the class sums did not pass"));
            }
            compared += c["gate"]["graphs_compared"].as_u64().unwrap_or(0);
            equal += c["gate"]["graphs_equal"].as_u64().unwrap_or(0);
            no_partner += c["gate"]["graphs_with_no_bstar_partner"].as_u64().unwrap_or(0);
            let fc = &c["flagged_constants"];
            counts.no_flagged_group += fc["constants_with_no_flagged_group"].as_u64().unwrap_or(0);
            counts.all_resolved += fc["constants_with_flagged_groups_all_resolved"].as_u64().unwrap_or(0);
            counts.unresolved += fc["constants_with_an_unresolved_group"].as_u64().unwrap_or(0);
            counts.zero_convergent_root += fc["zero_convergent_roots"].as_u64().unwrap_or(0);
            counts.not_counted += fc["graphs_not_counted"].as_u64().unwrap_or(0);
            for r in c["refusals"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
                refusals.push(r.as_str().unwrap_or("?").to_owned());
            }
            per_class.insert(id, json!({"gate": c["gate"]["pass"], "share": c["share"]["pass"]}));
        }
        if self.required_classes.is_empty() {
            refusals.push("RequiredClassesEmpty: the verdict names no required class (--required is mandatory)".into());
        }
        // one provenance across every report: the same models, verdicts, bases, plan, graph set and order
        let mut pins: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
        let all = self.classes.iter().chain(self.rows.iter()).chain(self.stores.iter()).chain(self.options.iter()).chain(self.graph_set.iter());
        for r in all {
            for (k, v) in report_pins(r) {
                pins.entry(k).or_default().insert(v);
            }
        }
        if let Some(g) = &self.graph_set_sha256 {
            pins.entry("graph_set").or_default().insert(g.clone());
        }
        if self.order != 0 {
            pins.entry("order").or_default().insert(self.order.to_string());
        }
        for (k, vs) in &pins {
            if vs.len() > 1 {
                refusals.push(format!("ProvenanceDiffers: the reports name {} different {k} pins: {vs:?}", vs.len()));
            }
        }
        let missing: Vec<&String> = self.required_classes.iter().filter(|c| !per_class.contains_key(*c)).collect();
        if !missing.is_empty() {
            refusals.push(format!("RequiredClassMissing: {missing:?}"));
        }
        if no_partner > 0 {
            refusals.push(format!("DirectGraphWithoutPartner: {no_partner} direct graph(s) without a B* partner over the classes"));
        }
        if let Some(r) = &self.rows {
            if r["pass"] != json!(true) {
                refusals.push("RowsFail: a row (i) or a closure (ii) is not equal by bytes, expansion or both deciders".into());
            }
            if r["direct"] != json!(true) {
                refusals.push("RowsNotDirect: the rows report has no direct side (a B*-only dry-run control is not a qualification row)".into());
            }
            let have: BTreeSet<&String> = r["rows"].as_object().map(|m| m.keys().collect()).unwrap_or_default();
            let lacking: Vec<&String> = self.required_classes.iter().filter(|c| ghost_one.contains(*c) && !have.contains(c)).collect();
            if !lacking.is_empty() {
                refusals.push(format!("RowsMissing: the required ghost-one classes {lacking:?} have no row"));
            }
            for (cl, row) in r["rows"].as_object().into_iter().flatten() {
                if let Some(v) = per_class.get_mut(cl) {
                    v["row"] = row["pass"].clone();
                }
            }
        }
        let mut store_orders: BTreeSet<u64> = BTreeSet::new();
        let mut store_gaps: Vec<String> = Vec::new();
        for s in &self.stores {
            let o = s["order"].as_u64().unwrap_or(0);
            if !store_orders.insert(o) {
                refusals.push(format!("DuplicateReport: a store report of order {o} twice"));
            }
            if s["pass"] != json!(true) {
                refusals.push(format!("StoreFails: order {o}: the store comparison did not pass"));
            }
            if let Some(g) = s["provenance_gap"].as_str()
                && !store_gaps.iter().any(|x| x == g)
            {
                store_gaps.push(g.to_owned());
            }
            for r in s["refusals"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
                refusals.push(format!("order {}: {}", s["order"], r.as_str().unwrap_or("?")));
            }
        }
        if !self.stores.is_empty() {
            let lacking: Vec<u32> = (1..=order).filter(|o| !store_orders.contains(&u64::from(*o))).collect();
            if !lacking.is_empty() {
                refusals.push(format!("StoreOrderMissing: no store comparison of order(s) {lacking:?} (every order 1..={order} is required)"));
            }
        }
        // the generated classes of the graph set (both ghost numbers): each has its class report
        let generated: Vec<&str> = self
            .graph_set
            .as_ref()
            .and_then(|g| g["generated_classes"].as_array())
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        if let Some(g) = &self.graph_set {
            if g["generated_classes"].as_array().is_none() {
                refusals.push("GraphSetFails: the graph-set summary lists no generated classes (made by an older tool)".into());
            }
            let lacking: Vec<&&str> = generated.iter().filter(|c| !per_class.contains_key(**c)).collect();
            if !lacking.is_empty() {
                refusals.push(format!("ClassMissingFromVerdict: {} generated class(es) of the graph set have no class report: {:?}", lacking.len(), lacking.iter().take(10).collect::<Vec<_>>()));
            }
        }
        if let Some(o) = &self.options {
            if o["pass"] != json!(true) {
                refusals.push("OptionsDiffer: option C's readouts are not equal to option A's on every graph".into());
            }
            // the option comparison's own refusals by name (the flagged-group rule on both options,
            // writer receipts)
            for (cl, x) in o["classes"].as_object().into_iter().flatten() {
                for r in x["refusals"].as_array().map(Vec::as_slice).unwrap_or(&[]) {
                    refusals.push(format!("options, class {cl}: {}", r.as_str().unwrap_or("?")));
                }
            }
            let have: BTreeSet<&String> = o["classes"].as_object().map(|m| m.keys().collect()).unwrap_or_default();
            let lacking: Vec<&String> = self.required_classes.iter().filter(|c| !have.contains(c)).collect();
            if !lacking.is_empty() {
                refusals.push(format!("OptionsMissing: the required classes {lacking:?} have no option comparison"));
            }
            // every generated class of the graph set
            let lacking: Vec<&str> = generated.iter().filter(|c| !have.iter().any(|h| h.as_str() == **c)).copied().collect();
            if !lacking.is_empty() {
                refusals.push(format!("OptionsMissing: {} generated class(es) of the graph set have no option comparison: {:?}", lacking.len(), lacking.iter().take(10).collect::<Vec<_>>()));
            }
        }
        if let Some(g) = &self.graph_set {
            if g["qualification_scope"] != json!(true) {
                refusals.push("GraphSetFails: the graph-set summary did not pass over every class of the plan".into());
            }
            // every generated ghost-one class of the graph set has its class report: none is silently missing
            // from the counts
            let lacking: Vec<&str> = g["ghost_one_classes"]
                .as_array()
                .map(|a| a.iter().filter_map(Value::as_str).filter(|c| !per_class.contains_key(*c)).collect())
                .unwrap_or_default();
            if g["ghost_one_classes"].as_array().is_none() {
                refusals.push("GraphSetFails: the graph-set summary lists no ghost-one classes (made by an older tool)".into());
            } else if !lacking.is_empty() {
                refusals.push(format!("ClassMissingFromVerdict: {} generated ghost-one class(es) of the graph set have no class report (their constants are not in the counts of the flagged groups): {:?}", lacking.len(), lacking.iter().take(10).collect::<Vec<_>>()));
            }
        }
        let checks_pass = refusals.is_empty();
        let mut not_qualified: Vec<String> = Vec::new();
        if !self.independent_fields {
            if self.fields_gaps.is_empty() {
                not_qualified.push(D18_GAP.to_owned());
            }
            for g in &self.fields_gaps {
                if !not_qualified.contains(g) {
                    not_qualified.push(g.clone());
                }
            }
        }
        if let Some(g) = &self.model_file_gap {
            not_qualified.push(g.clone());
        }
        if self.rows.is_none() {
            not_qualified.push("RowsNotComputed: the rows (i) and the closures (ii) are not in this verdict".into());
        }
        if self.stores.is_empty() {
            not_qualified.push("StoresNotCompared: no store comparison in this verdict".into());
        }
        not_qualified.extend(store_gaps);
        if self.options.is_none() {
            not_qualified.push("OptionsNotCompared: option C's readouts against option A's are not in this verdict".into());
        }
        if self.graph_set.is_none() {
            not_qualified.push("GraphSetNotInVerdict: the full-scope graph-set summary is not in this verdict".into());
        }
        // the physical-only form is owed: this verdict is of the FULL form only
        not_qualified.push(PHYSICAL_ONLY_GAP.to_owned());
        if counts.unresolved > 0 {
            not_qualified.push(format!("UnresolvedConstants: {} constant(s) with an unresolved flagged group (the closing cannot be claimed)", counts.unresolved));
        }
        json!({
            "schema": REPORT_SCHEMA, "kind": "verdict", "tool": TOOL,
            "per_class": per_class,
            "gate": {"graphs_compared": compared, "graphs_equal": equal, "graphs_with_no_bstar_partner": no_partner},
            "flagged_constants": counts.to_json(),
            "not_applicable": not_applicable(),
            "refusals": refusals,
            "checks_pass": checks_pass,
            "form": "full",
            "qualified": checks_pass && not_qualified.is_empty(),
            "not_qualified_because": not_qualified,
        })
    }
}
