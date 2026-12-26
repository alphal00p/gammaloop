//! The own comparison tool for the stores of the Standard Model with a symbolic number `N_g` of generations.
//!
//! # Independent of the producer
//!
//! It never calls the order step's comparison ([`crate::mu_ladder::order1::compare_stores`]) nor its zero decision
//! ([`crate::baction::certified_zero`]); it READS stores with the library's reader ([`OrderStore::from_json`]) and
//! decodes the flavour content of every term with its OWN decoder ([`FlavourDecoder`]: a walk along the flavour
//! labels of the term; the spelling of words is the words library's, [`crate::flavour_words`]).
//!
//! # Equality BY VALUE (the binding decision)
//!
//! Equal canonical forms over `Q(i)` (the crate's canonical densities, [`Density`]) are equal. Otherwise the difference
//! is decided BY VALUE ([`value`]): the library's fingerprints on random samples in the dimensions of rule 1, on two
//! prime fields drawn after both inputs are read and below every prime the library draws, with a full-rank certificate
//! on the samples (and, for two `N_g` stores, a certificate that the sampling size separates the words). Never the
//! producer's comparison or zero decision. A difference that cannot be decided is [`VALUE_UNDECIDED`], never a pass.
//! The verdict records the fields, the stores' and the ledgers' digests.
//!
//! # Three declared domains ([`Domain`])
//!
//! - **D1** (`N_g = 1`): an `sm_ng` store against a one-family store (`sm_one_family`), every term mapped (`N_g -> 1`,
//!   flavour slots removed, each letter `y_x` and `y_x^dag` -> the real scalar `y_x`; coincident words summed by the
//!   canonical form of the one-family density) and compared with the one-family density of the same entry, key and
//!   class (by value in `sm_one_family`).
//! - **D2** (`N = 3`): an `sm_ng` store with `N_g -> 3` against a three-family store (`sm`), on a DECLARED scope of
//!   common entries; by value in `sm` (three families: Cayley-Hamilton relations hold there by construction).
//! - **D3** (word by word): two `sm_ng` stores, no specialisation: by value in `sm_ng` at a sampling size `M` above the
//!   largest word degree, with `N_g` a random scalar and the certificate that `M` separates the words of each class:
//!   canonical words and `N_g` powers exact.
//!
//! # Coverage first, in stages
//!
//! `entries` -> `metadata` -> `windows` -> `keys` -> `decode` -> `classes` -> `ledger` -> `presence` -> `values`. A
//! stage runs only when every earlier stage passed; the verdict names the first failing stage's refusal and lists its
//! failures. Expected keys come from the bookkeeping table of [`crate::store`] ([`expected_keys`]), not from either
//! store. Classes are compared over the UNION of the classes present on either side (no filter); every class with data
//! must belong to the model's enumeration of its ghost sector (a class with an antighost or auxiliary leg is a source
//! image, outside the fit enumeration by construction: compared, declared, no ledger), and both enumerations must agree.
//! A class absent from a side (a sparse zero) is admitted only with that side's CLASS LEDGERS ([`Ledger`]), one per loop
//! order of its entries: the order step's records (the plan's classes proved empty, the rest computed, one to one with
//! the plan; the highest order bound to the store file's sha256, each lower one to the lower store that the next
//! order's record names) or a declared statement, which the verdict carries. A class with data on one side only is a
//! failure, never skipped.
//!
//! Refusals by name: [`INPUT`], [`ENTRY_MISSING`], [`ENTRY_METADATA`], [`WINDOW_DIFFERS`], [`KEY_MISSING`],
//! [`KEY_UNEXPECTED`], [`NOT_EXACT`], [`FLAVOUR_SPLIT`], [`CLASS_OUTSIDE`], [`LEDGER`], [`CLASS_ONE_SIDED`],
//! [`VALUE_DIFFERS`], [`VALUE_UNDECIDED`], [`CRITERIA_DISAGREE`].

use std::collections::{BTreeMap, BTreeSet, HashMap};

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::fields::{FieldKind, Space};
use crate::flavour_words::{Alphabet, FlavourFactor, FlavourSpace, Letter, Role, Structure, TensorDecl};
use crate::functional::{Density, Monomial, Occurrence, heads, label_kind, LabelKind, parameter, parameter_symbol};
use crate::exact::PrimeField;
use crate::index_model::{Dim, Qi};
use crate::spec::{Model, Multiplicity};
use crate::store::{Bookkeeping, LaurentKey, OrderStore, Role as StoreRole, StoreEntry};

pub mod bcheck;
pub mod fixtures;
pub mod reality;
pub mod value;

/// An input that cannot be read or does not fit the domain.
pub const INPUT: &str = "ng_compare_input";
/// An entry of the scope on one side only.
pub const ENTRY_MISSING: &str = "entry_missing";
/// Loop order, role, bookkeeping, vertex flag or restoring normalisation of an entry differ.
pub const ENTRY_METADATA: &str = "entry_metadata";
/// The key windows of an entry differ.
pub const WINDOW_DIFFERS: &str = "window_differs";
/// A key of the bookkeeping table absent on a side.
pub const KEY_MISSING: &str = "key_missing";
/// A key outside the bookkeeping table on a side (or an entry without a table).
pub const KEY_UNEXPECTED: &str = "key_unexpected";
/// A term whose flavour content does not decode into a typed flavour factor.
pub const FLAVOUR_SPLIT: &str = "flavour_split";
/// A class outside the model's enumeration, or two enumerations that differ.
pub const CLASS_OUTSIDE: &str = "class_outside_enumeration";
/// A class ledger missing, inconsistent, bound to another store, or contradicted by the data.
pub const LEDGER: &str = "class_ledger";
/// A class with data on one side only (after the domain's map).
pub const CLASS_ONE_SIDED: &str = "class_one_sided";
/// The values of an entry, key and class differ.
pub const VALUE_DIFFERS: &str = "value_differs";
/// Equal canonical densities whose word-by-word coefficients differ (a defect of a decoder).
pub const CRITERIA_DISAGREE: &str = "criteria_disagree";
/// A difference the evaluation cannot decide (rule 1 out of reach, a certificate that does not close, two fields that
/// disagree): never a pass.
pub const VALUE_UNDECIDED: &str = "value_undecided";
/// A coefficient that is not an exact number of `Q(i)` (a floating-point number).
pub const NOT_EXACT: &str = "not_exact";

/// The stages, in order.
pub const STAGES: [&str; 9] =
    ["entries", "metadata", "windows", "keys", "decode", "classes", "ledger", "presence", "values"];

/// One failure, by name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Refusal {
    /// One of the constants of this module.
    pub name: &'static str,
    /// What failed.
    pub detail: String,
}

impl std::fmt::Display for Refusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "refused [{}]: {}", self.name, self.detail)
    }
}

impl std::error::Error for Refusal {}

fn refuse(name: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal { name, detail: detail.into() }
}

/// The declared comparison domain.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Domain {
    /// `N_g = 1` against a one-family store.
    OneFamily,
    /// `N_g = 3` against a three-family store, on a declared scope.
    ThreeFamily,
    /// Two `sm_ng` stores, word by word.
    Words,
}

impl Domain {
    /// `D1`, `D2`, `D3`.
    pub fn as_str(self) -> &'static str {
        match self {
            Domain::OneFamily => "D1",
            Domain::ThreeFamily => "D2",
            Domain::Words => "D3",
        }
    }

    /// From `d1`, `d2`, `d3` (any case).
    pub fn parse(text: &str) -> Option<Self> {
        match text.to_ascii_lowercase().as_str() {
            "d1" => Some(Domain::OneFamily),
            "d2" => Some(Domain::ThreeFamily),
            "d3" => Some(Domain::Words),
            _ => None,
        }
    }
}

/// A class ledger: where each class of the enumeration stands at one loop order, so that a class absent from the
/// store (a sparse zero) has its provenance. A side holds one per loop order of its entries (a declared one covers
/// every order); the ledger of the highest order is bound to the store file, each lower one to the lower store that
/// the next order's record names (the chain of the records).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Ledger {
    /// From the order step's record: the plan's classes proved empty; every other class of the plan computed.
    Step {
        /// Where it was read.
        source: String,
        /// The sha256 of the record file (when read from a file).
        record_sha256: Option<String>,
        /// The target of the step's store.
        target: u32,
        /// Every prime the record mentions (excluded from the verification fields).
        primes: BTreeSet<u64>,
        /// The loop order of the step.
        order: u32,
        /// The sha256 of the lower store the step read (its record's `lower_store`).
        lower_sha256: Option<String>,
        /// The sha256 of the store the record wrote (bound to the side's store when both are known).
        store_sha256: Option<String>,
        /// The number of classes of the plan.
        plan_classes: usize,
        /// The record states rows one to one with the plan.
        one_to_one: bool,
        /// The classes proved empty (field names sorted).
        proved_empty: BTreeSet<Vec<String>>,
    },
    /// A declared statement (a fixture without a step record); carried by the verdict.
    Declared(String),
}

impl Ledger {
    /// The ledger of an order step's record (`order_step` JSON). Refused ([`LEDGER`]): a record that did not pass
    /// (`pass` not `true`); one that is not final (`provenance.final` not `true`); one whose step declares the sampling
    /// of a symbolic model (`header.port_sampling`) without the admission of its bases (`header.bases_sampling`, whose
    /// three file digests must be the ones the step decoded, `header.bases_sha256`); one that states unverified fits
    /// (`fit_verification.unverified` not 0; a record written before the step stated it has no `fit_verification`:
    /// its step refused every unverified fit before the store, `order_l::refuse_unverified_fits`); an incomplete one
    /// (`records_read_and_verified` not `named_by_the_binding`, `rows` not `plan_classes`, proved-empty plus records not
    /// the plan); no `store.sha256` (64 hex digits); at order two or more no sha256 of its lower store; no order or
    /// target.
    pub fn from_step_record(source: &str, record: &Value, record_sha256: Option<String>) -> Result<Self, Refusal> {
        let bad = |d: String| refuse(LEDGER, format!("{source}: {d}"));
        if record["pass"].as_bool() != Some(true) {
            return Err(bad(format!("the record did not pass (pass = {})", record["pass"])));
        }
        if record["provenance"]["final"].as_bool() != Some(true) {
            return Err(bad(format!("the record is not final (provenance.final = {})", record["provenance"]["final"])));
        }
        let header = &record["header"];
        if !header["port_sampling"].is_null() {
            let files = &header["bases_sampling"]["files"];
            if !files.is_object() {
                return Err(bad("the step declares the sampling of its model (header.port_sampling) and states no admission of its bases (header.bases_sampling)".into()));
            }
            if *files != header["bases_sha256"] {
                return Err(bad(format!(
                    "the bases' manifest digests (header.bases_sampling.files {files}) are not those the step decoded (header.bases_sha256 {})",
                    header["bases_sha256"]
                )));
            }
        }
        if let Some(fv) = record.get("fit_verification")
            && fv["unverified"].as_u64() != Some(0)
        {
            return Err(bad(format!("the record states unverified fits (fit_verification.unverified = {})", fv["unverified"])));
        }
        let c = &record["completeness"];
        let (named, read) = (c["named_by_the_binding"].as_u64(), c["records_read_and_verified"].as_u64());
        if named.is_none() || named != read {
            return Err(bad(format!("incomplete: {read:?} records read and verified of {named:?} named")));
        }
        let rows = &record["completeness"]["rows_against_the_plan"];
        let plan_classes = rows["plan_classes"]
            .as_u64()
            .ok_or_else(|| refuse(LEDGER, format!("{source}: no completeness.rows_against_the_plan.plan_classes")))?
            as usize;
        let one_to_one = rows["one_to_one"]
            .as_bool()
            .ok_or_else(|| refuse(LEDGER, format!("{source}: no completeness.rows_against_the_plan.one_to_one")))?;
        let mut proved_empty = BTreeSet::new();
        for p in record["proved_empty"]
            .as_array()
            .ok_or_else(|| refuse(LEDGER, format!("{source}: no proved_empty list")))?
        {
            let c = p["class"]
                .as_str()
                .ok_or_else(|| refuse(LEDGER, format!("{source}: a proved_empty row without its class: {p}")))?;
            proved_empty.insert(sorted_class(c.split(' ')));
        }
        if rows["rows"].as_u64() != Some(plan_classes as u64)
            || read.map(|r| r as usize + proved_empty.len()) != Some(plan_classes)
        {
            return Err(bad(format!(
                "incomplete: {} rows, {read:?} records and {} proved empty for {plan_classes} plan classes",
                rows["rows"],
                proved_empty.len()
            )));
        }
        let hex = |x: Option<&str>| x.filter(|h| h.len() == 64 && h.bytes().all(|b| b.is_ascii_hexdigit())).map(str::to_owned);
        let store_sha256 = Some(hex(record["store"]["sha256"].as_str()).ok_or_else(|| bad("no store.sha256 (the ledger binds by digest)".into()))?);
        let order = record["order"].as_u64().and_then(|o| u32::try_from(o).ok()).ok_or_else(|| bad("no order".into()))?;
        let target = record["target"].as_u64().and_then(|o| u32::try_from(o).ok()).ok_or_else(|| bad("no target".into()))?;
        let lower = &record["lower_store"];
        let lower_sha256 = hex(lower["sha256"].as_str()).or_else(|| hex(lower["provenance"]["lower_store_sha256"].as_str()));
        if order >= 2 && lower_sha256.is_none() {
            return Err(bad(format!("order {order} without the sha256 of its lower store")));
        }
        let mut primes = BTreeSet::new();
        collect_primes(record, &mut primes);
        Ok(Ledger::Step {
            source: source.to_owned(),
            record_sha256,
            target,
            primes,
            order,
            lower_sha256,
            store_sha256,
            plan_classes,
            one_to_one,
            proved_empty,
        })
    }

    fn describe(&self) -> String {
        match self {
            Ledger::Step { source, order, plan_classes, proved_empty, .. } => format!(
                "order {order}, step record {source}: {plan_classes} plan classes, {} proved empty, the others computed",
                proved_empty.len()
            ),
            Ledger::Declared(s) => format!("DECLARED: {s}"),
        }
    }

    fn digests(&self) -> Value {
        match self {
            Ledger::Step { source, record_sha256, store_sha256, lower_sha256, order, target, .. } => json!({
                "order": order, "target": target, "record": source, "record_sha256": record_sha256,
                "store_sha256": store_sha256, "lower_store_sha256": lower_sha256,
            }),
            Ledger::Declared(s) => json!({"declared": s}),
        }
    }
}

/// Every integer of a JSON document that is a prime of at least `2^20` (the fields a record may name): JSON numbers,
/// and every maximal run of decimal digits inside a string (`"p = 1073741827"`, `"[2146435201, ...]"`; a run inside a
/// hexadecimal digest is taken too: excluding more primes only narrows the choice of the verification fields).
fn collect_primes(v: &Value, out: &mut BTreeSet<u64>) {
    let mut take = |x: u64| {
        if (1 << 20..1 << 63).contains(&x) && crate::exact::PrimeField::is_prime(x) {
            out.insert(x);
        }
    };
    match v {
        Value::Number(n) => {
            if let Some(x) = n.as_u64() {
                take(x);
            }
        }
        Value::String(s) => {
            for run in s.split(|c: char| !c.is_ascii_digit()).filter(|r| !r.is_empty()) {
                if let Ok(x) = run.parse::<u64>() {
                    take(x);
                }
            }
        }
        Value::Array(a) => a.iter().for_each(|x| collect_primes(x, out)),
        Value::Object(o) => o.values().for_each(|x| collect_primes(x, out)),
        _ => {}
    }
}

/// One side of a comparison: its model, its store, the sha256 of the file read (if any) and its class ledgers.
pub struct Side {
    /// A label for the verdict (`A: <path>`).
    pub label: String,
    /// The model the store was read with.
    pub model: Model,
    /// The store.
    pub store: OrderStore,
    /// The sha256 of the file read.
    pub sha256: Option<String>,
    /// The class ledgers (one per loop order, or a declared one).
    pub ledgers: Vec<Ledger>,
}

fn sorted_class<S: AsRef<str>>(fields: impl IntoIterator<Item = S>) -> Vec<String> {
    let mut c: Vec<String> = fields.into_iter().map(|s| s.as_ref().to_owned()).collect();
    c.sort();
    c
}

/// The keys of an entry by the bookkeeping table of [`crate::store`] (its module documentation), for a store of
/// target `target`; `None` for a name the table does not know.
pub fn expected_keys(e: &StoreEntry, target: u32) -> Option<BTreeSet<LaurentKey>> {
    let l = e.loop_order;
    let li = i32::try_from(l).ok()?;
    let depth = i64::from(target) - i64::from(l);
    let mut out = BTreeSet::new();
    if e.bookkeeping == Bookkeeping::B {
        let names = if e.vertex { [format!("E{l}"), format!("hatDelta{l}")] } else { [format!("deltaS{l}_eta"), format!("Lambda{l}")] };
        if depth < 1 || !names.contains(&e.name) {
            return None;
        }
        if e.vertex {
            for n in 0..=depth.max(-1) {
                out.insert((u32::try_from(n).ok()?, 0));
            }
        } else {
            for k in 1..=li {
                for r in 0..=(depth + i64::from(k)).max(-1) {
                    out.insert((u32::try_from(r).ok()?, -k));
                }
            }
        }
        return Some(out);
    }
    let n = e.name.as_str();
    let singular = |out: &mut BTreeSet<LaurentKey>, from: i32| {
        for k in from..=li {
            out.insert((0, -k));
        }
    };
    let a = e.bookkeeping == Bookkeeping::A;
    let finite = (!a && ((n == "S0" && l == 0) || (n == "Delta1" && l == 0) || n == format!("DeltaS{l}")))
        || (a && n == format!("bd_DeltaS{l}"));
    if finite {
        out.insert((0, 0));
    } else if (!a && n == format!("deltaS{l}")) || (a && n == format!("bd_deltaS{l}")) {
        singular(&mut out, 1);
    } else if a && n == format!("Sq{l}") {
        singular(&mut out, 0);
    } else {
        return None;
    }
    Some(out)
}

fn key_text(k: LaurentKey) -> String {
    format!("({}, {})", k.0, k.1)
}

// ------------------------------------------------------------------------------------------ the flavour decoder

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum End {
    Leg(usize),
    Row(usize),
    Col(usize),
    Delta(usize, usize),
}

/// A term decoded: its flavour factor, its number, the other coefficient factors, the flavour factors as written,
/// the occurrences as written and with their flavour slots removed.
#[derive(Clone, Debug)]
pub struct Decoded {
    /// The flavour factor (powers of the multiplicity, chains, traces), canonical and typed.
    pub factor: FlavourFactor,
    /// The number (in `Q(i)`).
    pub number: Atom,
    /// The other factors of the coefficient (couplings, `pi`, Lorentz, spin and gauge heads).
    pub rest: Atom,
    /// The letters, conjugated letters and flavour deltas as written.
    pub flavour: Atom,
    /// The occurrences as written.
    pub occurrences: Vec<Occurrence>,
    /// The occurrences without their flavour slots.
    pub stripped: Vec<Occurrence>,
}

/// The flavour decoder of a model with flavour (its own walk; the words library's spelling and typing): the five
/// generation spaces (`gen.X`, the space of the field `X`, a chain END; `gen.Xbar`, of its conjugate, a chain
/// START), the letters (`y` on `(gen.<row>bar, gen.<column>)`, its adjoint `y^dag`), the multiplicity symbol.
pub struct FlavourDecoder {
    alphabet: Alphabet,
    legs: BTreeMap<String, (String, Role)>,
    matrices: Vec<(Symbol, String)>,
    multiplicity: Option<(Symbol, String)>,
}

impl FlavourDecoder {
    /// The decoder of `model` (refused: a model without flavour matrices or flavoured fields).
    pub fn new(model: &Model) -> Result<Self, Refusal> {
        let ms = model.flavour_matrices();
        let multiplets = model.flavoured_multiplets();
        if ms.is_empty() || multiplets.is_empty() {
            return Err(refuse(INPUT, format!("model {}: no flavour matrices or flavoured fields", model.name())));
        }
        let dim = match model.multiplicity() {
            Multiplicity::Symbol(s) => Dim::Symbol(s.clone()),
            Multiplicity::Number(n) => Dim::Int(*n as u64),
        };
        let mut spaces = BTreeMap::new();
        for m in &multiplets {
            let (x, xbar) = (format!("gen.{m}"), format!("gen.{m}bar"));
            spaces.insert(x.clone(), FlavourSpace { dual: xbar.clone(), dim: dim.clone(), role: Role::End });
            spaces.insert(xbar, FlavourSpace { dual: x, dim: dim.clone(), role: Role::Start });
        }
        let mut tensors = Vec::new();
        let mut matrices = Vec::new();
        for m in ms {
            let adj = format!("{}_dag", m.name);
            tensors.push(TensorDecl {
                name: m.name.clone(),
                slots: vec![format!("gen.{}bar", m.row), format!("gen.{}", m.column)],
                conjugate: Some((adj.clone(), vec![1, 0], Qi::one(), true)),
            });
            tensors.push(TensorDecl {
                name: adj,
                slots: vec![format!("gen.{}bar", m.column), format!("gen.{}", m.row)],
                conjugate: Some((m.name.clone(), vec![1, 0], Qi::one(), false)),
            });
            let s = parameter(model, &m.name).map_err(|e| refuse(INPUT, format!("matrix {}: {e}", m.name)))?;
            matrices.push((s, m.name.clone()));
        }
        let alphabet = Alphabet::new(&spaces, &tensors).map_err(|e| refuse(INPUT, e.to_string()))?;
        let mut legs = BTreeMap::new();
        for info in model.fields().iter() {
            if !matches!(info.slots.last().map(|s| &s.space), Some(Space::Flavour { .. })) {
                continue;
            }
            let base = match &info.source_of {
                Some(of) => model.fields().get(of).map(|i| i.kind),
                None => Some(info.kind),
            };
            let like_f = matches!(base, Some(FieldKind::Fermion | FieldKind::Scalar)) != info.is_source();
            let m = info
                .multiplet
                .clone()
                .ok_or_else(|| refuse(INPUT, format!("field {}: a flavour slot without a multiplet", info.name)))?;
            let (space, role) = if like_f { (format!("gen.{m}"), Role::End) } else { (format!("gen.{m}bar"), Role::Start) };
            if !spaces.contains_key(&space) {
                return Err(refuse(INPUT, format!("field {}: space {space} is not a generation space", info.name)));
            }
            legs.insert(info.name.clone(), (space, role));
        }
        let multiplicity = model.multiplicity().symbol().map(|s| (parameter_symbol(s, true), s.to_owned()));
        Ok(Self { alphabet, legs, matrices, multiplicity })
    }

    /// The alphabet.
    pub fn alphabet(&self) -> &Alphabet {
        &self.alphabet
    }

    /// The start and end generation spaces of the flavoured legs of an occurrence list, in order.
    pub fn leg_spaces(&self, occ: &[Occurrence]) -> (Vec<String>, Vec<String>) {
        let (mut starts, mut ends) = (Vec::new(), Vec::new());
        for o in occ {
            match self.legs.get(&o.field) {
                Some((space, Role::Start)) => starts.push(space.clone()),
                Some((space, Role::End)) => ends.push(space.clone()),
                None => {}
            }
        }
        (starts, ends)
    }

    fn is_multiplicity(&self, s: Symbol) -> bool {
        self.multiplicity.as_ref().is_some_and(|(m, _)| *m == s)
    }

    /// A symbol of the flavour content found in `view`: the multiplicity, or any symbol whose name (namespace aside)
    /// is a matrix's.
    fn leak(&self, view: AtomView) -> Option<String> {
        let names: BTreeSet<&str> = self.matrices.iter().map(|(_, n)| n.as_str()).collect();
        let mult = self.multiplicity.as_ref().map(|(_, n)| n.as_str());
        let mut found = None;
        view.visitor(&mut |a| {
            let s = match a {
                AtomView::Var(v) => Some(v.get_symbol()),
                AtomView::Fun(f) => Some(f.get_symbol()),
                _ => None,
            };
            if let Some(s) = s {
                let n = s.get_stripped_name();
                if names.contains(n) || Some(n) == mult {
                    found = Some(s.get_name().to_owned());
                }
            }
            found.is_none()
        });
        found
    }

    /// The letter of a matrix symbol.
    fn matrix(&self, s: Symbol) -> Option<&str> {
        self.matrices.iter().find(|(x, _)| *x == s).map(|(_, n)| n.as_str())
    }

    fn is_flav(view: AtomView) -> bool {
        label_kind(view) == Some(LabelKind::Flavour)
    }

    fn has_flav(view: AtomView) -> bool {
        let mut found = false;
        view.visitor(&mut |a| {
            if Self::is_flav(a) {
                found = true;
            }
            !found
        });
        found
    }

    fn two_flav(view: AtomView) -> Option<(String, String)> {
        let AtomView::Fun(f) = view else { return None };
        let args: Vec<AtomView> = f.iter().collect();
        (args.len() == 2 && args.iter().all(|a| Self::is_flav(*a)))
            .then(|| (args[0].to_canonical_string(), args[1].to_canonical_string()))
    }

    /// Decodes one canonical monomial (refused by name [`FLAVOUR_SPLIT`]).
    pub fn decode(&self, m: &Monomial) -> Result<Decoded, Refusal> {
        let bad = |d: String| refuse(FLAVOUR_SPLIT, d);
        let h = heads();
        let factors: Vec<AtomView> = match m.coefficient.as_view() {
            AtomView::Mul(mm) => mm.iter().collect(),
            v => vec![v],
        };
        let mut number = Atom::num(1);
        let mut rest = Atom::num(1);
        let mut flavour = Atom::num(1);
        let mut power: i64 = 0;
        let mut letters: Vec<(Letter, String, String)> = Vec::new();
        let mut deltas: Vec<(String, String)> = Vec::new();
        for f in factors {
            match f {
                AtomView::Num(n) => {
                    if matches!(n.get_coeff_view(), symbolica::coefficient::CoefficientView::Float(..)) {
                        return Err(refuse(NOT_EXACT, format!("a floating-point coefficient {f}")));
                    }
                    number = &number * f.to_owned()
                }
                AtomView::Var(v) if self.is_multiplicity(v.get_symbol()) => power += 1,
                AtomView::Pow(p) => {
                    let (base, exp) = p.get_base_exp();
                    match (base, crate::functional::small_integer(exp)) {
                        (AtomView::Var(v), Some(k)) if self.is_multiplicity(v.get_symbol()) && k > 0 => {
                            power = power.checked_add(k).ok_or_else(|| bad(format!("a power out of range: {f}")))?
                        }
                        (AtomView::Var(v), _) if self.is_multiplicity(v.get_symbol()) => {
                            return Err(bad(format!("a power of the multiplicity that is not a positive integer: {f}")));
                        }
                        _ if Self::has_flav(f) => return Err(bad(format!("a power of a flavour object: {f}"))),
                        _ => rest = &rest * f.to_owned(),
                    }
                }
                AtomView::Fun(fun) if self.matrix(fun.get_symbol()).is_some() => {
                    let (r, c) = Self::two_flav(f).ok_or_else(|| bad(format!("a matrix without two flavour labels: {f}")))?;
                    let name = self.matrix(fun.get_symbol()).expect("a matrix").to_owned();
                    letters.push((Letter { name, dagger: false }, r, c));
                    flavour = &flavour * f.to_owned();
                }
                AtomView::Fun(fun) if fun.get_symbol() == Symbol::CONJ => {
                    let inner = fun.iter().next().filter(|_| fun.get_nargs() == 1);
                    let Some(AtomView::Fun(g)) = inner else {
                        return Err(bad(format!("a conjugate that is not a matrix: {f}")));
                    };
                    let name = self
                        .matrix(g.get_symbol())
                        .ok_or_else(|| bad(format!("a conjugate that is not a matrix: {f}")))?
                        .to_owned();
                    let (r, c) = Self::two_flav(inner.expect("checked"))
                        .ok_or_else(|| bad(format!("a matrix without two flavour labels: {f}")))?;
                    // conj(y(i, j)) = y^dag(j, i)
                    letters.push((Letter { name, dagger: true }, c, r));
                    flavour = &flavour * f.to_owned();
                }
                AtomView::Fun(fun) if fun.get_symbol() == h.delta && Self::two_flav(f).is_some() => {
                    deltas.push(Self::two_flav(f).expect("checked"));
                    flavour = &flavour * f.to_owned();
                }
                _ if Self::has_flav(f) => return Err(bad(format!("a flavour label in another factor: {f}"))),
                _ => rest = &rest * f.to_owned(),
            }
        }
        // nothing of the flavour content leaks into the rest: no multiplicity, no symbol named like a matrix (a
        // one-family real scalar y_x, a bare complex y_x without its labels), in any form
        if let Some(leak) = self.leak(rest.as_view()) {
            return Err(bad(format!("{leak} outside a typed letter: the term's rest is {rest}")));
        }
        // the legs: occurrences of fields with a flavour slot (the last slot)
        let mut stripped = Vec::with_capacity(m.occurrences.len());
        let mut ends: HashMap<String, Vec<End>> = HashMap::new();
        let mut leg_info: Vec<(String, Role, String)> = Vec::new();
        for (k, o) in m.occurrences.iter().enumerate() {
            match self.legs.get(&o.field) {
                Some((space, role)) => {
                    let last = o.slots.last().filter(|l| Self::is_flav(l.as_view()));
                    let Some(last) = last else {
                        return Err(bad(format!("occurrence {k} of {} without its flavour label", o.field)));
                    };
                    if o.slots[..o.slots.len() - 1].iter().any(|l| Self::has_flav(l.as_view())) {
                        return Err(bad(format!("occurrence {k} of {}: a flavour label in another slot", o.field)));
                    }
                    ends.entry(last.to_canonical_string()).or_default().push(End::Leg(leg_info.len()));
                    leg_info.push((space.clone(), *role, last.to_canonical_string()));
                    stripped.push(Occurrence {
                        field: o.field.clone(),
                        slots: o.slots[..o.slots.len() - 1].to_vec(),
                        derivatives: o.derivatives.clone(),
                    });
                }
                None => {
                    if o.slots.iter().chain(&o.derivatives).any(|l| Self::has_flav(l.as_view())) {
                        return Err(bad(format!("occurrence {k} of {}: a flavour label on a field without flavour", o.field)));
                    }
                    stripped.push(o.clone());
                }
            }
        }
        for (i, (_, r, c)) in letters.iter().enumerate() {
            ends.entry(r.clone()).or_default().push(End::Row(i));
            ends.entry(c.clone()).or_default().push(End::Col(i));
        }
        for (i, (a, b)) in deltas.iter().enumerate() {
            ends.entry(a.clone()).or_default().push(End::Delta(i, 0));
            ends.entry(b.clone()).or_default().push(End::Delta(i, 1));
        }
        if let Some((l, e)) = ends.iter().find(|(_, e)| e.len() != 2) {
            return Err(bad(format!("flavour label {l} occurs {} times (twice expected)", e.len())));
        }
        let label_of = |e: End| -> &String {
            match e {
                End::Leg(i) => &leg_info[i].2,
                End::Row(i) => &letters[i].1,
                End::Col(i) => &letters[i].2,
                End::Delta(i, 0) => &deltas[i].0,
                End::Delta(i, _) => &deltas[i].1,
            }
        };
        let other = |from: End| -> End {
            let l = label_of(from);
            let v = &ends[l];
            if v[0] == from { v[1] } else { v[0] }
        };
        let starts: Vec<usize> = (0..leg_info.len()).filter(|i| leg_info[*i].1 == Role::Start).collect();
        let finals: Vec<usize> = (0..leg_info.len()).filter(|i| leg_info[*i].1 == Role::End).collect();
        let mut used_letter = vec![false; letters.len()];
        let mut used_delta = vec![false; deltas.len()];
        let mut chains = Vec::new();
        for (si, s) in starts.iter().enumerate() {
            let mut word = Vec::new();
            let mut at = End::Leg(*s);
            loop {
                match other(at) {
                    End::Row(l) => {
                        if used_letter[l] {
                            return Err(bad(format!("letter {l} reached twice")));
                        }
                        used_letter[l] = true;
                        word.push(letters[l].0.clone());
                        at = End::Col(l);
                    }
                    End::Delta(d, side) => {
                        used_delta[d] = true;
                        at = End::Delta(d, 1 - side);
                    }
                    End::Leg(e) if leg_info[e].1 == Role::End => {
                        let j = finals.iter().position(|x| *x == e).expect("an end leg");
                        chains.push((si, word, j));
                        break;
                    }
                    x => return Err(bad(format!("a chain from start leg {si} runs into {x:?} (backwards)"))),
                }
            }
        }
        let mut traces = Vec::new();
        while let Some(l0) = used_letter.iter().position(|u| !u) {
            used_letter[l0] = true;
            let mut word = vec![letters[l0].0.clone()];
            let mut at = End::Col(l0);
            loop {
                match other(at) {
                    End::Row(l) if l == l0 => break,
                    End::Row(l) => {
                        if used_letter[l] {
                            return Err(bad(format!("letter {l} reached twice")));
                        }
                        used_letter[l] = true;
                        word.push(letters[l].0.clone());
                        at = End::Col(l);
                    }
                    End::Delta(d, side) => {
                        used_delta[d] = true;
                        at = End::Delta(d, 1 - side);
                    }
                    x => return Err(bad(format!("a closed word runs into {x:?}"))),
                }
            }
            traces.push(word);
        }
        if used_delta.iter().any(|u| !u) {
            return Err(bad("a closed loop of flavour deltas (a store writes the multiplicity as its symbol)".into()));
        }
        let mut powers = BTreeMap::new();
        if power > 0 {
            let (_, name) = self.multiplicity.as_ref().expect("a power needs the symbol");
            powers.insert(name.clone(), u32::try_from(power).map_err(|_| bad("a power out of range".into()))?);
        }
        let factor = FlavourFactor { powers, structure: Structure { chains, traces } }
            .canonical()
            .map_err(|e| bad(e.to_string()))?;
        let start_spaces: Vec<String> = starts.iter().map(|i| leg_info[*i].0.clone()).collect();
        let end_spaces: Vec<String> = finals.iter().map(|i| leg_info[*i].0.clone()).collect();
        self.alphabet
            .check(&factor, Some((&start_spaces, &end_spaces)))
            .map_err(|e| bad(format!("{factor}: {e}")))?;
        Ok(Decoded { factor, number, rest, flavour, occurrences: m.occurrences.clone(), stripped })
    }
}

/// The multiplicity's bound on one decoded term: `N_g^k` with `k + #traces <= loop_order` (one closed generation
/// cycle per loop at most). Returns `k`; beyond the bound, the text of the refusal ([`FLAVOUR_SPLIT`] at the
/// caller). The one place of the bound on the comparison side: the decode stage of [`compare`] and the B check
/// ([`multiplicity_degree`]) both call it.
///
/// # Errors
///
/// The term beyond the bound.
pub fn multiplicity_bound(d: &Decoded, loop_order: u32) -> Result<u32, String> {
    let k = d.factor.powers.values().copied().sum::<u32>();
    let traces = d.factor.structure.traces.len() as u64;
    if u64::from(k) + traces > u64::from(loop_order) {
        return Err(format!("{} beyond the bound k + #traces <= {loop_order} (the loop order)", d.factor));
    }
    Ok(k)
}

/// [`multiplicity_bound`] on every monomial of every entry of `store` (at the entry's own loop order), each decoded by
/// the flavour decoder of `model` ([`FlavourDecoder`]), whatever a later check selects: the number of monomials held
/// to the bound and the refusals by name ([`FLAVOUR_SPLIT`]: a term that does not decode or is beyond the bound, with
/// its entry, key and class). A polynomial in the multiplicity of degree at most the loop order `L` is fixed by its
/// values at `L + 1` sizes; a check at numeric sizes needs this bound first.
///
/// # Errors
///
/// A model without a flavour decoder; a functional that does not split by class or into monomials ([`INPUT`]).
pub fn multiplicity_degree(model: &Model, store: &OrderStore) -> Result<(usize, Vec<Refusal>), Refusal> {
    let dec = FlavourDecoder::new(model)?;
    let mut held = 0usize;
    let mut refusals = Vec::new();
    for e in store.entries() {
        for (key, f) in &e.laurent {
            let at = |class: &[String]| format!("{} {} class {}", e.name, key_text(*key), class.join(" "));
            let parts = f.by_class().map_err(|x| refuse(INPUT, format!("{} {}: {x}", e.name, key_text(*key))))?;
            for (class, part) in parts {
                let monomials =
                    part.density().monomials().map_err(|x| refuse(INPUT, format!("{}: {x}", at(&class))))?;
                for m in &monomials {
                    match dec.decode(m).map_err(|r| refuse(r.name, format!("{}: {}", at(&class), r.detail))).and_then(|d| {
                        multiplicity_bound(&d, e.loop_order).map_err(|x| refuse(FLAVOUR_SPLIT, format!("{}: {x}", at(&class))))
                    }) {
                        Ok(_) => held += 1,
                        Err(r) => refusals.push(r),
                    }
                }
            }
        }
    }
    Ok((held, refusals))
}

fn occurrences_text(occ: &[Occurrence]) -> String {
    occ.iter()
        .map(|o| {
            let s: Vec<String> = o.slots.iter().map(|x| x.to_canonical_string()).collect();
            let d: Vec<String> = o.derivatives.iter().map(|x| x.to_canonical_string()).collect();
            format!("{}[{}]d[{}]", o.field, s.join(","), d.join(","))
        })
        .collect::<Vec<_>>()
        .join(" ")
}

// ------------------------------------------------------------------------------------------ the maps

/// The data of one class at one key of one entry after the domain's map: the canonical density expression, the
/// exact coefficient of every (word, stripped term) where the domain decodes words, the words themselves and the
/// class's start and end spaces (for the word certificate of D3).
#[derive(Clone, Debug, Default)]
struct ClassData {
    canonical: Atom,
    words: BTreeMap<String, Atom>,
    factors: BTreeSet<String>,
    legs: Option<(Vec<String>, Vec<String>)>,
    degree: usize,
}

type Mapped = BTreeMap<(String, LaurentKey), BTreeMap<Vec<String>, ClassData>>;

/// Entry -> the classes with data as written.
type Written = BTreeMap<String, BTreeSet<Vec<String>>>;

fn add_word(words: &mut BTreeMap<String, Atom>, key: String, value: Atom) {
    let e = words.entry(key).or_default();
    *e = &*e + &value;
}

fn word_key(factor: &FlavourFactor, d: &Decoded) -> String {
    format!("{factor} | {} | {}", d.rest.to_canonical_string(), occurrences_text(&d.stripped))
}

/// What the map does with a side.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Map {
    /// To the one-family model.
    OneFamily,
    /// `N_g -> n`, flavour kept.
    Number(u64),
    /// As written.
    AsWritten,
    /// D1's reference: as written, no words.
    Plain,
}

/// The first floating-point number in an expression.
fn float_in(view: AtomView) -> Option<String> {
    let mut found = None;
    view.visitor(&mut |a| {
        if let AtomView::Num(n) = a
            && matches!(n.get_coeff_view(), symbolica::coefficient::CoefficientView::Float(..))
        {
            found = Some(a.to_string());
        }
        found.is_none()
    });
    found
}

fn map_side(
    side: &Side,
    scope: &[String],
    map: Map,
    target: &Model,
    failures: &mut Vec<Refusal>,
) -> Result<(Mapped, Written), Refusal> {
    let decoder = match map {
        Map::Plain => None,
        _ => Some(FlavourDecoder::new(&side.model)?),
    };
    let mut out: Mapped = BTreeMap::new();
    let mut original: Written = BTreeMap::new();
    for name in scope {
        let Some(e) = side.store.entry(name) else { continue };
        for (key, f) in &e.laurent {
            let at = |class: &[String]| format!("{} {name} {} class {}", side.label, key_text(*key), class.join(" "));
            if let Some(x) = float_in(f.density().expression().as_view()) {
                failures.push(refuse(NOT_EXACT, format!("{} {name} {}: a floating-point coefficient {x}", side.label, key_text(*key))));
                continue;
            }
            let parts = f.by_class().map_err(|x| refuse(INPUT, format!("{} {name} {}: {x}", side.label, key_text(*key))))?;
            let slot = out.entry((name.clone(), *key)).or_default();
            for (class, part) in parts {
                original.entry(name.clone()).or_default().insert(sorted_class(&class));
                let monomials = part
                    .density()
                    .monomials()
                    .map_err(|x| refuse(INPUT, format!("{} {name} {}: {x}", side.label, key_text(*key))))?;
                let Some(dec) = &decoder else {
                    let data = ClassData { canonical: part.density().expression().clone(), ..Default::default() };
                    slot.insert(sorted_class(&class), data);
                    continue;
                };
                let mut mapped = Vec::with_capacity(monomials.len());
                let mut data = ClassData::default();
                let mut ok = true;
                for m in &monomials {
                    let d = match dec.decode(m) {
                        Ok(d) => d,
                        Err(r) => {
                            failures.push(refuse(r.name, format!("{}: {}", at(&class), r.detail)));
                            ok = false;
                            continue;
                        }
                    };
                    // the multiplicity's bound (multiplicity_bound)
                    let k = match multiplicity_bound(&d, e.loop_order) {
                        Ok(k) => k,
                        Err(x) => {
                            failures.push(refuse(FLAVOUR_SPLIT, format!("{}: {x}", at(&class))));
                            ok = false;
                            continue;
                        }
                    };
                    let mut bare = d.factor.clone();
                    bare.powers.clear();
                    data.degree = data.degree.max(bare.degree());
                    data.factors.insert(bare.to_string());
                    if data.legs.is_none() {
                        data.legs = Some(dec.leg_spaces(&d.occurrences));
                    }
                    match map {
                        Map::OneFamily => {
                            let counts = dec.alphabet().to_one_family(&d.factor).map_err(|e| refuse(FLAVOUR_SPLIT, e.to_string()))?;
                            let mut c = &d.number * &d.rest;
                            for (letter, n) in counts {
                                let s = parameter(target, &letter).map_err(|e| refuse(INPUT, format!("{letter}: {e}")))?;
                                if !s.is_real() {
                                    return Err(refuse(INPUT, format!("{letter} is not a real scalar of {}", target.name())));
                                }
                                c *= Atom::var(s).pow(Atom::num(i64::from(n)));
                            }
                            mapped.push(Monomial { coefficient: c, occurrences: d.stripped.clone() });
                        }
                        Map::Number(n) => {
                            // exact: n^k as a Symbolica number (no machine overflow)
                            let base = Atom::num(i64::try_from(n).map_err(|_| refuse(INPUT, format!("N = {n} out of range")))?);
                            let scale = base.pow(Atom::num(i64::from(k)));
                            let c = &(&d.number * &scale) * &(&d.rest * &d.flavour);
                            mapped.push(Monomial { coefficient: c, occurrences: d.occurrences.clone() });
                            add_word(&mut data.words, word_key(&bare, &d), &d.number * &scale);
                        }
                        Map::AsWritten => {
                            add_word(&mut data.words, word_key(&d.factor, &d), d.number.clone());
                        }
                        Map::Plain => unreachable!("no decoder"),
                    }
                }
                if !ok {
                    continue;
                }
                data.words.retain(|_, v| !v.is_zero());
                data.canonical = match map {
                    Map::AsWritten => part.density().expression().clone(),
                    _ => Density::from_monomials(target.fields(), mapped)
                        .map_err(|x| refuse(INPUT, format!("{} {name} {}: the map: {x}", side.label, key_text(*key))))?
                        .expression()
                        .clone(),
                };
                // the map keeps the fields (the class); its value may vanish (a word that is zero at one family)
                if data.canonical.is_zero() {
                    continue;
                }
                slot.insert(sorted_class(&class), data);
            }
        }
    }
    Ok((out, original))
}

// ------------------------------------------------------------------------------------------ the verdict

/// The result of a comparison.
#[derive(Clone, Debug)]
pub struct Verdict {
    /// The domain.
    pub domain: Domain,
    /// Every stage passed.
    pub pass: bool,
    /// The refusal of the first failing stage.
    pub refusal: Option<&'static str>,
    /// The failures of that stage.
    pub failures: Vec<Refusal>,
    /// Stage -> `pass`, `fail` or `not run`.
    pub stages: Vec<(String, String)>,
    /// Counts (entries, keys, classes compared, equal).
    pub counts: BTreeMap<String, usize>,
    /// What was declared: the scope, the ledgers, the map, the options.
    pub declared: Vec<String>,
    /// The digests of the two stores and of their ledgers.
    pub digests: Value,
    /// The verification fields (`p`), drawn after reading both inputs.
    pub prime_fields: Vec<u64>,
    /// The classes decided equal BY VALUE (entry, key, class: the record).
    pub by_value: Vec<String>,
}

impl Verdict {
    /// The verdict as JSON (failures capped at 50, their number given).
    pub fn to_json(&self) -> Value {
        json!({
            "tool": "feynkit-ng-compare",
            "domain": self.domain.as_str(),
            "pass": self.pass,
            "refusal": self.refusal,
            "failures_total": self.failures.len(),
            "failures": self.failures.iter().take(50).map(|f| json!({"name": f.name, "detail": f.detail})).collect::<Vec<_>>(),
            "stages": self.stages.iter().map(|(s, v)| json!([s, v])).collect::<Vec<_>>(),
            "counts": self.counts,
            "declared": self.declared,
            "digests": self.digests,
            "decision": "equal canonical forms over Q(i), else BY VALUE: the library's fingerprints in the dimensions of rule 1 on the two prime_fields (drawn after reading, below every prime of the library, none named by a ledger record), with a full-rank certificate on the samples (D3: and on the words at the sampling size)",
            "prime_fields": self.prime_fields,
            "by_value": self.by_value,
        })
    }

    /// The names of the failures (for tests).
    pub fn names(&self) -> BTreeSet<&'static str> {
        self.failures.iter().map(|f| f.name).collect()
    }
}

/// The model the reference side of a domain must have: one family, a number of generations, or the symbol.
fn check_models(domain: Domain, a: &Side, b: &Side) -> Result<Option<u64>, Refusal> {
    if a.model.multiplicity().symbol().is_none() {
        return Err(refuse(INPUT, format!("side A ({}) is not a model with a symbolic multiplicity", a.model.name())));
    }
    match (domain, b.model.multiplicity()) {
        (Domain::OneFamily, Multiplicity::Number(1)) => Ok(None),
        (Domain::ThreeFamily, Multiplicity::Number(n)) if *n > 1 => Ok(Some(*n as u64)),
        (Domain::Words, Multiplicity::Symbol(s)) if Some(s.as_str()) == a.model.multiplicity().symbol() => Ok(None),
        (d, m) => Err(refuse(INPUT, format!("{}: side B's model {} (generations {m}) does not fit", d.as_str(), b.model.name()))),
    }
}

/// A class with an antighost or auxiliary leg: a source image (the store's `record_classes` rule), outside the fit
/// enumeration by construction.
fn is_derived(model: &Model, class: &[String]) -> bool {
    class.iter().any(|x| {
        matches!(model.fields().get(x).map(|i| i.kind), Some(FieldKind::Antighost | FieldKind::Auxiliary))
    })
}

/// A class every leg of which is a gauge field.
fn is_pure_gauge(model: &Model, class: &[String]) -> bool {
    class.iter().all(|x| matches!(model.fields().get(x).map(|i| i.kind), Some(FieldKind::Gauge)))
}

/// The model's enumeration of fit classes at ghost numbers 0 and 1, computed once per model in a process.
fn enumeration(model: &Model) -> Result<[BTreeSet<Vec<String>>; 2], Refusal> {
    type Classes = [BTreeSet<Vec<String>>; 2];
    static CACHE: std::sync::LazyLock<std::sync::Mutex<HashMap<String, Classes>>> = std::sync::LazyLock::new(Default::default);
    let key = format!("{}|{}|{}", model.name(), model.multiplicity(), model.generations());
    if let Some(hit) = CACHE.lock().expect("the enumeration cache").get(&key) {
        return Ok(hit.clone());
    }
    let out = enumeration_uncached(model)?;
    CACHE.lock().expect("the enumeration cache").insert(key, out.clone());
    Ok(out)
}

fn enumeration_uncached(model: &Model) -> Result<[BTreeSet<Vec<String>>; 2], Refusal> {
    let mut out = [BTreeSet::new(), BTreeSet::new()];
    for (g, slot) in out.iter_mut().enumerate() {
        *slot = crate::orders::model_fit_classes(model, g as i32)
            .map_err(|e| refuse(INPUT, format!("the enumeration of {} at ghost number {g}: {e}", model.name())))?
            .into_iter()
            .map(sorted_class)
            .collect();
    }
    Ok(out)
}

/// Declared options of a comparison (each one is written into the verdict).
#[derive(Clone, Debug, Default)]
pub struct Options {
    /// Classes all of whose legs are gauge fields are not compared (declared: at one loop a closed generation loop
    /// without a matrix, the only `N_g` that a one-family or `N = 3` value bakes into its numbers, sits on them).
    pub exclude_pure_gauge: bool,
    /// The restoring normalisations are not compared (declared: a store without a header has none).
    pub no_restoring_metadata: bool,
}

fn side_digest(side: &Side) -> Result<String, Refusal> {
    match &side.sha256 {
        Some(s) => Ok(s.clone()),
        None => {
            use sha2::Digest;
            let text = side.store.to_native_json().map_err(|e| refuse(INPUT, format!("{}: {e}", side.label)))?;
            Ok(format!("{:x}", sha2::Sha256::digest(text.as_bytes())))
        }
    }
}

/// Compares two stores in a domain (module documentation). `scope`: the declared entries (required for D2; the union
/// of both stores' entries when `None`; never empty, no entry twice).
///
/// # Errors
///
/// [`INPUT`]: models that do not fit the domain, an empty scope or one that names an entry twice, a store that cannot
/// be split, an enumeration that cannot be built.
pub fn compare(domain: Domain, a: &Side, b: &Side, scope: Option<&[String]>, options: &Options) -> Result<Verdict, Refusal> {
    let number = check_models(domain, a, b)?;
    let mut declared = vec![
        format!("domain {}: A = {} (model {}), B = {} (model {})", domain.as_str(), a.label, a.model.name(), b.label, b.model.name()),
        match domain {
            Domain::OneFamily => "map: N_g -> 1, flavour slots removed, y_x and y_x^dag -> the real scalar y_x; coincident words summed".into(),
            Domain::ThreeFamily => format!("map: N_g -> {}; flavour labels, letters and words kept", number.unwrap_or(0)),
            Domain::Words => "no map: canonical words and N_g powers exact".into(),
        },
    ];
    if options.exclude_pure_gauge {
        declared.push("DECLARED: classes all of whose legs are gauge fields are not compared (the N_g-dependent classes at one loop)".into());
    }
    if options.no_restoring_metadata {
        declared.push("DECLARED: restoring normalisations not compared".into());
    }
    let names_a: BTreeSet<String> = a.store.entries().iter().map(|e| e.name.clone()).collect();
    let names_b: BTreeSet<String> = b.store.entries().iter().map(|e| e.name.clone()).collect();
    let scope: Vec<String> = match scope {
        Some(s) => {
            if s.is_empty() {
                return Err(refuse(INPUT, "an empty scope compares nothing"));
            }
            let set: BTreeSet<&String> = s.iter().collect();
            if set.len() != s.len() {
                return Err(refuse(INPUT, format!("the scope names an entry twice: {s:?}")));
            }
            declared.push(format!("declared scope: {}", s.join(", ")));
            if domain == Domain::ThreeFamily {
                declared.push("D2: restoring normalisations not compared (a three-family store may have no header)".into());
            }
            let outside: Vec<&String> = names_a.union(&names_b).filter(|n| !s.contains(n)).collect();
            if !outside.is_empty() {
                declared.push(format!("entries outside the declared scope (not compared): {outside:?}"));
            }
            s.to_vec()
        }
        None if domain == Domain::ThreeFamily => {
            return Err(refuse(INPUT, "D2 compares a DECLARED scope of common entries only: none given"));
        }
        None => names_a.union(&names_b).cloned().collect(),
    };
    if scope.is_empty() {
        return Err(refuse(INPUT, "an empty scope compares nothing (both stores without entries)"));
    }
    // the pure-gauge exclusion holds only for one-loop entries that are not breaking: a breaking entry and every
    // entry from two loops on carry N_g outside the pure-gauge classes
    if options.exclude_pure_gauge {
        for n in &scope {
            for side in [a, b] {
                if let Some(e) = side.store.entry(n)
                    && (e.loop_order != 1 || e.role == StoreRole::Breaking)
                {
                    return Err(refuse(
                        INPUT,
                        format!(
                            "--exclude-classes pure-gauge is admitted only on one-loop entries that are not breaking: {} entry {n} has loop order {}, role {:?}",
                            side.label, e.loop_order, e.role
                        ),
                    ));
                }
            }
        }
    }
    // the verification fields, drawn now that both inputs are read
    let (da, db) = (side_digest(a)?, side_digest(b)?);
    let mut excluded = BTreeSet::new();
    for l in a.ledgers.iter().chain(&b.ledgers) {
        if let Ledger::Step { primes, .. } = l {
            excluded.extend(primes.iter().copied());
        }
    }
    let seed_text = format!("{}|{da}|{db}", domain.as_str());
    let fields = value::verification_fields(&seed_text, &excluded);
    let seed = value::sample_seed(&seed_text);
    let digests = json!({
        "A": {"store_sha256": da, "file": a.sha256.is_some(), "ledgers": a.ledgers.iter().map(Ledger::digests).collect::<Vec<_>>()},
        "B": {"store_sha256": db, "file": b.sha256.is_some(), "ledgers": b.ledgers.iter().map(Ledger::digests).collect::<Vec<_>>()},
    });
    let prime_fields: Vec<u64> = fields.iter().map(PrimeField::p).collect();
    let mut by_value: Vec<String> = Vec::new();
    let mut stages: Vec<(String, String)> = Vec::new();
    let mut counts = BTreeMap::new();
    macro_rules! stage {
        ($name:expr, $failures:expr) => {{
            let f: Vec<Refusal> = $failures;
            stages.push(($name.to_owned(), "pass".to_owned()));
            if !f.is_empty() {
                let failed = stages.len();
                stages[failed - 1].1 = "fail".to_owned();
                for s in STAGES.iter().skip(failed) {
                    stages.push(((*s).to_owned(), "not run".to_owned()));
                }
                let refusal = f.first().map(|x| x.name);
                return Ok(Verdict {
                    domain,
                    pass: false,
                    refusal,
                    failures: f,
                    stages,
                    counts,
                    declared,
                    digests,
                    prime_fields,
                    by_value,
                });
            }
        }};
    }
    // 1 entries
    let mut f = Vec::new();
    for n in &scope {
        for (side, names) in [(a, &names_a), (b, &names_b)] {
            if !names.contains(n) {
                f.push(refuse(ENTRY_MISSING, format!("entry {n} absent from {}", side.label)));
            }
        }
    }
    stage!("entries", f);
    counts.insert("entries".to_owned(), scope.len());
    // 2 metadata
    let mut f = Vec::new();
    for n in &scope {
        let (x, y) = (a.store.entry(n).expect("entries"), b.store.entry(n).expect("entries"));
        let mx = (x.loop_order, x.role, x.bookkeeping, x.vertex);
        let my = (y.loop_order, y.role, y.bookkeeping, y.vertex);
        if mx != my {
            f.push(refuse(ENTRY_METADATA, format!("entry {n}: (loop order, role, bookkeeping, vertex) {mx:?} against {my:?}")));
        }
        if domain != Domain::ThreeFamily && !options.no_restoring_metadata {
            let (na, nb) = (a.store.restoring_normalisation(n), b.store.restoring_normalisation(n));
            let (ra, rb) = (a.store.restoring_rule(n), b.store.restoring_rule(n));
            if na != nb || ra != rb {
                f.push(refuse(ENTRY_METADATA, format!("entry {n}: restoring normalisation {na:?} / {ra:?} against {nb:?} / {rb:?}")));
            }
        }
    }
    stage!("metadata", f);
    // 3 windows
    let mut f = Vec::new();
    for n in &scope {
        let (x, y) = (a.store.entry(n).expect("entries"), b.store.entry(n).expect("entries"));
        let (wx, wy) = (x.window(a.store.target()), y.window(b.store.target()));
        if wx != wy {
            f.push(refuse(WINDOW_DIFFERS, format!("entry {n}: window {wx:?} (A, target {}) against {wy:?} (B, target {})", a.store.target(), b.store.target())));
        }
    }
    stage!("windows", f);
    // 4 keys
    let mut f = Vec::new();
    let mut nkeys = 0;
    for n in &scope {
        for side in [a, b] {
            let e = side.store.entry(n).expect("entries");
            let Some(want) = expected_keys(e, side.store.target()) else {
                f.push(refuse(KEY_UNEXPECTED, format!("entry {n} of {}: no key table for this entry (name, bookkeeping, vertex)", side.label)));
                continue;
            };
            let have: BTreeSet<LaurentKey> = e.keys().into_iter().collect();
            for k in want.difference(&have) {
                f.push(refuse(KEY_MISSING, format!("entry {n} of {}: key {} of the table absent", side.label, key_text(*k))));
            }
            for k in have.difference(&want) {
                f.push(refuse(KEY_UNEXPECTED, format!("entry {n} of {}: key {} outside the table", side.label, key_text(*k))));
            }
            if std::ptr::eq(side, a) {
                nkeys += have.len();
            }
        }
    }
    stage!("keys", f);
    counts.insert("keys".to_owned(), nkeys);
    // 5 decode (and map)
    let mut f = Vec::new();
    let (map_a, map_b) = match domain {
        Domain::OneFamily => (Map::OneFamily, Map::Plain),
        Domain::ThreeFamily => (Map::Number(number.expect("D2 has a number")), Map::AsWritten),
        Domain::Words => (Map::AsWritten, Map::AsWritten),
    };
    let (mut ma, oa) = map_side(a, &scope, map_a, &b.model, &mut f)?;
    let (mut mb, ob) = map_side(b, &scope, map_b, &b.model, &mut f)?;
    stage!("decode", f);
    // 6 classes
    let mut f = Vec::new();
    let ea = enumeration(&a.model)?;
    let eb = enumeration(&b.model)?;
    for g in 0..2 {
        if ea[g] != eb[g] {
            let only_a: Vec<String> = ea[g].difference(&eb[g]).map(|c| c.join(" ")).collect();
            let only_b: Vec<String> = eb[g].difference(&ea[g]).map(|c| c.join(" ")).collect();
            f.push(refuse(CLASS_OUTSIDE, format!("the enumerations at ghost number {g} differ: only A {only_a:?}, only B {only_b:?}")));
        }
    }
    let mut derived: BTreeSet<String> = BTreeSet::new();
    for (side, orig) in [(a, &oa), (b, &ob)] {
        for (n, classes) in orig {
            let e = side.store.entry(n).expect("entries");
            let g = usize::from(e.role == StoreRole::Breaking);
            for c in classes {
                if is_derived(&side.model, c) {
                    derived.insert(c.join(" "));
                    continue;
                }
                if !ea[g].contains(c) {
                    f.push(refuse(CLASS_OUTSIDE, format!("{} entry {n}: class {} is not in the enumeration at ghost number {g}", side.label, c.join(" "))));
                }
            }
        }
    }
    if !derived.is_empty() {
        declared.push(format!(
            "classes with an antighost or auxiliary leg (source images, outside the fit enumeration by construction; compared, no ledger): {}",
            derived.iter().cloned().collect::<Vec<_>>().join(", ")
        ));
    }
    stage!("classes", f);
    counts.insert("enumeration".to_owned(), ea[0].len() + ea[1].len());
    counts.insert("derived_classes".to_owned(), derived.len());
    // 7 ledger: every loop order of the SCOPE (an all-zero entry included) needs its ledger
    let mut f = Vec::new();
    let every: BTreeSet<&Vec<String>> = ea[0].iter().chain(ea[1].iter()).collect();
    for (side, orig) in [(a, &oa), (b, &ob)] {
        for l in &side.ledgers {
            declared.push(format!("{} ledger: {}", side.label, l.describe()));
            if let Ledger::Declared(s) = l
                && s.trim().is_empty()
            {
                f.push(refuse(LEDGER, format!("{}: an empty declared ledger", side.label)));
            }
        }
        let steps: BTreeMap<u32, &Ledger> = side
            .ledgers
            .iter()
            .filter_map(|l| match l {
                Ledger::Step { order, .. } => Some((*order, l)),
                Ledger::Declared(_) => None,
            })
            .collect();
        if steps.len() != side.ledgers.iter().filter(|l| matches!(l, Ledger::Step { .. })).count() {
            f.push(refuse(LEDGER, format!("{}: two step ledgers of one loop order", side.label)));
        }
        let any_declared = side.ledgers.iter().any(|l| matches!(l, Ledger::Declared(_)));
        let top = steps.keys().next_back().copied();
        for (order, l) in &steps {
            let Ledger::Step { store_sha256, plan_classes, one_to_one, proved_empty, target, .. } = l else {
                continue;
            };
            // the binding: the top ledger to the store read, a lower one to the next order's recorded lower store
            let bound_to = if Some(*order) == top {
                side.sha256.clone()
            } else {
                match steps.get(&(order + 1)) {
                    Some(Ledger::Step { lower_sha256, .. }) => lower_sha256.clone(),
                    _ => None,
                }
            };
            match (store_sha256, &bound_to) {
                (Some(x), Some(y)) if x == y => {}
                (Some(x), Some(y)) => f.push(refuse(LEDGER, format!("{}: the order-{order} record wrote store {x}, bound to {y}", side.label))),
                _ => f.push(refuse(
                    LEDGER,
                    format!(
                        "{}: the order-{order} ledger cannot be bound ({})",
                        side.label,
                        if Some(*order) == top { "the store read has no file digest" } else { "no next-order record names its lower store" }
                    ),
                )),
            }
            if *target != side.store.target() {
                f.push(refuse(LEDGER, format!("{}: the order-{order} record is of target {target}, the store of {}", side.label, side.store.target())));
            }
            if !one_to_one {
                f.push(refuse(LEDGER, format!("{}: the order-{order} record's rows are not one to one with its plan", side.label)));
            }
            if *plan_classes != every.len() {
                f.push(refuse(LEDGER, format!("{}: the order-{order} plan has {plan_classes} classes, the enumeration {}", side.label, every.len())));
            }
            for c in proved_empty {
                if !every.contains(c) {
                    f.push(refuse(LEDGER, format!("{}: class {} proved empty at order {order} is not in the enumeration", side.label, c.join(" "))));
                }
            }
        }
        for n in &scope {
            let lo = side.store.entry(n).expect("entries").loop_order;
            match steps.get(&lo) {
                Some(Ledger::Step { proved_empty, .. }) => {
                    for c in orig.get(n).into_iter().flat_map(|cs| cs.intersection(proved_empty)) {
                        f.push(refuse(LEDGER, format!("{} entry {n}: class {} has data and is recorded as proved empty at order {lo}", side.label, c.join(" "))));
                    }
                }
                _ if any_declared => {}
                _ => f.push(refuse(LEDGER, format!("{} entry {n}: no class ledger of loop order {lo} (a sparse zero needs its provenance)", side.label))),
            }
        }
    }
    stage!("ledger", f);
    // the declared exclusion of pure-gauge classes
    if options.exclude_pure_gauge {
        let mut excluded_classes = BTreeSet::new();
        for m in [&mut ma, &mut mb] {
            for classes in m.values_mut() {
                classes.retain(|c, _| {
                    let keep = !is_pure_gauge(&b.model, c);
                    if !keep {
                        excluded_classes.insert(c.join(" "));
                    }
                    keep
                });
            }
        }
        declared.push(format!("classes not compared (pure gauge): {}", excluded_classes.into_iter().collect::<Vec<_>>().join(", ")));
    }
    // the evaluation model: D1 one family, D2 the numeric model, D3 sm_ng at a sampling size above every word degree
    let eval_model: Model = match domain {
        Domain::Words => {
            let degree = ma.values().chain(mb.values()).flat_map(|c| c.values()).map(|d| d.degree).max().unwrap_or(0);
            let minimum = (degree + 1).max(2);
            declared.push(format!("D3: evaluated at the sampling size M = {minimum} (largest word degree {degree} + 1)"));
            Model::sampled(a.model.spec().clone(), crate::spec::SamplingSize { minimum, margin: 0 })
                .map_err(|e| refuse(INPUT, format!("the sampling size {minimum}: {e}")))?
        }
        _ => b.model.clone(),
    };
    let decoder = match domain {
        Domain::Words => Some(FlavourDecoder::new(&eval_model)?),
        _ => None,
    };
    // 8 presence: a class with data on one side only is a failure unless that data is ZERO BY VALUE (the two sides
    // then agree; recorded)
    let mut f = Vec::new();
    let empty = BTreeMap::new();
    let none = ClassData::default();
    let mut keys: BTreeSet<&(String, LaurentKey)> = ma.keys().collect();
    keys.extend(mb.keys());
    let (mut both, mut one_sided_zero) = (0, 0);
    for k in &keys {
        let (x, y) = (ma.get(*k).unwrap_or(&empty), mb.get(*k).unwrap_or(&empty));
        let cx: BTreeSet<&Vec<String>> = x.keys().collect();
        let cy: BTreeSet<&Vec<String>> = y.keys().collect();
        for c in cx.symmetric_difference(&cy) {
            let (on, data) = if cx.contains(c) { (&a.label, &x[*c]) } else { (&b.label, &y[*c]) };
            let at = format!("entry {} key {} class {}", k.0, key_text(k.1), c.join(" "));
            match by_value_class(&eval_model, decoder.as_ref(), data, &none, &fields, seed) {
                Ok(rec) if rec.zero => {
                    one_sided_zero += 1;
                    by_value.push(format!("{at}: data on {on} only, ZERO by value: {}", rec.detail));
                }
                Ok(_) => f.push(refuse(CLASS_ONE_SIDED, format!("{at}: data on {on} only (not zero by value)"))),
                Err(r) => f.push(refuse(r.name, format!("{at}: data on {on} only: {}", r.detail))),
            }
        }
        both += cx.intersection(&cy).count();
    }
    stage!("presence", f);
    counts.insert("classes_compared".to_owned(), both + one_sided_zero);
    counts.insert("classes_one_sided_zero_by_value".to_owned(), one_sided_zero);
    // 9 values: equal canonical forms, else by value
    let mut f = Vec::new();
    let (mut equal, mut equal_value) = (0, one_sided_zero);
    for k in &keys {
        let (x, y) = (ma.get(*k).unwrap_or(&empty), mb.get(*k).unwrap_or(&empty));
        for (c, dx) in x {
            let Some(dy) = y.get(c) else { continue };
            let at = format!("entry {} key {} class {}", k.0, key_text(k.1), c.join(" "));
            match decide_class(&at, domain != Domain::OneFamily, (&dx.canonical, &dy.canonical), (&dx.words, &dy.words)) {
                Outcome::Equal => equal += 1,
                Outcome::Refused(r) => f.push(r),
                Outcome::ByValue => match by_value_class(&eval_model, decoder.as_ref(), dx, dy, &fields, seed) {
                    Ok(rec) if rec.zero => {
                        equal_value += 1;
                        by_value.push(format!("{at}: {}", rec.detail));
                    }
                    Ok(_) => f.push(refuse(VALUE_DIFFERS, format!("{at}: not zero by value; {}", word_differences(&dx.words, &dy.words)))),
                    Err(r) => f.push(refuse(r.name, format!("{at}: {}", r.detail))),
                },
            }
        }
    }
    counts.insert("classes_equal_canonical".to_owned(), equal);
    counts.insert("classes_equal_by_value".to_owned(), equal_value);
    counts.insert("classes_equal".to_owned(), equal + equal_value);
    stage!("values", f);
    Ok(Verdict { domain, pass: true, refusal: None, failures: Vec::new(), stages, counts, declared, digests, prime_fields, by_value })
}

/// The decision on a class by value: the difference of the two canonical densities in the evaluation model, the
/// distinct monomials of both sides as the certificate's columns; for D3 first the words' certificate at the sampling
/// size.
fn by_value_class(
    model: &Model,
    decoder: Option<&FlavourDecoder>,
    dx: &ClassData,
    dy: &ClassData,
    fields: &[PrimeField; 2],
    seed: u64,
) -> Result<value::ValueRecord, Refusal> {
    let fail = |e: String| refuse(VALUE_UNDECIDED, e);
    if let Some(dec) = decoder {
        let words: BTreeSet<String> = dx.factors.union(&dy.factors).cloned().collect();
        let (starts, ends) = dx.legs.clone().or_else(|| dy.legs.clone()).unwrap_or_default();
        let m = model.generations();
        value::word_certificate(dec.alphabet(), &words, &starts, &ends, m, &fields[0], seed)?;
    }
    let delta = Density::from_expression(model.fields(), &(&dx.canonical - &dy.canonical)).map_err(|e| fail(e.to_string()))?;
    let delta = crate::functional::LocalFunctional::integrate(delta).map_err(|e| fail(e.to_string()))?;
    let mut columns = Vec::new();
    let mut seen = BTreeSet::new();
    for side in [&dx.canonical, &dy.canonical] {
        let d = Density::from_expression(model.fields(), side).map_err(|e| fail(e.to_string()))?;
        for m in d.monomials().map_err(|e| fail(e.to_string()))? {
            let mut unit = m.clone();
            // the column is the monomial's structure: its number set to one
            unit.coefficient = strip_number(&m.coefficient);
            let one = Density::from_monomials(model.fields(), [unit]).map_err(|e| fail(e.to_string()))?;
            if one.is_zero() || !seen.insert(one.expression().to_canonical_string()) {
                continue;
            }
            columns.push(crate::functional::LocalFunctional::integrate(one).map_err(|e| fail(e.to_string()))?);
        }
    }
    value::value_zero(model, &delta, &columns, fields, seed)
}

/// A coefficient without its numerical factor.
fn strip_number(c: &Atom) -> Atom {
    match c.as_view() {
        AtomView::Mul(m) => {
            let mut out = Atom::num(1);
            for f in m.iter() {
                if !matches!(f, AtomView::Num(_)) {
                    out = &out * f.to_owned();
                }
            }
            out
        }
        AtomView::Num(_) => Atom::num(1),
        _ => c.clone(),
    }
}

fn word_differences(x: &BTreeMap<String, Atom>, y: &BTreeMap<String, Atom>) -> String {
    if x.is_empty() && y.is_empty() {
        return "(densities compared; no words in this domain)".into();
    }
    let mut keys: BTreeSet<&String> = x.keys().collect();
    keys.extend(y.keys());
    let show = |v: Option<&Atom>| v.map_or("0".to_owned(), |v| v.to_canonical_string());
    let differing: Vec<String> = keys
        .into_iter()
        .filter(|w| x.get(*w) != y.get(*w))
        .take(4)
        .map(|w| format!("{}: {} against {}", w.split(" | ").next().unwrap_or(""), show(x.get(w)), show(y.get(w))))
        .collect();
    format!("words that differ in form: {}", differing.join("; "))
}

/// The first decision on one class.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    /// Equal canonical forms (and, when words are compared, equal words).
    Equal,
    /// Canonical forms differ: decided by value.
    ByValue,
    /// Equal canonical densities with different words: [`CRITERIA_DISAGREE`].
    Refused(Refusal),
}

/// The first decision on one class from its canonical forms (`words`: the domain compares words): equal canonical
/// densities are equal (with equal words; different words are [`CRITERIA_DISAGREE`], a decoder defect); different
/// canonical densities go to the decision by value.
pub fn decide_class(
    at: &str,
    words: bool,
    canonical: (&Atom, &Atom),
    word_maps: (&BTreeMap<String, Atom>, &BTreeMap<String, Atom>),
) -> Outcome {
    if canonical.0 != canonical.1 {
        return Outcome::ByValue;
    }
    if words && word_maps.0 != word_maps.1 {
        return Outcome::Refused(refuse(
            CRITERIA_DISAGREE,
            format!("{at}: equal canonical densities but different words ({})", word_differences(word_maps.0, word_maps.1)),
        ));
    }
    Outcome::Equal
}

/// The word census of a flavoured store on `scope`: per entry, key and class, every flavour factor with its number of
/// terms, and the factors grouped by their one-family image (a group of two or more is a pair one family cannot tell
/// apart).
pub fn word_census(model: &Model, store: &OrderStore, scope: &[String]) -> Result<Value, Refusal> {
    let dec = FlavourDecoder::new(model)?;
    let mut rows = Vec::new();
    let mut invisible = Vec::new();
    for e in store.entries().iter().filter(|e| scope.contains(&e.name)) {
        for (key, f) in &e.laurent {
            for (class, part) in f.by_class().map_err(|x| refuse(INPUT, x.to_string()))? {
                let mut words: BTreeMap<String, usize> = BTreeMap::new();
                let mut images: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
                for m in part.density().monomials().map_err(|x| refuse(INPUT, x.to_string()))? {
                    let d = dec.decode(&m)?;
                    *words.entry(d.factor.to_string()).or_insert(0) += 1;
                    let mut bare = d.factor.clone();
                    bare.powers.clear();
                    let image = dec.alphabet().to_one_family(&bare).map_err(|x| refuse(FLAVOUR_SPLIT, x.to_string()))?;
                    images.entry(format!("{image:?}")).or_default().insert(bare.to_string());
                }
                let at = format!("{} {} {}", e.name, key_text(*key), class.join(" "));
                for (image, ws) in &images {
                    if ws.len() > 1 {
                        invisible.push(json!({"at": at, "image": image, "words": ws}));
                    }
                }
                rows.push(json!({"at": at, "words": words}));
            }
        }
    }
    Ok(json!({"model": model.name(), "scope": scope, "classes": rows, "one_family_invisible_groups": invisible}))
}
