//! M13-ng, step 1: COVERAGE both ways between the groups the port's functionals EXPECT and the groups the run model
//! WRITES, per (operator, class fields, canonical flavour factor with its power of `N_g`).
//!
//! - Expected ([`expected_groups`]): every functional of an operator split at its vertex functions
//!   ([`crate::flavour_split::split_functional`]: per leg class and canonical factor the flavour-free vertex function;
//!   zero pieces dropped); never the writer under test.
//! - Written ([`model_groups`]): every rule of the operators asked for, its colour rows walked
//!   ([`crate::ng_rules::walk_row`], the walker of the flavour chains) into canonical words, each coupling cell of the
//!   row expanded in `N_g` ([`crate::rules_min::poly`]): one group per (word, exponent of `N_g` with a non-zero
//!   coefficient); the fields of a rule are its particles' fields (`reverse_map`), sorted.
//! - [`coverage`]: every expected group written and every written group expected; each miss one failure, named
//!   [`COVERAGE`].
//!
//! - [`metadata`] (step 2): loop order and role per operator, the `YUK` and `CT` tags of every coupling cell against
//!   its row's word and the loop order (the Laurent block against the expression is format 2's admission check).
//!
//! - [`values`] (step 3): the comparison BY VALUE per group (gauge components, Lorentz at conserved momenta, D, seeds,
//!   every field, each group decided by the one function).
//! - [`admit`] (the admission takes NO choice from its caller): THE ADMISSION, from the run model's bytes, the lower
//!   store's bytes and the run's records as a [`VerifiedBinding`]; the port model, the operators (the vertex entries of
//!   the tagged path's store, [`tagged_store`]), their expected functionals and metadata and the settings are derived
//!   inside; the stages in order (admission and artifact, the names `m13_ng` reads by name ([`names`]), operators,
//!   coverage with the expected groups decided non-zero by value, metadata, values); the first failing stage is the
//!   refusal, by name; an [`Admission`] has private fields and that one constructor.
//! - [`diagnose`]: the same stages on a caller's choice of functionals, metadata and settings, as a [`Diagnostic`]
//!   (a distinct type: never an admission).
//! - [`pre_launch`]: the stages of [`admit`] (the same code, `run_stages`) BEFORE LAUNCH, on the run model's bytes
//!   against the DIRECT composition store's bytes of the consuming order (its provenance, the direct writer's maximum,
//!   its target and vertex entries), with no binding, as a [`PreLaunch`] (a distinct type: never an admission; the
//!   consuming step's own bound M13-ng stays mandatory).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::Value;

use crate::flavour_split::split_functional;
use crate::flavour_words::FlavourFactor;
use crate::functional::LocalFunctional;
use crate::mu_ladder::binding::VerifiedBinding;
use crate::networks::build::NetModel;
use crate::ng_rules::{RulesRefusal, walk_row};
use crate::rules_min::poly;
use crate::spec::Model;
use crate::store::{LaurentKey, OrderStore, Role};

pub mod names;
pub mod propagators;
pub mod values;
pub mod walker;

/// A group missing on one side.
pub const COVERAGE: &str = "m13ng_coverage";
/// An input this cannot read (a functional the split refuses, a rule without fields, a coupling that does not parse,
/// a negative power of `N_g`).
pub const INPUT: &str = "m13ng_input";

/// The symbol of the number of generations.
const N_G: &str = crate::writer::generations::N_G;

/// Whether the run model has a flavour group (`sm_ng`); without one (the one-family model) every row's word is `1`.
fn flavoured(m: &NetModel) -> Result<bool, RulesRefusal> {
    Ok(crate::networks::flavour::alphabet(m)
        .map_err(|e| refuse(INPUT, format!("the alphabet: {e}")))?
        .is_some())
}

fn refuse(name: &str, detail: impl Into<String>) -> RulesRefusal {
    RulesRefusal {
        name: name.to_owned(),
        detail: detail.into(),
    }
}

/// One group: operator, the class's fields (sorted), the canonical factor's text (its power of `N_g` included).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Group {
    /// The operator (`DeltaS1`, `E1`, ...).
    pub operator: String,
    /// The fields of the class, sorted.
    pub fields: Vec<String>,
    /// The canonical flavour factor (words library's print form).
    pub factor: String,
}

/// The groups the functionals `(operator, functional)` expect.
///
/// # Errors
///
/// [`INPUT`]: the flavour split's refusal, named.
pub fn expected_groups(ng: &Model, functionals: &[(String, LocalFunctional)]) -> Result<BTreeSet<Group>, RulesRefusal> {
    let mut out = BTreeSet::new();
    for (op, f) in functionals {
        let split = split_functional(ng, f).map_err(|e| refuse(INPUT, format!("{op}: [{}] {e}", e.name())))?;
        for (class, factor, v) in split {
            if v.is_zero() {
                continue;
            }
            let mut fields = class;
            fields.sort();
            out.insert(Group {
                operator: op.clone(),
                fields,
                factor: factor.to_string(),
            });
        }
    }
    Ok(out)
}

/// The groups the rules of the operators `ops` write.
///
/// # Errors
///
/// [`INPUT`] (a particle without field, a coupling that does not parse or holds a negative power of `N_g`, a rule
/// whose rows and colour rows disagree), the walker's refusals.
pub fn model_groups(m: &NetModel, ops: &BTreeSet<String>) -> Result<BTreeSet<Group>, RulesRefusal> {
    let doc = &m.value;
    let fields_of = |p: &str| -> Result<String, RulesRefusal> {
        doc.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{p}/field"))
            .and_then(Value::as_str)
            .map(str::to_owned)
            .ok_or_else(|| refuse(INPUT, format!("particle {p}: no field in the reverse map")))
    };
    let mut powers_of: BTreeMap<String, BTreeSet<u32>> = BTreeMap::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let name = c["name"].as_str().unwrap_or_default().to_owned();
        let e = c["expression"]
            .as_str()
            .ok_or_else(|| refuse(INPUT, format!("coupling {name}: no expression")))?;
        let p = poly::parse(e).map_err(|x| refuse(INPUT, format!("coupling {name}: {x}")))?;
        let mut ks = BTreeSet::new();
        for (mono, q) in &p {
            if q.is_zero() {
                continue;
            }
            let k = mono.iter().filter(|(s, _)| s == N_G).map(|(_, n)| *n).sum::<i64>();
            let k = u32::try_from(k).map_err(|_| refuse(INPUT, format!("coupling {name}: a power {k} of {N_G}")))?;
            ks.insert(k);
        }
        powers_of.insert(name, ks);
    }
    let block_rules = doc.pointer("/extensions/hepkit_renorm/index_model/rules");
    let flavoured = flavoured(m)?;
    let mut out = BTreeSet::new();
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let Some(op) = r["operator"].as_str().filter(|o| ops.contains(*o)) else { continue };
        let name = r["name"].as_str().unwrap_or_default();
        let mut fields: Vec<String> = r["particles"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|p| fields_of(p.as_str().unwrap_or_default()))
            .collect::<Result<_, _>>()?;
        fields.sort();
        let grid = r["couplings"].as_array().cloned().unwrap_or_default();
        let entry_rows = block_rules
            .and_then(|b| b.get(name))
            .map_or(0, |e| e["rows"].as_array().map_or(0, Vec::len));
        for (i, row) in grid.iter().enumerate() {
            let words: BTreeSet<FlavourFactor> = if entry_rows == 0 || !flavoured {
                [FlavourFactor::one()].into()
            } else {
                let idx = if entry_rows == grid.len() {
                    i
                } else if entry_rows == 1 {
                    0
                } else {
                    return Err(refuse(INPUT, format!("rule {name}: {entry_rows} rows for {} colour rows", grid.len())));
                };
                walk_row(m, name, idx)?.into_iter().map(|t| t.flavour).collect()
            };
            let mut ks: BTreeSet<u32> = BTreeSet::new();
            for c in row.as_array().into_iter().flatten().filter_map(Value::as_str) {
                ks.extend(powers_of.get(c).into_iter().flatten().copied());
            }
            for w in &words {
                for k in &ks {
                    let mut f = w.clone();
                    if *k > 0 {
                        f.powers.insert(N_G.to_owned(), *k);
                    }
                    out.insert(Group {
                        operator: op.to_owned(),
                        fields: fields.clone(),
                        factor: f.to_string(),
                    });
                }
            }
        }
    }
    Ok(out)
}

/// Coverage both ways: one failure per expected group not written and per written group not expected.
pub fn coverage(expected: &BTreeSet<Group>, written: &BTreeSet<Group>) -> Vec<String> {
    let mut out = Vec::new();
    for g in expected.difference(written) {
        out.push(format!(
            "{COVERAGE}: expected and not written: {} {:?} {}",
            g.operator, g.fields, g.factor
        ));
    }
    for g in written.difference(expected) {
        out.push(format!(
            "{COVERAGE}: written and not expected: {} {:?} {}",
            g.operator, g.fields, g.factor
        ));
    }
    out
}

/// Metadata of a rule that is not right for its operator.
pub const METADATA: &str = "m13ng_metadata";
/// A coupling's order tags that do not match its row, its rule or its expression.
pub const ORDERS: &str = "m13ng_orders";

/// `m13_ng`'s metadata checks on the rules of the operators of `expected` (operator -> (loop order, admitted
/// roles)), with the port model `spec`:
/// - [`METADATA`]: a rule's `loop_order` other than its operator's, a `role` outside the operator's roles, a
///   `grassmann_order` other than the rule's odd legs in printed order (the order the expected vertex is taken in);
/// - [`ORDERS`]: EVERY `orders` tag of every coupling cell against what the cell must carry: the coupling kind from
///   each monomial of its expression (`G<factor>` = the degree in that factor's gauge coupling, `YUK` = the letters
///   of the row's word plus the degree in the Yukawa couplings, `POT` = the degree in the quartic potential
///   couplings; every monomial of one coupling the same), the role kind from the rule (`CT` = the operator's loop
///   order, `DELTA` for `breaking`, `CTPOLE` for `ct_singular`, `CTFIN` for `ct_finite`, `SRC` = the number of
///   source legs); a tag outside these, or one missing, is refused.
///
/// A Laurent block that is not its coupling's expression and a Grassmann order that is not the set of odd legs are
/// refused before, at the admission of the model (format 2's parser, `format2_parser`: "the Laurent block ... does
/// not sum to its expression"; FeynKit's `GrassmannOrder`), which every input of these checks passes
/// ([`NetModel::from_text`]).
///
/// # Errors
///
/// [`INPUT`] (a coupling that does not parse, rows that do not match the colour rows, a particle without field), the
/// walker's refusals.
#[allow(clippy::too_many_lines)]
pub fn metadata(
    spec: &Model,
    m: &NetModel,
    expected: &BTreeMap<String, (i64, BTreeSet<String>)>,
) -> Result<Vec<String>, RulesRefusal> {
    let doc = &m.value;
    let flavoured = flavoured(m)?;
    let names = crate::writer::OrderNames::default();
    // the coupling-kind tag of each symbol
    let mut kind_of: BTreeMap<String, String> = BTreeMap::new();
    for f in spec.spec().group.factors() {
        kind_of.insert(f.coupling().to_owned(), names.gauge.replace("{factor}", f.name()));
    }
    for y in &spec.spec().yukawas {
        kind_of.insert(y.coupling.clone(), names.yukawa.clone());
    }
    for t in spec.spec().potential.iter().filter(|t| t.bilinears.len() >= 2) {
        kind_of.insert(t.coupling.clone(), names.potential.clone());
    }
    let table = spec.fields();
    let field_of = |p: &str| -> Result<String, RulesRefusal> {
        doc.pointer(&format!("/extensions/hepkit_renorm/reverse_map/particles/{p}/field"))
            .and_then(Value::as_str)
            .map(str::to_owned)
            .ok_or_else(|| refuse(INPUT, format!("particle {p}: no field in the reverse map")))
    };
    let mut out = Vec::new();
    let mut couplings: BTreeMap<String, &Value> = BTreeMap::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        couplings.insert(c["name"].as_str().unwrap_or_default().to_owned(), c);
    }
    let block_rules = doc.pointer("/extensions/hepkit_renorm/index_model/rules");
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let Some(op) = r["operator"].as_str() else { continue };
        let Some((lo, roles)) = expected.get(op) else { continue };
        let name = r["name"].as_str().unwrap_or_default();
        if r["loop_order"].as_i64() != Some(*lo) {
            out.push(format!("{METADATA}: rule {name}: loop order {} (operator {op}: {lo})", r["loop_order"]));
        }
        let role = r["role"].as_str().unwrap_or_default();
        if !roles.contains(role) {
            out.push(format!("{METADATA}: rule {name}: role {role} (operator {op}: {roles:?})"));
        }
        let mut odd = Vec::new();
        let mut sources = 0i64;
        for (k, p) in r["particles"].as_array().into_iter().flatten().enumerate() {
            let f = field_of(p.as_str().unwrap_or_default())?;
            let info = table
                .get(&f)
                .ok_or_else(|| refuse(INPUT, format!("rule {name}: field {f} not in the port model")))?;
            if info.odd {
                odd.push(k as i64);
            }
            if info.is_source() {
                sources += 1;
            }
        }
        let declared: Option<Vec<i64>> = r["grassmann_order"]
            .as_array()
            .map(|a| a.iter().filter_map(Value::as_i64).collect());
        if declared.as_ref() != Some(&odd) {
            out.push(format!(
                "{METADATA}: rule {name}: grassmann_order {} (the odd legs in printed order: {odd:?})",
                r["grassmann_order"]
            ));
        }
        // the role-kind tags this rule's cells carry
        let mut role_tags: BTreeMap<String, i64> = BTreeMap::new();
        if sources > 0 {
            role_tags.insert(names.source.clone(), sources);
        }
        match role {
            "breaking" => {
                role_tags.insert(names.breaking.clone(), 1);
            }
            "ct_singular" => {
                role_tags.insert(names.singular.clone(), 1);
            }
            "ct_finite" => {
                role_tags.insert(names.finite.clone(), 1);
            }
            _ => {}
        }
        if *lo > 0 {
            role_tags.insert(names.loop_order.clone(), *lo);
        }
        let grid = r["couplings"].as_array().cloned().unwrap_or_default();
        let entry_rows = block_rules
            .and_then(|b| b.get(name))
            .map_or(0, |e| e["rows"].as_array().map_or(0, Vec::len));
        for (i, row) in grid.iter().enumerate() {
            let weights: BTreeSet<usize> = if entry_rows == 0 || !flavoured {
                [0].into()
            } else {
                let idx = if entry_rows == grid.len() {
                    i
                } else if entry_rows == 1 {
                    0
                } else {
                    return Err(refuse(INPUT, format!("rule {name}: {entry_rows} rows for {} colour rows", grid.len())));
                };
                walk_row(m, name, idx)?.into_iter().map(|t| t.flavour.degree()).collect()
            };
            if weights.len() != 1 {
                out.push(format!("{ORDERS}: rule {name}, row {i}: words of weights {weights:?} in one row"));
                continue;
            }
            let w = *weights.iter().next().expect("one weight") as i64;
            for cn in row.as_array().into_iter().flatten().filter_map(Value::as_str) {
                let Some(c) = couplings.get(cn) else {
                    return Err(refuse(INPUT, format!("rule {name}: coupling {cn} not declared")));
                };
                let mut have: BTreeMap<String, i64> = BTreeMap::new();
                for p in c["orders"].as_array().into_iter().flatten() {
                    if let (Some(o), Some(n)) = (p[0].as_str(), p[1].as_i64()) {
                        *have.entry(o.to_owned()).or_insert(0) += n;
                    }
                }
                have.retain(|_, n| *n != 0);
                let e = c["expression"]
                    .as_str()
                    .ok_or_else(|| refuse(INPUT, format!("coupling {cn}: no expression")))?;
                let p = poly::parse(e).map_err(|x| refuse(INPUT, format!("coupling {cn}: {x}")))?;
                let mut kinds: BTreeSet<BTreeMap<String, i64>> = BTreeSet::new();
                for (mono, q) in &p {
                    if q.is_zero() {
                        continue;
                    }
                    let mut k: BTreeMap<String, i64> = BTreeMap::new();
                    for (s, n) in mono {
                        if let Some(o) = kind_of.get(s) {
                            *k.entry(o.clone()).or_insert(0) += n;
                        }
                    }
                    kinds.insert(k);
                }
                if kinds.len() > 1 {
                    out.push(format!(
                        "{ORDERS}: rule {name}, row {i}, coupling {cn}: monomials of different orders {kinds:?}"
                    ));
                    continue;
                }
                let mut want = kinds.into_iter().next().unwrap_or_default();
                *want.entry(names.yukawa.clone()).or_insert(0) += w;
                for (o, n) in &role_tags {
                    want.insert(o.clone(), *n);
                }
                want.retain(|_, n| *n != 0);
                let tags: BTreeSet<&String> = have.keys().chain(want.keys()).collect();
                for o in tags {
                    let (h, x) = (have.get(o).copied().unwrap_or(0), want.get(o).copied().unwrap_or(0));
                    if h == x {
                        continue;
                    }
                    let why = if *o == names.loop_order {
                        format!("loop order {lo}")
                    } else if *o == names.yukawa {
                        format!("the row's word has {w} letters, the expression {} Yukawa couplings", x - w)
                    } else if role_tags.contains_key(o) || [&names.breaking, &names.singular, &names.finite, &names.source].contains(&o) {
                        format!("role {role}, {sources} source legs")
                    } else if kind_of.values().any(|k| k == o) {
                        "the expression".to_owned()
                    } else {
                        "not a tag of this model's couplings".to_owned()
                    };
                    out.push(format!("{ORDERS}: rule {name}, row {i}, coupling {cn}: {o} {h}, {why}"));
                }
            }
        }
    }
    Ok(out)
}

/// The operator metadata of a store's entries for [`metadata`]: per entry its loop order and the roles its rules
/// carry (the entry's role; a `tree` entry's classes with a source leg are written `source`).
pub fn meta_of_store(store: &OrderStore, ops: &BTreeSet<String>) -> BTreeMap<String, (i64, BTreeSet<String>)> {
    let mut out = BTreeMap::new();
    for e in store.entries().iter().filter(|e| ops.contains(&e.name)) {
        let mut roles: BTreeSet<String> = [e.role.as_str().to_owned()].into();
        if e.role == Role::Tree {
            roles.insert("source".to_owned());
        }
        out.insert(e.name.clone(), (i64::from(e.loop_order), roles));
    }
    out
}

/// The declarations of the run model the admission checks against the tagged path's store, each failure named
/// [`METADATA`]:
/// - the declared Laurent window (`extensions.hepkit_renorm.operators.<op>`) of every operator of the store it
///   declares: `laurent_powers` is the entry's powers of `eps` ([`crate::store::StoreEntry::powers`]); `laurent_keys`,
///   where declared, the entry's keys; an operator the model writes without a declared window is refused;
/// - `N_g`, when a coupling's expression uses it: declared once, `external` and `real` (a number of generations).
///
/// # Errors
///
/// [`INPUT`]: a coupling expression that does not parse.
pub fn declarations(m: &NetModel, store: &OrderStore) -> Result<Vec<String>, RulesRefusal> {
    const N_G: &str = crate::writer::generations::N_G;
    let doc = &m.value;
    let mut out = Vec::new();
    let declared = doc.pointer("/extensions/hepkit_renorm/operators").and_then(Value::as_object);
    let written = written_operators(m);
    for e in store.entries() {
        let Some(ann) = declared.and_then(|d| d.get(&e.name)) else {
            if written.contains(&e.name) {
                out.push(format!(
                    "{METADATA}: operator {}: written, no declared Laurent window (extensions.hepkit_renorm.operators)",
                    e.name
                ));
            }
            continue;
        };
        let want: Vec<i64> = e.powers().into_iter().map(i64::from).collect();
        let have: Option<Vec<i64>> = ann["laurent_powers"]
            .as_array()
            .and_then(|a| a.iter().map(Value::as_i64).collect::<Option<Vec<_>>>());
        if have.as_ref() != Some(&want) {
            out.push(format!(
                "{METADATA}: operator {}: the declared Laurent window laurent_powers {} is not the store's (its powers of eps {want:?})",
                e.name, ann["laurent_powers"]
            ));
        }
        if let Some(keys) = ann.get("laurent_keys") {
            let want: Vec<(i64, i64)> = e.keys().into_iter().map(|(r, x)| (i64::from(r), i64::from(x))).collect();
            let have: Option<Vec<(i64, i64)>> = keys
                .as_array()
                .and_then(|a| a.iter().map(|k| Some((k[0].as_i64()?, k[1].as_i64()?))).collect::<Option<Vec<_>>>());
            if have.as_ref() != Some(&want) {
                out.push(format!(
                    "{METADATA}: operator {}: the declared laurent_keys {keys} are not the store's {want:?}",
                    e.name
                ));
            }
        }
    }
    let mut uses = false;
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let e = c["expression"].as_str().unwrap_or_default();
        let p = poly::parse(e).map_err(|x| refuse(INPUT, format!("coupling {}: {x}", c["name"])))?;
        uses |= p.keys().any(|mono| mono.iter().any(|(s, _)| s == N_G));
    }
    if uses {
        let ps: Vec<&Value> = doc["parameters"].as_array().into_iter().flatten().filter(|p| p["name"] == N_G).collect();
        match ps.as_slice() {
            [p] => {
                if p["nature"] != "external" {
                    out.push(format!("{METADATA}: {N_G}: used by the couplings, its nature is {} (external expected)", p["nature"]));
                }
                if p["parameter_type"] != "real" {
                    out.push(format!(
                        "{METADATA}: {N_G}: used by the couplings, its parameter_type is {} (real expected: a number of generations)",
                        p["parameter_type"]
                    ));
                }
            }
            _ => out.push(format!("{METADATA}: {N_G}: used by the couplings, declared {} times as a parameter", ps.len())),
        }
    }
    Ok(out)
}

/// A run model its admission refuses ([`NetModel::from_text`]: FeynKit's model with format 2's parser, the scheme,
/// the index model's admission for runs, the label rows): the admission's own name in the detail.
pub const ADMISSION: &str = "m13ng_admission";
/// An operator the run model writes that is not a vertex entry of the tagged path's store, or a vertex entry whose
/// expected vertex is not zero and that the run model does not write.
pub const OPERATORS: &str = "m13ng_operators";
/// The records' binding is not of the consuming order (the tagged path: the order the lower store is the store of, its
/// target; a direct step: the order that consumes the step's composition, whose target is at least that order).
pub const BINDING: &str = "m13ng_binding";

/// The stages' findings (the admission's, or a diagnostic's), in the order of the stages.
#[derive(Clone, Debug, Default)]
struct Stages {
    operators: Vec<String>,
    coverage: Vec<String>,
    metadata: Vec<String>,
    values: values::ValueReport,
    expected_groups: usize,
    written_groups: usize,
}

impl Stages {
    /// The first stage with a failure (operators, coverage, metadata, values), refused by the name of its first
    /// failure, every failure of that stage in the detail.
    fn first_failure(&self) -> Result<(), RulesRefusal> {
        for stage in [&self.operators, &self.coverage, &self.metadata, &self.values.failures] {
            if let Some(first) = stage.first() {
                let name = first.split(':').next().unwrap_or(first);
                return Err(refuse(name, stage.join("; ")));
            }
        }
        Ok(())
    }
}

/// The operators the run model WRITES: those of its vertex rules (an operator declared with no rule writes nothing).
fn written_operators(m: &NetModel) -> BTreeSet<String> {
    m.value["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|r| r["operator"].as_str().map(str::to_owned))
        .collect()
}

/// The stages on an admitted model `m` with the expected functionals, the metadata and the settings given; with
/// `required` (the admission) the operator check too: every written operator is one of `required`, every operator
/// with an expected group decided non-zero is written.
fn stages(
    spec: &Model,
    m: &NetModel,
    expected: &[(String, Vec<(LaurentKey, LocalFunctional)>)],
    meta: &BTreeMap<String, (i64, BTreeSet<String>)>,
    opts: &values::ValueOptions,
    required: Option<&BTreeSet<String>>,
) -> Result<Stages, RulesRefusal> {
    let ops: BTreeSet<String> = expected.iter().map(|(o, _)| o.clone()).chain(meta.keys().cloned()).collect();
    let values = values::compare_values(spec, m, expected, opts)?;
    let written = model_groups(m, &ops)?;
    let coverage = coverage(&values.expected_nonzero, &written);
    let metadata = metadata(spec, m, meta)?;
    let mut operators = Vec::new();
    if let Some(required) = required {
        let file = written_operators(m);
        for o in file.difference(required) {
            operators.push(format!(
                "{OPERATORS}: operator {o}: written, not a vertex entry of the tagged path's store (its vertex entries: {required:?})"
            ));
        }
        let nonzero: BTreeSet<&String> = values.expected_nonzero.iter().map(|g| &g.operator).collect();
        for o in nonzero {
            if !file.contains(o) {
                operators.push(format!("{OPERATORS}: operator {o}: its expected vertex is not zero, the model writes no rule of it"));
            }
        }
    }
    Ok(Stages {
        operators,
        coverage,
        metadata,
        expected_groups: values.expected_nonzero.len(),
        written_groups: written.len(),
        values,
    })
}

/// What a DIAGNOSTIC comparison ([`diagnose`]) found: the stages on the caller's expected functionals, metadata and
/// settings. A diagnostic is never an admission: its type is not [`Admission`], and nothing converts one into the
/// other.
///
/// ```compile_fail,E0308
/// fn no_admission_from_a_diagnostic(d: feynkit_renorm::m13_ng::Diagnostic) -> feynkit_renorm::m13_ng::Admission {
///     d
/// }
/// ```
#[derive(Clone, Debug, Default)]
pub struct Diagnostic {
    /// sha256 of the run model's text.
    pub model_sha256: String,
    /// The stage [`names`]: its findings, each line starting with its name.
    pub names: Vec<String>,
    /// Groups expected (non-zero by value) of the operators asked for.
    pub expected_groups: usize,
    /// Groups written of the operators asked for.
    pub written_groups: usize,
    /// Coverage both ways ([`COVERAGE`]).
    pub coverage: Vec<String>,
    /// Metadata ([`METADATA`], [`ORDERS`]).
    pub metadata: Vec<String>,
    /// The values ([`values::VALUE`]).
    pub values: values::ValueReport,
}

impl Diagnostic {
    /// The first stage with a failure (names, coverage, metadata, values) by the name of its first failure.
    ///
    /// # Errors
    ///
    /// That failure.
    pub fn first_failure(&self) -> Result<(), RulesRefusal> {
        names::first_failure(&self.names)?;
        Stages {
            operators: Vec::new(),
            coverage: self.coverage.clone(),
            metadata: self.metadata.clone(),
            values: self.values.clone(),
            ..Default::default()
        }
        .first_failure()
    }
}

/// A DIAGNOSTIC of M13-ng (never an admission: [`Diagnostic`]): the stages of [`admit`] on the CALLER's expected
/// functionals `expected` (`(operator, [(Laurent key, functional)])`), operator metadata `meta` ([`meta_of_store`])
/// and settings `opts` (a subset of the operators, other dimensions: what a reader wants to look at), without the
/// operator check and without any binding. [`admit`] is the admission.
///
/// Named limit: `diagnose` runs the stages even where the stage [`names`] refuses (the reverse map's rows among them,
/// are in [`Diagnostic::names`]), so the values stage runs on a file that [`admit`] refuses at `names`. It is a
/// diagnostic only, never an admission.
///
/// # Errors
///
/// [`ADMISSION`], the artifact's refusal, [`INPUT`], the walker's refusals.
pub fn diagnose(
    spec: &Model,
    model_text: &str,
    expected: &[(String, Vec<(LaurentKey, LocalFunctional)>)],
    meta: &BTreeMap<String, (i64, BTreeSet<String>)>,
    opts: &values::ValueOptions,
) -> Result<Diagnostic, RulesRefusal> {
    // the stage `names`' regularization check on the file's JSON, BEFORE the model's admission, as
    // in [`admit`]
    if let Ok(doc) = serde_json::from_str::<Value>(model_text) {
        names::first_failure(&names::regularization(&doc))?;
    }
    let m = NetModel::from_text(model_text).map_err(|e| refuse(ADMISSION, format!("[{}] {}", e.name, e.detail)))?;
    if flavoured(&m)? {
        crate::multiplet_check::sm_ng_artifact(&m.value).map_err(|(n, c)| refuse(n, c))?;
    }
    let names = names::names(spec, &m.value);
    let s = stages(spec, &m, expected, meta, opts, None)?;
    Ok(Diagnostic {
        model_sha256: crate::group_graphs::sha256_hex(model_text.as_bytes()),
        names,
        expected_groups: s.expected_groups,
        written_groups: s.written_groups,
        coverage: s.coverage,
        metadata: s.metadata,
        values: s.values,
    })
}

/// The store the tagged path's run model is written from, composed from the lower store `lower` exactly as the
/// order step composes it ([`crate::writer::full_store`]: the tree action `S0` and the tree breaking `Delta1` of the
/// port model's BRST, every entry of `lower`, the `b_d` images `bd_deltaS<l>`, `bd_DeltaS<l>` of every lower order
/// `l` that has `deltaS<l>`). A store with no `deltaS<l>` at all (a fixture of one entry; `full_store` refuses it)
/// has no image to add: `S0`, `Delta1` and its entries.
///
/// # Errors
///
/// The store's refusals (an entry named twice, ...).
pub fn tagged_store(spec: &Model, lower: &OrderStore) -> Result<OrderStore, String> {
    if lower
        .entries()
        .iter()
        .any(|e| e.name.starts_with("deltaS") && !e.name.ends_with("_eta"))
    {
        return crate::writer::full_store(spec, lower);
    }
    let e = |x: &dyn std::fmt::Display| x.to_string();
    let brst = crate::brst::Brst::new(spec);
    let mut out = OrderStore::new(lower.model(), lower.target())
        .map_err(|x| e(&x))?
        .with_generations(lower.generations().map(str::to_owned));
    out.add(
        crate::store::StoreEntry::new("S0", 0, Role::Tree, [((0u32, 0i32), brst.action().map_err(|x| e(&x))?.clone())], "the model's tree action")
            .map_err(|x| e(&x))?,
    )
    .map_err(|x| e(&x))?;
    out.add(
        crate::store::StoreEntry::new("Delta1", 0, Role::Breaking, [((0u32, 0i32), brst.breaking().map_err(|x| e(&x))?.clone())], "the model's tree breaking")
            .map_err(|x| e(&x))?,
    )
    .map_err(|x| e(&x))?;
    for entry in lower.entries() {
        out.add(entry.clone()).map_err(|x| e(&x))?;
    }
    Ok(out)
}

/// The port model a lower store's text names (its header's `model`, `target`): the builtin model; a model with a
/// symbolic multiplicity at the sampling size of the step that wrote the store's entries
/// ([`crate::classes::step_sampling_minimum`] at loop order `target - 1`).
///
/// # Errors
///
/// [`INPUT`]: no JSON, no model named, an unknown model.
pub fn port_model(lower_text: &str) -> Result<Model, RulesRefusal> {
    use crate::spec::SamplingSize;
    let doc: Value =
        serde_json::from_str(lower_text).map_err(|e| refuse(INPUT, format!("the lower store is not JSON: {e}")))?;
    let header = doc.get("header").unwrap_or(&doc);
    let name = header["model"]
        .as_str()
        .ok_or_else(|| refuse(INPUT, "the lower store names no model (header.model)"))?;
    let target = header["target"].as_u64().or_else(|| doc["target"].as_u64()).unwrap_or(1);
    let spec = Model::builtin_spec(name).map_err(|e| refuse(INPUT, format!("the lower store's model {name}: {e}")))?;
    let symbolic = matches!(spec.generations, crate::spec::Multiplicity::Symbol(_));
    let bad = |e: &dyn std::fmt::Display| refuse(INPUT, format!("the port model {name}: {e}"));
    if !symbolic {
        return Model::builtin(name).map_err(|e| bad(&e));
    }
    let probe = Model::builtin_sampled(name, SamplingSize { minimum: 2, margin: 0 }).map_err(|e| bad(&e))?;
    let l = u32::try_from(target.saturating_sub(1).max(1)).map_err(|e| bad(&e))?;
    let minimum = crate::classes::step_sampling_minimum(&probe, l).map_err(|e| bad(&e))?.minimum;
    Model::builtin_sampled(name, SamplingSize { minimum, margin: 0 }).map_err(|e| bad(&e))
}

/// The three statement lines of an `m13_ng` admission, in its order ([`admission_statement`]): one per check. A line
/// leaves only if no named limit of the check behind it lets an admitted input pass unchecked; otherwise it is
/// REPLACED by that limit in one line.
/// - Line 1, [`propagators::NOT_COMPARED`]: the check behind it is the propagator gate (stage 6); its named limits: a
///   port with a symbolic multiplicity (not run), widths (not read) and the named limit of the values. The gate's
///   other L1 entries are named in `propagators.rs`'s module documentation; none joins the line.
/// - Line 2: the check behind it is [`crate::index_model::spinor_roles::check`], the first check of every admission's
///   values stage ([`values::SPINOR_CHAIN`]); its named limit: a label shared by a Lorentz slot and a spinor slot is
///   admitted when the terms cancel.
/// - Line 3: the check behind it is the values stage on the two-leg classes of `S0` with a source leg (the narrowed
///   skip, [`values::ValueOptions::propagators`]); its named limit: the values are decided on the fixed public sample
///   stream, so a term crafted against it passes (`propagators.rs`).
pub const STATEMENT: [&str; 3] = [
    propagators::NOT_COMPARED,
    "spinor roles: checked except a label shared by a Lorentz slot and a spinor slot (M13-ng)",
    "two-leg source vertices of S0: checked except a term crafted against the fixed public sample stream (M13-ng)",
];

/// THE statement of an M13-ng admission: the ONE function [`admit`] calls, and `PublicationCheck` at its step 5; its
/// first line is the admission report's key `propagators` byte for byte.
///
/// The lines are [`STATEMENT`]'s, the same in every admission: THE ONE statement change replaced each line by its
/// named limits ([`propagators::NOT_COMPARED`]). Whatever the gate found, its report is carried BESIDE the statement
/// ([`Admission::propagator_gate`]), never in it.
#[must_use]
pub fn admission_statement() -> Vec<String> {
    STATEMENT.iter().map(|l| (*l).to_owned()).collect()
}

/// An admitted run model: private fields, one constructor ([`admit`]). It carries the digests of the bytes the
/// admission read, the port model, the binding's record and the operators it compared. What it states: [`admit`]
/// and the three lines of [`STATEMENT`].
#[derive(Clone, Debug)]
pub struct Admission {
    model_sha256: String,
    store_sha256: String,
    port_model: String,
    binding: Value,
    records: BTreeMap<String, String>,
    operators: BTreeSet<String>,
    expected_groups: usize,
    written_groups: usize,
    values: values::ValueReport,
    propagator_gate: Option<propagators::PropagatorReport>,
    statement: Vec<String>,
}

impl Admission {
    /// sha256 of the run model's bytes as read.
    #[must_use]
    pub fn model_sha256(&self) -> &str {
        &self.model_sha256
    }
    /// sha256 of the lower store's bytes as read.
    #[must_use]
    pub fn store_sha256(&self) -> &str {
        &self.store_sha256
    }
    /// The port model the lower store names.
    #[must_use]
    pub fn port_model(&self) -> &str {
        &self.port_model
    }
    /// The binding's admission record ([`VerifiedBinding::report`]).
    #[must_use]
    pub fn binding(&self) -> &Value {
        &self.binding
    }
    /// Class id -> the sha256 of the record the binding names.
    #[must_use]
    pub fn records(&self) -> &BTreeMap<String, String> {
        &self.records
    }
    /// The operators compared: the vertex entries of the tagged path's store ([`tagged_store`]).
    #[must_use]
    pub fn operators(&self) -> &BTreeSet<String> {
        &self.operators
    }
    /// Groups expected (non-zero by value).
    #[must_use]
    pub fn expected_groups(&self) -> usize {
        self.expected_groups
    }
    /// Groups written.
    #[must_use]
    pub fn written_groups(&self) -> usize {
        self.written_groups
    }
    /// What the comparison by value did (every group agreed).
    #[must_use]
    pub fn values(&self) -> &values::ValueReport {
        &self.values
    }
    /// The admission's statement ([`admission_statement`]).
    #[must_use]
    pub fn statement(&self) -> &[String] {
        &self.statement
    }
    /// The admission report's key `propagators`: the statement's first line, byte for byte.
    #[must_use]
    pub fn propagators(&self) -> &str {
        &self.statement[0]
    }
    /// The propagator gate's report ([`propagators::gate_on_admitted`]), every check passed: `Some` on a port without a
    /// symbolic multiplicity; `None` on `sm_ng` ([`propagators::NOT_RUN_NG`], a named limit). It never sets the
    /// statement.
    #[must_use]
    pub fn propagator_gate(&self) -> Option<&propagators::PropagatorReport> {
        self.propagator_gate.as_ref()
    }
}

/// M13-ng, THE ADMISSION of a run model of the tagged path. It takes no choice from its caller: its inputs are the run
/// model's bytes `model_text`, the lower store's bytes `lower_store` and the run's records as a [`VerifiedBinding`];
/// everything else is DERIVED inside:
/// - the digests of the two inputs (the bytes read);
/// - the port model, named by the lower store ([`port_model`]);
/// - the binding of the order the lower store is the store of (its target; else [`BINDING`]);
/// - the operators: every vertex entry of the tagged path's store [`tagged_store`] (the lower store completed by
///   `S0`, `Delta1` and the `b_d` images, as the order step composes it); their expected functionals and metadata
///   ([`meta_of_store`]);
/// - the settings of the comparison ([`values::ValueOptions::default`]).
///
/// Stages, each refusing by name, the first that fails is the refusal:
/// 1. the admission of the model ([`ADMISSION`]) and, for a model with a flavour group, the artifact
///    ([`crate::multiplet_check::sm_ng_artifact`]: its own `sm_ng_*` name); a model whose flavour group is not its
///    lower store's model's ([`INPUT`]); then the stage [`names`]: the names `m13_ng` reads by name, as the run model
///    declares them, and the rows of its reverse map of parameters against the port ([`names::REVERSE_MAP`],
///    [`crate::reverse_map::check_rows`]) (every finding in the detail);
/// 2. the operators ([`OPERATORS`]): every operator the model writes is a vertex entry of the store, every entry
///    with an expected vertex decided non-zero is written;
/// 3. coverage both ways ([`coverage`]);
/// 4. [`metadata`] and [`declarations`] (the declared Laurent windows against the store's, `N_g` external and real);
/// 5. the values per group ([`values::compare_values`]): first the roles of the spinor indices of every vertex rule
///    ([`values::SPINOR_CHAIN`], the one check [`crate::index_model::spinor_roles::check`]) and the closed spinor
///    cycles of the compared rules ([`values::SPINOR_CYCLE`]), then every written tuple of `S0` that the expected side
///    does not create ([`values::WRITTEN_PROPAGATOR_CLASS`]), then the values;
/// 6. the propagator gate ([`propagators::gate_on_admitted`], its names `m13ng_propgate_*`), with the `S0` entry of
///    the tagged path's store, on a port without a symbolic multiplicity. On `sm_ng` it is not run
///    ([`propagators::NOT_RUN_NG`], a named limit).
///
/// What an admission states: "At the compared dimensions D = 4, 6, 8, extended by 2 while undecided and refused past
/// 14, equality of the written and the expected vertex values is an identity in D, up to the chance of an unlucky
/// sample, for a document chosen independently of the comparison's sample stream." Then the three lines of
/// [`STATEMENT`] ([`admission_statement`]), in every admission:
/// - [`propagators::NOT_COMPARED`]: stage 6 compares the run model's `propagators` with `S0` on a port without a
///   symbolic multiplicity (the two-leg classes of `S0` without a source leg are not expected of the vertex rules,
///   [`values::ValueOptions::propagators`]);
/// - "spinor roles: checked except a label shared by a Lorentz slot and a spinor slot (M13-ng)": stage 5's first
///   check;
/// - "two-leg source vertices of S0: checked except a term crafted against the fixed public sample stream (M13-ng)":
///   stage 5 compares them.
///
/// The sample stream is fixed and public: a document built against it can be admitted; the claim is provisional
/// ("decided in four fixed public prime fields; a term crafted as a multiple of their product is not caught").
///
/// # Errors
///
/// The refusals of the stages; [`INPUT`] (a lower store that does not parse, a composition its store refuses), the
/// walker's refusals.
pub fn admit(model_text: &str, lower_store: &str, binding: &VerifiedBinding) -> Result<Admission, RulesRefusal> {
    let model_sha256 = crate::group_graphs::sha256_hex(model_text.as_bytes());
    let store_sha256 = crate::group_graphs::sha256_hex(lower_store.as_bytes());
    let spec = port_model(lower_store)?;
    let lower = OrderStore::from_json(&spec, lower_store)
        .map_err(|e| refuse(INPUT, format!("the lower store (sha256 {store_sha256}): {e}")))?;
    if binding.order() != lower.target() {
        return Err(refuse(
            BINDING,
            format!(
                "{}: binds records of order {}; the lower store (sha256 {store_sha256}) is the store of order {}",
                binding.stated_by(),
                binding.order(),
                lower.target()
            ),
        ));
    }
    let store = tagged_store(&spec, &lower).map_err(|e| refuse(INPUT, format!("the tagged path's store: {e}")))?;
    let s0_source = "the S0 entry of the tagged path's store (tagged_store: Brst::new(&spec).action())";
    admit_stages(&spec, model_text, &store, model_sha256, store_sha256, binding, s0_source)
}

/// `m13_ng` of a DIRECT step: the run model admitted by the stages of [`admit`] against the step's OWN in-memory
/// composition `composed` (in place of [`tagged_store`]), the port model the step's `spec` (no `port_model`).
/// `store_sha256` is the sha256 of `composed.to_json()` (the numeric arm's regenerated composition text). The
/// binding binds records of the CONSUMING order `consuming` (the step's order `c`), and the composition's target is
/// at least `c` ([`BINDING`] otherwise: at `c < T`, the order-2 step at `T = 3`, the records are of order `c`, not
/// of the target).
///
/// # Errors
///
/// As [`admit`]; [`INPUT`] when the composition has no text.
pub(crate) fn admit_composed(
    spec: &Model,
    model_text: &str,
    composed: &OrderStore,
    binding: &VerifiedBinding,
    consuming: u32,
) -> Result<Admission, RulesRefusal> {
    let model_sha256 = crate::group_graphs::sha256_hex(model_text.as_bytes());
    let text = composed.to_json().map_err(|e| refuse(INPUT, format!("the step's composition has no text: {e}")))?;
    let store_sha256 = crate::group_graphs::sha256_hex(text.as_bytes());
    if binding.order() != consuming || composed.target() < consuming {
        return Err(refuse(
            BINDING,
            format!(
                "{}: binds records of order {}; the step consumes the composition of order {consuming} (target {}; sha256 {store_sha256})",
                binding.stated_by(),
                binding.order(),
                composed.target()
            ),
        ));
    }
    let s0_source = "the S0 entry of the step's composition (direct_closing::composition_locked)";
    admit_stages(spec, model_text, composed, model_sha256, store_sha256, binding, s0_source)
}

/// The stages of [`admit`] and [`admit_composed`] on `store` (unchanged from [`admit`]'s body): [`run_stages`], then
/// the binding's record.
fn admit_stages(
    spec: &Model,
    model_text: &str,
    store: &OrderStore,
    model_sha256: String,
    store_sha256: String,
    binding: &VerifiedBinding,
    s0_source: &str,
) -> Result<Admission, RulesRefusal> {
    let c = run_stages(spec, model_text, store, &model_sha256, &store_sha256, s0_source, binding.stated_by())?;
    Ok(Admission {
        model_sha256,
        store_sha256,
        port_model: spec.name().to_owned(),
        binding: binding.report().clone(),
        records: binding.digests().clone(),
        operators: c.required,
        expected_groups: c.expected_groups,
        written_groups: c.written_groups,
        values: c.values,
        propagator_gate: c.propagator_gate,
        statement: admission_statement(),
    })
}

/// What the stages found on an admitted run model (every stage passed): the operators compared, the group counts, the
/// values and the propagator gate's report.
struct Passed {
    required: BTreeSet<String>,
    expected_groups: usize,
    written_groups: usize,
    values: values::ValueReport,
    propagator_gate: Option<propagators::PropagatorReport>,
}

/// THE stages 1 to 6 of [`admit`] on `store` (the body [`admit_stages`] had before the pre-launch entry; moved, not
/// changed): `run` names the run in the propagator gate's report ([`VerifiedBinding::stated_by`] for an admission,
/// the pre-launch text for [`pre_launch`]). The first failing stage is the refusal.
fn run_stages(
    spec: &Model,
    model_text: &str,
    store: &OrderStore,
    model_sha256: &str,
    store_sha256: &str,
    s0_source: &str,
    run: String,
) -> Result<Passed, RulesRefusal> {
    let required: BTreeSet<String> = store.entries().iter().filter(|e| e.vertex).map(|e| e.name.clone()).collect();
    // the stage `names`' regularization check on the file's JSON, BEFORE the model's admission:
    // FeynKit's load reads that block itself
    if let Ok(doc) = serde_json::from_str::<Value>(model_text) {
        names::first_failure(&names::regularization(&doc))?;
    }
    let m = NetModel::from_text(model_text).map_err(|e| refuse(ADMISSION, format!("[{}] {}", e.name, e.detail)))?;
    let flavoured = flavoured(&m)?;
    if flavoured != spec.is_symbolic() {
        return Err(refuse(
            INPUT,
            format!(
                "the run model {} a flavour group; the lower store's model {} {} a symbolic multiplicity",
                if flavoured { "has" } else { "has no" },
                spec.name(),
                if spec.is_symbolic() { "has" } else { "has no" }
            ),
        ));
    }
    if flavoured {
        crate::multiplet_check::sm_ng_artifact(&m.value).map_err(|(n, c)| refuse(n, c))?;
    }
    // the stage `names`: right after the model's admission and the artifact, before every other stage
    names::first_failure(&names::names(spec, &m.value))?;
    let expected = values::expected_of_store(store, &required);
    let meta = meta_of_store(store, &required);
    let mut s = stages(spec, &m, &expected, &meta, &values::ValueOptions::default(), Some(&required))?;
    s.metadata.extend(declarations(&m, store)?);
    s.first_failure()?;
    // 6. the propagator gate: the last stage, on a port without a symbolic multiplicity
    let propagator_gate = if spec.is_symbolic() {
        None
    } else {
        let s0 = store.entry("S0").and_then(|e| e.laurent.get(&(0, 0))).ok_or_else(|| {
            refuse(propagators::INPUT, format!("{}: the tagged path's store has no S0 at (0, 0)", propagators::INPUT))
        })?;
        let mut r = propagators::gate_on_admitted(spec, &m, s0, &s.values.expected_nonzero)?;
        model_sha256.clone_into(&mut r.model_sha256);
        store_sha256.clone_into(&mut r.store_sha256);
        r.port_model = format!("port model named by the lower store: {}", spec.name());
        r.model_name = m.model.name().to_owned();
        r.s0_source = s0_source.to_owned();
        r.run = run;
        r.first_failure()?;
        Some(r)
    };
    Ok(Passed {
        required,
        expected_groups: s.expected_groups,
        written_groups: s.written_groups,
        values: s.values,
        propagator_gate,
    })
}

// ------------------------------------------------------------------------------- the unbound pre-launch stages

/// The direct composition read before launch is not of the consuming order `c`: a consuming order below 2, a
/// provenance order other than `c`, a direct writer maximum other than `c - 1`, a target below `c`, or a highest VERTEX
/// entry of a loop order other than `c - 1` (a non-vertex entry supplies no order).
pub const PRE_LAUNCH_ORDER: &str = "m13ng_pre_launch_order";
/// The composition read before launch is not a DIRECT composition: its provenance does not state the direct composer
/// ([`direct_composition_producer`]), or it names a lower-order solution that this build cannot read ([`own_lower`]).
pub const PRE_LAUNCH_NOT_DIRECT: &str = "m13ng_pre_launch_not_direct";
/// The keys under which a file states where its lower-order solution comes from, when that solution is not one this
/// program computed itself. The program writes none of them.
pub const LOWER_SOLUTION_KEYS: [&str; 3] = ["lower_producer", "lower_final", "lower_producer_report_sha256"];

/// The text of the refusal of such a file.
pub const LOWER_SOLUTION_UNREADABLE: &str = "this file refers to a lower-order solution that this build cannot read";

/// The counterterms of an order need those of the orders below it, the lower-order solution, and this program reads
/// one of its own closings only. `provenance` is a composition's (its store's or its producer report's) or the
/// `composition_provenance` of a pre-use record.
///
/// # Errors
///
/// [`LOWER_SOLUTION_UNREADABLE`] when the provenance has one of [`LOWER_SOLUTION_KEYS`], whatever its value.
pub fn own_lower(provenance: &Value) -> Result<(), &'static str> {
    if LOWER_SOLUTION_KEYS.iter().any(|k| provenance.get(k).is_some()) { Err(LOWER_SOLUTION_UNREADABLE) } else { Ok(()) }
}
/// The name of the pre-launch check in its report ([`PreLaunch::report`]) and in the pre-use record.
pub const PRE_LAUNCH_CHECK: &str = "m13ng_pre_launch_unbound";
/// The keys of [`PreLaunch::report`], every one always present (the pre-use record's check reads exactly these).
pub const PRE_LAUNCH_KEYS: [&str; 14] = [
    "check",
    "bound",
    "model_sha256",
    "composition_sha256",
    "composition_provenance",
    "port_model",
    "consuming_order",
    "operators",
    "expected_groups",
    "written_groups",
    "values",
    "propagator_gate_run",
    "statement",
    "states",
];
/// What a pre-launch result states, and what it does not.
pub const PRE_LAUNCH_STATEMENT: &str = "pre-launch, UNBOUND: M13-ng's stages 1 to 6 passed on the run model's bytes \
    against the composition store's bytes read before launch; no run's records are bound; this is not the consuming \
    step's admission (its own bound M13-ng against its own composition stays mandatory)";

/// The producer a DIRECT composition's provenance states (`direct_closing::compose`: `"<PRODUCER>::composition"`).
#[must_use]
pub fn direct_composition_producer() -> String {
    format!("{}::composition", crate::direct_closing::PRODUCER)
}

/// The result of M13-ng's stages run BEFORE LAUNCH ([`pre_launch`]): the stages of [`admit`] on the run model against
/// the composition store's bytes, with NO binding (no run exists yet). Private fields and one constructor; it is never
/// an [`Admission`] and nothing converts one into the other, so no step can take it for its own admission (the
/// direct step's `admit_composed` returns an [`Admission`] only).
///
/// ```compile_fail,E0308
/// fn no_admission_from_a_pre_launch(p: feynkit_renorm::m13_ng::PreLaunch) -> feynkit_renorm::m13_ng::Admission {
///     p
/// }
/// ```
#[derive(Clone, Debug)]
pub struct PreLaunch {
    model_sha256: String,
    composition_sha256: String,
    provenance_producer: String,
    writer_max_loop_order: u32,
    port_model: String,
    consuming_order: u32,
    operators: BTreeSet<String>,
    expected_groups: usize,
    written_groups: usize,
    values: values::ValueReport,
    propagator_gate: Option<propagators::PropagatorReport>,
    statement: Vec<String>,
}

impl PreLaunch {
    /// sha256 of the run model's bytes as read.
    #[must_use]
    pub fn model_sha256(&self) -> &str {
        &self.model_sha256
    }
    /// sha256 of the composition store's bytes as read.
    #[must_use]
    pub fn composition_sha256(&self) -> &str {
        &self.composition_sha256
    }
    /// The producer the composition's provenance states ([`direct_composition_producer`]).
    #[must_use]
    pub fn provenance_producer(&self) -> &str {
        &self.provenance_producer
    }
    /// The direct writer's maximal loop order on the composition (`flavour_rows::mode_max_loop_order`, DIRECT: the
    /// provenance order minus one), equal to the consuming order minus one.
    #[must_use]
    pub fn writer_max_loop_order(&self) -> u32 {
        self.writer_max_loop_order
    }
    /// The port model the stages ran with (its name).
    #[must_use]
    pub fn port_model(&self) -> &str {
        &self.port_model
    }
    /// The order that consumes the composition (the run's order; the composition's provenance order).
    #[must_use]
    pub fn consuming_order(&self) -> u32 {
        self.consuming_order
    }
    /// The operators compared: the vertex entries of the composition.
    #[must_use]
    pub fn operators(&self) -> &BTreeSet<String> {
        &self.operators
    }
    /// Groups expected (non-zero by value).
    #[must_use]
    pub fn expected_groups(&self) -> usize {
        self.expected_groups
    }
    /// Groups written.
    #[must_use]
    pub fn written_groups(&self) -> usize {
        self.written_groups
    }
    /// What the comparison by value did (every group agreed).
    #[must_use]
    pub fn values(&self) -> &values::ValueReport {
        &self.values
    }
    /// The propagator gate's report: `None` on a port with a symbolic multiplicity ([`propagators::NOT_RUN_NG`]).
    #[must_use]
    pub fn propagator_gate(&self) -> Option<&propagators::PropagatorReport> {
        self.propagator_gate.as_ref()
    }
    /// The statement lines of the stages ([`admission_statement`]'s, the same lines an admission carries).
    #[must_use]
    pub fn statement(&self) -> &[String] {
        &self.statement
    }
    /// The result as the pre-use record carries it (`model_admission`'s key `pre_launch_m13_ng`): every key always
    /// present.
    #[must_use]
    pub fn report(&self) -> Value {
        serde_json::json!({
            "check": PRE_LAUNCH_CHECK,
            "bound": false,
            "model_sha256": self.model_sha256,
            "composition_sha256": self.composition_sha256,
            "composition_provenance": {
                "producer": self.provenance_producer,
                "order": self.consuming_order,
                "writer_max_loop_order": self.writer_max_loop_order,
            },
            "port_model": self.port_model,
            "consuming_order": self.consuming_order,
            "operators": self.operators,
            "expected_groups": self.expected_groups,
            "written_groups": self.written_groups,
            "values": {"groups": self.values.groups, "digest": self.values.digest},
            "propagator_gate_run": self.propagator_gate.is_some(),
            "statement": self.statement,
            "states": PRE_LAUNCH_STATEMENT,
        })
    }
}

#[cfg(test)]
impl PreLaunch {
    /// A STAND-IN result for the unit tests of the record's assembly (`model_admission`): no stage is run. Compiled in
    /// tests only, so outside them [`pre_launch`] is the one constructor.
    pub(crate) fn stand_in(model_sha256: &str, composition_sha256: &str, port_model: &str, consuming_order: u32) -> PreLaunch {
        PreLaunch {
            model_sha256: model_sha256.to_owned(),
            composition_sha256: composition_sha256.to_owned(),
            provenance_producer: direct_composition_producer(),
            writer_max_loop_order: consuming_order.saturating_sub(1),
            port_model: port_model.to_owned(),
            consuming_order,
            operators: ["DeltaS1".to_owned()].into(),
            expected_groups: 1,
            written_groups: 1,
            values: values::ValueReport { groups: 1, digest: "ab".repeat(32), ..Default::default() },
            propagator_gate: None,
            statement: admission_statement(),
        }
    }
}

/// M13-ng BEFORE LAUNCH: the stages 1 to 6 of [`admit`] ([`run_stages`], the same code) on the run model's bytes
/// `model_text` against the composition store's bytes `composition_text` (the c-composition the run model is written
/// from: `feynkit-mu-ladder direct-composition`'s store), with the port model `spec` of the consuming order `consuming`
/// (the caller's `classes::step_model`, as the direct step builds it). No binding: no run exists yet. The result is a
/// [`PreLaunch`], never an [`Admission`]; the consuming step's own bound M13-ng against its own composition is
/// unchanged and stays mandatory.
///
/// Before the stages, the composition must be the DIRECT composition of the consuming order `c`: its provenance states
/// the direct composer ([`PRE_LAUNCH_NOT_DIRECT`]) and the order `c >= 2`; the direct writer's maximal loop order on it
/// (`writer::flavour_rows::mode_max_loop_order`, the one the writer checks its `--max-loop-order` against) is `c - 1`;
/// its target is at least `c`; and its highest VERTEX entry is of loop order `c - 1` ([`PRE_LAUNCH_ORDER`]). A
/// non-vertex entry supplies no order: neither the writer nor the stages use it. A composition that names a lower-order
/// solution of another origin is refused ([`own_lower`]; [`PRE_LAUNCH_NOT_DIRECT`]).
///
/// # Errors
///
/// [`PRE_LAUNCH_NOT_DIRECT`], [`PRE_LAUNCH_ORDER`]; [`INPUT`] (a composition its store refuses); the refusals of the
/// stages, as [`admit`].
pub fn pre_launch(spec: &Model, model_text: &str, composition_text: &str, consuming: u32) -> Result<PreLaunch, RulesRefusal> {
    let model_sha256 = crate::group_graphs::sha256_hex(model_text.as_bytes());
    let composition_sha256 = crate::group_graphs::sha256_hex(composition_text.as_bytes());
    let composed = OrderStore::from_json(spec, composition_text)
        .map_err(|e| refuse(INPUT, format!("the composition store (sha256 {composition_sha256}): {e}")))?;
    let (provenance_producer, writer_max_loop_order) = direct_order(&composed, consuming, &composition_sha256)?;
    let s0_source = "the S0 entry of the composition store read before launch (m13_ng::pre_launch)";
    let run = format!("pre-launch, unbound (no run's records; composition sha256 {composition_sha256})");
    let c = run_stages(spec, model_text, &composed, &model_sha256, &composition_sha256, s0_source, run)?;
    Ok(PreLaunch {
        model_sha256,
        composition_sha256,
        provenance_producer,
        writer_max_loop_order,
        port_model: spec.name().to_owned(),
        consuming_order: consuming,
        operators: c.required,
        expected_groups: c.expected_groups,
        written_groups: c.written_groups,
        values: c.values,
        propagator_gate: c.propagator_gate,
        statement: admission_statement(),
    })
}

/// [`pre_launch`]'s order checks of a DIRECT composition consumed by order `consuming`: the provenance's producer, its
/// lower-order solution one of this program, its order, the direct writer's maximum, the target, the highest vertex
/// entry. Returns the producer and the maximum.
fn direct_order(composed: &OrderStore, consuming: u32, sha256: &str) -> Result<(String, u32), RulesRefusal> {
    use crate::writer::flavour_rows::{LoopsMode, mode_max_loop_order};
    let provenance = composed.provenance();
    let producer = provenance.and_then(|p| p["producer"].as_str()).unwrap_or_default();
    let want = direct_composition_producer();
    if producer != want {
        return Err(refuse(
            PRE_LAUNCH_NOT_DIRECT,
            format!("the composition store (sha256 {sha256}) states the producer {producer:?} in its provenance, not the direct composition {want:?} (refused)"),
        ));
    }
    own_lower(provenance.unwrap_or(&Value::Null))
        .map_err(|e| refuse(PRE_LAUNCH_NOT_DIRECT, format!("the composition store (sha256 {sha256}): {e} (refused)")))?;
    let stated = provenance.map_or(Value::Null, |p| p["order"].clone());
    let max = mode_max_loop_order(composed, LoopsMode::Direct)
        .map_err(|e| refuse(PRE_LAUNCH_ORDER, format!("the composition store (sha256 {sha256}): [{}] {}", e.name, e.detail)))?;
    let top = composed.entries().iter().filter(|e| e.vertex).map(|e| e.loop_order).max();
    if consuming < 2
        || stated.as_u64() != Some(u64::from(consuming))
        || max != consuming - 1
        || composed.target() < consuming
        || top != Some(consuming - 1)
    {
        return Err(refuse(
            PRE_LAUNCH_ORDER,
            format!(
                "the direct composition store (sha256 {sha256}) states the order {stated}, the writer's maximum {max}, \
                 target {}, vertex entries up to loop order {top:?}; the order consuming it is {consuming}: the direct \
                 composition of order c >= 2 states c, the writer's maximum c - 1, target >= c, the highest vertex \
                 entry c - 1 (refused)",
                composed.target()
            ),
        ));
    }
    Ok((producer.to_owned(), max))
}
