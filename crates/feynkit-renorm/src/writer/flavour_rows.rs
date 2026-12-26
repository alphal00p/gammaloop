//! The loop-order-`1..=L` rules of `sm_ng` with flavour rows (up to loop order `L = c - 1`).
//!
//! [`write_loops_upto`] adds to the loop-order-0 `N_g` document (written by [`super::generations::write`]) the rules
//! of every vertex entry of loop order `1 <= l <= L` of an `sm_ng` store (tagged path: `deltaS<l>`, `DeltaS<l>`, the
//! `bd_` images, the remainders `E1`, `hatDelta1`; direct path: the composition of order `c = L + 1`; whatever the
//! one-family writer writes of such an entry), with no component copy per generation; a vertex entry of loop order
//! above `L` is refused ([`LOOP_ORDER`]), never skipped:
//!
//! 1. every coefficient of every such vertex entry is SPLIT by its canonical flavour factor
//!    ([`crate::flavour_split::flavour_split`], the words library's one printer and parser): per factor
//!    `N_g^k x [w]_(i,j) x Tr(...)` a flavour-free density;
//! 2. the pieces of one factor form a store of the ONE-FAMILY port model (the generation slot of every flavoured
//!    occurrence dropped; its tree entry only the BILINEAR part of the one-family action, for the propagators,
//!    so that no tree vertex is written per factor), written by the one-family
//!    writer in the multiplet layout and its exact-rank form ([`super::insertion_model`], [`super::index_rules::finish`]):
//!    Lorentz structures, couplings, Laurent blocks, roles, Grassmann orders and gauge rows are the one-family
//!    writer's own;
//! 3. the written rules are MERGED per (operator, legs, coupling-order class): a row of factor `F` is the gauge row
//!    (a sum of terms in general) times the flavour network of `F` without its power, the product expanded and
//!    printed canonically ([`crate::ng_rules::flavour_network`]: open chain on the
//!    chain's typed legs, closed traces on summed labels, never a closed delta); rows of one word and one gauge row
//!    with different powers of `N_g` are ONE row whose couplings are `sum_k c_k N_g^k` (Laurent blocks term by
//!    term); the rows of one word that pieces of DIFFERENT powers wrote are then reduced jointly by exact value (each
//!    piece's exact-rank rows are combined networks on its own pivots, so two pieces' rows may be dependent): a
//!    maximal independent subset is kept and every other row re-expressed on it, its couplings moved there
//!    (`reduce_word_rows`), so the merged rule is written at its exact rank; the coupling orders gain `YUK` = the
//!    number of letters (the one-family coupling carries `y^w`); a rule
//!    is named `<operator>_<fields>`, with `_<n>` (its order class's place, the one-family writer's order) when the
//!    operator has more than one order class on those legs;
//! 4. `N_g` is declared an external real parameter (format 2 requires a default card value: the writer's placeholder
//!    `1.0` of block `HEPKITRENORM`, as for every coupling; no value set of the index model gives `N_g` a dimension),
//!    the operators and their extension entries are added, and the document is admitted for a run
//!    ([`crate::index_model::admit_for_run`]).
//!
//! Refusals by name ([`crate::ng_rules::RulesRefusal`]): [`COMPONENT_COUNT`] (the one-family writer handed a model that
//! is not ONE numeric generation: its component expansion `n.pow(#internal labels)`, `writer.rs` `flavour_value`, the
//! census, is never reached on the `N_g` path), [`SPLIT`] (the flavour split's refusal), [`POWER_SYMBOL`] (a power of a
//! symbol other than `N_g`), [`WRITER`] (the one-family writer's or `finish`'s error), [`DOCUMENT`] (a written document
//! this cannot read, cells of one rule in two order classes, one rule of two loop orders), [`ADMISSION`] (the merged
//! document refused by the checker, its name kept), [`LOOP_ORDER`] (a vertex entry above the maximal loop order, a
//! maximal loop order 0, a maximum that is not the one of the store's mode: [`write_loops`]), and those of
//! [`crate::ng_rules`].

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::{
    WriterOptions,
    index_rules::{RowForm, exact_coordinates, finish},
    insertion_model,
};
use crate::exact::{PrimeField, decision_fields};
use crate::flavour::flavour_role;
use crate::flavour_split::flavour_split;
use crate::flavour_words::FlavourFactor;
use crate::functional::{Density, LocalFunctional, Monomial, Occurrence};
use crate::index_model::{Network, OpenLabel, Qi, values};
use crate::networks::build::NetModel;
use crate::networks::flavour::flavour_spaces;
use crate::ng_rules::{RulesRefusal, flavour_network, particles_chain_ends};
use crate::rules_min::num::{Q, q_text};
use crate::spec::Model;
use crate::store::{LaurentKey, OrderStore, Role, StoreEntry};

/// The one-family writer handed a model that is not one numeric generation.
pub const COMPONENT_COUNT: &str = "ng_rules_component_count";
/// The flavour split refused a coefficient.
pub const SPLIT: &str = "ng_rules_split";
/// A power of a dimension symbol other than `N_g`.
pub const POWER_SYMBOL: &str = "ng_rules_power_symbol";
/// The one-family writer or `finish` failed.
pub const WRITER: &str = "ng_rules_writer";
/// A written document this cannot read.
pub const DOCUMENT: &str = "ng_rules_document";
/// The merged document refused by the checker.
pub const ADMISSION: &str = "ng_rules_admission";
/// The rank table of the loop-order-`1..=L` document ([`rank_table`]) cannot be formed from its base table.
pub const RANK_TABLE: &str = "ng_rules_rank_table";
/// A vertex entry of loop order above the maximal loop order written (refused, never skipped), a maximal loop order
/// 0, or a maximal loop order that is not the one of the store's mode ([`write_loops`]).
pub const LOOP_ORDER: &str = "ng_rules_loop_order";

/// The symbol of the number of generations.
pub const N_G: &str = super::generations::N_G;

fn refuse(name: &str, detail: impl Into<String>) -> RulesRefusal {
    RulesRefusal {
        name: name.to_owned(),
        detail: detail.into(),
    }
}

/// The written document and what was written.
#[derive(Clone, Debug)]
pub struct WrittenRules {
    /// The document: the loop-order-0 `N_g` document plus the rules of loop orders 1 to the maximum.
    pub document: Value,
    /// The canonical flavour factors met, in order (their texts).
    pub factors: Vec<String>,
    /// The rules of loop orders 1 to the maximum written, by name.
    pub rules: Vec<String>,
}

/// A flavour-free piece of an `sm_ng` density as a density of the one-family port model: the generation slot (the
/// last) of every flavoured occurrence dropped.
///
/// # Errors
///
/// [`SPLIT`]: a monomial the functional layer refuses.
pub fn one_family_density(one: &Model, ng: &Model, d: &Density) -> Result<Density, RulesRefusal> {
    let monos = d.monomials().map_err(|e| refuse(SPLIT, e.to_string()))?;
    let mut out: Vec<Monomial> = Vec::with_capacity(monos.len());
    for m in monos {
        let occurrences = m
            .occurrences
            .into_iter()
            .map(|o| {
                let mut slots = o.slots;
                if flavour_role(ng, &o.field).is_some() {
                    slots.pop();
                }
                Occurrence {
                    field: o.field,
                    slots,
                    derivatives: o.derivatives,
                }
            })
            .collect();
        out.push(Monomial {
            coefficient: m.coefficient,
            occurrences,
        });
    }
    Density::from_monomials(one.fields(), out).map_err(|e| refuse(SPLIT, e.to_string()))
}

type Pieces = BTreeMap<FlavourFactor, BTreeMap<String, BTreeMap<LaurentKey, Density>>>;

/// Step 1: every vertex entry of loop order `1..=max_loop_order` split by flavour factor, each piece on the
/// one-family model; a vertex entry of a higher loop order is refused ([`LOOP_ORDER`]), never skipped.
fn split_entries(one: &Model, ng: &Model, store: &OrderStore, max_loop_order: u32) -> Result<Pieces, RulesRefusal> {
    if let Some(e) = store.entries().iter().find(|e| e.vertex && e.loop_order > max_loop_order) {
        return Err(refuse(
            LOOP_ORDER,
            format!(
                "{} is a vertex entry of loop order {}; the rules are written up to loop order {max_loop_order} (refused, never skipped)",
                e.name, e.loop_order
            ),
        ));
    }
    let mut out: Pieces = BTreeMap::new();
    for e in store.entries().iter().filter(|e| (1..=max_loop_order).contains(&e.loop_order) && e.vertex) {
        for (k, f) in &e.laurent {
            let split = flavour_split(ng, f.density())
                .map_err(|x| refuse(SPLIT, format!("{} key {k:?}: [{}] {x}", e.name, x.name())))?;
            for (factor, d) in split.pieces() {
                if let Some(s) = factor.powers.keys().find(|s| s.as_str() != N_G) {
                    return Err(refuse(POWER_SYMBOL, format!("{} key {k:?}: {factor}: a power of {s}", e.name)));
                }
                let d1 = one_family_density(one, ng, d)?;
                let slot = out
                    .entry(factor.clone())
                    .or_default()
                    .entry(e.name.clone())
                    .or_default();
                let sum = match slot.remove(k) {
                    Some(old) => Density::from_expression(one.fields(), &(old.expression() + d1.expression()))
                        .map_err(|x| refuse(SPLIT, x.to_string()))?,
                    None => d1,
                };
                if !sum.is_zero() {
                    slot.insert(*k, sum);
                }
            }
        }
    }
    Ok(out)
}

/// The bilinear part of the one-family action (its two-field classes): the tree entry of every piece's store, for
/// the propagators only.
fn bilinear_tree(one: &Model) -> Result<LocalFunctional, RulesRefusal> {
    let w = |x: &dyn std::fmt::Display| refuse(WRITER, x.to_string());
    let brst = crate::brst::Brst::new(one);
    let mut d = Density::zero();
    for (class, f) in brst.action().map_err(|x| w(&x))?.by_class().map_err(|x| w(&x))? {
        if class.len() == 2 {
            d = &d + f.density();
        }
    }
    LocalFunctional::integrate(d).map_err(|x| w(&x))
}

/// Step 2: the one-family store of one factor's pieces (its tree entry the bilinear part `tree`), written in the
/// multiplet layout and its exact-rank form.
fn write_piece(
    one: &Model,
    tree: &LocalFunctional,
    store: &OrderStore,
    entries: &BTreeMap<String, BTreeMap<LaurentKey, Density>>,
    options: &WriterOptions,
) -> Result<Value, RulesRefusal> {
    let w = |x: &dyn std::fmt::Display| refuse(WRITER, x.to_string());
    // the tree entry: the bilinear part only (the writer takes the propagators from it; the tree rules of the N_g
    // model are N1's, `generations::write`)
    let mut s = OrderStore::for_model(one, store.target()).map_err(|x| w(&x))?;
    s.add(
        StoreEntry::new("S0", 0, Role::Tree, [((0u32, 0i32), tree.clone())], "the tree action's bilinear part")
            .map_err(|x| w(&x))?,
    )
    .map_err(|x| w(&x))?;
    // the entries in the store's order
    for e in store.entries() {
        let Some(keys) = entries.get(&e.name) else { continue };
        let mut laurent = Vec::new();
        for (k, d) in keys {
            laurent.push((*k, LocalFunctional::integrate(d.clone()).map_err(|x| w(&x))?));
        }
        let mut entry = StoreEntry::new(&e.name, e.loop_order, e.role, laurent, &e.description).map_err(|x| w(&x))?;
        entry.bookkeeping = e.bookkeeping;
        entry.vertex = e.vertex;
        s.add(entry).map_err(|x| w(&x))?;
        if let Some(cs) = store.remainder_classes().get(&e.name) {
            s.record_classes(&e.name, cs, one.fields()).map_err(|x| w(&x))?;
        }
        if let Some(n) = store.restoring_normalisation(&e.name) {
            s.set_restoring_normalisation(&e.name, n.clone()).map_err(|x| w(&x))?;
        }
    }
    let written = insertion_model(one, &s, options).map_err(|x| w(&x))?;
    let pending = written.index.as_ref().ok_or_else(|| refuse(WRITER, "no index data (the multiplet layout is needed)"))?;
    let fin = finish(one, &written.document, pending, RowForm::ExactRank).map_err(|x| refuse(WRITER, x))?;
    serde_json::from_str(&fin.document.dumps(Some(1), false)).map_err(|x| refuse(WRITER, x.to_string()))
}

/// The coupling-order class of a coupling: `(order, power)` sorted by name.
type Orders = Vec<(String, i64)>;

fn orders_of(c: &Value) -> Result<Orders, RulesRefusal> {
    let mut out: BTreeMap<String, i64> = BTreeMap::new();
    for p in c["orders"].as_array().into_iter().flatten() {
        let name = p[0].as_str().ok_or_else(|| refuse(DOCUMENT, format!("coupling {}: an order name", c["name"])))?;
        let k = p[1].as_i64().ok_or_else(|| refuse(DOCUMENT, format!("coupling {}: an order power", c["name"])))?;
        *out.entry(name.to_owned()).or_insert(0) += k;
    }
    Ok(out.into_iter().filter(|(_, k)| *k != 0).collect())
}

/// A Lorentz structure's identity: spins and structure text.
type LorentzKey = (String, String);

#[derive(Clone, Debug, Default)]
struct MergedRow {
    /// Lorentz column -> the coupling of each power of `N_g`.
    cells: BTreeMap<LorentzKey, BTreeMap<u32, Value>>,
    /// The pieces that wrote it.
    pieces: BTreeSet<usize>,
}

#[derive(Clone, Debug, Default)]
struct MergedRule {
    /// The loop order of the rules merged (one per merged rule: [`DOCUMENT`] otherwise).
    loop_order: Option<i64>,
    role: Value,
    grassmann: Value,
    /// Columns in order of appearance.
    columns: Vec<LorentzKey>,
    /// (word without powers, gauge row) -> row.
    rows: BTreeMap<(FlavourFactor, String), MergedRow>,
}

fn base_name(name: &str, operator: &str, particles: &[String], doc: &Value) -> String {
    // the one-family writer appends `_<n>` when an operator has several order classes on the same legs
    let siblings = doc["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .filter(|r| {
            r["operator"].as_str() == Some(operator)
                && r["particles"].as_array().is_some_and(|p| {
                    p.len() == particles.len() && p.iter().zip(particles).all(|(a, b)| a.as_str() == Some::<&str>(b))
                })
        })
        .count();
    if siblings > 1
        && let Some((stem, n)) = name.rsplit_once('_')
        && n.chars().all(|c| c.is_ascii_digit())
    {
        return stem.to_owned();
    }
    name.to_owned()
}

/// The largest `sum(n)` label of a network text (0 without one).
fn max_sum_label(net: &str) -> u32 {
    net.match_indices("sum(")
        .filter_map(|(i, _)| {
            let rest = &net[i + 4..];
            rest.split(')').next()?.parse::<u32>().ok()
        })
        .max()
        .unwrap_or(0)
}

fn compose(cells: &BTreeMap<u32, String>) -> String {
    if cells.len() == 1
        && let Some(e) = cells.get(&0)
    {
        return e.clone();
    }
    let terms: Vec<String> = cells
        .iter()
        .map(|(k, e)| match k {
            0 => format!("({e})"),
            1 => format!("({e})*{N_G}"),
            k => format!("({e})*({N_G})^({k})"),
        })
        .collect();
    format!("({})", terms.join("+"))
}

/// Per concrete model and decision field, the values of a row in the two embeddings of `i` (plus, minus).
type RowValues = Vec<(Vec<u64>, Vec<u64>)>;

/// The values of a gauge row `gauge` (a network of the one-family writer on the legs `particles`) in the admitted
/// `N_g` document `m`: lowered on the legs' GAUGE slots (`ValidatedModel::network_explicit`), per decision field,
/// both embeddings of `i`, every concrete model of the block in turn (concatenated).
fn row_values(m: &NetModel, gauge: &str, particles: &[String]) -> Result<RowValues, RulesRefusal> {
    let d = |x: String| refuse(DOCUMENT, format!("the row {gauge}: {x}"));
    let block = m.vm.block.as_ref().ok_or_else(|| d("no index-model block".into()))?;
    let decl = m.vm.decl.as_ref().ok_or_else(|| d("no declarations".into()))?;
    let parsed = Network::parse(gauge).map_err(|e| d(format!("[{}] {}", e.name(), e.context)))?;
    let net = m.vm.network_explicit(&parsed, particles).map_err(|e| d(format!("[{}] {}", e.name(), e.context)))?;
    let mut conj = net.clone();
    for t in &mut conj.terms {
        t.coef = t.coef.conj();
    }
    let gens = flavour_spaces(m);
    let mut open: Vec<(OpenLabel, String)> = Vec::new();
    for (k, p) in particles.iter().enumerate() {
        let slots = m.particle_slots(p).ok_or_else(|| d(format!("particle {p}")))?;
        for (j, s) in slots.iter().enumerate() {
            if gens.contains_key(s) {
                continue;
            }
            let leg = u32::try_from(k + 1).map_err(|e| d(e.to_string()))?;
            let slot = u32::try_from(j).map_err(|e| d(e.to_string()))?;
            open.push((OpenLabel { leg, slot }, s.clone()));
        }
    }
    open.sort();
    let sets: Vec<&String> = block.values.as_ref().map(|v| v.keys().collect()).unwrap_or_default();
    if sets.is_empty() {
        return Err(d("no concrete model".into()));
    }
    let mut out = Vec::new();
    for f in decision_fields() {
        let (mut plus, mut minus) = (Vec::new(), Vec::new());
        for set in &sets {
            let t = values::concrete_tables(block, set, &f.field)
                .map_err(|e| d(format!("values.{set}: [{}] {}", e.name(), e.context)))?;
            let mut c = t.clone();
            std::mem::swap(&mut c.plus, &mut c.minus);
            let a = values::evaluate(&t, decl, &net, &open)
                .ok_or_else(|| d(format!("values.{set}: the evaluator does not take the row")))?;
            let b = values::evaluate(&c, decl, &conj, &open)
                .ok_or_else(|| d(format!("values.{set}: the evaluator does not take the row")))?;
            plus.extend(a.data);
            minus.extend(b.data);
        }
        out.push((plus, minus));
    }
    Ok(out)
}

/// `sum_s a_s c_s` of coupling records (expression and Laurent block term by term); one part with `a = 1` is that
/// coupling itself.
fn combine_couplings(parts: &[(Qi, Value)]) -> Result<Value, RulesRefusal> {
    if let [(a, c)] = parts
        && a.is_one()
    {
        return Ok(c.clone());
    }
    let text = |a: &Qi, e: &str| {
        format!(
            "{}*({e})",
            q_text(&Q {
                re: a.re.clone(),
                im: a.im.clone(),
            })
        )
    };
    let mut exprs = Vec::new();
    let mut laurent: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut variable: Option<Value> = None;
    for (a, c) in parts {
        let e = c["expression"].as_str().ok_or_else(|| refuse(DOCUMENT, "a coupling without expression"))?;
        exprs.push(text(a, e));
        if let Some(l) = c.get("laurent").filter(|l| !l.is_null()) {
            variable.get_or_insert_with(|| l["variable"].clone());
            for (p, t) in l["terms"].as_object().into_iter().flatten() {
                let t = t.as_str().ok_or_else(|| refuse(DOCUMENT, "a Laurent term without expression"))?;
                laurent.entry(p.clone()).or_default().push(text(a, t));
            }
        }
    }
    let mut out = parts
        .first()
        .ok_or_else(|| refuse(DOCUMENT, "an empty combination of couplings"))?
        .1
        .clone();
    out["expression"] = json!(format!("({})", exprs.join("+")));
    if let Some(v) = variable {
        let t: serde_json::Map<String, Value> =
            laurent.into_iter().map(|(p, e)| (p, json!(format!("({})", e.join("+"))))).collect();
        out["laurent"] = json!({"variable": v, "terms": t});
    }
    Ok(out)
}

/// Step 3 (b): the rows of one word that pieces of DIFFERENT powers of `N_g` wrote. Each piece's exact-rank rows
/// are combined networks on the pivots of ITS coupling matrix, so the rows of two pieces may be linearly dependent
/// by value (the checker: `dependent_directions`). They are reduced jointly: a greedy maximal independent subset of
/// the rows by exact value (every slot component of every concrete model of the piece documents, in every decision
/// field and both embeddings of `i`, in the `N_g` document's concrete models;
/// [`super::index_rules::exact_coordinates`]) is kept, every other row re-expressed on it exactly and its couplings
/// moved there (`c_q + sum_s A_{s,q} c_s`, per Lorentz column and power of `N_g`). The couplings of the rows of one
/// word are independent (pivot couplings of each piece, the powers of `N_g` apart), so the kept rows are exactly
/// the rank.
fn reduce_word_rows(m: &mut MergedRule, base: &NetModel, particles: &[String], label: &str) -> Result<(), RulesRefusal> {
    let mut by_word: BTreeMap<FlavourFactor, Vec<(FlavourFactor, String)>> = BTreeMap::new();
    for key in m.rows.keys() {
        by_word.entry(key.0.clone()).or_default().push(key.clone());
    }
    for keys in by_word.into_values() {
        if keys.len() < 2 || keys.iter().any(|k| k.1.is_empty()) {
            continue;
        }
        let pieces: BTreeSet<usize> = keys.iter().flat_map(|k| m.rows[k].pieces.iter().copied()).collect();
        if pieces.len() < 2 {
            continue;
        }
        let per_row: Vec<RowValues> =
            keys.iter().map(|k| row_values(base, &k.1, particles)).collect::<Result<_, _>>()?;
        let fields: Vec<PrimeField> = decision_fields().iter().map(|f| f.field.clone()).collect();
        let values: Vec<Vec<(Vec<u64>, Vec<u64>)>> =
            (0..fields.len()).map(|g| per_row.iter().map(|r| r[g].clone()).collect()).collect();
        let (chosen, coords) = exact_coordinates(&fields, &values)
            .map_err(|e| refuse(DOCUMENT, format!("{label}: the rows of one word by value: {e}")))?;
        if chosen.len() == keys.len() {
            continue;
        }
        let old: Vec<MergedRow> = keys.iter().map(|k| m.rows.remove(k).expect("a row of the word")).collect();
        for (qi, &q) in chosen.iter().enumerate() {
            let mut parts: BTreeMap<LorentzKey, BTreeMap<u32, Vec<(Qi, Value)>>> = BTreeMap::new();
            let mut row = MergedRow {
                cells: BTreeMap::new(),
                pieces: BTreeSet::new(),
            };
            for (s, o) in old.iter().enumerate() {
                let a = &coords[s][qi];
                if a.is_zero() {
                    continue;
                }
                row.pieces.extend(o.pieces.iter().copied());
                for (col, per) in &o.cells {
                    for (k, c) in per {
                        parts.entry(col.clone()).or_default().entry(*k).or_default().push((a.clone(), c.clone()));
                    }
                }
            }
            for (col, per) in parts {
                for (k, list) in per {
                    row.cells.entry(col.clone()).or_default().insert(k, combine_couplings(&list)?);
                }
            }
            m.rows.insert(keys[q].clone(), row);
        }
    }
    Ok(())
}

/// The value on `N_g`'s default card: the writer's placeholder, as for every coupling (format 2 requires a card
/// value; no consumer may read it: [`crate::ng_rules::parameter_card`] refuses it, `ng_rules_card`).
pub const NG_CARD: f64 = 1.0;

/// The written document's rules of loop orders `1..=max_loop_order` merged into the loop-order-0 `N_g` document
/// `base` (module documentation), `N_g`'s card at [`NG_CARD`].
///
/// # Errors
///
/// The refusals of the module documentation; [`LOOP_ORDER`]: `max_loop_order` 0, or a vertex entry of `store` of a
/// higher loop order (refused, never skipped).
pub fn write_loops_upto(
    one: &Model,
    ng: &Model,
    store: &OrderStore,
    options: &WriterOptions,
    base: &Value,
    max_loop_order: u32,
) -> Result<WrittenRules, RulesRefusal> {
    write_loops_upto_with_card(one, ng, store, options, base, max_loop_order, NG_CARD)
}

/// How [`write_loops`] composes its store.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LoopsMode {
    /// The TAGGED method: the store completed by [`crate::writer::full_store`] (`S0`, `Delta1`, the `b_d` images of
    /// every `deltaS<l>`, `DeltaS<l>`), the composition M13-ng's `tagged_store` makes; the maximal loop order is the
    /// store's highest `deltaS<l>` order.
    Tagged,
    /// The DIRECT method: the store is the pinned direct composition of order `c`, written as given; the maximal loop
    /// order is `c - 1`, `c` the order its provenance states.
    Direct,
}

/// The highest loop order `l` of the `deltaS<l>` entries of `store` (`_eta` excluded; none: `None`).
fn highest_delta_s(store: &OrderStore) -> Option<u32> {
    store
        .entries()
        .iter()
        .filter(|e| e.name.starts_with("deltaS") && !e.name.ends_with("_eta"))
        .map(|e| e.loop_order)
        .max()
}

/// The maximal loop order `mode` writes of `store`: DIRECT, the composition's provenance order `c` minus 1;
/// TAGGED, the store's highest `deltaS<l>` order.
///
/// # Errors
///
/// [`LOOP_ORDER`]: a direct store without a provenance order `c >= 2`; a tagged store without a `deltaS<l>`.
pub fn mode_max_loop_order(store: &OrderStore, mode: LoopsMode) -> Result<u32, RulesRefusal> {
    match mode {
        LoopsMode::Direct => {
            let order = store.provenance().and_then(|p| p["order"].as_u64());
            match order.and_then(|c| u32::try_from(c).ok()) {
                Some(c @ 2..) => Ok(c - 1),
                _ => Err(refuse(
                    LOOP_ORDER,
                    format!(
                        "the direct store states no composition order c >= 2 in its provenance (order {}): its maximal loop order c - 1 is not known",
                        store.provenance().map_or(Value::Null, |p| p["order"].clone())
                    ),
                )),
            }
        }
        LoopsMode::Tagged => highest_delta_s(store).ok_or_else(|| {
            refuse(LOOP_ORDER, "the tagged store has no deltaS<l>: its maximal loop order is not known")
        }),
    }
}

/// The `N_g` model of loop orders `1..=max_loop_order`: [`write_loops_upto`] on the store composed by `mode`, then
/// every WRITTEN operator's declared Laurent window taken from its UNSPLIT entry: `laurent_powers` = the entry's
/// powers (an explicit zero at a power of its own included, which no piece carries), `laurent_keys` the entry's keys
/// exactly when one has `r > 0` (the writer's `tagged_keys` rule), absent otherwise. `max_loop_order` must be the
/// mode's maximum ([`mode_max_loop_order`]).
///
/// # Errors
///
/// [`LOOP_ORDER`]: `max_loop_order` is not the mode's maximum (or that maximum is not known); [`WRITER`]: the tagged
/// composition refused; those of [`write_loops_upto`].
pub fn write_loops(
    one: &Model,
    ng: &Model,
    store: &OrderStore,
    mode: LoopsMode,
    max_loop_order: u32,
    options: &WriterOptions,
    base: &Value,
) -> Result<WrittenRules, RulesRefusal> {
    let expected = mode_max_loop_order(store, mode)?;
    if max_loop_order != expected {
        return Err(refuse(
            LOOP_ORDER,
            format!(
                "the maximal loop order {max_loop_order} is not the {mode:?} store's: {expected} (DIRECT: the composition's order minus 1; TAGGED: its highest deltaS<l> order)"
            ),
        ));
    }
    let tagged;
    let composed = match mode {
        LoopsMode::Tagged => {
            tagged = super::full_store(ng, store).map_err(|e| refuse(WRITER, format!("the tagged composition: {e}")))?;
            &tagged
        }
        LoopsMode::Direct => store,
    };
    let mut w = write_loops_upto(one, ng, composed, options, base, max_loop_order)?;
    declared_windows(&mut w.document, composed, max_loop_order)?;
    Ok(w)
}

/// The Laurent window on a written document: each vertex operator of loop order `1..=max_loop_order` of
/// `store` that the document declares gets the window of its unsplit entry ([`write_loops`]).
fn declared_windows(doc: &mut Value, store: &OrderStore, max_loop_order: u32) -> Result<(), RulesRefusal> {
    let ops = doc
        .pointer_mut("/extensions/hepkit_renorm/operators")
        .and_then(Value::as_object_mut)
        .ok_or_else(|| refuse(DOCUMENT, "the written document has no extensions.hepkit_renorm.operators"))?;
    for e in store.entries().iter().filter(|e| (1..=max_loop_order).contains(&e.loop_order) && e.vertex) {
        let Some(ann) = ops.get_mut(&e.name).and_then(Value::as_object_mut) else { continue };
        ann.insert("laurent_powers".into(), json!(e.powers()));
        let keys = e.keys();
        if keys.iter().any(|k| k.0 > 0) {
            ann.insert("laurent_keys".into(), json!(keys.iter().map(|(r, k)| json!([r, k])).collect::<Vec<_>>()));
        } else {
            ann.remove("laurent_keys");
        }
    }
    Ok(())
}

/// [`write_loops_upto`] with `N_g`'s card value `card` (the placeholder-invariance test writes 1.0 and 7.0: the
/// files differ in that one number, and no check reads it).
///
/// # Errors
///
/// As [`write_loops_upto`].
pub fn write_loops_upto_with_card(
    one: &Model,
    ng: &Model,
    store: &OrderStore,
    options: &WriterOptions,
    base: &Value,
    max_loop_order: u32,
    card: f64,
) -> Result<WrittenRules, RulesRefusal> {
    if max_loop_order == 0 {
        return Err(refuse(
            LOOP_ORDER,
            "the maximal loop order 0: the loop-order-0 rules are generations::write's (nothing written; refused)",
        ));
    }
    if one.is_symbolic() || one.generations() != 1 {
        return Err(refuse(
            COMPONENT_COUNT,
            format!(
                "model {}: the pieces are written by the one-family writer, whose component expansion (n.pow of the internal labels) is exact for one numeric generation only",
                one.name()
            ),
        ));
    }
    if !ng.is_symbolic() {
        return Err(refuse(SPLIT, format!("model {}: not a model with a symbolic multiplicity", ng.name())));
    }
    let pieces = split_entries(one, ng, store, max_loop_order)?;
    let tree = bilinear_tree(one)?;
    let base_net = NetModel::from_text(&base.to_string()).map_err(|e| refuse(ADMISSION, e.to_string()))?;
    // the loop orders written, as the written documents state them
    let loop_orders = 1..=i64::from(max_loop_order);
    // merged rules: (operator, particles, orders) -> rule
    let mut merged: BTreeMap<(String, Vec<String>, Orders), MergedRule> = BTreeMap::new();
    let mut base_names: BTreeMap<(String, Vec<String>), String> = BTreeMap::new();
    let mut operators: BTreeMap<String, Value> = BTreeMap::new();
    let mut op_ext: BTreeMap<String, Value> = BTreeMap::new();
    let mut block_ops: BTreeMap<String, Value> = BTreeMap::new();
    let mut remainders: BTreeSet<String> = BTreeSet::new();
    let mut order_decls: BTreeMap<String, Value> = BTreeMap::new();
    for (pi, (factor, entries)) in pieces.iter().enumerate() {
        let k = factor.powers.get(N_G).copied().unwrap_or(0);
        let word = FlavourFactor {
            powers: BTreeMap::new(),
            structure: factor.structure.clone(),
        };
        let yuk = factor.degree() as i64;
        let doc = write_piece(one, &tree, store, entries, options)?;
        let lorentz: BTreeMap<String, LorentzKey> = doc["lorentz_structures"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|l| Some((l["name"].as_str()?.to_owned(), (l["spins"].to_string(), l["structure"].as_str()?.to_owned()))))
            .collect();
        let couplings: BTreeMap<String, Value> = doc["couplings"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|c| Some((c["name"].as_str()?.to_owned(), c.clone())))
            .collect();
        let block = doc
            .pointer("/extensions/hepkit_renorm/index_model")
            .ok_or_else(|| refuse(DOCUMENT, "the written piece has no index model"))?;
        for op in doc["operators"].as_array().into_iter().flatten() {
            if op["loop_order"].as_i64().is_some_and(|l| loop_orders.contains(&l))
                && let Some(n) = op["name"].as_str()
            {
                operators.entry(n.to_owned()).or_insert_with(|| op.clone());
            }
        }
        if let Some(ext) = doc.pointer("/extensions/hepkit_renorm/operators").and_then(Value::as_object) {
            for (n, v) in ext {
                if operators.contains_key(n) {
                    let e = op_ext.entry(n.clone()).or_insert_with(|| v.clone());
                    let mut powers: BTreeSet<i64> = e["laurent_powers"].as_array().into_iter().flatten().filter_map(Value::as_i64).collect();
                    powers.extend(v["laurent_powers"].as_array().into_iter().flatten().filter_map(Value::as_i64));
                    e["laurent_powers"] = json!(powers.into_iter().collect::<Vec<_>>());
                }
            }
        }
        if let Some(ops) = block.get("operators").and_then(Value::as_object) {
            for (n, v) in ops {
                if operators.contains_key(n) {
                    block_ops.entry(n.clone()).or_insert_with(|| v.clone());
                }
            }
        }
        for o in doc["orders"].as_array().into_iter().flatten() {
            if let Some(n) = o["name"].as_str() {
                order_decls.entry(n.to_owned()).or_insert_with(|| o.clone());
            }
        }
        for r in doc.pointer("/extensions/hepkit_renorm/insertion_model/remainders").and_then(Value::as_array).into_iter().flatten() {
            if let Some(n) = r.as_str() {
                remainders.insert(n.to_owned());
            }
        }
        for r in doc["vertex_rules"].as_array().into_iter().flatten() {
            let Some(loop_order) = r["loop_order"].as_i64().filter(|l| loop_orders.contains(l)) else {
                continue;
            };
            let name = r["name"].as_str().ok_or_else(|| refuse(DOCUMENT, "a rule without a name"))?;
            let operator = r["operator"].as_str().ok_or_else(|| refuse(DOCUMENT, format!("rule {name}: no operator")))?.to_owned();
            let particles: Vec<String> = r["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|p| p.as_str().map(str::to_owned))
                .collect();
            let cols: Vec<LorentzKey> = r["lorentz_structures"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|l| {
                    l.as_str()
                        .and_then(|l| lorentz.get(l).cloned())
                        .ok_or_else(|| refuse(DOCUMENT, format!("rule {name}: Lorentz structure {l}")))
                })
                .collect::<Result<_, _>>()?;
            let grid = r["couplings"].as_array().ok_or_else(|| refuse(DOCUMENT, format!("rule {name}: couplings")))?;
            let rows: Vec<String> = match block["rules"].get(name) {
                Some(entry) => entry["rows"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .map(|x| x["network"].as_str().map(str::to_owned).ok_or_else(|| refuse(DOCUMENT, format!("rules.{name}: a row"))))
                    .collect::<Result<_, _>>()?,
                None => vec![String::new()],
            };
            if rows.len() != grid.len() {
                return Err(refuse(DOCUMENT, format!("rule {name}: {} rows, {} coupling rows", rows.len(), grid.len())));
            }
            let mut class: Option<Orders> = None;
            for c in grid.iter().flat_map(|row| row.as_array().into_iter().flatten()) {
                let Some(cn) = c.as_str() else { continue };
                let cv = couplings.get(cn).ok_or_else(|| refuse(DOCUMENT, format!("rule {name}: coupling {cn}")))?;
                let o = orders_of(cv)?;
                match &class {
                    None => class = Some(o),
                    Some(x) if *x != o => {
                        return Err(refuse(DOCUMENT, format!("rule {name}: cells in two order classes {x:?}, {o:?}")));
                    }
                    _ => {}
                }
            }
            let mut orders: BTreeMap<String, i64> = class.unwrap_or_default().into_iter().collect();
            if yuk > 0 {
                *orders.entry("YUK".to_owned()).or_insert(0) += yuk;
            }
            let orders: Orders = orders.into_iter().collect();
            base_names
                .entry((operator.clone(), particles.clone()))
                .or_insert_with(|| base_name(name, &operator, &particles, &doc));
            let m = merged.entry((operator.clone(), particles.clone(), orders)).or_default();
            match m.loop_order {
                None => m.loop_order = Some(loop_order),
                Some(l) if l != loop_order => {
                    return Err(refuse(
                        DOCUMENT,
                        format!("rule {name}: of loop order {loop_order}, merged with rules of loop order {l}"),
                    ));
                }
                _ => {}
            }
            m.role = r["role"].clone();
            m.grassmann = r["grassmann_order"].clone();
            for (i, gauge) in rows.iter().enumerate() {
                let row = m.rows.entry((word.clone(), gauge.clone())).or_default();
                row.pieces.insert(pi);
                for (c, col) in cols.iter().enumerate() {
                    let Some(cn) = grid[i].get(c).and_then(Value::as_str) else { continue };
                    if !m.columns.contains(col) {
                        m.columns.push(col.clone());
                    }
                    let cv = couplings[cn].clone();
                    if row.cells.entry(col.clone()).or_default().insert(k, cv).is_some() {
                        return Err(refuse(DOCUMENT, format!("rule {name}: two cells of one power at one place")));
                    }
                }
            }
        }
    }
    // the rows of one word written by pieces of different powers of N_g, reduced jointly (step 3)
    for ((op, ps, _), m) in &mut merged {
        reduce_word_rows(m, &base_net, ps, &format!("{op} {ps:?}"))?;
    }
    // the document
    let mut doc = base.clone();
    let mut lorentz_names: BTreeMap<LorentzKey, String> = BTreeMap::new();
    let mut next_l = 0u64;
    for l in doc["lorentz_structures"].as_array().into_iter().flatten() {
        let n = l["name"].as_str().unwrap_or_default().to_owned();
        if let Some(x) = n.strip_prefix('L').and_then(|x| x.parse::<u64>().ok()) {
            next_l = next_l.max(x);
        }
        lorentz_names.insert((l["spins"].to_string(), l["structure"].as_str().unwrap_or_default().to_owned()), n);
    }
    let mut next_c = 0u64;
    for c in doc["couplings"].as_array().into_iter().flatten() {
        if let Some(x) = c["name"].as_str().and_then(|n| n.strip_prefix("GC_")).and_then(|x| x.parse::<u64>().ok()) {
            next_c = next_c.max(x);
        }
    }
    let block_rules = doc
        .pointer("/extensions/hepkit_renorm/index_model/rules")
        .and_then(Value::as_object)
        .ok_or_else(|| refuse(DOCUMENT, "the base document has no index-model rules"))?;
    let mut next_label = block_rules
        .values()
        .flat_map(|e| e["rows"].as_array().into_iter().flatten())
        .filter_map(|r| r["label"].as_u64())
        .max()
        .unwrap_or(0);
    let mut existing: BTreeSet<String> = doc["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|r| r["name"].as_str().map(str::to_owned))
        .collect();
    let mut new_lorentz: Vec<Value> = Vec::new();
    let mut new_couplings: Vec<Value> = Vec::new();
    let mut new_rules: Vec<Value> = Vec::new();
    let mut new_entries: BTreeMap<String, Value> = BTreeMap::new();
    let mut written: Vec<String> = Vec::new();
    let mut uses_n_g = false;
    let mut op_rules: BTreeMap<String, Vec<String>> = BTreeMap::new();
    // order classes per (operator, particles), in the one-family writer's order (Orders sorted)
    let mut groups: BTreeMap<(String, Vec<String>), Vec<Orders>> = BTreeMap::new();
    for (op, ps, o) in merged.keys() {
        groups.entry((op.clone(), ps.clone())).or_default().push(o.clone());
    }
    for ((op, ps, orders), m) in &merged {
        let classes = &groups[&(op.clone(), ps.clone())];
        let stem = &base_names[&(op.clone(), ps.clone())];
        let name = if classes.len() > 1 {
            let n = classes.iter().position(|x| x == orders).unwrap_or(0) + 1;
            format!("{stem}_{n}")
        } else {
            stem.clone()
        };
        if !existing.insert(name.clone()) {
            return Err(refuse(DOCUMENT, format!("rule {name}: already in the document")));
        }
        let (alphabet, ends) = particles_chain_ends(&base_net, ps)?;
        let mut lnames: Vec<String> = Vec::new();
        for col in &m.columns {
            let n = match lorentz_names.get(col) {
                Some(n) => n.clone(),
                None => {
                    next_l += 1;
                    let n = format!("L{next_l}");
                    let spins: Value = serde_json::from_str(&col.0).map_err(|e| refuse(DOCUMENT, e.to_string()))?;
                    new_lorentz.push(json!({"name": n, "spins": spins, "structure": col.1}));
                    lorentz_names.insert(col.clone(), n.clone());
                    n
                }
            };
            lnames.push(n);
        }
        let mut grid: Vec<Vec<Value>> = Vec::new();
        let mut rows: Vec<String> = Vec::new();
        for ((word, gauge), row) in &m.rows {
            let first = max_sum_label(gauge) + 1;
            let (fnet, _) = flavour_network(&alphabet, word, &ends, first)?;
            let net = match (gauge.is_empty(), fnet.is_empty()) {
                (true, _) => fnet,
                (_, true) => gauge.clone(),
                // the PRODUCT of the gauge row (a sum of terms in general: `delta delta + delta delta` on
                // `H H Hdag Hdag`) and the flavour network, expanded and printed canonically (the text `{gauge}*{fnet}`
                // would bind the flavour network to the gauge row's LAST term only)
                _ => Network::parse(&format!("({gauge})*({fnet})"))
                    .map_err(|e| refuse(DOCUMENT, format!("rule {name}: the row ({gauge})*({fnet}): [{}] {}", e.name(), e.context)))?
                    .to_text(),
            };
            rows.push(net);
            let mut cells: Vec<Value> = Vec::new();
            for col in &m.columns {
                let Some(per_power) = row.cells.get(col) else {
                    cells.push(Value::Null);
                    continue;
                };
                uses_n_g |= per_power.keys().any(|k| *k > 0);
                let exprs: BTreeMap<u32, String> = per_power
                    .iter()
                    .map(|(k, c)| Ok((*k, c["expression"].as_str().ok_or_else(|| refuse(DOCUMENT, "a coupling without expression"))?.to_owned())))
                    .collect::<Result<_, RulesRefusal>>()?;
                next_c += 1;
                let cname = format!("GC_{next_c}");
                let mut c = json!({
                    "name": cname,
                    "expression": compose(&exprs),
                    "orders": orders.iter().map(|(o, k)| json!([o, k])).collect::<Vec<_>>(),
                    "value": null,
                });
                let mut terms: BTreeMap<String, BTreeMap<u32, String>> = BTreeMap::new();
                let mut variable: Option<Value> = None;
                for (k, cv) in per_power {
                    if let Some(l) = cv.get("laurent").filter(|l| !l.is_null()) {
                        variable.get_or_insert_with(|| l["variable"].clone());
                        for (p, t) in l["terms"].as_object().into_iter().flatten() {
                            terms.entry(p.clone()).or_default().insert(*k, t.as_str().unwrap_or_default().to_owned());
                        }
                    }
                }
                if let Some(v) = variable {
                    let t: serde_json::Map<String, Value> = terms.iter().map(|(p, e)| (p.clone(), json!(compose(e)))).collect();
                    c["laurent"] = json!({"variable": v, "terms": t});
                }
                new_couplings.push(c);
                cells.push(json!(cname));
            }
            grid.push(cells);
        }
        let rank = rows.len();
        let entry_needed = rows.iter().any(|r| !r.is_empty());
        let mut colour: Vec<Value> = Vec::new();
        let mut entry_rows: Vec<Value> = Vec::new();
        for r in &rows {
            if rank == 1 {
                colour.push(json!("1"));
                entry_rows.push(json!({"label": null, "network": r}));
            } else {
                next_label += 1;
                colour.push(json!(format!("lab({next_label})")));
                entry_rows.push(json!({"label": next_label, "network": r}));
            }
        }
        if entry_needed {
            if rows.iter().any(String::is_empty) {
                return Err(refuse(DOCUMENT, format!("rule {name}: a row without network beside rows with one")));
            }
            new_entries.insert(name.clone(), json!({"rank": rank, "rows": entry_rows}));
        }
        let loop_order = m.loop_order.ok_or_else(|| refuse(DOCUMENT, format!("rule {name}: no loop order")))?;
        new_rules.push(json!({
            "name": name, "particles": ps, "color_structures": colour, "lorentz_structures": lnames,
            "couplings": grid, "loop_order": loop_order, "role": m.role, "operator": op, "grassmann_order": m.grassmann,
        }));
        op_rules.entry(op.clone()).or_default().push(name.clone());
        written.push(name);
    }
    // assemble
    let arr = |doc: &mut Value, key: &str| -> Result<(), RulesRefusal> {
        if !doc[key].is_array() {
            return Err(refuse(DOCUMENT, format!("the base document has no list {key}")));
        }
        Ok(())
    };
    for key in ["lorentz_structures", "couplings", "vertex_rules", "operators", "parameters", "orders"] {
        arr(&mut doc, key)?;
    }
    // the coupling orders: the union by name, sorted, the hierarchy the place in that order (as the writer numbers
    // them for a model with loop entries)
    for o in doc["orders"].as_array().expect("list") {
        if let Some(n) = o["name"].as_str() {
            order_decls.insert(n.to_owned(), o.clone());
        }
    }
    let mut orders_list: Vec<Value> = Vec::new();
    for (k, (_, mut o)) in order_decls.into_iter().enumerate() {
        o["hierarchy"] = json!(k + 1);
        orders_list.push(o);
    }
    doc["orders"] = Value::Array(orders_list);
    doc["lorentz_structures"].as_array_mut().expect("list").extend(new_lorentz);
    doc["couplings"].as_array_mut().expect("list").extend(new_couplings);
    doc["vertex_rules"].as_array_mut().expect("list").extend(new_rules);
    for (op, mut v) in operators {
        v["vertex_rules"] = json!(op_rules.get(&op).cloned().unwrap_or_default());
        doc["operators"].as_array_mut().expect("list").push(v);
    }
    if uses_n_g && !doc["parameters"].as_array().expect("list").iter().any(|p| p["name"] == N_G) {
        // format 2 gives every external parameter a value on its default card: N_g takes the writer's placeholder
        // card entry like every coupling (block HEPKITRENORM, the next code, `card`: NG_CARD = 1.0); the index model has no value of
        // N_g (no dimension in any value set), so no reduction evaluates the generation index
        let code = doc["parameters"]
            .as_array()
            .expect("list")
            .iter()
            .filter(|p| p["lhablock"] == "HEPKITRENORM")
            .filter_map(|p| p["lhacode"][0].as_i64())
            .max()
            .unwrap_or(0)
            + 1;
        doc["parameters"].as_array_mut().expect("list").push(json!({
            "name": N_G, "lhablock": "HEPKITRENORM", "lhacode": [code], "nature": "external",
            "parameter_type": "real", "value": [card, 0.0], "expression": null}));
    }
    let ext = doc
        .pointer_mut("/extensions/hepkit_renorm")
        .ok_or_else(|| refuse(DOCUMENT, "the base document has no extensions.hepkit_renorm"))?;
    if let Some(o) = ext.get_mut("operators").and_then(Value::as_object_mut) {
        for (n, v) in op_ext {
            o.entry(n).or_insert(v);
        }
    }
    if let Some(r) = ext.pointer_mut("/insertion_model/remainders").and_then(Value::as_array_mut) {
        let mut all: BTreeSet<String> = r.iter().filter_map(|x| x.as_str().map(str::to_owned)).collect();
        all.extend(remainders);
        *r = all.into_iter().map(Value::from).collect();
    }
    let block = ext
        .get_mut("index_model")
        .ok_or_else(|| refuse(DOCUMENT, "the base document has no index model"))?;
    if !block_ops.is_empty() {
        if block.get("operators").is_none_or(Value::is_null) {
            block["operators"] = json!({});
        }
        if let Some(o) = block["operators"].as_object_mut() {
            for (n, v) in block_ops {
                o.entry(n).or_insert(v);
            }
        }
    }
    let rules = block["rules"].as_object_mut().ok_or_else(|| refuse(DOCUMENT, "index-model rules"))?;
    for (n, e) in new_entries {
        rules.insert(n, e);
    }
    crate::index_model::admit_for_run(&doc)
        .map_err(|e| refuse(ADMISSION, format!("[{}] {}", e.name(), e.context)))?;
    Ok(WrittenRules {
        document: doc,
        factors: pieces.keys().map(ToString::to_string).collect(),
        rules: written,
    })
}

/// The rank table of the loop-order-`1..=L` `N_g` document `written` ([`write_loops`]), for the run's row-form check
/// (`gammaloop_renorm_forest::multiplet::check_row_form`: every rule of the document's index-model block listed once
/// in `layouts.multiplet.rules`, its `rows.<form>` the rows the block gives it, no other rule). The lines of
/// `base_table` (the table of the loop-order-0 document `write_loops` was given, [`super::generations::rank_table`])
/// are kept as they are, each checked against the WRITTEN block (one line per rule, its exact-rank rows and rank the
/// block's); one line is appended per block entry `write_loops` inserted (a rule of [`WrittenRules::rules`], in the
/// block's name order): `{"rule", "rank", "rows": {"exact_rank": n}, "entry": "flavour_rows"}`, `n` the rows the
/// written block gives it. The base table's top-level fields are kept; its `model`, when it has one, becomes the
/// written document's `name`; `layouts.multiplet.rules_with_declared_slots` counts the lines written, and
/// `layouts.multiplet.entries_made_by_flavour_rows` names the appended rules.
///
/// # Errors
///
/// [`RANK_TABLE`]: a base table whose `format` is not [`super::generations::RANK_TABLE_FORMAT`] or without
/// `layouts.multiplet.rules`; a base line without a rule name, a rule with two base lines, a base line whose rule is
/// not in the written block, or whose exact-rank rows or rank differ from the block's; a rule both in the base table
/// and written by `write_loops`; an inserted entry whose rank is not its row count; a rule of the written block in
/// neither set; a base table with a `model` and a written document without a `name`. [`DOCUMENT`]: no index-model
/// rules in the written document.
pub fn rank_table(base_table: &Value, written: &WrittenRules) -> Result<Value, RulesRefusal> {
    let format = super::generations::RANK_TABLE_FORMAT;
    if base_table["format"].as_str() != Some(format) {
        return Err(refuse(RANK_TABLE, format!("the base table's format is {}, not {format:?}", base_table["format"])));
    }
    let base_lines = base_table["layouts"]["multiplet"]["rules"]
        .as_array()
        .ok_or_else(|| refuse(RANK_TABLE, "the base table has no layouts.multiplet.rules"))?;
    let block = written.document["extensions"]["hepkit_renorm"]["index_model"]["rules"]
        .as_object()
        .ok_or_else(|| refuse(DOCUMENT, "the written document has no extensions.hepkit_renorm.index_model.rules"))?;
    let rows_of = |entry: &Value| entry["rows"].as_array().map_or(0, Vec::len) as u64;
    let mut base_names: BTreeSet<&str> = BTreeSet::new();
    for line in base_lines {
        let name = line["rule"].as_str().ok_or_else(|| refuse(RANK_TABLE, format!("a base line without a rule name: {line}")))?;
        if !base_names.insert(name) {
            return Err(refuse(RANK_TABLE, format!("rule {name}: two lines in the base table")));
        }
        let entry = block
            .get(name)
            .ok_or_else(|| refuse(RANK_TABLE, format!("rule {name}: a base line, no rule in the written block")))?;
        let (rows, rank) = (rows_of(entry), entry["rank"].as_u64());
        if line["rows"]["exact_rank"].as_u64() != Some(rows) || line["rank"].as_u64() != rank {
            return Err(refuse(
                RANK_TABLE,
                format!(
                    "rule {name}: {rows} rows, rank {rank:?} in the written block; the base line: {} rows, rank {}",
                    line["rows"]["exact_rank"], line["rank"]
                ),
            ));
        }
    }
    let inserted: BTreeSet<&str> = written.rules.iter().map(String::as_str).filter(|n| block.contains_key(*n)).collect();
    if let Some(n) = inserted.intersection(&base_names).next() {
        return Err(refuse(RANK_TABLE, format!("rule {n}: in the base table and written by write_loops")));
    }
    let mut lines = base_lines.clone();
    let mut appended = Vec::new();
    for (name, entry) in block {
        if base_names.contains(name.as_str()) {
            continue;
        }
        if !inserted.contains(name.as_str()) {
            return Err(refuse(
                RANK_TABLE,
                format!("rule {name}: in the written block, neither a line of the base table nor an entry written by write_loops"),
            ));
        }
        let rows = rows_of(entry);
        if entry["rank"].as_u64() != Some(rows) {
            return Err(refuse(RANK_TABLE, format!("rule {name}: rank {} and {rows} rows in the written block", entry["rank"])));
        }
        lines.push(json!({"rule": name, "rank": rows, "rows": {"exact_rank": rows}, "entry": "flavour_rows"}));
        appended.push(name.clone());
    }
    let mut out = base_table.clone();
    if out.get("model").is_some() {
        let name = written.document["name"]
            .as_str()
            .ok_or_else(|| refuse(RANK_TABLE, "the base table names its model and the written document has no name"))?;
        out["model"] = json!(name);
    }
    let multiplet = &mut out["layouts"]["multiplet"];
    multiplet["rules_with_declared_slots"] = json!(lines.len());
    multiplet["rules"] = Value::Array(lines);
    multiplet["entries_made_by_flavour_rows"] = json!(appended);
    Ok(out)
}
