//! The model with a SYMBOLIC number of generations `N_g`: the multiplet model written by the port at ONE generation,
//! with the generations added as declared index spaces and tensors, never as components.
//!
//! What [`symbolic`] adds to a finished multiplet document (every choice derived from the port's
//! specification and the document, never from rule names):
//!
//! - per flavoured fermion multiplet `X` of the specification (in its order) the pair of spaces `gen.X`,
//!   `gen.Xbar` of the symbolic dimension [`N_G`], all in ONE group `Fl` of kind `flavour` (labels `X`,
//!   `Xbar`);
//! - per Yukawa term `-y Xbar S Y + h.c.` of the specification whose coupling `y` is a flavour parameter:
//!   the tensor `y` on `(gen.Xbar, gen.Y)` (row = barred leg, column = unbarred leg) and its adjoint
//!   `y_dag` on `(gen.Ybar, gen.X)`, declared as `y`'s conjugate (perm `[1, 0]`, factor `1`: the
//!   conjugate tensor IS the adjoint), both of group `Fl`, no value table, no `orders`;
//! - the generation slot LAST on every written particle of a flavoured fermion (its own space; the
//!   conjugate field carries the dual) and of a source of one (the dual of the space of the field it is
//!   the source of);
//! - every rule with two generation legs, one unbarred (`gen.A`) and one barred (`gen.Bbar`): each row
//!   times `delta[gen.A](unbarred leg, barred leg)` when `A = B`, else times the ONE Yukawa tensor whose
//!   slot spaces are the two legs' spaces, its arguments in slot order; such a rule's couplings carry
//!   that tensor's coupling `y` to the power one in every monomial and lose it (`i y -> i`; the coupling
//!   orders, `YUK 1`, stay). A rule with generation legs but no entry in `index_model.rules` gets the
//!   rank-1 entry of that factor alone;
//! - the scalar Yukawa parameters (`y_u`, ...) removed from `parameters` and from
//!   `extensions.hepkit_renorm.reverse_map.parameters`: no coupling carries them any more, and a parameter's identity
//!   includes its arity (the matrix is the tensor, not the scalar);
//! - the conventions entry `flavour` and the model's name.
//!
//! Refused by name ([`GenerationsRefusal`]): a rule of loop order other than 0 (`loop_order`: the rules of
//! loop orders 1 to k of the `N_g` model are written by [`super::flavour_rows::write_loops`], not from the one-family
//! store); a rule with generation legs other than one unbarred and one barred (`fermion_legs`); two legs of
//! different multiplets that no declared Yukawa joins, or that two join (`no_yukawa_tensor`); a coupling
//! with a Yukawa to a power other than 0 or 1 (`yukawa_power`) or with two different Yukawas
//! (`two_yukawas`); a Yukawa coupling on a rule that is not the Yukawa vertex of that coupling, or a
//! Yukawa vertex without it (`yukawa_mismatch`); a coupling this cannot read or with a Laurent block on a
//! Yukawa coupling (`coupling_form`); a scalar Yukawa still carried by a coupling after the division
//! (`parameter_in_use`); a specification whose Yukawa terms do not give one tensor per flavour
//! coupling (`spec`); a block that already declares one of the names added (`name_clash`); a document that
//! is not a finished multiplet document (`document`). The writer's option ([`option`]): a value other than
//! `symbolic` (`generations_option`), a layout other than `multiplet` (`generations_layout`).
//!
//! [`write`] is the whole route of `feynkit-multiplet-writer write --generations symbolic --max-loop-order 0`:
//! the port's multiplet layout restricted to loop order 0 (`WriterOptions::max_loop_order`), its exact-rank
//! form ([`super::index_rules::finish`]), then [`symbolic`]. A store with entries of a higher loop order is
//! REFUSED (`loop_order`) unless the caller states loop order 0 ([`not_written`]); those entries are then
//! named and never written. Any other stated loop order is refused (`loop_order`).
//!
//! [`rank_table`] is the rank table of the written `N_g` model (`write --generations symbolic --rank-table <file>`),
//! the input of the runner's row-form check: one line per rule of the block, [`finish`]'s line for a rule with
//! declared gauge slots, rank 1 with one row for an entry [`symbolic`] made; every line checked against the block's
//! rows (`rank_table`).

use std::collections::{BTreeMap, BTreeSet};

use super::{
    WriterOptions,
    index_rules::{RankLine, RowForm, finish},
    insertion_model,
};
use crate::{
    fields::FieldKind,
    index_model::{
        Arg, Conjugate, Dim, Dual, Factor, Group, GroupKind, Head, IndexModel, IndexSpace, Network,
        Qi, Row, RuleEntry, Tensor, Term,
    },
    rules_min::poly,
    spec::Model,
    store::{Bookkeeping, OrderStore, Role, json::Json},
};

/// The symbol of the number of generations.
pub const N_G: &str = "N_g";

/// The name of the flavour group.
pub const FLAVOUR_GROUP: &str = "Fl";

/// The suffix of an adjoint Yukawa tensor.
pub const ADJOINT_SUFFIX: &str = "_dag";

/// The format-2 name of the `N_g` model of the port `sm_one_family`.
pub const SM_NG: &str = "sm_ng";

/// The one value of the writer's option `--generations`.
pub const SYMBOLIC: &str = "symbolic";

/// The writer's option `--generations <value>` with `--layout <layout>`: only `symbolic` with `multiplet`.
///
/// # Errors
///
/// `generations_option` (another value), `generations_layout` (another layout).
pub fn option(value: &str, layout: &str) -> Result<(), GenerationsRefusal> {
    if value != SYMBOLIC {
        return Err(refuse(
            "generations_option",
            format!("--generations {value:?} (the one value: {SYMBOLIC:?})"),
        ));
    }
    if layout != "multiplet" {
        return Err(refuse(
            "generations_layout",
            format!("--generations {SYMBOLIC} with --layout {layout:?} (only \"multiplet\")"),
        ));
    }
    Ok(())
}

/// A refusal of [`symbolic`], by name.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("refused [{name}]: {context}")]
pub struct GenerationsRefusal {
    /// The stable name (tests assert it).
    pub name: &'static str,
    /// Where and why.
    pub context: String,
}

fn refuse(name: &'static str, context: impl Into<String>) -> GenerationsRefusal {
    GenerationsRefusal {
        name,
        context: context.into(),
    }
}

/// One Yukawa tensor of the `N_g` model.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct YukawaTensor {
    /// The tensor's name (`y_u`, `y_u_dag`).
    pub name: String,
    /// The coupling of the specification it carries (`y_u` for both).
    pub coupling: String,
    /// Its two slot spaces (row, column).
    pub slots: [String; 2],
    /// Whether it is the adjoint (declared as the conjugate of the other).
    pub adjoint: bool,
}

/// The flavour content of the `N_g` model, derived from the port's specification.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Flavour {
    /// Per flavoured fermion multiplet (specification order): its name.
    pub multiplets: Vec<String>,
    /// The Yukawa tensors (per Yukawa coupling the tensor, then its adjoint).
    pub tensors: Vec<YukawaTensor>,
}

/// The space of the multiplet `x`'s generation index.
pub fn space(x: &str) -> String {
    format!("gen.{x}")
}

/// The dual of a generation space (`gen.X <-> gen.Xbar`).
pub fn dual(space: &str) -> String {
    match space.strip_suffix("bar") {
        Some(s) => s.to_owned(),
        None => format!("{space}bar"),
    }
}

impl Flavour {
    /// The flavour content of a port model: its flavoured fermion multiplets and one tensor and its adjoint
    /// per Yukawa coupling that is a flavour parameter.
    ///
    /// # Errors
    ///
    /// `spec`: a Yukawa coupling that is not a flavour parameter, a flavour coupling of two Yukawa terms
    /// with different fields, or a Yukawa term on an unflavoured multiplet.
    pub fn of(model: &Model) -> Result<Self, GenerationsRefusal> {
        let spec = model.spec();
        let multiplets: Vec<String> = spec
            .fermions
            .iter()
            .filter(|f| f.flavoured)
            .map(|f| f.name.clone())
            .collect();
        let mut seen: BTreeMap<String, (String, String)> = BTreeMap::new();
        let mut tensors = Vec::new();
        for y in &spec.yukawas {
            let flavour = spec
                .parameters
                .iter()
                .find(|p| p.name == y.coupling)
                .is_some_and(|p| p.flavour);
            if !flavour {
                return Err(refuse(
                    "spec",
                    format!(
                        "Yukawa coupling {}: not a flavour parameter (its tensor needs one)",
                        y.coupling
                    ),
                ));
            }
            for f in [&y.fermion_bar, &y.fermion] {
                if !multiplets.contains(f) {
                    return Err(refuse(
                        "spec",
                        format!(
                            "Yukawa coupling {}: fermion {f} is not a flavoured multiplet",
                            y.coupling
                        ),
                    ));
                }
            }
            let pair = (y.fermion_bar.clone(), y.fermion.clone());
            match seen.get(&y.coupling) {
                Some(p) if *p == pair => continue,
                Some(p) => {
                    return Err(refuse(
                        "spec",
                        format!(
                            "Yukawa coupling {}: on ({}, {}) and on ({}, {})",
                            y.coupling, p.0, p.1, pair.0, pair.1
                        ),
                    ));
                }
                None => {
                    seen.insert(y.coupling.clone(), pair);
                }
            }
            tensors.push(YukawaTensor {
                name: y.coupling.clone(),
                coupling: y.coupling.clone(),
                slots: [dual(&space(&y.fermion_bar)), space(&y.fermion)],
                adjoint: false,
            });
            tensors.push(YukawaTensor {
                name: format!("{}{ADJOINT_SUFFIX}", y.coupling),
                coupling: y.coupling.clone(),
                slots: [dual(&space(&y.fermion)), space(&y.fermion_bar)],
                adjoint: true,
            });
        }
        Ok(Self {
            multiplets,
            tensors,
        })
    }

    /// The Yukawa couplings.
    pub fn couplings(&self) -> BTreeSet<&str> {
        self.tensors.iter().map(|t| t.coupling.as_str()).collect()
    }

    /// The generation space of a field of the port: `gen.X` for a fermion of the flavoured multiplet
    /// `X`, `gen.Xbar` for its conjugate, the dual of the sourced field's space for a source; `None`
    /// otherwise.
    pub fn field_space(&self, model: &Model, field: &str) -> Option<String> {
        let info = model.fields().get(field)?;
        match info.kind {
            FieldKind::Fermion | FieldKind::FermionBar => {
                let x = info.multiplet.as_ref()?;
                if !self.multiplets.contains(x) {
                    return None;
                }
                Some(if info.kind == FieldKind::Fermion {
                    space(x)
                } else {
                    dual(&space(x))
                })
            }
            FieldKind::Source => {
                let of = info.source_of.as_ref()?;
                self.field_space(model, of).map(|s| dual(&s))
            }
            _ => None,
        }
    }
}

/// What [`symbolic`] did.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GenerationsReport {
    /// Rules of the document.
    pub rules: usize,
    /// Rules given `delta[gen.X]`.
    pub delta: Vec<String>,
    /// Rules given a Yukawa tensor: (rule, tensor).
    pub yukawa: Vec<(String, String)>,
    /// Rules that had no `index_model.rules` entry and got one.
    pub new_entries: Vec<String>,
    /// Couplings divided by their Yukawa: (name, old expression, new expression).
    pub couplings: Vec<(String, String, String)>,
    /// Particles given a generation slot: (particle, space).
    pub particles: Vec<(String, String)>,
    /// The scalar Yukawa parameters removed (from `parameters` and the reverse map).
    pub parameters: Vec<String>,
}

fn strs(v: Option<&Json>) -> Option<Vec<String>> {
    match v {
        Some(Json::Array(a)) => a
            .iter()
            .map(|x| match x {
                Json::Str(s) => Some(s.clone()),
                _ => None,
            })
            .collect(),
        _ => None,
    }
}

fn get_mut<'a>(doc: &'a mut Json, key: &str) -> Option<&'a mut Json> {
    match doc {
        Json::Object(items) => items.iter_mut().find(|(k, _)| k == key).map(|(_, v)| v),
        _ => None,
    }
}

/// The powers of the Yukawa couplings in one monomial (only the non-zero ones).
fn yukawa_powers<'a>(mono: &'a poly::Mono, yukawas: &BTreeSet<&str>) -> Vec<(&'a str, i64)> {
    mono.iter()
        .filter(|(s, k)| *k != 0 && yukawas.contains(s.as_str()))
        .map(|(s, k)| (s.as_str(), *k))
        .collect()
}

/// The `N_g` model of a finished multiplet document `doc` of the port `model` (one generation), named
/// `name`; see the module documentation.
///
/// # Errors
///
/// A [`GenerationsRefusal`], by name.
pub fn symbolic(
    model: &Model,
    doc: &Json,
    name: &str,
) -> Result<(Json, GenerationsReport), GenerationsRefusal> {
    let fl = Flavour::of(model)?;
    let yuk = fl.couplings();
    let block_json = doc
        .get("extensions")
        .and_then(|e| e.get("hepkit_renorm"))
        .and_then(|e| e.get("index_model"))
        .ok_or_else(|| refuse("document", "no extensions.hepkit_renorm.index_model"))?;
    let mut block = IndexModel::read(&block_json.to_serde())
        .map_err(|e| refuse("document", format!("the block: {e}")))?;
    let mut report = GenerationsReport::default();

    // names added: none declared yet
    let mut new_spaces = Vec::new();
    for x in &fl.multiplets {
        new_spaces.push(space(x));
        new_spaces.push(dual(&space(x)));
    }
    for s in &new_spaces {
        if block.index_spaces.iter().any(|x| &x.name == s) {
            return Err(refuse(
                "name_clash",
                format!("index space {s} declared already"),
            ));
        }
    }
    for t in &fl.tensors {
        if block.tensors.iter().any(|x| x.name == t.name) {
            return Err(refuse(
                "name_clash",
                format!("tensor {} declared already", t.name),
            ));
        }
    }
    if block
        .groups
        .iter()
        .flatten()
        .any(|g| g.name == FLAVOUR_GROUP)
    {
        return Err(refuse(
            "name_clash",
            format!("group {FLAVOUR_GROUP} declared already"),
        ));
    }

    // spaces, group, tensors
    let mut labels = BTreeMap::new();
    for x in &fl.multiplets {
        for (label, s) in [(x.clone(), space(x)), (format!("{x}bar"), dual(&space(x)))] {
            block.index_spaces.push(IndexSpace {
                name: s.clone(),
                dim: Dim::Symbol(N_G.into()),
                dual: Dual::Space(dual(&s)),
                metric: None,
            });
            labels.insert(label, s);
        }
    }
    block.groups.get_or_insert_with(Vec::new).push(Group {
        name: FLAVOUR_GROUP.into(),
        kind: GroupKind::Flavour,
        n: None,
        native: false,
        spaces: Some(labels),
        heads: None,
    });
    for (k, t) in fl.tensors.iter().enumerate() {
        let conjugate = (!t.adjoint).then(|| Conjugate {
            tensor: fl.tensors[k + 1].name.clone(),
            perm: vec![1, 0],
            factor: Qi::one(),
        });
        block.tensors.push(Tensor {
            name: t.name.clone(),
            slots: t.slots.to_vec(),
            symmetric: Vec::new(),
            antisymmetric: Vec::new(),
            conjugate,
            orders: None,
            mass_dimension: None,
            group: Some(FLAVOUR_GROUP.into()),
        });
    }
    block.conventions.insert(
        "flavour".into(),
        format!(
            "gen.X: the generation index of the fermion multiplet X, dimension {N_G}, the slot last on the particle; \
             y(row = barred leg, column = unbarred leg), y{ADJOINT_SUFFIX} its adjoint = its conjugate (perm [1, 0]); \
             delta[gen.X](unbarred leg, barred leg)"
        ),
    );

    // particles: field of each format-2 particle
    let parts = match doc.get("particles") {
        Some(Json::Array(ps)) => ps,
        _ => return Err(refuse("document", "no particles")),
    };
    // particle -> (field, antiname, written: its own entry covers it)
    let mut field_of: BTreeMap<String, (String, String, bool)> = BTreeMap::new();
    for p in parts {
        let (Some(Json::Str(pn)), Some(Json::Str(f)), Some(Json::Str(anti))) = (
            p.get("name"),
            p.get("multiplet").and_then(|m| m.get("name")),
            p.get("antiname"),
        ) else {
            return Err(refuse(
                "document",
                "a particle without name, antiname or multiplet.name",
            ));
        };
        let code = match p.get("pdg_code") {
            Some(Json::Int(c)) => *c,
            _ => 0,
        };
        field_of.insert(
            pn.clone(),
            (f.clone(), anti.clone(), code >= 0 || pn == anti),
        );
    }
    // a written particle: its field's space; its partner: the dual (as the block derives its slots)
    let particle_space = |p: &str| -> Result<Option<String>, GenerationsRefusal> {
        let (f, anti, written) = field_of
            .get(p)
            .ok_or_else(|| refuse("document", format!("particle {p} is not declared")))?;
        if *written {
            return Ok(fl.field_space(model, f));
        }
        let (af, _, _) = field_of
            .get(anti)
            .ok_or_else(|| refuse("document", format!("particle {anti} is not declared")))?;
        Ok(fl.field_space(model, af).map(|s| dual(&s)))
    };
    for (pn, entry) in block.particles.iter_mut() {
        if let Some(s) = particle_space(pn)? {
            entry.slots.push(s.clone());
            report.particles.push((pn.clone(), s));
        }
    }

    // rules
    let rules = match doc.get("vertex_rules") {
        Some(Json::Array(rs)) => rs,
        _ => return Err(refuse("document", "no vertex_rules")),
    };
    report.rules = rules.len();
    // coupling -> the Yukawa it is divided by (a coupling is divided by y exactly when every monomial carries
    // y once: two rules that share it cannot want different divisions unless it is zero)
    let mut divide: BTreeMap<String, String> = BTreeMap::new();
    let couplings = match doc.get("couplings") {
        Some(Json::Array(cs)) => cs,
        _ => return Err(refuse("document", "no couplings")),
    };
    let mut coupling_text: BTreeMap<String, String> = BTreeMap::new();
    let mut coupling_laurent: BTreeSet<String> = BTreeSet::new();
    for c in couplings {
        let (Some(Json::Str(cn)), Some(Json::Str(e))) = (c.get("name"), c.get("expression")) else {
            return Err(refuse(
                "coupling_form",
                "a coupling without name or expression",
            ));
        };
        coupling_text.insert(cn.clone(), e.clone());
        if c.get("laurent").is_some_and(|l| *l != Json::Null) {
            coupling_laurent.insert(cn.clone());
        }
    }
    for r in rules {
        let Some(Json::Str(rn)) = r.get("name") else {
            return Err(refuse("document", "a rule without name"));
        };
        match r.get("loop_order") {
            Some(Json::Int(0)) => {}
            other => {
                return Err(refuse(
                    "loop_order",
                    format!(
                        "rule {rn}: loop order {other:?}; the N_g model's rules of loop orders 1 to k are written by flavour_rows::write_loops (--max-loop-order k >= 1)"
                    ),
                ));
            }
        }
        let particles = strs(r.get("particles"))
            .ok_or_else(|| refuse("document", format!("rule {rn}: no particles")))?;
        // the generation legs: (leg, space)
        let mut legs = Vec::new();
        for (k, p) in particles.iter().enumerate() {
            if let Some(s) = particle_space(p)? {
                legs.push((u32::try_from(k + 1).unwrap_or(u32::MAX), s));
            }
        }
        // the couplings of the rule and their Yukawa content
        let mut cells: Vec<(String, poly::Poly)> = Vec::new();
        if let Some(Json::Array(rows)) = r.get("couplings") {
            for row in rows {
                let Json::Array(cols) = row else {
                    return Err(refuse("document", format!("rule {rn}: couplings")));
                };
                for c in cols {
                    match c {
                        Json::Null => {}
                        Json::Str(cn) => {
                            let text = coupling_text.get(cn).ok_or_else(|| {
                                refuse(
                                    "coupling_form",
                                    format!("rule {rn}: coupling {cn} is not declared"),
                                )
                            })?;
                            let p = poly::parse(text).map_err(|e| {
                                refuse("coupling_form", format!("coupling {cn} = {text}: {e}"))
                            })?;
                            cells.push((cn.clone(), p));
                        }
                        _ => return Err(refuse("document", format!("rule {rn}: couplings"))),
                    }
                }
            }
        }
        let mut carried: BTreeSet<&str> = BTreeSet::new();
        for (cn, p) in &cells {
            for mono in p.keys() {
                let ys = yukawa_powers(mono, &yuk);
                if let Some((y, k)) = ys.iter().find(|(_, k)| *k != 1) {
                    return Err(refuse(
                        "yukawa_power",
                        format!("rule {rn}: coupling {cn} has {y} to the power {k}"),
                    ));
                }
                if ys.len() > 1 {
                    return Err(refuse(
                        "two_yukawas",
                        format!("rule {rn}: coupling {cn} has {ys:?}"),
                    ));
                }
                carried.extend(ys.iter().map(|(y, _)| *y));
            }
        }
        let factor = match legs.as_slice() {
            [] => None,
            [(a, sa), (b, sb)] => {
                let a_unbarred = !sa.ends_with("bar");
                let b_unbarred = !sb.ends_with("bar");
                if a_unbarred == b_unbarred {
                    return Err(refuse(
                        "fermion_legs",
                        format!(
                            "rule {rn}: generation legs {a} ({sa}) and {b} ({sb}) of one orientation"
                        ),
                    ));
                }
                let ((u, su), (bl, sbar)) = if a_unbarred {
                    ((*a, sa), (*b, sb))
                } else {
                    ((*b, sb), (*a, sa))
                };
                if dual(su) == *sbar {
                    Some((
                        Factor {
                            head: Head::Delta(su.clone()),
                            args: vec![
                                Arg::Leg { leg: u, nth: None },
                                Arg::Leg { leg: bl, nth: None },
                            ],
                        },
                        None,
                    ))
                } else {
                    let found: Vec<&YukawaTensor> = fl
                        .tensors
                        .iter()
                        .filter(|t| {
                            (t.slots[0] == *su && t.slots[1] == *sbar)
                                || (t.slots[0] == *sbar && t.slots[1] == *su)
                        })
                        .collect();
                    let [t] = found.as_slice() else {
                        return Err(refuse(
                            "no_yukawa_tensor",
                            format!(
                                "rule {rn}: legs {u} ({su}) and {bl} ({sbar}) of different multiplets, joined by {} declared Yukawa tensors",
                                found.len()
                            ),
                        ));
                    };
                    let leg_of = |s: &str| if s == su { u } else { bl };
                    Some((
                        Factor {
                            head: Head::Tensor(t.name.clone()),
                            args: vec![
                                Arg::Leg {
                                    leg: leg_of(&t.slots[0]),
                                    nth: None,
                                },
                                Arg::Leg {
                                    leg: leg_of(&t.slots[1]),
                                    nth: None,
                                },
                            ],
                        },
                        Some(t.coupling.clone()),
                    ))
                }
            }
            _ => {
                return Err(refuse(
                    "fermion_legs",
                    format!(
                        "rule {rn}: {} generation legs {legs:?} (0 or 2)",
                        legs.len()
                    ),
                ));
            }
        };
        // the Yukawa content agrees with the legs
        let wanted = factor.as_ref().and_then(|(_, y)| y.clone());
        match &wanted {
            None => {
                if let Some(y) = carried.iter().next() {
                    return Err(refuse(
                        "yukawa_mismatch",
                        format!(
                            "rule {rn}: coupling with {y} on a rule that is not its Yukawa vertex"
                        ),
                    ));
                }
            }
            Some(y) => {
                for (cn, p) in &cells {
                    for mono in p.keys() {
                        let ys = yukawa_powers(mono, &yuk);
                        if ys != [(y.as_str(), 1)] {
                            return Err(refuse(
                                "yukawa_mismatch",
                                format!(
                                    "rule {rn}: the Yukawa vertex of {y}, coupling {cn} has {ys:?} in a monomial"
                                ),
                            ));
                        }
                    }
                }
            }
        }
        if let Some(y) = &wanted {
            for (cn, _) in &cells {
                divide.insert(cn.clone(), y.clone());
            }
        }
        // the rows
        let Some((f, _)) = factor else { continue };
        match block.rules.get_mut(rn) {
            Some(entry) => {
                for row in &mut entry.rows {
                    for t in &mut row.network.terms {
                        t.factors.push(f.clone());
                    }
                }
            }
            None => {
                block.rules.insert(
                    rn.clone(),
                    RuleEntry {
                        rows: vec![Row {
                            label: None,
                            network: Network {
                                terms: vec![Term {
                                    coef: Qi::one(),
                                    params: BTreeMap::new(),
                                    factors: vec![f.clone()],
                                }],
                            },
                        }],
                        rank: 1,
                    },
                );
                report.new_entries.push(rn.clone());
            }
        }
        match &f.head {
            Head::Delta(_) => report.delta.push(rn.clone()),
            Head::Tensor(t) => report.yukawa.push((rn.clone(), t.clone())),
        }
    }

    // the couplings divided by their Yukawa
    let mut out = doc.clone();
    let cs = get_mut(&mut out, "couplings").ok_or_else(|| refuse("document", "no couplings"))?;
    if let Json::Array(items) = cs {
        for c in items.iter_mut() {
            let Some(Json::Str(cn)) = c.get("name").cloned() else {
                continue;
            };
            let Some(y) = divide.get(&cn) else {
                continue;
            };
            if coupling_laurent.contains(&cn) {
                return Err(refuse(
                    "coupling_form",
                    format!("coupling {cn}: a Laurent block on a Yukawa coupling"),
                ));
            }
            let old = coupling_text[&cn].clone();
            let p = poly::parse(&old)
                .map_err(|e| refuse("coupling_form", format!("coupling {cn}: {e}")))?;
            let mut q = poly::Poly::new();
            for (mono, coef) in p {
                let rest: poly::Mono = mono.into_iter().filter(|(s, _)| s != y).collect();
                q.insert(rest, coef);
            }
            let text = poly::text(&q);
            if poly::parse(&text).ok().as_ref() != Some(&q) {
                return Err(refuse(
                    "coupling_form",
                    format!("coupling {cn}: {text} does not read back"),
                ));
            }
            c.set("expression", Json::Str(text.clone()));
            report.couplings.push((cn, old, text));
        }
    }

    // the scalar Yukawas: carried by no coupling any more, removed from the parameters and the reverse map
    if let Some(Json::Array(items)) = out.get("couplings") {
        for c in items {
            let (Some(Json::Str(cn)), Some(Json::Str(e))) = (c.get("name"), c.get("expression"))
            else {
                continue;
            };
            let p = poly::parse(e)
                .map_err(|x| refuse("coupling_form", format!("coupling {cn}: {x}")))?;
            if let Some(y) = p
                .keys()
                .flat_map(|m| yukawa_powers(m, &yuk))
                .map(|(y, _)| y)
                .next()
            {
                return Err(refuse(
                    "parameter_in_use",
                    format!("coupling {cn} = {e} still carries the scalar {y}"),
                ));
            }
        }
    }
    if let Some(Json::Array(items)) = get_mut(&mut out, "parameters") {
        items.retain(|p| {
            let gone = matches!(p.get("name"), Some(Json::Str(n)) if yuk.contains(n.as_str()));
            if gone && let Some(Json::Str(n)) = p.get("name") {
                report.parameters.push(n.clone());
            }
            !gone
        });
    }

    // the block, the reverse map and the name
    let mut ext = out
        .get("extensions")
        .and_then(|e| e.get("hepkit_renorm"))
        .cloned()
        .ok_or_else(|| refuse("document", "no extensions.hepkit_renorm"))?;
    if let Some(Json::Object(rm)) =
        get_mut(&mut ext, "reverse_map").and_then(|r| get_mut(r, "parameters"))
    {
        rm.retain(|(k, _)| !yuk.contains(k.as_str()));
    }
    ext.set("index_model", Json::from_serde(&block.write()));
    let mut e = out.get("extensions").cloned().unwrap_or_else(Json::object);
    e.set("hepkit_renorm", ext);
    out.set("extensions", e);
    out.set("name", Json::str(name));
    Ok((out, report))
}

/// The `N_g` model written by [`write`].
#[derive(Clone, Debug)]
pub struct WrittenGenerations {
    /// The document.
    pub document: Json,
    /// What [`symbolic`] did.
    pub report: GenerationsReport,
    /// The store's entries of loop order above 0: (name, loop order), not written (the caller stated loop
    /// order 0, [`not_written`]).
    pub refused_entries: Vec<(String, u32)>,
    /// The rules of evanescent operators (breaking or bookkeeping B), for the minimal-form check.
    pub evanescent: BTreeSet<String>,
    /// [`finish`]'s rank table of the one-family document in the exact-rank form, one line per rule with
    /// declared gauge slots (the input of [`rank_table`]).
    pub table: Vec<RankLine>,
}

/// The format of the rank table (the one the runner's row-form check reads, written for one family by
/// `feynkit-multiplet-writer rank-table`).
pub const RANK_TABLE_FORMAT: &str = "gamma5-multiplet-rank-table/1";

/// The rank table of the `N_g` model `w` in the exact-rank form, layout `multiplet` only: per rule of the
/// written block (in name order) [`finish`]'s line when the rule has one ([`symbolic`] appends ONE flavour
/// factor to every term of every row and keeps the rows), else rank 1 with one row when [`symbolic`] made the
/// entry ([`GenerationsReport::new_entries`]: the flavour factor alone). Fields as `rank-table` writes them;
/// an entry made by [`symbolic`] carries `"entry": "generations"` and no Lorentz counts.
///
/// # Errors
///
/// `rank_table`: the written block cannot be read; a rule of the block with neither a line nor a new entry;
/// a line with no rule in the block; a new entry that also has a line; a rule whose rows in the block are not
/// the line's exact-rank rows (or not one for a new entry), or whose rank differs from the line's.
pub fn rank_table(w: &WrittenGenerations) -> Result<serde_json::Value, GenerationsRefusal> {
    let block_json = w
        .document
        .get("extensions")
        .and_then(|e| e.get("hepkit_renorm"))
        .and_then(|e| e.get("index_model"))
        .ok_or_else(|| refuse("rank_table", "no extensions.hepkit_renorm.index_model"))?;
    let block = IndexModel::read(&block_json.to_serde())
        .map_err(|e| refuse("rank_table", format!("the written block: {e}")))?;
    let lines: BTreeMap<&str, &RankLine> = w.table.iter().map(|l| (l.rule.as_str(), l)).collect();
    if lines.len() != w.table.len() {
        return Err(refuse("rank_table", "a rule with two lines in finish's table"));
    }
    let new: BTreeSet<&str> = w.report.new_entries.iter().map(String::as_str).collect();
    for l in &w.table {
        if !block.rules.contains_key(&l.rule) {
            return Err(refuse(
                "rank_table",
                format!("finish's line {} has no rule in the written block", l.rule),
            ));
        }
    }
    let mut rules = Vec::new();
    for (name, entry) in &block.rules {
        let rows = entry.rows.len();
        let line = match (lines.get(name.as_str()), new.contains(name.as_str())) {
            (Some(_), true) => {
                return Err(refuse(
                    "rank_table",
                    format!("rule {name}: a line of finish and an entry made by symbolic"),
                ));
            }
            (None, false) => {
                return Err(refuse(
                    "rank_table",
                    format!("rule {name}: in the written block, neither a line of finish nor an entry made by symbolic"),
                ));
            }
            (None, true) => {
                if rows != 1 || entry.rank != 1 {
                    return Err(refuse(
                        "rank_table",
                        format!("rule {name}: an entry made by symbolic with {rows} rows, rank {}", entry.rank),
                    ));
                }
                serde_json::json!({
                    "rule": name, "rank": 1, "directions": 1,
                    "rows": {"basis": 1, "exact_rank": 1, "default": 1},
                    "entry": "generations",
                })
            }
            (Some(l), false) => {
                if rows != l.rows_rank || entry.rank != l.rank as u64 {
                    return Err(refuse(
                        "rank_table",
                        format!(
                            "rule {name}: {rows} rows, rank {} in the written block; finish's line: {} rows, rank {}",
                            entry.rank, l.rows_rank, l.rank
                        ),
                    ));
                }
                serde_json::json!({
                    "rule": name, "operator": l.operator, "particles": l.particles,
                    "leg_kinds": l.kinds, "rank": l.rank, "directions": l.directions,
                    "rows": {"basis": l.rows_basis, "exact_rank": l.rows_rank},
                    "lorentz_monomial_row_pairs": {"basis": l.monomials_basis, "exact_rank": l.monomials_rank},
                    "distinct_lorentz_monomials": l.monomials_rule,
                })
            }
        };
        rules.push(line);
    }
    // a table written again is compared byte for byte with the accepted one: another text needs a new format
    Ok(serde_json::json!({
        "format": RANK_TABLE_FORMAT,
        "model": SM_NG,
        "forms": {"exact_rank": "one row per pivot direction, DESIGN 14.3; the N_g model is written in this form only"},
        "rank": "exact, over Q(i), on (canonical Lorentz monomial of the full split, coupling monomial), of the one-family rule (the flavour factor is common to every row)",
        "layouts": {"multiplet": {
            "rules_with_declared_slots": rules.len(),
            "rules": rules,
            "entries_made_by_symbolic": w.report.new_entries,
        }},
    }))
}

/// The store's entries above loop order 0 (name, loop order), which this loop-order-0 route never writes (the rules
/// of loop orders 1 to k are [`super::flavour_rows::write_loops`]'s, `--max-loop-order k >= 1`), for the loop
/// order the caller states (`--max-loop-order`): `Some(0)` names them; no statement is accepted only for a store
/// without them.
///
/// # Errors
///
/// `loop_order`: a stated loop order other than 0, or entries above loop order 0 and no statement.
pub fn not_written(
    store: &OrderStore,
    max_loop_order: Option<u32>,
) -> Result<Vec<(String, u32)>, GenerationsRefusal> {
    let above: Vec<(String, u32)> = store
        .entries()
        .iter()
        .filter(|e| e.loop_order > 0)
        .map(|e| (e.name.clone(), e.loop_order))
        .collect();
    match max_loop_order {
        Some(0) => Ok(above),
        Some(k) => Err(refuse(
            "loop_order",
            format!(
                "--max-loop-order {k}: this route writes the N_g model at loop order 0 only; its rules of loop orders 1 to k are written by flavour_rows::write_loops"
            ),
        )),
        None if above.is_empty() => Ok(above),
        None => Err(refuse(
            "loop_order",
            format!(
                "the store holds {} entries above loop order 0 ({}); the N_g model writes loop order 0 only: state it with --max-loop-order 0",
                above.len(),
                above
                    .iter()
                    .map(|(n, k)| format!("{n} (loop order {k})"))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        )),
    }
}

/// The `N_g` model from a one-family store: the multiplet layout `options` at loop order 0, its exact-rank
/// form, then [`symbolic`] named [`SM_NG`]; `max_loop_order` is the caller's statement ([`not_written`]).
///
/// # Errors
///
/// The writer's or [`finish`]'s error, or a [`GenerationsRefusal`], as text.
pub fn write(
    model: &Model,
    store: &OrderStore,
    options: &WriterOptions,
    max_loop_order: Option<u32>,
) -> Result<WrittenGenerations, String> {
    let refused_entries = not_written(store, max_loop_order).map_err(|e| e.to_string())?;
    let mut o = options.clone();
    o.max_loop_order = Some(0);
    let written = insertion_model(model, store, &o).map_err(|e| format!("writer: {e}"))?;
    let pending = written
        .index
        .clone()
        .ok_or("writer: no index data (the option needs the multiplet layout)")?;
    let fin = finish(model, &written.document, &pending, RowForm::ExactRank)
        .map_err(|e| format!("finish: {e}"))?;
    let (document, report) = symbolic(model, &fin.document, SM_NG).map_err(|e| e.to_string())?;
    let evanescent = written
        .written
        .iter()
        .filter(|e| e.role == Role::Breaking || e.bookkeeping == Bookkeeping::B)
        .map(|e| e.name.clone())
        .collect();
    Ok(WrittenGenerations {
        document,
        report,
        refused_entries,
        evanescent,
        table: fin.table,
    })
}
