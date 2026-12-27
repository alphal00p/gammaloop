//! The graphs of a group, generated natively from a format-2 model and the
//! scheme's selection rules (no Python at run time).
//!
//! A *group* is one combination of external legs at a given total loop order
//! `l`: at multiplet level (the fields of a class, every component tuple of
//! written particles) or at component level (one tuple of particles). Its
//! graphs are FeynKit's (`feynkit-generator`) with the selection rules of the
//! scheme, read as DATA from the model file, never from the spelling of a
//! name:
//!
//! - for every `L = 1..=l` separately: `L` loops, one-particle irreducible
//!   for loop graphs, self loops allowed, no self-energy, tadpole or snail
//!   filter; inserted vertices of total loop order `l - L`
//!   (`TotalLoopOrderRange(l, l)`);
//! - exactly `g` vertices of role `breaking`, `g` the group's ghost number
//!   (read from the particles' `ghost_number`; `g` in `{0, 1}`), and NO vertex
//!   of role `ct_singular` (the engine's forest computes the singular
//!   children in place);
//! - never a vertex of a bookkeeping-A operator
//!   (`extensions.hepkit_renorm.operators.<op>.bookkeeping == "A"`, e.g.
//!   `b_d deltaS`, `b_d DeltaS`): such rules are vetoed during generation (the
//!   Python route dropped the same diagrams after generation);
//! - split Lorentz spaces (the hatted structures have no four-dimensional
//!   lowering), the Wick sign in the class leg order, projector `1`,
//!   numerator prefactor `1`, one generator thread unless the caller asks for
//!   more ([`for_each_graph_streamed`]; the graphs do not depend on it).
//!
//! **One-leg groups** ([`one_leg_options`]; a component tuple of ONE leg, e.g.
//! the abelian ghost `(gh_B,)` at ghost number 1): the same vertex set (every
//! selection above but the 1PI filter, unchanged), zero-flow edges allowed,
//! and the one-particle irreducibility tested on every FINISHED topology
//! through FeynKit's public topology `filter`, with FeynKit's own bridge test
//! (spanning tree at node 0, chain decomposition, no bridge; the bridge count
//! of Symbolica's graphs never counts an external leg). Why: a lone external
//! leg carries zero momentum, and Symbolica's enumeration (graphica
//! `distribute_edges`, the "zero-flow bridge" pruning) drops the first vertex
//! of every one-leg topology whenever the bridge limit is 0 (which FeynKit's
//! 1PI filter sets) or zero-flow edges are not allowed: without this route
//! no one-point graph is ever generated. Groups of two legs or more use
//! [`options`] exactly as before.
//!
//! The numerators are instantiated by the generator from the model's rules as
//! the model writes them. Every graph carries its DOT (`FeynmanDiagram::to_dot`,
//! the writer the Python route used) with `feynkit_name = <group>-<16 hex>`, the
//! sha256 of the DOT in canonical form (num_interface lists sorted) and of the
//! model file, its symmetry factor and its Wick sign. The diagrams are STREAMED
//! out of the generator and dropped as soon as their DOT is written; the graphs
//! are handed on in the order, and with the ids, of the generation in memory
//! ([`for_each_graph_streamed`], which hands each DOT to the caller where it is
//! written and holds none; [`for_each_graph_prepared`] holds them for its sink).
//!
//! FAIL CLOSED: a role, bookkeeping value or field the reader does not know, a
//! name it does not know among the blocks of `extensions.hepkit_renorm`
//! ([`BLOCK_NAMES`]) or in an operator's annotation ([`ANNOTATION_NAMES`]), a
//! file that states the bookkeeping of only some of its ordinary breaking
//! rules, a rule without operator, an operator without annotation, a particle without
//! ghost number, a ghost number outside `{0, 1}`, a generator error, an
//! incomplete generation, a diagram of the wrong loop count, two diagrams with
//! the same DOT: refused by name ([`GroupError`]). A group for which the
//! generator returns NO graph is refused ([`GroupError::NoGraphs`]) unless the
//! caller names the reason explicitly ([`GroupRequest::empty_reason`]): a graph
//! without a generated diagram is never assumed zero.
//!
//! What the reader cannot see: an operator without a bookkeeping is an ordinary
//! one, so an operator of bookkeeping A whose mark is missing altogether is read
//! as ordinary and its rules enter the graphs. The number of graphs of each
//! class shows it.
//!
//! [`dot`] reads the DOT files (ours and those of older runs with the SAME
//! reader) and [`content_key`] gives a canonical key of a graph's content
//! (vertex rules and roles, lines by particle and direction, external legs,
//! optionally the vertex slot of every half-edge), independent of ids,
//! vertex numbering and numerator texts.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, Process, VertexSelector,
};
use feynkit_graph::{ExternalState, FeynmanDiagram};
use feynkit_model::{Model, VertexRole};
use serde_json::Value;
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView};

use crate::group_plan::vertex_cut::VertexCut;

/// A refusal of the entry, by name.
#[derive(Debug, thiserror::Error)]
pub enum GroupError {
    #[error("the model file: {0}")]
    Model(String),
    #[error(
        "unknown vertex role {role:?} of rule {rule} (known: tree, source, breaking, ct_finite, ct_singular)"
    )]
    UnknownRole { rule: String, role: String },
    #[error("unknown bookkeeping {value:?} of operator {operator} (known: absent, \"ordinary\", \"B\", \"A\")")]
    UnknownBookkeeping { operator: String, value: String },
    #[error(
        "breaking rule {rule} (operator {operator}) has no bookkeeping, but the file states \"ordinary\" for the breaking \
         rule {stated}: a file states it for all of its ordinary breaking rules or for none"
    )]
    BookkeepingNotStated {
        rule: String,
        operator: String,
        stated: String,
    },
    #[error("unknown name {name:?} in {place} (known: {})", known.join(", "))]
    UnknownName {
        place: String,
        name: String,
        known: &'static [&'static str],
    },
    #[error("unknown field {0:?}: no written particle of the reverse map has it")]
    UnknownField(String),
    #[error("unknown particle {0:?}")]
    UnknownParticle(String),
    #[error(
        "group {group}: ghost number {ghost} (the scheme has loop graphs at ghost number 0 and 1 only)"
    )]
    GhostNumber { group: String, ghost: i64 },
    #[error("group {group}: component tuples of different ghost numbers {ghosts:?}")]
    MixedGhostNumber { group: String, ghosts: Vec<i64> },
    #[error("group {group}, tuple {tuple:?}, {loops} loops: the generator failed: {message}")]
    Generator {
        group: String,
        tuple: Vec<String>,
        loops: usize,
        message: String,
    },
    #[error("group {group}, tuple {tuple:?}, {loops} loops: the generation did not complete")]
    Incomplete {
        group: String,
        tuple: Vec<String>,
        loops: usize,
    },
    #[error("group {group}: a diagram of {got} loops when {loops} were asked")]
    LoopCount {
        group: String,
        loops: usize,
        got: usize,
    },
    #[error("group {group}: two diagrams with the same DOT (id {id})")]
    DuplicateDot { group: String, id: String },
    #[error(
        "group {group}: the generator returned NO graph at order {order} (per loop count {per_loops:?}); a graph \
         without a generated diagram is never assumed zero: refused (name the reason explicitly to accept an empty group)"
    )]
    NoGraphs {
        group: String,
        order: usize,
        per_loops: BTreeMap<usize, usize>,
    },
    #[error("order {0}: the order must be >= 1")]
    Order(usize),
    #[error("DOT: {0}")]
    Dot(String),
    #[error("{0}")]
    Mapping(String),
    #[error("occurrence labels: {0}")]
    Labels(String),
    /// A graph or an order the vertex cut refuses ([`crate::group_plan::vertex_cut`]; the text begins with the name).
    #[error("{0}")]
    VertexCut(String),
}

/// The role of a vertex rule (the model's `role`, version 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Role {
    Tree,
    Source,
    Breaking,
    CtFinite,
    CtSingular,
}

impl Role {
    fn parse(rule: &str, text: &str) -> Result<Self, GroupError> {
        Ok(match text {
            "tree" => Self::Tree,
            "source" => Self::Source,
            "breaking" => Self::Breaking,
            "ct_finite" => Self::CtFinite,
            "ct_singular" => Self::CtSingular,
            other => {
                return Err(GroupError::UnknownRole {
                    rule: rule.to_owned(),
                    role: other.to_owned(),
                });
            }
        })
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Tree => "tree",
            Self::Source => "source",
            Self::Breaking => "breaking",
            Self::CtFinite => "ct_finite",
            Self::CtSingular => "ct_singular",
        }
    }

    /// The role of a rule of FeynKit's model.
    #[must_use]
    pub fn of(role: VertexRole) -> Self {
        match role {
            VertexRole::Tree => Self::Tree,
            VertexRole::Source => Self::Source,
            VertexRole::Breaking => Self::Breaking,
            VertexRole::CtFinite => Self::CtFinite,
            VertexRole::CtSingular => Self::CtSingular,
        }
    }
}

/// The bookkeeping of an operator (`extensions.hepkit_renorm.operators`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Bookkeeping {
    /// An ordinary entry of the action and its counterterms: no bookkeeping field, or `"ordinary"`.
    Plain,
    /// A remainder of bookkeeping B* (inserted).
    B,
    /// A bookkeeping-A entry (`b_d deltaS`, `b_d DeltaS`, `S_q`): never inserted.
    A,
}

/// The names that an operator's annotation (`extensions.hepkit_renorm.operators.<operator>`) can have: its
/// bookkeeping, its Laurent window, the mark of a remainder, and its coefficients as the writer states them.
pub const ANNOTATION_NAMES: [&str; 9] = [
    "bookkeeping",
    "laurent_powers",
    "laurent_keys",
    "insertion_only",
    "units",
    "coefficients",
    "singular_coefficients",
    "evanescent_coefficients",
    "renormalisation_constants",
];

/// The blocks that `extensions.hepkit_renorm` can have. A tool with data of its own writes them under its own name
/// beside `hepkit_renorm`; what stands there is not read and not checked.
pub const BLOCK_NAMES: [&str; 18] = [
    "writer",
    "schema",
    "header",
    "provenance",
    "conventions",
    "regularization",
    "operators",
    "reverse_map",
    "index_model",
    "insertion_model",
    "auxiliary",
    "flavour",
    "basis",
    "lagrangian",
    "parameters",
    "monomials",
    "renormalisation_constants",
    "zero_rules",
];

/// Refuses the first name of `object` that is not one of `known`.
fn known_names(
    object: &serde_json::Map<String, Value>,
    known: &'static [&'static str],
    place: impl FnOnce() -> String,
) -> Result<(), GroupError> {
    match object.keys().find(|k| !known.contains(&k.as_str())) {
        None => Ok(()),
        Some(name) => Err(GroupError::UnknownName {
            place: place(),
            name: name.clone(),
            known,
        }),
    }
}

impl Bookkeeping {
    /// The bookkeeping that an operator's annotation states, `None` when it states none (the operator is then an
    /// ordinary one, [`Self::Plain`]).
    ///
    /// # Errors
    ///
    /// An annotation that is not an object, a name outside [`ANNOTATION_NAMES`], and a value other than
    /// `"ordinary"`, `"B"` and `"A"`.
    pub fn stated(operator: &str, annotation: &Value) -> Result<Option<Self>, GroupError> {
        let annotation = annotation
            .as_object()
            .ok_or_else(|| GroupError::Model(format!("the annotation of operator {operator} is not an object")))?;
        known_names(annotation, &ANNOTATION_NAMES, || {
            format!("the annotation of operator {operator}")
        })?;
        match annotation.get("bookkeeping") {
            None => Ok(None),
            Some(Value::String(s)) if s == "ordinary" => Ok(Some(Self::Plain)),
            Some(Value::String(s)) if s == "A" => Ok(Some(Self::A)),
            Some(Value::String(s)) if s == "B" => Ok(Some(Self::B)),
            Some(other) => Err(GroupError::UnknownBookkeeping {
                operator: operator.to_owned(),
                value: other.to_string(),
            }),
        }
    }
}

#[derive(Debug, Clone)]
pub struct ParticleInfo {
    pub pdg: i64,
    pub antiname: String,
    pub ghost: i64,
    /// The multiplet field of the reverse map (absent without one).
    pub field: Option<String>,
}

#[derive(Debug, Clone)]
pub struct RuleInfo {
    pub role: Role,
    pub loop_order: u64,
    pub operator: String,
    pub bookkeeping: Bookkeeping,
}

/// The scheme's data of a model file.
#[derive(Debug, Clone)]
pub struct Scheme {
    /// sha256 of the model file's bytes.
    pub model_sha256: String,
    pub particles: BTreeMap<String, ParticleInfo>,
    pub rules: BTreeMap<String, RuleInfo>,
    /// Whether the file has `extensions.hepkit_renorm.reverse_map.particles`.
    pub has_reverse_map: bool,
    /// The occurrence labels of the model's rules (`crate::label_probe::label_table`, read from the
    /// `color_structures`); `None` for a model without any label. A labelled model's graphs get the rewrite of
    /// the labels (`crate::label_probe::rewrite_diagram`) before their DOT and id, and the DOT checker's checks
    /// (`crate::label_probe::check_diagram`).
    pub labels: Option<crate::label_probe::LabelTable>,
    /// DIAGNOSTIC ONLY (`feynkit-group-graphs generate --label-rewrite-off`, off by default): a labelled model's
    /// graphs are written WITHOUT the rewrite and without the checker, and every graph's id is stamped
    /// `crate::label_probe::NO_REWRITE_STAMP` (refused by the checker everywhere else).
    pub label_rewrite_off: bool,
}

fn need<'a>(v: &'a Value, key: &str, what: &str) -> Result<&'a Value, GroupError> {
    v.get(key)
        .filter(|x| !x.is_null())
        .ok_or_else(|| GroupError::Model(format!("{what}: no field {key:?}")))
}

fn need_str<'a>(v: &'a Value, key: &str, what: &str) -> Result<&'a str, GroupError> {
    need(v, key, what)?
        .as_str()
        .ok_or_else(|| GroupError::Model(format!("{what}: {key:?} is not a string")))
}

fn need_i64(v: &Value, key: &str, what: &str) -> Result<i64, GroupError> {
    need(v, key, what)?
        .as_i64()
        .ok_or_else(|| GroupError::Model(format!("{what}: {key:?} is not an integer")))
}

/// The conjugation the generator relies on: a particle and its antiparticle
/// carry opposite PDG codes (a self-conjugate particle is its own
/// antiparticle). The generator finds the conjugate of a line by the sign of
/// the code (a process leg of negative code is the outgoing particle,
/// `Scheme::process`); a model whose antiparticle carries another code loses
/// every graph with a fermion or ghost loop SILENTLY. Refused here by name
/// instead.
///
/// # Errors
///
/// [`GroupError::Model`] naming every particle whose antiparticle's code is not the negative of its own
/// (or a self-conjugate particle of negative code).
pub fn check_conjugate_codes(particles: &BTreeMap<String, ParticleInfo>) -> Result<(), GroupError> {
    let mut bad = Vec::new();
    for (name, info) in particles {
        let Some(anti) = particles.get(&info.antiname) else {
            continue;
        };
        if info.antiname == *name {
            if info.pdg < 0 {
                bad.push(format!(
                    "{name} is self-conjugate with the negative code {}",
                    info.pdg
                ));
            }
        } else if anti.pdg != -info.pdg || info.pdg == 0 || anti.antiname != *name {
            bad.push(format!(
                "{name} (code {}) and its antiparticle {} (code {}, antiparticle {}): the codes are not opposite",
                info.pdg, info.antiname, anti.pdg, anti.antiname
            ));
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(GroupError::Model(format!(
            "conjugate particles must carry opposite PDG codes (the generator pairs them by the sign; other codes lose graphs \
             with fermion and ghost loops silently): {} (refused)",
            bad.join("; ")
        )))
    }
}

/// Lower-case hex encoding of a digest slice.
fn hex_lower(digest: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(digest.len() * 2);
    for &b in digest {
        out.push(HEX[(b >> 4) as usize] as char);
        out.push(HEX[(b & 0xf) as usize] as char);
    }
    out
}

/// sha256 in lower-case hex.
pub fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    hex_lower(&digest)
}

impl Scheme {
    /// Reads the scheme's data from the model file's text (module
    /// documentation); refuses what it does not know.
    pub fn from_text(text: &str) -> Result<Self, GroupError> {
        Self::from_text_excluding(text, &BTreeSet::new())
    }

    /// [`Self::from_text`] with the value sets named in `by_value_excluded` left out of the BY-VALUE part of the
    /// over-complete check of its index-model admission only (`index_model::validate::admit_for_run_excluding`);
    /// every other check as in [`Self::from_text`]. Crate-private: its callers are [`Self::from_text`] (the
    /// empty set) and `networks::build::NetModel::from_text_excluding`.
    pub(crate) fn from_text_excluding(text: &str, by_value_excluded: &BTreeSet<String>) -> Result<Self, GroupError> {
        let data: Value =
            serde_json::from_str(text).map_err(|e| GroupError::Model(format!("not JSON: {e}")))?;
        if data.get("schema_version").and_then(Value::as_i64) != Some(2) {
            return Err(GroupError::Model("schema_version is not 2".into()));
        }
        if let Some(blocks) = data.pointer("/extensions/hepkit_renorm").and_then(Value::as_object) {
            known_names(blocks, &BLOCK_NAMES, || "extensions.hepkit_renorm".into())?;
        }
        // a model with an index block is admitted for a run before any graph is generated (the index
        // model's `admit_for_run`, called here); a model without the block keeps today's path
        if data.pointer(crate::index_model::BLOCK_POINTER).is_some() {
            crate::index_model::validate::admit_for_run_excluding(&data, by_value_excluded).map_err(|e| {
                GroupError::Model(format!("index_model refused [{}]: {}", e.name(), e.context))
            })?;
        }
        let reverse = data
            .pointer("/extensions/hepkit_renorm/reverse_map/particles")
            .and_then(Value::as_object);
        let mut particles = BTreeMap::new();
        for p in need(&data, "particles", "model")?
            .as_array()
            .ok_or_else(|| GroupError::Model("particles is not a list".into()))?
        {
            let name = need_str(p, "name", "a particle")?.to_owned();
            let what = format!("particle {name}");
            let field = match reverse {
                Some(map) => Some(
                    map.get(&name)
                        .ok_or_else(|| GroupError::Model(format!("{what}: not in the reverse map")))
                        .and_then(|r| need_str(r, "field", &what))?
                        .to_owned(),
                ),
                None => None,
            };
            particles.insert(
                name.clone(),
                ParticleInfo {
                    pdg: need_i64(p, "pdg_code", &what)?,
                    antiname: need_str(p, "antiname", &what)?.to_owned(),
                    ghost: need_i64(p, "ghost_number", &what)?,
                    field,
                },
            );
        }
        for (name, info) in &particles {
            if !particles.contains_key(&info.antiname) {
                return Err(GroupError::Model(format!(
                    "particle {name}: antiparticle {} is not a particle",
                    info.antiname
                )));
            }
        }
        check_conjugate_codes(&particles)?;
        let annotations = data
            .pointer("/extensions/hepkit_renorm/operators")
            .and_then(Value::as_object)
            .ok_or_else(|| {
                GroupError::Model(
                    "no extensions.hepkit_renorm.operators (the operators' bookkeeping)".into(),
                )
            })?;
        let mut bookkeeping = BTreeMap::new();
        for (op, annotation) in annotations {
            bookkeeping.insert(op.clone(), Bookkeeping::stated(op, annotation)?);
        }
        // the operators' own rule lists, when the file gives them, must agree
        // with the rules' `operator` fields
        let mut listed: BTreeMap<String, String> = BTreeMap::new();
        if let Some(ops) = data.get("operators").and_then(Value::as_array) {
            for op in ops {
                let name = need_str(op, "name", "an operator")?;
                if let Some(rules) = op.get("vertex_rules").and_then(Value::as_array) {
                    for r in rules {
                        let r = r.as_str().ok_or_else(|| {
                            GroupError::Model(format!(
                                "operator {name}: a rule name is not a string"
                            ))
                        })?;
                        if let Some(prev) = listed.insert(r.to_owned(), name.to_owned()) {
                            return Err(GroupError::Model(format!(
                                "rule {r} listed by operators {prev} and {name}"
                            )));
                        }
                    }
                }
            }
        }
        // the first ordinary breaking rule with a stated bookkeeping, and the first one without
        let (mut stated, mut not_stated) = (None, None);
        let mut rules = BTreeMap::new();
        for r in need(&data, "vertex_rules", "model")?
            .as_array()
            .ok_or_else(|| GroupError::Model("vertex_rules is not a list".into()))?
        {
            let name = need_str(r, "name", "a vertex rule")?.to_owned();
            let what = format!("rule {name}");
            let role = Role::parse(&name, need_str(r, "role", &what)?)?;
            let loop_order = need(r, "loop_order", &what)?
                .as_u64()
                .ok_or_else(|| GroupError::Model(format!("{what}: loop_order is not >= 0")))?;
            let operator = need_str(r, "operator", &what)?.to_owned();
            let book = *bookkeeping.get(&operator).ok_or_else(|| {
                GroupError::Model(format!(
                    "{what}: operator {operator} has no annotation in extensions.hepkit_renorm.operators"
                ))
            })?;
            if role == Role::Breaking {
                match book {
                    Some(Bookkeeping::Plain) => _ = stated.get_or_insert_with(|| name.clone()),
                    None => _ = not_stated.get_or_insert_with(|| (name.clone(), operator.clone())),
                    Some(Bookkeeping::A | Bookkeeping::B) => {}
                }
            }
            if let Some(op) = listed.get(&name)
                && op != &operator
            {
                return Err(GroupError::Model(format!(
                    "{what}: operator {operator}, but operator {op} lists it"
                )));
            }
            for p in need(r, "particles", &what)?
                .as_array()
                .ok_or_else(|| GroupError::Model(format!("{what}: particles")))?
            {
                let p = p.as_str().unwrap_or_default();
                if !particles.contains_key(p) {
                    return Err(GroupError::Model(format!("{what}: unknown particle {p:?}")));
                }
            }
            if rules
                .insert(
                    name.clone(),
                    RuleInfo {
                        role,
                        loop_order,
                        operator,
                        bookkeeping: book.unwrap_or(Bookkeeping::Plain),
                    },
                )
                .is_some()
            {
                return Err(GroupError::Model(format!("{what}: two rules of that name")));
            }
        }
        if let (Some(stated), Some((rule, operator))) = (stated, not_stated) {
            return Err(GroupError::BookkeepingNotStated { rule, operator, stated });
        }
        let labels =
            crate::label_probe::label_table(&data).map_err(|e| GroupError::Labels(e.to_string()))?;
        Ok(Self {
            model_sha256: sha256_hex(text.as_bytes()),
            particles,
            rules,
            has_reverse_map: reverse.is_some(),
            labels,
            label_rewrite_off: false,
        })
    }

    /// Checks that FeynKit's reading of the model has the same rules with the
    /// same roles and loop orders as this reader.
    pub fn check_model(&self, model: &Model) -> Result<(), GroupError> {
        let mut seen = BTreeSet::new();
        for rule in model.vertex_rules() {
            let ours = self.rules.get(&rule.name).ok_or_else(|| {
                GroupError::Model(format!(
                    "FeynKit has rule {} the file reader has not",
                    rule.name
                ))
            })?;
            if Role::of(rule.role) != ours.role || u64::from(rule.loop_order) != ours.loop_order {
                return Err(GroupError::Model(format!(
                    "rule {}: FeynKit reads role {:?} loop order {}, the file says {:?} {}",
                    rule.name, rule.role, rule.loop_order, ours.role, ours.loop_order
                )));
            }
            seen.insert(rule.name.clone());
        }
        if seen.len() != self.rules.len() {
            return Err(GroupError::Model(format!(
                "FeynKit has {} rules, the file {}",
                seen.len(),
                self.rules.len()
            )));
        }
        Ok(())
    }

    /// The rules of bookkeeping-A operators: never inserted.
    pub fn bookkeeping_a_rules(&self) -> Vec<String> {
        self.rules
            .iter()
            .filter(|(_, r)| r.bookkeeping == Bookkeeping::A)
            .map(|(n, _)| n.clone())
            .collect()
    }

    fn particle(&self, name: &str) -> Result<&ParticleInfo, GroupError> {
        self.particles
            .get(name)
            .ok_or_else(|| GroupError::UnknownParticle(name.to_owned()))
    }

    /// Every choice of written particles (one per leg) for the fields of a
    /// class, in leg order (the reverse map's particles of each field).
    pub fn component_tuples(&self, fields: &[String]) -> Result<Vec<Vec<String>>, GroupError> {
        if !self.has_reverse_map {
            return Err(GroupError::Model(
                "a group of fields needs extensions.hepkit_renorm.reverse_map.particles".into(),
            ));
        }
        let mut tuples = vec![Vec::new()];
        for field in fields {
            let names: Vec<&String> = self
                .particles
                .iter()
                .filter(|(_, p)| p.field.as_deref() == Some(field.as_str()))
                .map(|(n, _)| n)
                .collect();
            if names.is_empty() {
                return Err(GroupError::UnknownField(field.clone()));
            }
            tuples = tuples
                .into_iter()
                .flat_map(|t: Vec<String>| {
                    names.iter().map(move |n| {
                        let mut next = t.clone();
                        next.push((*n).clone());
                        next
                    })
                })
                .collect();
        }
        Ok(tuples)
    }

    /// The field names of the reverse map.
    pub fn fields(&self) -> BTreeSet<String> {
        self.particles
            .values()
            .filter_map(|p| p.field.clone())
            .collect()
    }

    /// The ghost number of a tuple of particles.
    pub fn ghost_number(&self, tuple: &[String]) -> Result<i64, GroupError> {
        tuple
            .iter()
            .map(|p| self.particle(p).map(|p| p.ghost))
            .sum()
    }

    /// The process of a tuple (a leg of an antiparticle, negative PDG code, is
    /// the outgoing particle), the Wick-sign leg order (external indices in
    /// class leg order) and `position[i]`, the class leg of external index `i`.
    pub fn process(
        &self,
        tuple: &[String],
    ) -> Result<(Process, Vec<usize>, Vec<usize>), GroupError> {
        let mut incoming = Vec::new();
        let mut outgoing = Vec::new();
        for (position, name) in tuple.iter().enumerate() {
            let pdg = self.particle(name)?.pdg;
            if pdg < 0 {
                outgoing.push((position, -pdg));
            } else {
                incoming.push((position, pdg));
            }
        }
        let order: Vec<(usize, i64)> = incoming.iter().chain(outgoing.iter()).copied().collect();
        let mut leg_order: Vec<usize> = (0..order.len()).collect();
        leg_order.sort_by_key(|i| order[*i].0);
        let position = order.iter().map(|(p, _)| *p).collect();
        Ok((
            Process::new(
                incoming.iter().map(|(_, pdg)| *pdg),
                outgoing.iter().map(|(_, pdg)| *pdg),
            ),
            leg_order,
            position,
        ))
    }
}

/// The generation options of the selection rules (module documentation) for
/// `loops` loops at total order `order` and ghost number `ghost`;
/// `one_particle_irreducible` false only for diagnoses.
pub fn options(
    scheme: &Scheme,
    order: usize,
    loops: usize,
    ghost: usize,
    leg_order: Vec<usize>,
    one_particle_irreducible: bool,
) -> GenerationOptions {
    let mut options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .expect("minimum == maximum")
        .allow_self_loops(true);
    if one_particle_irreducible {
        options = options.with_graph_filter(GenerationFilter::LoopOneParticleIrreducible);
    }
    options = options
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((order, order)))
        .with_graph_filter(GenerationFilter::RoleCounts(BTreeMap::from([
            (VertexRole::Breaking, (ghost, Some(ghost))),
            (VertexRole::CtSingular, (0, Some(0))),
        ])));
    let vetoed = scheme.bookkeeping_a_rules();
    if !vetoed.is_empty() {
        options = options.with_graph_filter(GenerationFilter::VertexVeto(
            vetoed.into_iter().map(VertexSelector::Name).collect(),
        ));
    }
    options
        .lorentz_spaces(LorentzSpaces::Split)
        .grassmann_signs(GrassmannSignMode::Wick)
        .grassmann_leg_order(leg_order)
        .projector(Atom::one())
        .numerator_prefactor(Atom::one())
        .threads(1)
}

/// The generation options of a ONE-LEG group (module documentation, "One-leg
/// groups"): [`options`] without FeynKit's `LoopOneParticleIrreducible`
/// filter (it sets Symbolica's bridge limit to 0, which prunes every one-leg
/// topology), with `allow_zero_flow_edges(true)`, and, when
/// `one_particle_irreducible`, the 1PI test on every finished topology
/// through [`GenerationOptions::filter`] ([`is_one_particle_irreducible`]).
/// Roles, loop orders, vetoes, Lorentz spaces, signs: those of [`options`].
pub fn one_leg_options(
    scheme: &Scheme,
    order: usize,
    loops: usize,
    ghost: usize,
    leg_order: Vec<usize>,
    one_particle_irreducible: bool,
) -> GenerationOptions {
    let options =
        options(scheme, order, loops, ghost, leg_order, false).allow_zero_flow_edges(true);
    if !one_particle_irreducible {
        return options;
    }
    options.filter(|graph, completed| {
        // a partial topology may still grow: only a finished one is tested
        completed < graph.nodes().len() || is_one_particle_irreducible(graph)
    })
}

/// FeynKit's own test of `LoopOneParticleIrreducible`
/// (`feynkit-generator` `passes_topology_filters`) on a Symbolica topology
/// with at least one loop: no bridge (Symbolica's `count_bridges` never
/// counts an external leg).
pub fn is_one_particle_irreducible<N, E>(graph: &symbolica::graph::Graph<N, E>) -> bool {
    let mut tree = graph.get_spanning_tree(0);
    tree.chain_decomposition();
    tree.count_bridges() == 0
}

/// The external legs of a group.
#[derive(Debug, Clone)]
pub enum Legs {
    /// Multiplet fields (every component tuple).
    Fields(Vec<String>),
    /// One tuple of written particles.
    Particles(Vec<String>),
    /// ONE component tuple `particles` of the class `fields` (a group of the
    /// two-loop plan): the graphs are named by the class (`<fields joined by
    /// _>-<16 hex>`, as a generation of the whole class names them), and the
    /// tuple must be one of the class's component tuples.
    ClassTuple {
        fields: Vec<String>,
        particles: Vec<String>,
    },
}

#[derive(Debug, Clone)]
pub struct GroupRequest {
    /// The total loop order `l >= 1`.
    pub order: usize,
    pub legs: Legs,
    /// An explicit reason that makes an empty group acceptable (recorded);
    /// `None`: an empty group is refused.
    pub empty_reason: Option<String>,
    /// Only for diagnoses: `false` drops the one-particle-irreducible filter.
    pub one_particle_irreducible: bool,
}

impl GroupRequest {
    pub fn fields(order: usize, fields: &[&str]) -> Self {
        Self {
            order,
            legs: Legs::Fields(fields.iter().map(|s| (*s).to_owned()).collect()),
            empty_reason: None,
            one_particle_irreducible: true,
        }
    }
}

/// One generated graph of a group (its diagram is dropped where the generator builds it: what a caller needs of
/// the diagram itself is computed there, [`for_each_graph_prepared`]).
#[derive(Debug, Clone)]
pub struct GroupGraph {
    pub tuple: Vec<String>,
    pub loops: usize,
    /// `position[i]`: the class leg of external index `i`.
    pub position: Vec<usize>,
    /// `<group>-<16 hex>`.
    pub id: String,
    /// The DOT with `feynkit_name` set to the id.
    pub dot: String,
    pub symmetry_factor: u64,
    /// The Wick sign (`GrassmannSign` of the overall factor), if written.
    pub sign: Option<i64>,
}

/// A [`GroupGraph`] without its DOT: what [`for_each_graph_streamed`] hands to its sink (the DOT went to its
/// `keep` where the graph was built).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphHead {
    pub tuple: Vec<String>,
    pub loops: usize,
    /// `position[i]`: the class leg of external index `i`.
    pub position: Vec<usize>,
    /// `<group>-<16 hex>`.
    pub id: String,
    pub symmetry_factor: u64,
    /// The Wick sign (`GrassmannSign` of the overall factor), if written.
    pub sign: Option<i64>,
}

impl GraphHead {
    /// The graph with its DOT.
    pub fn with_dot(self, dot: String) -> GroupGraph {
        GroupGraph {
            tuple: self.tuple,
            loops: self.loops,
            position: self.position,
            id: self.id,
            dot,
            symmetry_factor: self.symmetry_factor,
            sign: self.sign,
        }
    }
}

/// The graphs of a group.
#[derive(Debug, Clone)]
pub struct Group {
    pub name: String,
    pub order: usize,
    pub ghost: usize,
    pub tuples: Vec<Vec<String>>,
    pub graphs: Vec<GroupGraph>,
    /// Number of graphs per loop count.
    pub per_loops: BTreeMap<usize, usize>,
    /// The rules vetoed as bookkeeping A.
    pub vetoed_rules: Vec<String>,
    /// The caller's reason when the group is empty.
    pub empty_reason: Option<String>,
}

/// The DOT in canonical form for the id: every `num_interface` list sorted
/// (the generator writes these lists in the order in which the process first
/// met their indices, so it changes with what the process did before; the DOT
/// handed on keeps FeynKit's own order).
pub fn canonical_dot(text: &str) -> String {
    const KEY: &str = "num_interface=\"";
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find(KEY) {
        out.push_str(&rest[..at + KEY.len()]);
        rest = &rest[at + KEY.len()..];
        let (value, used) = dot::read_quoted_body(rest);
        rest = &rest[used..];
        let sorted = match serde_json::from_str::<Vec<String>>(&value) {
            Ok(mut list) => {
                list.sort();
                serde_json::to_string(&list).expect("strings")
            }
            Err(_) => value,
        };
        out.push_str(&dot::escape(&sorted));
        out.push('"');
    }
    out.push_str(rest);
    out
}

/// The Wick sign written in an overall factor (`GrassmannSign(+-1)`).
pub fn grassmann_sign(overall_factor: &str) -> Option<i64> {
    let at = overall_factor.find("GrassmannSign(")? + "GrassmannSign(".len();
    let end = overall_factor[at..].find(')')?;
    overall_factor[at..at + end].trim().parse().ok()
}

/// Read `GrassmannSign(+-1)` directly from an overall-factor `Atom`, avoiding
/// string formatting on the hot streaming path.
fn grassmann_sign_atom(overall_factor: &Atom) -> Option<i64> {
    let mut found = None;
    overall_factor.as_view().visitor(&mut |node| {
        if let AtomView::Fun(fun) = node
            && fun.get_symbol().get_stripped_name() == "GrassmannSign"
            && fun.get_nargs() == 1
        {
            if let Some(arg) = fun.iter().next()
                && let Ok(val) = i64::try_from(arg)
            {
                found = Some(val);
                return false;
            }
        }
        found.is_none()
    });
    found
}

/// The graphs of a group (module documentation), all held in memory.
pub fn generate_group(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
) -> Result<Group, GroupError> {
    let mut graphs = Vec::new();
    let mut group = for_each_graph(model, scheme, request, &mut |g| {
        graphs.push(g);
        Ok(())
    })?;
    group.graphs = graphs;
    Ok(group)
}

/// [`generate_group`] handing every graph to `sink` as soon as its component
/// tuple and loop count are generated (the returned [`Group`] has no
/// `graphs`; its counts are complete), on one generator thread
/// ([`for_each_graph_streamed`] with `threads` 1, each DOT held for `sink`
/// until its tuple and loop count are complete).
pub fn for_each_graph(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
    sink: &mut dyn FnMut(GroupGraph) -> Result<(), GroupError>,
) -> Result<Group, GroupError> {
    for_each_graph_cut(model, scheme, request, VertexCut::Uncut, sink)
}

/// [`for_each_graph`] under a vertex cut: only the loop counts of the cut are generated (the others are absent from
/// `per_loops`: outside the run, not zero), and every graph is checked against the cut before `sink` gets it.
pub fn for_each_graph_cut(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
    cut: VertexCut,
    sink: &mut dyn FnMut(GroupGraph) -> Result<(), GroupError>,
) -> Result<Group, GroupError> {
    for_each_graph_streamed_cut(
        model,
        scheme,
        request,
        cut,
        1,
        |_: &FeynmanDiagram, _: &str, dot: String| Ok(dot),
        &mut |head, dot| sink(head.with_dot(dot)),
    )
}

/// What [`for_each_graph_prepared`] computes from every diagram besides its graph, where the generator builds it
/// (in the generator's worker threads when there are several): `prepare(diagram, dot)`, the diagram after the
/// rewrite of the occurrence labels and its DOT as the graph hands it on (`feynkit_name` the graph's id). A
/// refusal stops the generation and is the group's refusal.
pub type Prepare<T> = Arc<dyn Fn(&FeynmanDiagram, &str) -> Result<T, GroupError> + Send + Sync>;

/// [`for_each_graph`] on `threads` generator threads (`0` is taken as 1), with `prepare` run on every diagram
/// where it is built and its value handed to `sink` with the graph.
///
/// [`for_each_graph_streamed`] with every DOT held for `sink`: what is kept per graph until its tuple and loop
/// count are complete is its id, DOT and prepared value; the graphs then reach `sink` in the generator's order.
/// The ids, DOTs, order and counts are those of the generation in memory, byte for byte, for every thread count.
/// A caller that does not need the DOTs in order should write them in [`for_each_graph_streamed`]'s `keep`
/// instead: nothing of the DOTs is held there.
///
/// # Errors
///
/// Those of [`for_each_graph_streamed`] and a refusal of `prepare`.
pub fn for_each_graph_prepared<T: Send + 'static>(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
    threads: usize,
    prepare: Prepare<T>,
    sink: &mut dyn FnMut(GroupGraph, T) -> Result<(), GroupError>,
) -> Result<Group, GroupError> {
    for_each_graph_streamed(
        model,
        scheme,
        request,
        threads,
        move |diagram: &FeynmanDiagram, _: &str, dot: String| {
            let prepared = prepare(diagram, dot.as_str())?;
            Ok((dot, prepared))
        },
        &mut |head, (dot, prepared)| sink(head.with_dot(dot), prepared),
    )
}

/// The caller's `keep` of [`for_each_graph_streamed`], shared by the streams of all tuples and loop counts.
type Keep<T> = Arc<dyn Fn(&FeynmanDiagram, &str, String) -> Result<T, GroupError> + Send + Sync>;

/// [`for_each_graph`] on `threads` generator threads (`0` is taken as 1), holding NO DOT: `keep(diagram, id, dot)`
/// runs on every graph where the generator builds it and is handed the graph's DOT (`feynkit_name` = `id`, the
/// diagram after the rewrite of the occurrence labels). What `keep` returns is all that is held of the graph
/// besides its [`GraphHead`]; the DOT is dropped with `keep`'s share of it. A caller that writes each DOT in
/// `keep` (`feynkit-group-graphs generate`, the forest's DOT directories) holds one DOT per worker at a time,
/// whatever the size of the group.
///
/// STREAMED: the generator hands every diagram to a sink (`GenerationOptions::diagram_sink`) as soon as its
/// numerator is built, with the index and the name the generation in memory gives it
/// (`GenerationOptions::stream_canonical_names`: the diagrams sorted by `FeynmanDiagram::canonical_key`, ties in
/// construction order, the `k`-th named `<prefix><k>`, zero-padded). There the diagram is checked (loop count),
/// rewritten (occurrence labels), written as DOT, given its id (sha256 of the DOT in canonical form, which holds
/// that name, and of the model file), checked against the ids of the group so far (two graphs with one id are
/// refused, [`GroupError::DuplicateDot`], and `keep` never sees the second), checked (the DOT checker), handed to
/// `keep` and DROPPED. With `threads > 1` this runs in the generator's worker threads, concurrently and in no
/// particular order; with one thread, on the calling thread in the generator's order. Once a tuple and loop count
/// are complete, the streamed count, the indices `0..n` and the names are checked and the heads reach `sink` on
/// the calling thread, in the generator's order. The ids, DOTs, order and counts are those of the generation in
/// memory, byte for byte, for every thread count.
///
/// `keep` may have run on graphs of a generation that is refused afterwards (by `keep` itself on another graph,
/// by the checks or by `sink`): a caller that writes files there removes them on a refusal.
///
/// # Errors
///
/// Those of [`for_each_graph`], a refusal of `keep` or `sink`, and streamed diagrams that are not the generator's
/// indices `0..n` named by their index.
pub fn for_each_graph_streamed<T, K>(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
    threads: usize,
    keep: K,
    sink: &mut dyn FnMut(GraphHead, T) -> Result<(), GroupError>,
) -> Result<Group, GroupError>
where
    T: Send + 'static,
    K: Fn(&FeynmanDiagram, &str, String) -> Result<T, GroupError> + Send + Sync + 'static,
{
    for_each_graph_streamed_cut(model, scheme, request, VertexCut::Uncut, threads, keep, sink)
}

/// [`for_each_graph_streamed`] under a vertex cut, as [`for_each_graph_cut`]: every graph is checked against the cut
/// where it is built, before `keep` gets its DOT.
///
/// # Errors
///
/// Those of [`for_each_graph_streamed`]; a graph outside the cut, or a cut that the order does not admit.
pub fn for_each_graph_streamed_cut<T, K>(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
    cut: VertexCut,
    threads: usize,
    keep: K,
    sink: &mut dyn FnMut(GraphHead, T) -> Result<(), GroupError>,
) -> Result<Group, GroupError>
where
    T: Send + 'static,
    K: Fn(&FeynmanDiagram, &str, String) -> Result<T, GroupError> + Send + Sync + 'static,
{
    if request.order > 0 {
        cut.check_order(request.order).map_err(GroupError::VertexCut)?;
    }
    let (name, tuples, ghost) = group_tuples(scheme, request)?;
    // the workers borrow nothing, and only a cut reads the scheme there
    let checked = cut.is_cut().then(|| Arc::new(scheme.clone()));
    let threads = threads.max(1);
    let keep: Keep<T> = Arc::new(keep);
    // occurrence labels (`crate::label_probe`): rewritten to `lab(<id>, <DOT vertex id>)` BEFORE the DOT and its
    // id; a model without labels is untouched
    let rewrite = scheme.labels.as_ref().filter(|_| !scheme.label_rewrite_off);
    let mut total = 0usize;
    let mut per_loops = BTreeMap::new();
    // the ids of the group so far (every tuple and loop count), checked where each graph is built
    let ids: Arc<Mutex<BTreeSet<String>>> = Arc::default();
    for loops in cut.loops(request.order) {
        per_loops.insert(loops, 0);
        for tuple in &tuples {
            let (process, leg_order, position) = scheme.process(tuple)?;
            // one leg: the one-leg route (module documentation); else unchanged
            let select = if tuple.len() == 1 {
                one_leg_options
            } else {
                options
            };
            let generator_error = |message: String| GroupError::Generator {
                group: name.clone(),
                tuple: tuple.clone(),
                loops,
                message,
            };
            let stream = Arc::new(Stream {
                rewrite: rewrite.cloned(),
                stamped: scheme.labels.is_some() && scheme.label_rewrite_off,
                model_sha256: scheme.model_sha256.clone(),
                group: name.clone(),
                tuple: tuple.clone(),
                loops,
                cut,
                scheme: checked.clone(),
                order: request.order,
                ghost,
                keep: Arc::clone(&keep),
                ids: Arc::clone(&ids),
                named: Mutex::new(Vec::new()),
                refusal: Mutex::new(None),
            });
            let worker = Arc::clone(&stream);
            let opts = select(
                scheme,
                request.order,
                loops,
                ghost,
                leg_order,
                request.one_particle_irreducible,
            )
            .threads(threads)
            .stream_canonical_names(true)
            .diagram_sink(move |index, diagram| worker.take(index, diagram));
            let result = process.generate_diagrams(model.clone(), &opts);
            // the sink's share of the stream goes with the options
            drop(opts);
            // a refusal of the sink is the group's own (the generator only carries its text)
            if let Some(refusal) = locked(&stream.refusal).take() {
                return Err(refusal);
            }
            let result = result.map_err(|e| generator_error(e.to_string()))?;
            if !result.report.completed {
                return Err(GroupError::Incomplete {
                    group: name.clone(),
                    tuple: tuple.clone(),
                    loops,
                });
            }
            let mut named = std::mem::take(&mut *locked(&stream.named));
            if named.len() != result.report.retained_count {
                return Err(generator_error(format!(
                    "{} diagrams streamed, the generator counts {}",
                    named.len(),
                    result.report.retained_count
                )));
            }
            // the generator's order: its indices 0..n, the k-th named <prefix><k> zero-padded to the digits of n-1
            named.sort_unstable_by_key(|g| g.index);
            let width = named.len().saturating_sub(1).to_string().len();
            for (at, g) in named.iter().enumerate() {
                if g.index != at || !g.name.ends_with(format!("{at:0width$}").as_str()) {
                    return Err(generator_error(format!(
                        "streamed diagram {} is named {:?}, not the {at}-th of {} diagrams",
                        g.index,
                        g.name,
                        named.len()
                    )));
                }
            }
            // the ids were checked where the graphs were built (no two in the group)
            for g in named {
                *per_loops.get_mut(&loops).expect("inserted") += 1;
                total += 1;
                sink(
                    GraphHead {
                        tuple: tuple.clone(),
                        loops,
                        position: position.clone(),
                        id: g.id,
                        symmetry_factor: g.symmetry_factor,
                        sign: g.sign,
                    },
                    g.kept,
                )?;
            }
        }
    }
    if total == 0 && request.empty_reason.is_none() {
        return Err(GroupError::NoGraphs {
            group: name,
            order: request.order,
            per_loops,
        });
    }
    Ok(Group {
        name,
        order: request.order,
        ghost,
        tuples,
        graphs: Vec::new(),
        per_loops,
        vetoed_rules: scheme.bookkeeping_a_rules(),
        empty_reason: request.empty_reason.clone(),
    })
}

/// The name of a group (its fields or particles joined by `_`), its component tuples and its ghost number, checked
/// (module documentation): what [`for_each_graph_streamed`] and [`count_group_diagrams`] generate or count.
fn group_tuples(
    scheme: &Scheme,
    request: &GroupRequest,
) -> Result<(String, Vec<Vec<String>>, usize), GroupError> {
    if request.order == 0 {
        return Err(GroupError::Order(0));
    }
    let (name, tuples) = match &request.legs {
        Legs::Fields(fields) => (fields.join("_"), scheme.component_tuples(fields)?),
        Legs::Particles(particles) => {
            for p in particles {
                scheme.particle(p)?;
            }
            (particles.join("_"), vec![particles.clone()])
        }
        Legs::ClassTuple { fields, particles } => {
            let tuples = scheme.component_tuples(fields)?;
            if !tuples.contains(particles) {
                return Err(GroupError::Model(format!(
                    "the tuple {particles:?} is not a component tuple of the class {fields:?}"
                )));
            }
            (fields.join("_"), vec![particles.clone()])
        }
    };
    let ghosts: BTreeSet<i64> = tuples
        .iter()
        .map(|t| scheme.ghost_number(t))
        .collect::<Result<_, _>>()?;
    if ghosts.len() > 1 {
        return Err(GroupError::MixedGhostNumber {
            group: name,
            ghosts: ghosts.into_iter().collect(),
        });
    }
    let ghost = ghosts.into_iter().next().unwrap_or(0);
    if !(0..=1).contains(&ghost) {
        return Err(GroupError::GhostNumber { group: name, ghost });
    }
    Ok((name, tuples, ghost as usize))
}

/// The number of graphs of a group per loop count (`1..=order`, zeros included): the counts of
/// [`for_each_graph`]'s `Group::per_loops`, from the generator's count of the diagrams it would build
/// (`Process::count_diagrams`: topologies, the topology filter and the interaction assignments with their filters,
/// no numerator, no DOT), on the same options per tuple and loop count (the one-leg route and its 1PI test
/// included: both are generator options, there is no filter after the generation). A group without a graph is
/// refused as [`for_each_graph`] refuses it, unless the request names the reason.
///
/// What only the generation sees is not checked here: a diagram of the wrong loop count, two graphs with one id,
/// a refusal of the occurrence labels. The generation of the counted graphs still refuses them.
///
/// # Errors
///
/// Those of the request ([`for_each_graph`]), a refusal of the generator's count, [`GroupError::NoGraphs`].
pub fn count_group_diagrams(
    model: &Arc<Model>,
    scheme: &Scheme,
    request: &GroupRequest,
) -> Result<BTreeMap<usize, usize>, GroupError> {
    let (name, tuples, ghost) = group_tuples(scheme, request)?;
    let mut per_loops = BTreeMap::new();
    for loops in 1..=request.order {
        let mut count = 0usize;
        for tuple in &tuples {
            let (process, leg_order, _) = scheme.process(tuple)?;
            let select = if tuple.len() == 1 {
                one_leg_options
            } else {
                options
            };
            let opts = select(
                scheme,
                request.order,
                loops,
                ghost,
                leg_order,
                request.one_particle_irreducible,
            );
            count += process.count_diagrams(model.clone(), &opts).map_err(|e| {
                GroupError::Generator {
                    group: name.clone(),
                    tuple: tuple.clone(),
                    loops,
                    message: e.to_string(),
                }
            })?;
        }
        per_loops.insert(loops, count);
    }
    if per_loops.values().sum::<usize>() == 0 && request.empty_reason.is_none() {
        return Err(GroupError::NoGraphs {
            group: name,
            order: request.order,
            per_loops,
        });
    }
    Ok(per_loops)
}

/// A mutex's data, also after a panic of another holder (the panic itself reaches the caller).
fn locked<X>(m: &Mutex<X>) -> MutexGuard<'_, X> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// What the generator's workers need to turn a streamed diagram into a named graph (owned: the generator's sink
/// borrows nothing), and what they leave.
struct Stream<T> {
    /// The label table when the labels are rewritten (`None`: no label, or the rewrite switched off).
    rewrite: Option<crate::label_probe::LabelTable>,
    /// The ids carry `crate::label_probe::NO_REWRITE_STAMP` (a labelled model, the rewrite switched off).
    stamped: bool,
    /// [`Scheme::model_sha256`], hashed into every id.
    model_sha256: String,
    group: String,
    tuple: Vec<String>,
    loops: usize,
    /// The vertex cut, with the scheme if there is one to check: every DOT is checked before `keep` gets it.
    cut: VertexCut,
    scheme: Option<Arc<Scheme>>,
    order: usize,
    ghost: usize,
    /// The caller's `keep` ([`for_each_graph_streamed`]): it is handed each DOT.
    keep: Keep<T>,
    /// The ids of the group so far, shared by the streams of all its tuples and loop counts.
    ids: Arc<Mutex<BTreeSet<String>>>,
    named: Mutex<Vec<Named<T>>>,
    /// The first refusal (the generator stops at the sink's error and keeps only its text).
    refusal: Mutex<Option<GroupError>>,
}

/// A streamed diagram reduced to its graph (its DOT went to `keep`).
struct Named<T> {
    /// The generator's index (the diagram's place in the generation in memory).
    index: usize,
    /// The generator's name of the diagram (`<prefix><index>`, zero-padded).
    name: String,
    id: String,
    symmetry_factor: u64,
    sign: Option<i64>,
    /// What `keep` returned.
    kept: T,
}

impl<T> Stream<T> {
    /// The generator's sink: the diagram becomes a named graph and is dropped; a refusal is kept and stops the
    /// generation.
    fn take(&self, index: usize, diagram: FeynmanDiagram) -> Result<(), String> {
        match self.named_graph(index, diagram) {
            Ok(g) => {
                locked(&self.named).push(g);
                Ok(())
            }
            Err(e) => {
                let text = e.to_string();
                let mut refusal = locked(&self.refusal);
                if refusal.is_none() {
                    *refusal = Some(e);
                }
                Err(text)
            }
        }
    }

    fn generator_error(&self, message: String) -> GroupError {
        GroupError::Generator {
            group: self.group.clone(),
            tuple: self.tuple.clone(),
            loops: self.loops,
            message,
        }
    }

    /// The graph of a streamed diagram, as the generation in memory made it.
    fn named_graph(&self, index: usize, diagram: FeynmanDiagram) -> Result<Named<T>, GroupError> {
        if diagram.loop_count() != self.loops {
            return Err(GroupError::LoopCount {
                group: self.group.clone(),
                loops: self.loops,
                got: diagram.loop_count(),
            });
        }
        let generated = diagram.name().to_owned();
        let group = &self.group;
        let rewrite = self.rewrite.as_ref();
        let diagram = match rewrite {
            Some(table) => crate::label_probe::rewrite_diagram(diagram, table)
                .map_err(|e| GroupError::Labels(e.to_string()))?,
            None => diagram,
        };
        let mut hasher = Sha256::new();
        let mut dot_spans = diagram
            .to_dot_with_canonical_chunks(|chunk| hasher.update(chunk))
            .map_err(|e| self.generator_error(format!("to_dot: {e}")))?;
        hasher.update(b"\0");
        hasher.update(self.model_sha256.as_bytes());
        let digest = hex_lower(&hasher.finalize());
        let id = if self.stamped {
            format!(
                "{}-{group}-{}",
                crate::label_probe::NO_REWRITE_STAMP,
                &digest[..16]
            )
        } else {
            format!("{group}-{}", &digest[..16])
        };
        // two graphs with one id: refused before the second reaches `keep` (which may write `<id>.dot`)
        if !locked(&self.ids).insert(id.clone()) {
            return Err(GroupError::DuplicateDot {
                group: group.clone(),
                id,
            });
        }
        dot_spans
            .dot
            .replace_range(dot_spans.name_start..dot_spans.name_end, &dot::escape(&id));
        let dot = dot_spans.dot;
        // the DOT checker's refusals on the diagram in memory (`check_diagram`: the checks of `check_dot`
        // without reading the DOT back; `id` is the name the DOT carries), reusing the uncooked graph numerator
        if let Some(table) = rewrite {
            crate::label_probe::check_diagram_with_graph_numerator(
                &diagram,
                &id,
                Some(table),
                false,
                Some(&dot_spans.graph_numerator),
            )
            .map_err(|e| GroupError::Labels(e.to_string()))?;
        }
        if let Some(scheme) = &self.scheme {
            self.cut.check_dot(&id, &dot, scheme, self.order, self.ghost as i64).map_err(GroupError::VertexCut)?;
        }
        let symmetry_factor = diagram.symmetry_factor();
        let sign = grassmann_sign_atom(diagram.overall_factor());
        // the DOT is handed over: nothing of it is held here
        let kept = (self.keep)(&diagram, id.as_str(), dot)?;
        Ok(Named {
            index,
            name: generated,
            id,
            symmetry_factor,
            sign,
            kept,
        })
    }
}

/// A minimal reader of FeynKit's DOT output (one `digraph` with `graph`, node
/// and edge statements and attribute lists).
pub mod dot {
    use super::GroupError;
    use std::collections::BTreeMap;

    /// A parsed DOT graph.
    #[derive(Debug, Clone, Default)]
    pub struct DotGraph {
        pub graph: BTreeMap<String, String>,
        /// (node name, attributes) in file order.
        pub nodes: Vec<(String, BTreeMap<String, String>)>,
        /// (source, target, attributes) in file order.
        pub edges: Vec<(String, String, BTreeMap<String, String>)>,
    }

    /// Reads the body of a quoted string (after the opening quote): the
    /// unescaped value and the number of bytes consumed INCLUDING the closing
    /// quote.
    pub fn read_quoted_body(s: &str) -> (String, usize) {
        let mut out = String::new();
        let mut chars = s.char_indices();
        while let Some((i, c)) = chars.next() {
            match c {
                '\\' => {
                    if let Some((_, n)) = chars.next() {
                        out.push(n);
                    }
                }
                '"' => return (out, i + 1),
                c => out.push(c),
            }
        }
        (out, s.len())
    }

    /// Escapes a value for a quoted DOT string.
    pub fn escape(s: &str) -> String {
        s.replace('\\', "\\\\").replace('"', "\\\"")
    }

    #[derive(Debug, PartialEq)]
    enum Tok {
        Id(String),
        Str(String),
        Arrow,
        Open,
        Close,
        LBrace,
        RBrace,
        Eq,
        Comma,
        Semi,
    }

    fn tokens(text: &str) -> Result<Vec<Tok>, GroupError> {
        let mut out = Vec::new();
        let b = text.as_bytes();
        let mut i = 0;
        while i < b.len() {
            let c = b[i] as char;
            match c {
                _ if b[i].is_ascii_whitespace() => i += 1,
                '[' => {
                    out.push(Tok::Open);
                    i += 1
                }
                ']' => {
                    out.push(Tok::Close);
                    i += 1
                }
                '{' => {
                    out.push(Tok::LBrace);
                    i += 1
                }
                '}' => {
                    out.push(Tok::RBrace);
                    i += 1
                }
                '=' => {
                    out.push(Tok::Eq);
                    i += 1
                }
                ',' => {
                    out.push(Tok::Comma);
                    i += 1
                }
                ';' => {
                    out.push(Tok::Semi);
                    i += 1
                }
                '-' if b.get(i + 1) == Some(&b'>') => {
                    out.push(Tok::Arrow);
                    i += 2
                }
                '"' => {
                    let (v, used) = read_quoted_body(&text[i + 1..]);
                    out.push(Tok::Str(v));
                    i += 1 + used;
                }
                _ => {
                    let start = i;
                    while i < b.len() {
                        let c = b[i] as char;
                        if b[i].is_ascii_whitespace() || "[]{}=,;\"".contains(c) {
                            break;
                        }
                        if c == '-' && b.get(i + 1) == Some(&b'>') {
                            break;
                        }
                        i += 1;
                    }
                    if i == start {
                        return Err(GroupError::Dot(format!("unexpected byte at {i}")));
                    }
                    out.push(Tok::Id(text[start..i].to_owned()));
                }
            }
        }
        Ok(out)
    }

    fn word(t: &Tok) -> Option<String> {
        match t {
            Tok::Id(s) | Tok::Str(s) => Some(s.clone()),
            _ => None,
        }
    }

    /// Parses one DOT text.
    pub fn parse(text: &str) -> Result<DotGraph, GroupError> {
        let toks = tokens(text)?;
        let mut g = DotGraph::default();
        let mut i = 0;
        // header: digraph <name>? {
        while i < toks.len() && toks[i] != Tok::LBrace {
            i += 1;
        }
        if i == toks.len() {
            return Err(GroupError::Dot("no '{'".into()));
        }
        i += 1;
        let attrs = |i: &mut usize| -> Result<BTreeMap<String, String>, GroupError> {
            let mut out = BTreeMap::new();
            if toks.get(*i) != Some(&Tok::Open) {
                return Ok(out);
            }
            *i += 1;
            loop {
                match toks.get(*i) {
                    Some(Tok::Close) => {
                        *i += 1;
                        return Ok(out);
                    }
                    Some(Tok::Comma) | Some(Tok::Semi) => *i += 1,
                    Some(t) => {
                        let k = word(t).ok_or_else(|| GroupError::Dot("attribute name".into()))?;
                        if toks.get(*i + 1) != Some(&Tok::Eq) {
                            return Err(GroupError::Dot(format!("attribute {k} without '='")));
                        }
                        let v = toks.get(*i + 2).and_then(word).ok_or_else(|| {
                            GroupError::Dot(format!("attribute {k} without value"))
                        })?;
                        out.insert(k, v);
                        *i += 3;
                    }
                    None => return Err(GroupError::Dot("unterminated attribute list".into())),
                }
            }
        };
        while i < toks.len() {
            match &toks[i] {
                Tok::RBrace => break,
                Tok::Semi => i += 1,
                t => {
                    let a = word(t)
                        .ok_or_else(|| GroupError::Dot(format!("statement at token {i}")))?;
                    i += 1;
                    if toks.get(i) == Some(&Tok::Arrow) {
                        let b = toks
                            .get(i + 1)
                            .and_then(word)
                            .ok_or_else(|| GroupError::Dot("edge without target".into()))?;
                        i += 2;
                        let at = attrs(&mut i)?;
                        g.edges.push((a, b, at));
                    } else {
                        let at = attrs(&mut i)?;
                        if a == "graph" {
                            g.graph.extend(at);
                        } else if a == "node" || a == "edge" {
                            // defaults: not used by FeynKit's writer
                        } else {
                            g.nodes.push((a, at));
                        }
                    }
                }
            }
        }
        Ok(g)
    }

    /// The DOT text with the graph's `feynkit_name` (the first occurrence,
    /// in the `graph` statement) set to `name`.
    pub fn set_graph_name(text: &str, name: &str) -> Result<String, GroupError> {
        const KEY: &str = "feynkit_name=\"";
        let at = text
            .find(KEY)
            .ok_or_else(|| GroupError::Dot("a DOT without feynkit_name".into()))?;
        let (_, used) = read_quoted_body(&text[at + KEY.len()..]);
        Ok(format!(
            "{}{}{}\"{}",
            &text[..at],
            KEY,
            escape(name),
            &text[at + KEY.len() + used..]
        ))
    }
}

/// The map of rule names old -> new of a rule mapping file (`rules[].rule` ->
/// `rules[].new_rule`, the output of `feynkit-rules-min`), checked against the
/// two models: its `old_sha256` / `new_sha256` are theirs, every rule keeps
/// its role, loop order and operator, no old rule twice, every old rule
/// covered. Returns the map and the number of rules whose name changes.
pub fn rule_mapping(
    mapping: &Value,
    old: &Scheme,
    new: &Scheme,
) -> Result<(BTreeMap<String, String>, usize), GroupError> {
    let fail = |text: String| GroupError::Mapping(text);
    if mapping["old_sha256"].as_str() != Some(old.model_sha256.as_str()) {
        return Err(fail(format!(
            "mapping old_sha256 {} is not the old model's {}",
            mapping["old_sha256"], old.model_sha256
        )));
    }
    if mapping["new_sha256"].as_str() != Some(new.model_sha256.as_str()) {
        return Err(fail(format!(
            "mapping new_sha256 {} is not the new model's {}",
            mapping["new_sha256"], new.model_sha256
        )));
    }
    let mut rename_map = BTreeMap::new();
    let mut renamed = 0usize;
    for r in mapping["rules"]
        .as_array()
        .ok_or_else(|| fail("mapping: no rules".into()))?
    {
        let (o, n) = (
            r["rule"]
                .as_str()
                .ok_or_else(|| fail("mapping: a rule without name".into()))?,
            r["new_rule"]
                .as_str()
                .ok_or_else(|| fail("mapping: a rule without new_rule".into()))?,
        );
        let (ro, rn) = (
            old.rules
                .get(o)
                .ok_or_else(|| fail(format!("mapping: {o} not in the old model")))?,
            new.rules
                .get(n)
                .ok_or_else(|| fail(format!("mapping: {n} not in the new model")))?,
        );
        if ro.role != rn.role || ro.loop_order != rn.loop_order || ro.operator != rn.operator {
            return Err(fail(format!(
                "mapping {o} -> {n}: role, loop order or operator differ"
            )));
        }
        renamed += usize::from(o != n);
        if rename_map.insert(o.to_owned(), n.to_owned()).is_some() {
            return Err(fail(format!("mapping: {o} twice")));
        }
    }
    if rename_map.len() != old.rules.len() {
        return Err(fail(format!(
            "mapping covers {} of the old model's {} rules",
            rename_map.len(),
            old.rules.len()
        )));
    }
    Ok((rename_map, renamed))
}

/// The content of one graph, read from its DOT.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Content {
    /// Canonical key without vertex slots.
    pub key: String,
    /// Canonical key with the vertex slot of every half-edge.
    pub slot_key: String,
    pub symmetry_factor: u64,
    pub sign: Option<i64>,
    pub loops: usize,
}

struct Line {
    a: usize,
    b: usize,
    particle: String,
    directed: bool,
    slot_a: String,
    slot_b: String,
}

/// The content of a parsed DOT graph: vertex rules (through `rename`, the map
/// of rule names to the model of `scheme`) with their roles, lines by particle
/// (an antiparticle along `a -> b` read as the particle along `b -> a`; a
/// self-conjugate line undirected), external legs by index, state and
/// particle; canonical under the relabelling of vertices.
pub fn content_key(
    g: &dot::DotGraph,
    scheme: &Scheme,
    rename: &dyn Fn(&str) -> Result<String, GroupError>,
) -> Result<Content, GroupError> {
    let mut vertex = BTreeMap::new();
    let mut labels = Vec::new();
    for (name, at) in &g.nodes {
        if let Some(rule) = at.get("interaction") {
            let rule = rename(rule)?;
            let info = scheme
                .rules
                .get(&rule)
                .ok_or_else(|| GroupError::Dot(format!("rule {rule} not in the model")))?;
            vertex.insert(name.clone(), labels.len());
            labels.push(format!("{}/{}", rule, info.role.as_str()));
        }
    }
    let n = labels.len();
    let mut externals: Vec<(String, usize, String)> = Vec::new(); // (leg text, vertex, slot)
    let mut lines = Vec::new();
    for (a, b, at) in &g.edges {
        let particle = at
            .get("particle")
            .ok_or_else(|| GroupError::Dot("an edge without particle".into()))?
            .clone();
        let get = |k: &str| at.get(k).cloned().unwrap_or_default();
        let external = at.get("external").filter(|s| s.as_str() != "null");
        if let Some(ext) = external {
            let leg: serde_json::Value = serde_json::from_str(ext)
                .map_err(|e| GroupError::Dot(format!("external {ext}: {e}")))?;
            let text = format!(
                "{}:{}:{}",
                leg["index"],
                leg["state"].as_str().unwrap_or_default(),
                particle
            );
            let (v, slot) = match (vertex.get(a), vertex.get(b)) {
                (Some(v), None) => (*v, get("source_slot")),
                (None, Some(v)) => (*v, get("target_slot")),
                _ => {
                    return Err(GroupError::Dot(
                        "an external edge without one vertex".into(),
                    ));
                }
            };
            externals.push((text, v, slot));
            continue;
        }
        let (Some(&va), Some(&vb)) = (vertex.get(a), vertex.get(b)) else {
            return Err(GroupError::Dot(format!(
                "internal edge {a} -> {b} between unknown vertices"
            )));
        };
        let info = scheme.particle(&particle)?;
        let (sa, sb) = (get("source_slot"), get("target_slot"));
        let line = if info.antiname == particle {
            Line {
                a: va,
                b: vb,
                particle,
                directed: false,
                slot_a: sa,
                slot_b: sb,
            }
        } else if info.pdg < 0 {
            Line {
                a: vb,
                b: va,
                particle: info.antiname.clone(),
                directed: true,
                slot_a: sb,
                slot_b: sa,
            }
        } else {
            Line {
                a: va,
                b: vb,
                particle,
                directed: true,
                slot_a: sa,
                slot_b: sb,
            }
        };
        lines.push(line);
    }
    let loops = (lines.len() + 1).saturating_sub(n);
    let symmetry_factor = g
        .graph
        .get("symmetry_factor")
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| GroupError::Dot("no symmetry_factor".into()))?;
    let sign = g
        .graph
        .get("overall_factor")
        .and_then(|s| grassmann_sign(s));
    let key = canonical(&labels, &externals, &lines, false)?;
    let slot_key = canonical(&labels, &externals, &lines, true)?;
    Ok(Content {
        key,
        slot_key,
        symmetry_factor,
        sign,
        loops,
    })
}

/// The content of one generated graph as `feynkit-group-graphs generate` lists it: the sha256 of the two
/// canonical keys of [`content_key`] (names as the model writes them) and the rules of its vertices, sorted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphContent {
    /// sha256 of [`Content::key`].
    pub content_sha256: String,
    /// sha256 of [`Content::slot_key`].
    pub slot_content_sha256: String,
    /// The `interaction` of every vertex, sorted.
    pub vertex_rules: Vec<String>,
}

/// [`GraphContent`] read from the DOT text (one parse): [`content_key`] with the rule names unchanged, and the
/// `interaction` of every node, sorted.
///
/// # Errors
///
/// The DOT does not parse, or [`content_key`] refuses it.
pub fn graph_content_of_dot(text: &str, scheme: &Scheme) -> Result<GraphContent, GroupError> {
    let g = dot::parse(text)?;
    let c = content_key(&g, scheme, &|r: &str| Ok(r.to_owned()))?;
    let mut vertex_rules: Vec<String> = g
        .nodes
        .iter()
        .filter_map(|(_, a)| a.get("interaction").cloned())
        .collect();
    vertex_rules.sort();
    Ok(GraphContent {
        content_sha256: sha256_hex(c.key.as_bytes()),
        slot_content_sha256: sha256_hex(c.slot_key.as_bytes()),
        vertex_rules,
    })
}

/// [`GraphContent`] of a generated graph read from its diagram, without parsing `dot` (the diagram's DOT,
/// `FeynmanDiagram::to_dot`, under any graph name): the same vertices, edges, names and slots in the same order
/// as [`graph_content_of_dot`] reads them from the DOT, hence the same bytes. A graph the diagram reading does not
/// take as it is (a rule or particle name with a control character, which the DOT writer escapes and the DOT reader
/// does not restore; an edge the DOT reading refuses) is read from `dot` instead, so a refusal is the DOT
/// reading's own.
///
/// # Errors
///
/// Those of [`graph_content_of_dot`], and a graph too symmetric to canonicalise.
pub fn graph_content(
    diagram: &FeynmanDiagram,
    dot: &str,
    scheme: &Scheme,
) -> Result<GraphContent, GroupError> {
    let Some((labels, externals, lines, mut vertex_rules)) = content_parts(diagram, scheme) else {
        return graph_content_of_dot(dot, scheme);
    };
    let key = canonical(&labels, &externals, &lines, false)?;
    let slot_key = canonical(&labels, &externals, &lines, true)?;
    vertex_rules.sort();
    Ok(GraphContent {
        content_sha256: sha256_hex(key.as_bytes()),
        slot_content_sha256: sha256_hex(slot_key.as_bytes()),
        vertex_rules,
    })
}

/// The vertex labels, external legs, lines and vertex rules [`content_key`] reads from the DOT of `diagram`
/// (identity rename), taken from the diagram itself; `None` when the reading from the DOT must decide (see
/// [`graph_content`]).
type ContentParts = (
    Vec<String>,
    Vec<(String, usize, String)>,
    Vec<Line>,
    Vec<String>,
);

fn content_parts(diagram: &FeynmanDiagram, scheme: &Scheme) -> Option<ContentParts> {
    // the DOT writer quotes names as JSON strings; its reader restores `\"` and `\\` but not the escapes of
    // control characters
    let plain = |s: &str| !s.chars().any(|c| c < ' ');
    let model = diagram.model();
    let mut vertex = BTreeMap::new();
    let mut labels = Vec::new();
    let mut vertex_rules = Vec::new();
    for (id, v) in diagram.vertices() {
        let Some(rule) = v.interaction else {
            continue;
        };
        let rule = &model.vertex_rule_by_id(rule).ok()?.name;
        if !plain(rule) {
            return None;
        }
        let info = scheme.rules.get(rule)?;
        vertex.insert(id, labels.len());
        labels.push(format!("{}/{}", rule, info.role.as_str()));
        vertex_rules.push(rule.clone());
    }
    let mut externals = Vec::new();
    let mut lines = Vec::new();
    for (_, ends, edge) in diagram.edges() {
        let particle = &model.particle_by_id(edge.particle).ok()?.name;
        if !plain(particle) {
            return None;
        }
        let va = ends.source.and_then(|v| vertex.get(&v).copied());
        let vb = ends.target.and_then(|v| vertex.get(&v).copied());
        let (sa, sb) = (
            edge.source_slot().0.to_string(),
            edge.target_slot().0.to_string(),
        );
        if let Some(leg) = &edge.external {
            let state = match leg.state {
                ExternalState::Incoming => "incoming",
                ExternalState::Outgoing => "outgoing",
            };
            let text = format!("{}:{}:{}", leg.index, state, particle);
            externals.push(match (va, vb) {
                (Some(v), None) => (text, v, sa),
                (None, Some(v)) => (text, v, sb),
                _ => return None,
            });
            continue;
        }
        let (Some(va), Some(vb)) = (va, vb) else {
            return None;
        };
        let info = scheme.particles.get(particle)?;
        lines.push(if info.antiname == *particle {
            Line {
                a: va,
                b: vb,
                particle: particle.clone(),
                directed: false,
                slot_a: sa,
                slot_b: sb,
            }
        } else if info.pdg < 0 {
            Line {
                a: vb,
                b: va,
                particle: info.antiname.clone(),
                directed: true,
                slot_a: sb,
                slot_b: sa,
            }
        } else {
            Line {
                a: va,
                b: vb,
                particle: particle.clone(),
                directed: true,
                slot_a: sa,
                slot_b: sb,
            }
        });
    }
    Some((labels, externals, lines, vertex_rules))
}

/// The MULTIPLET-level key of a parsed DOT graph (a graph of the multiplet
/// enumeration): the canonical form of [`content_key`] (without slots) with every vertex
/// labelled by its rule's operator and role instead of the rule, and every
/// line and external leg by the multiplet field of its particle (the reverse
/// map) instead of the particle, so that the component diagrams of one
/// multiplet graph share one key. Fails closed: a rule not in the model, a
/// particle without a field, an external edge without one vertex.
pub fn multiplet_key(g: &dot::DotGraph, scheme: &Scheme) -> Result<String, GroupError> {
    multiplet_key_by(g, scheme, &|_rule, info| {
        Ok(format!("{}/{}", info.operator, info.role.as_str()))
    })
}

/// [`multiplet_key`] with the vertex label given by `vertex_label(rule, info)` instead of the rule's operator and
/// role (rung G: the label of the multiplet rule a component rule is paired with, so that a key names ONE multiplet
/// graph); lines and external legs as in [`multiplet_key`]. Fails closed as it does, and on a refusal of
/// `vertex_label`.
pub fn multiplet_key_by(
    g: &dot::DotGraph,
    scheme: &Scheme,
    vertex_label: &dyn Fn(&str, &RuleInfo) -> Result<String, GroupError>,
) -> Result<String, GroupError> {
    let field = |p: &str| -> Result<String, GroupError> {
        scheme
            .particle(p)?
            .field
            .clone()
            .ok_or_else(|| GroupError::Dot(format!("particle {p} has no multiplet field")))
    };
    let mut vertex = BTreeMap::new();
    let mut labels = Vec::new();
    for (name, at) in &g.nodes {
        if let Some(rule) = at.get("interaction") {
            let info = scheme
                .rules
                .get(rule)
                .ok_or_else(|| GroupError::Dot(format!("rule {rule} not in the model")))?;
            vertex.insert(name.clone(), labels.len());
            labels.push(vertex_label(rule, info)?);
        }
    }
    let mut externals: Vec<(String, usize, String)> = Vec::new();
    let mut lines = Vec::new();
    for (a, b, at) in &g.edges {
        let particle = at
            .get("particle")
            .ok_or_else(|| GroupError::Dot("an edge without particle".into()))?;
        if let Some(ext) = at.get("external").filter(|s| s.as_str() != "null") {
            let leg: serde_json::Value = serde_json::from_str(ext)
                .map_err(|e| GroupError::Dot(format!("external {ext}: {e}")))?;
            let text = format!(
                "{}:{}:{}",
                leg["index"],
                leg["state"].as_str().unwrap_or_default(),
                field(particle)?
            );
            let v = match (vertex.get(a), vertex.get(b)) {
                (Some(v), None) | (None, Some(v)) => *v,
                _ => {
                    return Err(GroupError::Dot(
                        "an external edge without one vertex".into(),
                    ));
                }
            };
            externals.push((text, v, String::new()));
            continue;
        }
        let (Some(&va), Some(&vb)) = (vertex.get(a), vertex.get(b)) else {
            return Err(GroupError::Dot(format!(
                "internal edge {a} -> {b} between unknown vertices"
            )));
        };
        let info = scheme.particle(particle)?;
        let line = |a: usize, b: usize, p: &str, directed: bool| -> Result<Line, GroupError> {
            Ok(Line {
                a,
                b,
                particle: field(p)?,
                directed,
                slot_a: String::new(),
                slot_b: String::new(),
            })
        };
        lines.push(if info.antiname == *particle {
            line(va, vb, particle, false)?
        } else if info.pdg < 0 {
            line(vb, va, &info.antiname, true)?
        } else {
            line(va, vb, particle, true)?
        });
    }
    canonical(&labels, &externals, &lines, false)
}

/// The canonical key of a graph's content under the relabelling of its vertices: the least key
/// ([`relabelled_key`]) over the relabellings that keep the classes of a colour refinement ([`refined_classes`]),
/// the classes numbered in the order of their colours. Found by an exact branch and bound ([`searched_key`]) from
/// [`SEARCHED_FROM`] relabellings on, else (or where the bound does not apply) by writing out every relabelling
/// ([`enumerated_key`]): the same key either way.
fn canonical(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
) -> Result<String, GroupError> {
    canonical_from(labels, externals, lines, slots, SEARCHED_FROM)
}

/// From this many relabellings on, [`canonical`] searches the least key instead of writing out every relabelling
/// (below, the search's set-up costs more than it saves).
const SEARCHED_FROM: u128 = 24;

/// [`canonical`] with the search from `searched_from` relabellings on (`0`: always).
fn canonical_from(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
    searched_from: u128,
) -> Result<String, GroupError> {
    let (class_list, total) = refined_classes(labels, externals, lines, slots)?;
    if total >= searched_from
        && let Some(key) = searched_key(labels, externals, lines, slots, &class_list)
    {
        return Ok(key);
    }
    Ok(enumerated_key(labels, externals, lines, slots, class_list))
}

/// The classes of the colour refinement (vertex label and external legs, refined by the incident lines), in the
/// order of their colours, each with its vertices in increasing order, and the number of relabellings within
/// them; more than 5,000,000 relabellings are refused.
fn refined_classes(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
) -> Result<(Vec<Vec<usize>>, u128), GroupError> {
    let n = labels.len();
    let s = |x: &str| if slots { x.to_owned() } else { String::new() };
    // colour refinement
    let colour: Vec<String> = (0..n)
        .map(|v| {
            let mut ex: Vec<String> = externals
                .iter()
                .filter(|e| e.1 == v)
                .map(|e| format!("{}@{}", e.0, s(&e.2)))
                .collect();
            ex.sort();
            format!("{}{:?}", labels[v], ex)
        })
        .collect();
    let rank = |colour: &[String]| -> Vec<usize> {
        let set: BTreeSet<&String> = colour.iter().collect();
        let list: Vec<&String> = set.into_iter().collect();
        colour
            .iter()
            .map(|c| list.binary_search(&c).expect("present"))
            .collect()
    };
    let mut ranks = rank(&colour);
    for _ in 0..n {
        let next: Vec<String> = (0..n)
            .map(|v| {
                let mut inc: Vec<String> = Vec::new();
                for l in lines {
                    if l.a == v {
                        let d = if l.directed { "o" } else { "u" };
                        inc.push(format!(
                            "{d}:{}:{}:{}:{}",
                            l.particle,
                            s(&l.slot_a),
                            s(&l.slot_b),
                            ranks[l.b]
                        ));
                    }
                    if l.b == v {
                        let d = if l.directed { "i" } else { "u" };
                        inc.push(format!(
                            "{d}:{}:{}:{}:{}",
                            l.particle,
                            s(&l.slot_b),
                            s(&l.slot_a),
                            ranks[l.a]
                        ));
                    }
                }
                inc.sort();
                format!("{}|{}", ranks[v], inc.join(";"))
            })
            .collect();
        let next_ranks = rank(&next);
        let classes = |r: &[usize]| r.iter().collect::<BTreeSet<_>>().len();
        let stable = classes(&next_ranks) == classes(&ranks);
        ranks = next_ranks;
        if stable {
            break;
        }
    }
    // classes in rank order; permutations within each class
    let mut classes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (v, r) in ranks.iter().enumerate() {
        classes.entry(*r).or_default().push(v);
    }
    let mut total: u128 = 1;
    for c in classes.values() {
        for k in 1..=c.len() as u128 {
            total = total.saturating_mul(k);
        }
    }
    if total > 5_000_000 {
        return Err(GroupError::Dot(format!(
            "{total} relabellings: too symmetric to canonicalise"
        )));
    }
    Ok((classes.into_values().collect(), total))
}

/// The least key over every relabelling within the classes, each written out.
fn enumerated_key(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
    class_list: Vec<Vec<usize>>,
) -> String {
    let n = labels.len();
    let mut best: Option<String> = None;
    let mut perms: Vec<Vec<usize>> = class_list;
    loop {
        // perm[old] = new
        let mut perm = vec![0; n];
        let mut next = 0;
        for c in &perms {
            for v in c {
                perm[*v] = next;
                next += 1;
            }
        }
        let key = relabelled_key(labels, externals, lines, slots, &perm);
        if best.as_ref().is_none_or(|b| key < *b) {
            best = Some(key);
        }
        // advance the odometer of per-class permutations
        let mut advanced = false;
        for c in perms.iter_mut().rev() {
            if next_permutation(c) {
                advanced = true;
                break;
            }
            c.sort();
        }
        if !advanced {
            break;
        }
    }
    best.unwrap_or_default()
}

/// The key of a graph's content with vertex `v` numbered `perm[v]`: the vertex labels in the new order, the
/// external legs' texts ([`external_text`]) sorted, the lines' texts ([`line_text`]) sorted, the three parts
/// joined by `|`, the texts of a part by `,`.
fn relabelled_key(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
    perm: &[usize],
) -> String {
    let n = labels.len();
    let mut vl = vec![String::new(); n];
    for (old, new) in perm.iter().enumerate() {
        vl[*new].clone_from(&labels[old]);
    }
    let mut ex: Vec<String> = externals
        .iter()
        .map(|e| external_text(e, perm[e.1], slots))
        .collect();
    ex.sort();
    let mut ln: Vec<String> = lines
        .iter()
        .map(|l| line_text(l, perm[l.a], perm[l.b], slots))
        .collect();
    ln.sort();
    format!("{}|{}|{}", vl.join(","), ex.join(","), ln.join(","))
}

/// A slot in a key: itself with `slots`, else empty.
fn slot(text: &str, slots: bool) -> &str {
    if slots { text } else { "" }
}

/// An external leg's text in a key, its vertex numbered `p`.
fn external_text(e: &(String, usize, String), p: usize, slots: bool) -> String {
    format!("{}>{}@{}", e.0, p, slot(&e.2, slots))
}

/// A line's text in a key, its ends `a` and `b` numbered `x` and `y`: an undirected line is written from its lesser
/// end (number, then slot).
fn line_text(l: &Line, x: usize, y: usize, slots: bool) -> String {
    let (sa, sb) = (slot(&l.slot_a, slots), slot(&l.slot_b, slots));
    if l.directed || (x, sa) <= (y, sb) {
        format!("{}-{}:{}:{}:{}:{}", x, y, l.particle, l.directed, sa, sb)
    } else {
        format!("{}-{}:{}:{}:{}:{}", y, x, l.particle, l.directed, sb, sa)
    }
}

/// The least key over the relabellings within the classes (`class_list`, numbered in order), by an exact branch
/// and bound, the key written once, for the winner ([`relabelled_key`]); `None` where the bound does not apply
/// (then every relabelling is written out).
///
/// Why it is exact. The labels' part of the key is the same for every relabelling when every class has one label
/// (checked). The external legs' part is the sorted list of their texts joined by `,` and followed by `|`, the
/// lines' part the sorted list of theirs joined by `,` at the end of the key. Every text a relabelling can give is
/// interned as its rank among all of them, one table per part ([`text_ranks`]). Two keys then compare as their rank
/// vectors (the legs' sorted ranks, then the lines'), provided no text is a proper prefix of another followed by a
/// byte at or below the separator that can follow it (`|` for the legs, which also covers `,`; `,` for the lines;
/// checked between neighbours of the sorted table, which covers every pair). The least vector is searched: a
/// partial relabelling bounds each leg and line by the least rank its free ends allow; the sorted bounds lie below
/// the sorted ranks of every completion element by element, hence lexicographically; a branch is cut when its
/// bound is not below the best complete vector (only the least value is wanted: every relabelling that reaches it
/// writes the same key).
fn searched_key(
    labels: &[String],
    externals: &[(String, usize, String)],
    lines: &[Line],
    slots: bool,
    class_list: &[Vec<usize>],
) -> Option<String> {
    if labels.is_empty() {
        return Some(relabelled_key(labels, externals, lines, slots, &[]));
    }
    let mut search = Search::new(labels, externals, lines, slots, class_list)?;
    search.descend(0);
    if search.failed || search.best.is_none() {
        return None;
    }
    Some(relabelled_key(
        labels,
        externals,
        lines,
        slots,
        &search.best_perm,
    ))
}

/// The rank of every text among the distinct texts (byte order); `None` when a text is a proper prefix of the next
/// one in that order followed by a byte at or below `after` (the ranks would not order the joined texts as the
/// texts do).
fn text_ranks(texts: &[String], after: u8) -> Option<Vec<u32>> {
    let mut sorted: Vec<&str> = texts.iter().map(String::as_str).collect();
    sorted.sort_unstable();
    sorted.dedup();
    if sorted.windows(2).any(|w| {
        w[1].strip_prefix(w[0])
            .is_some_and(|rest| rest.as_bytes().first().is_some_and(|&c| c <= after))
    }) {
        return None;
    }
    texts
        .iter()
        .map(|t| {
            sorted
                .binary_search(&t.as_str())
                .ok()
                .and_then(|r| u32::try_from(r).ok())
        })
        .collect()
}

/// A line in [`Search`]: its ends and its first entry in the lines' rank table (`width` entries per position of
/// `a`, one per position of `b`).
struct Ends {
    a: usize,
    b: usize,
    at: usize,
    width: usize,
}

/// The branch and bound of [`searched_key`]: positions given vertices of their class one by one.
struct Search<'a> {
    class_list: &'a [Vec<usize>],
    class_of: Vec<usize>,
    /// The first position of every class.
    start: Vec<usize>,
    position_class: Vec<usize>,
    /// Every external leg: its vertex and its first entry in `leg_rank` (one per position of the vertex's class).
    legs: Vec<(usize, usize)>,
    leg_rank: Vec<u32>,
    ends: Vec<Ends>,
    line_rank: Vec<u32>,
    /// The positions in the order they are given (that of their decimal texts, the order of the key's texts).
    order: Vec<usize>,
    at: Vec<Option<usize>>,
    holder: Vec<Option<usize>>,
    best: Option<Vec<u32>>,
    best_perm: Vec<usize>,
    /// A bound could not be formed (not expected): the caller writes out every relabelling.
    failed: bool,
}

impl<'a> Search<'a> {
    /// The search over `class_list` (at least one vertex), its texts interned; `None` where the bound does not
    /// apply ([`searched_key`]).
    fn new(
        labels: &[String],
        externals: &[(String, usize, String)],
        lines: &[Line],
        slots: bool,
        class_list: &'a [Vec<usize>],
    ) -> Option<Self> {
        let n = labels.len();
        if class_list
            .iter()
            .any(|c| c.iter().any(|&v| labels[v] != labels[c[0]]))
        {
            return None;
        }
        let mut class_of = vec![0; n];
        let mut start = Vec::with_capacity(class_list.len());
        let mut position_class = Vec::with_capacity(n);
        for (k, c) in class_list.iter().enumerate() {
            start.push(position_class.len());
            for &v in c {
                class_of[v] = k;
                position_class.push(k);
            }
        }
        if n == 0 || position_class.len() != n {
            return None;
        }
        let mut leg_texts = Vec::new();
        let mut legs = Vec::with_capacity(externals.len());
        for e in externals {
            let k = *class_of.get(e.1)?;
            legs.push((e.1, leg_texts.len()));
            for j in 0..class_list[k].len() {
                leg_texts.push(external_text(e, start[k] + j, slots));
            }
        }
        let mut line_texts = Vec::new();
        let mut ends = Vec::with_capacity(lines.len());
        for l in lines {
            let (ka, kb) = (*class_of.get(l.a)?, *class_of.get(l.b)?);
            ends.push(Ends {
                a: l.a,
                b: l.b,
                at: line_texts.len(),
                width: class_list[kb].len(),
            });
            for i in 0..class_list[ka].len() {
                for j in 0..class_list[kb].len() {
                    line_texts.push(line_text(l, start[ka] + i, start[kb] + j, slots));
                }
            }
        }
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_cached_key(|p| p.to_string());
        Some(Self {
            class_list,
            class_of,
            start,
            position_class,
            leg_rank: text_ranks(&leg_texts, b'|')?,
            legs,
            line_rank: text_ranks(&line_texts, b',')?,
            ends,
            order,
            at: vec![None; n],
            holder: vec![None; n],
            best: None,
            best_perm: Vec::new(),
            failed: false,
        })
    }
}

impl Search<'_> {
    /// The positions of class `k` without a vertex, as offsets in the class.
    fn free(&self, k: usize) -> impl Iterator<Item = usize> + '_ {
        let start = self.start[k];
        (0..self.class_list[k].len()).filter(move |&j| self.holder[start + j].is_none())
    }

    /// The offset in its class of vertex `v`'s position, if it has one.
    fn offset(&self, v: usize) -> Option<usize> {
        self.at[v].map(|p| p - self.start[self.class_of[v]])
    }

    /// The least ranks the free positions allow, the legs' sorted, then the lines' sorted: below the vector of
    /// every completion element by element, as every entry of [`Self::least_ranks`] is below its own.
    fn bound(&self) -> Option<Vec<u32>> {
        let mut out = self.least_ranks()?;
        let legs = self.legs.len();
        out[..legs].sort_unstable();
        out[legs..].sort_unstable();
        Some(out)
    }

    /// The least rank the free positions allow for every leg, then every line, in their order.
    fn least_ranks(&self) -> Option<Vec<u32>> {
        let mut out = Vec::with_capacity(self.legs.len() + self.ends.len());
        for &(v, at) in &self.legs {
            out.push(match self.offset(v) {
                Some(j) => self.leg_rank[at + j],
                None => self
                    .free(self.class_of[v])
                    .map(|j| self.leg_rank[at + j])
                    .min()?,
            });
        }
        for e in &self.ends {
            let rank = |i: usize, j: usize| self.line_rank[e.at + i * e.width + j];
            let (ka, kb) = (self.class_of[e.a], self.class_of[e.b]);
            out.push(match (self.offset(e.a), self.offset(e.b)) {
                (Some(i), Some(j)) => rank(i, j),
                (Some(i), None) => self.free(kb).map(|j| rank(i, j)).min()?,
                (None, Some(j)) => self.free(ka).map(|i| rank(i, j)).min()?,
                (None, None) if e.a == e.b => self.free(ka).map(|i| rank(i, i)).min()?,
                (None, None) => {
                    let mut least: Option<u32> = None;
                    for i in self.free(ka) {
                        for j in self.free(kb) {
                            if ka != kb || i != j {
                                let r = rank(i, j);
                                least = Some(least.map_or(r, |m| m.min(r)));
                            }
                        }
                    }
                    least?
                }
            });
        }
        Some(out)
    }

    fn place(&mut self, v: usize, p: Option<usize>) {
        if let Some(q) = self.at[v].take() {
            self.holder[q] = None;
        }
        if let Some(p) = p {
            self.at[v] = Some(p);
            self.holder[p] = Some(v);
        }
    }

    /// Gives position `order[depth]` each free vertex of its class in turn, the least bound first; a branch whose
    /// bound is not below the best complete vector is cut.
    fn descend(&mut self, depth: usize) {
        let class_list = self.class_list;
        let p = self.order[depth];
        let mut children: Vec<(Vec<u32>, usize)> = Vec::new();
        for &v in &class_list[self.position_class[p]] {
            if self.at[v].is_some() {
                continue;
            }
            self.place(v, Some(p));
            let bound = self.bound();
            self.place(v, None);
            let Some(bound) = bound else {
                self.failed = true;
                return;
            };
            children.push((bound, v));
        }
        children.sort_unstable();
        for (bound, v) in children {
            if self.best.as_ref().is_some_and(|best| bound >= *best) {
                break;
            }
            self.place(v, Some(p));
            if depth + 1 == self.order.len() {
                // every vertex placed: the bound is the relabelling's own vector, below the best so far
                match self.at.iter().copied().collect::<Option<Vec<usize>>>() {
                    Some(perm) => {
                        self.best = Some(bound);
                        self.best_perm = perm;
                    }
                    None => self.failed = true,
                }
            } else {
                self.descend(depth + 1);
            }
            self.place(v, None);
            if self.failed {
                return;
            }
        }
    }
}

fn next_permutation(p: &mut [usize]) -> bool {
    let n = p.len();
    if n < 2 {
        return false;
    }
    let mut i = n - 1;
    while i > 0 && p[i - 1] >= p[i] {
        i -= 1;
    }
    if i == 0 {
        return false;
    }
    let mut j = n - 1;
    while p[j] <= p[i - 1] {
        j -= 1;
    }
    p.swap(i - 1, j);
    p[i..].reverse();
    true
}

/// The class fields of a campaign file prefix (`B_gh_B`): the unique
/// segmentation of the `_`-separated words into field names of the scheme.
pub fn split_class(prefix: &str, fields: &BTreeSet<String>) -> Result<Vec<String>, GroupError> {
    let words: Vec<&str> = prefix.split('_').collect();
    fn go(
        words: &[&str],
        fields: &BTreeSet<String>,
        acc: &mut Vec<String>,
        out: &mut Vec<Vec<String>>,
    ) {
        if words.is_empty() {
            out.push(acc.clone());
            return;
        }
        for k in 1..=words.len() {
            let f = words[..k].join("_");
            if fields.contains(&f) {
                acc.push(f);
                go(&words[k..], fields, acc, out);
                acc.pop();
            }
        }
    }
    let mut out = Vec::new();
    go(&words, fields, &mut Vec::new(), &mut out);
    match out.len() {
        1 => Ok(out.pop().expect("one")),
        0 => Err(GroupError::UnknownField(prefix.to_owned())),
        _ => Err(GroupError::Dot(format!(
            "class {prefix}: ambiguous fields {out:?}"
        ))),
    }
}

/// The map of external indices that takes the representative `rep` of an
/// orbit onto its member `member` (`member[i] = rep[perm[i]]`, class leg
/// order): the external index of the representative's class leg `perm[i]`
/// goes to the external index of class leg `i` (the process order of
/// [`Scheme::process`], the same for both tuples since identical legs have
/// the same conjugation).
pub fn member_index_map(
    scheme: &Scheme,
    rep: &[String],
    member: &[String],
    perm: &[usize],
) -> Result<BTreeMap<usize, usize>, GroupError> {
    let (_, _, pos_rep) = scheme.process(rep)?;
    let (_, _, pos_member) = scheme.process(member)?;
    if pos_rep != pos_member {
        return Err(GroupError::Model(format!(
            "the tuples {rep:?} and {member:?} order their external legs differently (not one orbit)"
        )));
    }
    let ext_of_leg: BTreeMap<usize, usize> =
        pos_rep.iter().enumerate().map(|(i, l)| (*l, i)).collect();
    let mut map = BTreeMap::new();
    for (i, j) in perm.iter().enumerate() {
        if member.get(i) != rep.get(*j) {
            return Err(GroupError::Model(format!("member[{i}] is not rep[{j}]")));
        }
        map.insert(ext_of_leg[j], ext_of_leg[&i]);
    }
    Ok(map)
}

/// A parsed DOT with the `index` of every external edge mapped by `map`
/// (the relabelled graph's external legs; everything else unchanged).
pub fn relabel_external_indices(
    g: &dot::DotGraph,
    map: &BTreeMap<usize, usize>,
) -> Result<dot::DotGraph, GroupError> {
    let mut out = g.clone();
    for (_, _, at) in &mut out.edges {
        let Some(ext) = at.get("external").filter(|s| s.as_str() != "null").cloned() else {
            continue;
        };
        let mut leg: Value = serde_json::from_str(&ext)
            .map_err(|e| GroupError::Dot(format!("external {ext}: {e}")))?;
        let i = leg["index"]
            .as_u64()
            .ok_or_else(|| GroupError::Dot(format!("external {ext}: no index")))?
            as usize;
        let to = *map
            .get(&i)
            .ok_or_else(|| GroupError::Dot(format!("external index {i} not in the map")))?;
        leg["index"] = serde_json::json!(to);
        at.insert("external".into(), leg.to_string());
    }
    Ok(out)
}

#[cfg(test)]
mod conjugate_code_tests {
    use super::*;

    fn p(pdg: i64, anti: &str) -> ParticleInfo {
        ParticleInfo {
            pdg,
            antiname: anti.into(),
            ghost: 0,
            field: None,
        }
    }

    #[test]
    fn opposite_codes_pass_and_other_codes_are_refused() {
        let good: BTreeMap<String, ParticleInfo> = [
            ("psi".to_owned(), p(11, "psi~")),
            ("psi~".to_owned(), p(-11, "psi")),
            ("A".to_owned(), p(22, "A")),
        ]
        .into();
        assert!(check_conjugate_codes(&good).is_ok());
        // a model of two particles: the antiparticle carries its own positive code
        let bad: BTreeMap<String, ParticleInfo> = [
            ("psi".to_owned(), p(11, "psi~")),
            ("psi~".to_owned(), p(12, "psi")),
        ]
        .into();
        let e = check_conjugate_codes(&bad).unwrap_err().to_string();
        assert!(e.contains("psi") && e.contains("not opposite"), "{e}");
        let neg_self: BTreeMap<String, ParticleInfo> = [("A".to_owned(), p(-22, "A"))].into();
        assert!(check_conjugate_codes(&neg_self).is_err());
    }
}

/// The search of [`canonical`] against the code before it, on random and symmetric multigraphs.
#[cfg(test)]
mod canonical_tests {
    use super::*;

    /// `canonical` before the search (every relabelling written out), verbatim: the reference.
    fn canonical_reference(
        labels: &[String],
        externals: &[(String, usize, String)],
        lines: &[Line],
        slots: bool,
    ) -> Result<String, GroupError> {
        let n = labels.len();
        let s = |x: &str| if slots { x.to_owned() } else { String::new() };
        // colour refinement
        let colour: Vec<String> = (0..n)
            .map(|v| {
                let mut ex: Vec<String> = externals
                    .iter()
                    .filter(|e| e.1 == v)
                    .map(|e| format!("{}@{}", e.0, s(&e.2)))
                    .collect();
                ex.sort();
                format!("{}{:?}", labels[v], ex)
            })
            .collect();
        let rank = |colour: &[String]| -> Vec<usize> {
            let set: BTreeSet<&String> = colour.iter().collect();
            let list: Vec<&String> = set.into_iter().collect();
            colour
                .iter()
                .map(|c| list.binary_search(&c).expect("present"))
                .collect()
        };
        let mut ranks = rank(&colour);
        for _ in 0..n {
            let next: Vec<String> = (0..n)
                .map(|v| {
                    let mut inc: Vec<String> = Vec::new();
                    for l in lines {
                        if l.a == v {
                            let d = if l.directed { "o" } else { "u" };
                            inc.push(format!(
                                "{d}:{}:{}:{}:{}",
                                l.particle,
                                s(&l.slot_a),
                                s(&l.slot_b),
                                ranks[l.b]
                            ));
                        }
                        if l.b == v {
                            let d = if l.directed { "i" } else { "u" };
                            inc.push(format!(
                                "{d}:{}:{}:{}:{}",
                                l.particle,
                                s(&l.slot_b),
                                s(&l.slot_a),
                                ranks[l.a]
                            ));
                        }
                    }
                    inc.sort();
                    format!("{}|{}", ranks[v], inc.join(";"))
                })
                .collect();
            let next_ranks = rank(&next);
            let classes = |r: &[usize]| r.iter().collect::<BTreeSet<_>>().len();
            let stable = classes(&next_ranks) == classes(&ranks);
            ranks = next_ranks;
            if stable {
                break;
            }
        }
        // classes in rank order; permutations within each class
        let mut classes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (v, r) in ranks.iter().enumerate() {
            classes.entry(*r).or_default().push(v);
        }
        let mut total: u128 = 1;
        for c in classes.values() {
            for k in 1..=c.len() as u128 {
                total = total.saturating_mul(k);
            }
        }
        if total > 5_000_000 {
            return Err(GroupError::Dot(format!(
                "{total} relabellings: too symmetric to canonicalise"
            )));
        }
        let class_list: Vec<Vec<usize>> = classes.into_values().collect();
        let mut best: Option<String> = None;
        let mut perms: Vec<Vec<usize>> = class_list.clone();
        loop {
            // perm[old] = new
            let mut perm = vec![0; n];
            let mut next = 0;
            for c in &perms {
                for v in c {
                    perm[*v] = next;
                    next += 1;
                }
            }
            let mut vl = vec![String::new(); n];
            for (old, new) in perm.iter().enumerate() {
                vl[*new].clone_from(&labels[old]);
            }
            let mut ex: Vec<String> = externals
                .iter()
                .map(|e| format!("{}>{}@{}", e.0, perm[e.1], s(&e.2)))
                .collect();
            ex.sort();
            let mut ln: Vec<String> = lines
                .iter()
                .map(|l| {
                    let (x, y) = (perm[l.a], perm[l.b]);
                    if l.directed || (x, s(&l.slot_a)) <= (y, s(&l.slot_b)) {
                        format!(
                            "{}-{}:{}:{}:{}:{}",
                            x,
                            y,
                            l.particle,
                            l.directed,
                            s(&l.slot_a),
                            s(&l.slot_b)
                        )
                    } else {
                        format!(
                            "{}-{}:{}:{}:{}:{}",
                            y,
                            x,
                            l.particle,
                            l.directed,
                            s(&l.slot_b),
                            s(&l.slot_a)
                        )
                    }
                })
                .collect();
            ln.sort();
            let key = format!("{}|{}|{}", vl.join(","), ex.join(","), ln.join(","));
            if best.as_ref().is_none_or(|b| key < *b) {
                best = Some(key);
            }
            // advance the odometer of per-class permutations
            let mut advanced = false;
            for c in perms.iter_mut().rev() {
                if next_permutation(c) {
                    advanced = true;
                    break;
                }
                c.sort();
            }
            if !advanced {
                break;
            }
        }
        Ok(best.unwrap_or_default())
    }

    /// xorshift64*: a fixed, platform-independent sequence.
    struct Rng(u64);

    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 >> 12;
            self.0 ^= self.0 << 25;
            self.0 ^= self.0 >> 27;
            self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
        }

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
    }

    /// Vertex labels, external legs (text, vertex, slot), lines.
    struct Graph {
        labels: Vec<String>,
        externals: Vec<(String, usize, String)>,
        lines: Vec<Line>,
    }

    fn line(a: usize, b: usize, particle: &str, slot_a: &str, slot_b: &str) -> Line {
        Line {
            a,
            b,
            particle: particle.to_owned(),
            // the gluon is its own antiparticle: undirected
            directed: particle != "G",
            slot_a: slot_a.to_owned(),
            slot_b: slot_b.to_owned(),
        }
    }

    const SLOTS: [&str; 4] = ["0", "1", "2", "10"];

    /// A random multigraph of `n` vertices with `kinds` labels (few: many vertices alike): self-loops, multiple
    /// lines, directed and undirected lines, slots, up to three external legs.
    fn random_graph(rng: &mut Rng, n: usize, kinds: usize) -> Graph {
        let labels = (0..n)
            .map(|_| format!("V{}/tree", rng.below(kinds)))
            .collect();
        let particles = ["G", "Q", "ghG"];
        let lines = (0..rng.below(2 * n + 1))
            .map(|_| {
                let (a, b) = (rng.below(n), rng.below(n));
                let p = particles[rng.below(particles.len())];
                line(a, b, p, SLOTS[rng.below(4)], SLOTS[rng.below(4)])
            })
            .collect();
        let externals = (0..rng.below(4))
            .map(|i| {
                let text = format!("{}:in:G", i + 1);
                (text, rng.below(n), SLOTS[rng.below(4)].to_owned())
            })
            .collect();
        Graph {
            labels,
            externals,
            lines,
        }
    }

    /// `n` vertices with one label; `pairs` lines of `particle`, slots `0` and `1`.
    fn uniform(n: usize, pairs: &[(usize, usize)], particle: &str) -> Graph {
        Graph {
            labels: vec!["V/tree".to_owned(); n],
            externals: Vec::new(),
            lines: pairs
                .iter()
                .map(|&(a, b)| line(a, b, particle, "0", "1"))
                .collect(),
        }
    }

    /// Symmetric graphs: complete graphs, cycles (directed and not), a cube, multiple lines and self-loops, a box
    /// with one leg per vertex, two disjoint triangles.
    fn symmetric_graphs() -> Vec<Graph> {
        let complete = |n: usize| -> Vec<(usize, usize)> {
            (0..n)
                .flat_map(|a| (a + 1..n).map(move |b| (a, b)))
                .collect()
        };
        let cycle =
            |n: usize| -> Vec<(usize, usize)> { (0..n).map(|a| (a, (a + 1) % n)).collect() };
        let mut out = vec![
            uniform(4, &complete(4), "G"),
            uniform(5, &complete(5), "G"),
            uniform(5, &cycle(5), "G"),
            uniform(6, &cycle(6), "Q"),
            uniform(7, &cycle(7), "G"),
            uniform(
                8,
                &[
                    (0, 1),
                    (1, 2),
                    (2, 3),
                    (3, 0),
                    (4, 5),
                    (5, 6),
                    (6, 7),
                    (7, 4),
                    (0, 4),
                    (1, 5),
                    (2, 6),
                    (3, 7),
                ],
                "G",
            ),
            uniform(2, &[(0, 1), (0, 1), (0, 1), (0, 1)], "G"),
            uniform(3, &[(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)], "G"),
            uniform(6, &[(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)], "Q"),
        ];
        let mut with_legs = uniform(4, &cycle(4), "G");
        with_legs.externals = (0..4)
            .map(|v| (format!("{}:in:G", v + 1), v, "2".to_owned()))
            .collect();
        out.push(with_legs);
        out
    }

    /// The same graph with vertex `v` renumbered `sigma[v]`.
    fn renumbered(g: &Graph, sigma: &[usize]) -> Graph {
        let mut labels = vec![String::new(); g.labels.len()];
        for (v, l) in g.labels.iter().enumerate() {
            labels[sigma[v]].clone_from(l);
        }
        Graph {
            labels,
            externals: g
                .externals
                .iter()
                .map(|(t, v, s)| (t.clone(), sigma[*v], s.clone()))
                .collect(),
            lines: g
                .lines
                .iter()
                .map(|l| Line {
                    a: sigma[l.a],
                    b: sigma[l.b],
                    particle: l.particle.clone(),
                    directed: l.directed,
                    slot_a: l.slot_a.clone(),
                    slot_b: l.slot_b.clone(),
                })
                .collect(),
        }
    }

    fn shuffled(rng: &mut Rng, n: usize) -> Vec<usize> {
        let mut sigma: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            sigma.swap(i, rng.below(i + 1));
        }
        sigma
    }

    /// The search, forced on every graph, the production rule and the reference give one key, with and without
    /// slots, also after a renumbering of the vertices; and the search applies (no fallback) to these graphs.
    fn check(g: &Graph, rng: &mut Rng) {
        for slots in [false, true] {
            let want = canonical_reference(&g.labels, &g.externals, &g.lines, slots).unwrap();
            let searched = canonical_from(&g.labels, &g.externals, &g.lines, slots, 0).unwrap();
            assert_eq!(searched, want, "slots {slots}");
            assert_eq!(
                canonical(&g.labels, &g.externals, &g.lines, slots).unwrap(),
                want
            );
            let (classes, _) = refined_classes(&g.labels, &g.externals, &g.lines, slots).unwrap();
            assert!(
                searched_key(&g.labels, &g.externals, &g.lines, slots, &classes).is_some(),
                "the search applies"
            );
            let h = renumbered(g, &shuffled(rng, g.labels.len()));
            assert_eq!(
                canonical_from(&h.labels, &h.externals, &h.lines, slots, 0).unwrap(),
                want,
                "renumbered"
            );
        }
    }

    #[test]
    fn the_search_finds_the_key_of_every_relabelling_on_random_multigraphs() {
        let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
        for case in 0..600 {
            let n = 1 + case % 7;
            let kinds = 1 + rng.below(2);
            check(&random_graph(&mut rng, n, kinds), &mut rng);
        }
    }

    /// Positions of two digits (`10` sorts before `2`, `1-10` before `1-1:`): random graphs of 11 and 12 vertices
    /// whose relabellings the reference writes out quickly.
    #[test]
    fn the_search_finds_the_key_with_positions_of_two_digits() {
        let mut rng = Rng(0xA5A5_5A5A_DEAD_BEEF);
        let mut compared = 0;
        for _ in 0..10_000 {
            let n = 11 + rng.below(2);
            let kinds = 3 + rng.below(2);
            let g = random_graph(&mut rng, n, kinds);
            let few = [false, true].iter().all(|&slots| {
                refined_classes(&g.labels, &g.externals, &g.lines, slots)
                    .is_ok_and(|(_, total)| (2..=20_000).contains(&total))
            });
            if few {
                check(&g, &mut rng);
                compared += 1;
                if compared == 60 {
                    break;
                }
            }
        }
        assert_eq!(compared, 60);
    }

    #[test]
    fn the_search_finds_the_key_of_every_relabelling_on_symmetric_graphs() {
        let mut rng = Rng(7);
        for g in symmetric_graphs() {
            check(&g, &mut rng);
        }
        // no vertex, no line
        let empty = Graph {
            labels: Vec::new(),
            externals: Vec::new(),
            lines: Vec::new(),
        };
        assert_eq!(
            canonical_from(&empty.labels, &empty.externals, &empty.lines, true, 0).unwrap(),
            canonical_reference(&empty.labels, &empty.externals, &empty.lines, true).unwrap()
        );
    }

    /// Beyond what the reference writes out in a test: a cycle of 9 alike vertices (9! relabellings) and a complete
    /// graph of 7 (7! with 21 lines): one key under renumbering.
    #[test]
    fn the_search_is_invariant_on_large_symmetric_graphs() {
        let mut rng = Rng(11);
        let cycle: Vec<(usize, usize)> = (0..9).map(|a| (a, (a + 1) % 9)).collect();
        let complete: Vec<(usize, usize)> = (0..7)
            .flat_map(|a| (a + 1..7).map(move |b| (a, b)))
            .collect();
        for g in [uniform(9, &cycle, "Q"), uniform(7, &complete, "G")] {
            for slots in [false, true] {
                let key = canonical(&g.labels, &g.externals, &g.lines, slots).unwrap();
                for _ in 0..3 {
                    let h = renumbered(&g, &shuffled(&mut rng, g.labels.len()));
                    assert_eq!(
                        canonical(&h.labels, &h.externals, &h.lines, slots).unwrap(),
                        key
                    );
                }
            }
        }
    }

    /// Where ranks would not order the keys as the texts do (a slot that extends another by a byte below `,`), or a
    /// class has two labels, the search does not apply and every relabelling is written out: the same key.
    #[test]
    fn the_search_steps_aside_where_its_bound_does_not_apply() {
        // two alike components of two parallel lines, one ending in slot `1`, the other in `1!`
        let mut g = uniform(4, &[(0, 1), (0, 1), (2, 3), (2, 3)], "G");
        g.lines[1].slot_b = "1!".to_owned();
        g.lines[3].slot_b = "1!".to_owned();
        let (classes, total) = refined_classes(&g.labels, &g.externals, &g.lines, true).unwrap();
        assert_eq!(total, 4);
        assert!(searched_key(&g.labels, &g.externals, &g.lines, true, &classes).is_none());
        assert_eq!(
            canonical_from(&g.labels, &g.externals, &g.lines, true, 0).unwrap(),
            canonical_reference(&g.labels, &g.externals, &g.lines, true).unwrap()
        );
        // two legs of one text whose slots `1` and `1x` (`x` below `|`) make one leg text a prefix of another
        let mut legs = uniform(2, &[(0, 1)], "G");
        legs.externals = vec![
            ("1:in:G".to_owned(), 0, "1".to_owned()),
            ("1:in:G".to_owned(), 1, "1x".to_owned()),
        ];
        legs.lines[0].slot_b = "0".to_owned();
        let (classes, _) =
            refined_classes(&legs.labels, &legs.externals, &legs.lines, false).unwrap();
        assert_eq!(classes, vec![vec![0, 1]]);
        assert!(searched_key(&legs.labels, &legs.externals, &legs.lines, true, &classes).is_none());
        assert_eq!(
            canonical_from(&legs.labels, &legs.externals, &legs.lines, true, 0).unwrap(),
            canonical_reference(&legs.labels, &legs.externals, &legs.lines, true).unwrap()
        );
        let two = vec!["A/tree".to_owned(), "B/tree".to_owned()];
        assert!(searched_key(&two, &[], &[], false, &[vec![0, 1]]).is_none());
        assert_eq!(text_ranks(&["1".into(), "1!".into()], b','), None);
        assert_eq!(
            text_ranks(&["1".into(), "10".into(), "1".into()], b','),
            Some(vec![0, 1, 0])
        );
        assert_eq!(
            text_ranks(&["a".into(), "a}".into()], b'|'),
            Some(vec![0, 1])
        );
        assert_eq!(text_ranks(&["a".into(), "a|".into()], b'|'), None);
    }

    /// Places a vertex of its class, at random, at every position from `order[from]` on.
    fn fill(search: &mut Search<'_>, rng: &mut Rng, from: usize) {
        for d in from..search.order.len() {
            let p = search.order[d];
            let free: Vec<usize> = search.class_list[search.position_class[p]]
                .iter()
                .copied()
                .filter(|&v| search.at[v].is_none())
                .collect();
            let v = free[rng.below(free.len())];
            search.place(v, Some(p));
        }
    }

    /// Frees every position from `order[from]` on.
    fn clear(search: &mut Search<'_>, from: usize) {
        for d in from..search.order.len() {
            if let Some(v) = search.holder[search.order[d]] {
                search.place(v, None);
            }
        }
    }

    /// What the search's exactness rests on, at every depth of random multigraphs and of a ring of ten alike
    /// vertices at positions 1..=10 (two digits: `1-10` sorts before `1-1:`): every leg's and line's least rank
    /// under a partial relabelling lies below its rank in every completion, so the bound lies below the vector of
    /// every completion element by element (legs, lines); and complete vectors order the relabellings as their keys
    /// do (equal vectors, equal keys).
    #[test]
    fn the_bound_lies_below_every_completion_and_vectors_order_as_keys() {
        let mut rng = Rng(0x0123_4567_89AB_CDEF);
        let mut compared = 0usize;
        let mut ring = uniform(11, &[], "Q");
        ring.labels[0] = "C/tree".to_owned();
        ring.lines = (1..=10)
            .map(|a| line(a, a % 10 + 1, "Q", "0", "1"))
            .collect();
        let mut graphs = vec![ring];
        for case in 0..300 {
            let kinds = 1 + rng.below(2);
            graphs.push(random_graph(&mut rng, 2 + case % 6, kinds));
        }
        for (case, g) in graphs.iter().enumerate() {
            let trials = if case == 0 { 40 } else { 3 };
            for slots in [false, true] {
                let (classes, _) =
                    refined_classes(&g.labels, &g.externals, &g.lines, slots).unwrap();
                let mut search =
                    Search::new(&g.labels, &g.externals, &g.lines, slots, &classes).unwrap();
                let legs = g.externals.len();
                for depth in 0..=g.labels.len() {
                    fill(&mut search, &mut rng, 0);
                    clear(&mut search, depth);
                    let least = search.least_ranks().unwrap();
                    let bound = search.bound().unwrap();
                    let mut complete: Vec<(Vec<u32>, String)> = Vec::new();
                    for _ in 0..trials {
                        fill(&mut search, &mut rng, depth);
                        let own = search.least_ranks().unwrap();
                        assert!(least.iter().zip(&own).all(|(l, o)| l <= o), "case {case}");
                        let exact = search.bound().unwrap();
                        let below = |part: std::ops::Range<usize>| {
                            bound[part.clone()]
                                .iter()
                                .zip(&exact[part])
                                .all(|(b, e)| b <= e)
                        };
                        assert!(below(0..legs) && below(legs..exact.len()), "case {case}");
                        let perm: Vec<usize> = search.at.iter().map(|p| p.unwrap()).collect();
                        let key = relabelled_key(&g.labels, &g.externals, &g.lines, slots, &perm);
                        complete.push((exact, key));
                        clear(&mut search, depth);
                    }
                    for x in &complete {
                        for y in &complete {
                            assert_eq!(x.0.cmp(&y.0), x.1.cmp(&y.1), "case {case}");
                            compared += 1;
                        }
                    }
                    clear(&mut search, 0);
                }
            }
        }
        assert!(compared > 10_000);
    }

    /// The cuts are sound whatever the best vector so far: the search started from a random relabelling as its best
    /// still ends at the least key.
    #[test]
    fn the_search_finds_the_least_key_from_any_first_best() {
        let mut rng = Rng(0x00C0_FFEE);
        let mut graphs = symmetric_graphs();
        for case in 0..400 {
            let kinds = 1 + rng.below(2);
            graphs.push(random_graph(&mut rng, 1 + case % 7, kinds));
        }
        for g in &graphs {
            for slots in [false, true] {
                let want = canonical_reference(&g.labels, &g.externals, &g.lines, slots).unwrap();
                let (classes, _) =
                    refined_classes(&g.labels, &g.externals, &g.lines, slots).unwrap();
                let mut search =
                    Search::new(&g.labels, &g.externals, &g.lines, slots, &classes).unwrap();
                fill(&mut search, &mut rng, 0);
                search.best = search.bound();
                search.best_perm = search.at.iter().map(|p| p.unwrap()).collect();
                clear(&mut search, 0);
                search.descend(0);
                assert!(!search.failed);
                let key =
                    relabelled_key(&g.labels, &g.externals, &g.lines, slots, &search.best_perm);
                assert_eq!(key, want);
            }
        }
    }

    /// Too many relabellings: refused by both, by the same words.
    #[test]
    fn too_symmetric_graphs_are_refused_as_before() {
        let g = uniform(11, &[], "G");
        let e = canonical(&g.labels, &g.externals, &g.lines, false).unwrap_err();
        let r = canonical_reference(&g.labels, &g.externals, &g.lines, false).unwrap_err();
        assert_eq!(e.to_string(), r.to_string());
        assert!(e.to_string().contains("too symmetric"), "{e}");
    }
}
