//! The network builder and the full DOT checker.
//!
//! Per DOT: `label_probe::check_dot` (FeynKit reads the DOT against the model, whose fingerprint holds the index
//! model; the labels of carrier 2 at exactly the occurrences of the labelled rules, `lab(<id>, <own vertex>)`), then
//! the builder's own checks, each refused by name ([`NetRefusal`]): every half-edge bound to exactly one leg of its
//! vertex's rule by `source_slot` / `target_slot` (`leg_bound_twice`, `unbound_leg`, `slot_out_of_range`); the rule's
//! leg particle equal to the edge particle at the target end and to its antiparticle at the source end
//! (`edge_particle`); a propagator's two ends in dual spaces (`propagator_slots`); the external legs joined to the
//! class by `Scheme::process` (`leg_join`); the labels of the DOT equal to the rows of `index_model.rules` (the
//! authority) at every occurrence (`label_rows_disagree`). Then per decoration (one row per occurrence of a rule with
//! more than one row; the empty decoration of a graph without one) the network `C_d`: the rows instantiated on the
//! half-edges (`leg(k)` -> the half-edge with slot `k - 1`; `sum(n)` -> a summed label of the occurrence), times the
//! propagator deltas, expanded into products, and its canonical form (the index model's one function).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use serde_json::Value;

use super::formats::{
    ClassLeg, GraphJoin, LabelRef, Monomial, Multidegree, NetFactor, NetTerm, NetworkJson, NetworksLine, Occurrence,
    SlotInfo,
};
use crate::group_graphs::{Scheme, dot, split_class};
use crate::index_model::canon::CanonicalNetwork;
use crate::index_model::{
    self, DimFactor, Dual, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Head, IndexModel, Label, OpenLabel, Qi,
    ValidatedModel,
};
use crate::label_probe::{self, LabelTable, ProbeError};

/// A refusal of the builder, by name.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("refused [{name}] graph {graph}: {detail}")]
pub struct NetRefusal {
    /// The name.
    pub name: String,
    /// The graph (`?` before its id is known; `-` for a model-level refusal).
    pub graph: String,
    /// The decoration, if any.
    pub labels: Option<Monomial>,
    /// What and where.
    pub detail: String,
}

/// A refusal.
pub fn refuse(name: &str, graph: &str, detail: impl Into<String>) -> NetRefusal {
    NetRefusal {
        name: name.to_owned(),
        graph: graph.to_owned(),
        labels: None,
        detail: detail.into(),
    }
}

/// PLANTS in production code: switched only by a test or the hidden option `--plant` of the DOT-only
/// mode, recorded in every output written under a plant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Plant {
    /// Production.
    #[default]
    None,
    /// The binding reads `source_slot` off by one (modulo the source vertex's leg count).
    SourceSlotOffByOne,
    /// The rows chosen at the first two labelled occurrences of a graph are exchanged in the network (each
    /// occurrence instantiates the row the decoration gives the OTHER one, where both have the rule).
    SwapTwoDecorations,
    /// THE TRANSPOSITION PLANT of rung C: in the rows of ONE rule (`NetModel::plant_rule`), the row and column
    /// arguments of every factor of a group's generator tensor (`groups[].heads.generator`) exchanged. (Written in the
    /// model it cannot be: the slots are typed, `leg(k)` of an `F` leg has no `Fbar` slot.)
    TransposeGenerator,
    /// A slot read off among IDENTICAL legs (rung C; the literal off-by-one is refused by the DOT checks): at every
    /// vertex, the half-edges of the first two legs of one particle exchanged.
    IdenticalLegsSwapped,
    /// THE FLAVOUR PLANTS (tests of the numeric flavour check and of the canonical form only): the walk of
    /// `networks::flavour` reads the first chain of more than one letter backwards (and the typed check of the
    /// walk's factor, a second defence, is off under every plant so that the numeric check is what sees it) ...
    ReverseFlavourChain,
    /// ... writes the first trace of two different letters or more one rotation off its smallest ...
    RotateFlavourTrace,
    /// ... or drops the powers of the generation dimension ...
    DropFlavourPower,
    /// ... or, in every trace, exchanges the letters of the first two matrices (byte order of their names), so that
    /// two type-compatible traces of equal weight (`Tr(y_d y_d^dag)`, `Tr(y_e y_e^dag)`) trade places.
    SwapFlavourTraces,
}

impl Plant {
    /// The plant of a name (`source_slot_off_by_one`, `swap_two_decorations`).
    pub fn from_name(name: &str) -> Option<Self> {
        match name {
            "source_slot_off_by_one" => Some(Self::SourceSlotOffByOne),
            "swap_two_decorations" => Some(Self::SwapTwoDecorations),
            "transpose_generator" => Some(Self::TransposeGenerator),
            "identical_legs_swapped" => Some(Self::IdenticalLegsSwapped),
            "reverse_flavour_chain" => Some(Self::ReverseFlavourChain),
            "rotate_flavour_trace" => Some(Self::RotateFlavourTrace),
            "drop_flavour_power" => Some(Self::DropFlavourPower),
            "swap_flavour_traces" => Some(Self::SwapFlavourTraces),
            _ => None,
        }
    }

    /// Its name (`none` for production).
    pub fn name(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::SourceSlotOffByOne => "source_slot_off_by_one",
            Self::SwapTwoDecorations => "swap_two_decorations",
            Self::TransposeGenerator => "transpose_generator",
            Self::IdenticalLegsSwapped => "identical_legs_swapped",
            Self::ReverseFlavourChain => "reverse_flavour_chain",
            Self::RotateFlavourTrace => "rotate_flavour_trace",
            Self::DropFlavourPower => "drop_flavour_power",
            Self::SwapFlavourTraces => "swap_flavour_traces",
        }
    }
}

/// A model loaded for the networks: FeynKit's model, the scheme, the index model admitted for a run.
pub struct NetModel {
    /// The file's text.
    pub text: String,
    /// The parsed file.
    pub value: Value,
    /// The scheme (particles, reverse map, labels of `color_structures`).
    pub scheme: Scheme,
    /// FeynKit's model.
    pub model: Arc<Model>,
    /// The index model admitted for a run (`admit_for_run`).
    pub vm: ValidatedModel,
    /// `index_model::fingerprint` of the block.
    pub fingerprint: String,
    /// The label table of `color_structures` (checked equal to `index_model.rules`).
    pub labels: Option<LabelTable>,
    /// Per format-2 rule: its coupling-order map split by kind.
    pub rule_orders: BTreeMap<String, Multidegree>,
    /// The plant (production: `Plant::None`).
    pub plant: Plant,
    /// The rule of the transposition plant.
    pub plant_rule: Option<String>,
}

fn model_refusal(name: &str, detail: impl Into<String>) -> NetRefusal {
    refuse(name, "-", detail)
}

impl NetModel {
    /// Loads a model file's text: FeynKit's model, the scheme, `admit_for_run` (a model without an `index_model`
    /// block is refused by name: the networks need the block), the label rows of `color_structures` equal to
    /// `index_model.rules`.
    pub fn from_text(text: &str) -> Result<Self, NetRefusal> {
        Self::from_text_excluding(text, &BTreeSet::new())
    }

    /// [`Self::from_text`] with the value sets named in `by_value_excluded` left out of the BY-VALUE part of the
    /// over-complete check only (`index_model::validate::admit_for_run_excluding`); every other check as in
    /// [`Self::from_text`], the scheme's own admission included (`group_graphs::Scheme::from_text_excluding`).
    /// Crate-private: its callers are [`Self::from_text`] (the empty set) and `networks::verify::model_with_values`
    /// (the one non-empty set: the external numeric value set it installs).
    pub(crate) fn from_text_excluding(text: &str, by_value_excluded: &BTreeSet<String>) -> Result<Self, NetRefusal> {
        let value: Value =
            serde_json::from_str(text).map_err(|e| model_refusal("model", format!("not JSON: {e}")))?;
        if value.pointer(index_model::BLOCK_POINTER).is_none() {
            return Err(model_refusal(
                "no_index_model",
                "the model has no extensions.hepkit_renorm.index_model block",
            ));
        }
        let vm = index_model::validate::admit_for_run_excluding(&value, by_value_excluded)
            .map_err(|e| model_refusal(&format!("index_model.{}", e.name()), e.context))?;
        let scheme = Scheme::from_text_excluding(text, by_value_excluded).map_err(|e| model_refusal("scheme", e.to_string()))?;
        let model = Model::from_json(text).map_err(|e| model_refusal("feynkit_model", e.to_string()))?;
        scheme
            .check_model(&model)
            .map_err(|e| model_refusal("scheme", e.to_string()))?;
        let fingerprint = vm
            .fingerprint
            .clone()
            .ok_or_else(|| model_refusal("no_index_model", "no fingerprint"))?;
        let labels = scheme.labels.clone();
        let block = vm.block.as_ref().expect("admitted with a block");
        check_label_rows(block, labels.as_ref())?;
        let rule_orders = rule_orders(&vm)?;
        Ok(Self {
            text: text.to_owned(),
            value,
            scheme,
            model: Arc::new(model),
            vm,
            fingerprint,
            labels,
            rule_orders,
            plant: Plant::None,
            plant_rule: None,
        })
    }

    /// The block.
    pub fn block(&self) -> &IndexModel {
        self.vm.block.as_ref().expect("admitted with a block")
    }

    /// The dual of a declared space.
    pub fn dual(&self, space: &str) -> Option<String> {
        self.block().index_spaces.iter().find(|s| s.name == space).map(|s| match &s.dual {
            Dual::SelfDual => s.name.clone(),
            Dual::Space(d) => d.clone(),
        })
    }

    /// The slot record of a declared space (its group and label).
    pub fn slot_info(&self, space: &str) -> SlotInfo {
        let g = self.vm.space_group(space);
        SlotInfo {
            space: space.to_owned(),
            group: g.as_ref().map(|g| g.group.clone()),
            rep: g.map(|g| g.label),
        }
    }

    /// The effective slots of a format-2 particle.
    pub fn particle_slots(&self, particle: &str) -> Option<&Vec<String>> {
        self.vm.particles.get(particle).map(|p| &p.slots)
    }

    /// The class fields of a class name (the graph ids' prefix).
    pub fn class_fields(&self, class: &str) -> Result<Vec<String>, NetRefusal> {
        split_class(class, &self.scheme.fields()).map_err(|e| model_refusal("class", e.to_string()))
    }
}

/// The label rows of `color_structures` (the probe's table) equal to `index_model.rules`: every rule with more
/// than one row has its ids in row order; no other rule has labels.
fn check_label_rows(block: &IndexModel, table: Option<&LabelTable>) -> Result<(), NetRefusal> {
    let mut wanted: BTreeMap<String, Vec<i64>> = BTreeMap::new();
    for (rule, entry) in &block.rules {
        if entry.rows.len() > 1 {
            let ids = entry
                .rows
                .iter()
                .map(|r| r.label.map(|l| l as i64))
                .collect::<Option<Vec<i64>>>()
                .ok_or_else(|| model_refusal("label_rows_disagree", format!("rules.{rule}: a row without label")))?;
            wanted.insert(rule.clone(), ids);
        }
    }
    let have: BTreeMap<String, Vec<i64>> = table
        .map(|t| t.rules.iter().map(|(r, l)| (r.clone(), l.ids.clone())).collect())
        .unwrap_or_default();
    if wanted != have {
        return Err(model_refusal(
            "label_rows_disagree",
            format!("index_model.rules labels {wanted:?}, color_structures labels {have:?}"),
        ));
    }
    Ok(())
}

fn rule_orders(vm: &ValidatedModel) -> Result<BTreeMap<String, Multidegree>, NetRefusal> {
    let f2 = vm.f2.as_ref().ok_or_else(|| model_refusal("model", "no format-2 view"))?;
    let mut out = BTreeMap::new();
    for rule in &f2.rules {
        let coupling = rule
            .couplings
            .iter()
            .flatten()
            .flatten()
            .next()
            .ok_or_else(|| model_refusal("model", format!("rule {}: no coupling", rule.name)))?;
        let orders = f2
            .coupling_orders
            .get(coupling)
            .ok_or_else(|| model_refusal("model", format!("coupling {coupling}: no orders")))?;
        let mut md = Multidegree::default();
        for (o, k) in orders {
            if *k == 0 {
                continue;
            }
            if vm.order_kinds.get(o).map(String::as_str) == Some("coupling") {
                md.physical.insert(o.clone(), *k);
            } else {
                md.bookkeeping.insert(o.clone(), *k);
            }
        }
        out.insert(rule.name.clone(), md);
    }
    Ok(out)
}

/// An internal edge: (edge index, source end (vertex, slot), target end (vertex, slot)).
type InternalEdge = (usize, (i64, usize), (i64, usize));
/// A vertex with its rule and its rows (label, instantiated network).
type VertexRows = (i64, String, Vec<(Option<u64>, ExplicitNetwork)>);

/// One half-edge: a vertex's leg bound to an edge end.
#[derive(Clone, Debug)]
struct HalfEdge {
    /// The particle of the rule's leg.
    particle: String,
    /// For an external leg: its class leg (1-based).
    class_leg: Option<u32>,
}

/// One decoration of a graph with its network.
#[derive(Clone, Debug)]
pub struct Decoration {
    /// The label monomial.
    pub labels: Monomial,
    /// Every occurrence with its chosen row.
    pub occurrences: Vec<Occurrence>,
    /// `C_d` as built (expanded, before the canonical form).
    pub network: ExplicitNetwork,
    /// Its canonical form.
    pub canonical: CanonicalNetwork,
}

/// The networks of one graph.
#[derive(Clone, Debug)]
pub struct GraphNets {
    /// The graph id.
    pub graph: String,
    /// The class name.
    pub class: String,
    /// The loop count.
    pub loops: u32,
    /// The DOT's `model_fingerprint`.
    pub model_fingerprint: String,
    /// The class legs with the graph's join.
    pub legs: Vec<ClassLeg>,
    /// The multidegree.
    pub multidegree: Multidegree,
    /// The decorations, ascending by monomial.
    pub decorations: Vec<Decoration>,
    /// Per occurrence (ascending vertex id): (vertex, rule, number of rows of its entry).
    pub vertices: Vec<(i64, String, usize)>,
}

fn int_attr(at: &BTreeMap<String, String>, key: &str, graph: &str) -> Result<i64, NetRefusal> {
    at.get(key)
        .and_then(|s| s.parse::<i64>().ok())
        .ok_or_else(|| refuse("dot", graph, format!("attribute {key} missing or not an integer")))
}

fn probe_refusal(e: ProbeError, graph: &str) -> NetRefusal {
    match e {
        ProbeError::Check { graph: g, kind, detail } => refuse(kind, &g, detail),
        other => refuse("dot_check", graph, other.to_string()),
    }
}

impl NetModel {
    /// The networks of one DOT of class `class` (its fields `fields`).
    pub fn build_graph(&self, class: &str, fields: &[String], text: &str) -> Result<GraphNets, NetRefusal> {
        self.build_graph_with(class, fields, text, true)
    }

    /// [`Self::build_graph`]; `check_labels` false: the TOPOLOGY of a DOT written from another FORM of this model
    /// (the same rules with the same legs) without the label checker and the label agreement (the DOT's labels and
    /// fingerprint are the other form's). Only the form-independence check uses it.
    pub fn build_graph_with(
        &self,
        class: &str,
        fields: &[String],
        text: &str,
        check_labels: bool,
    ) -> Result<GraphNets, NetRefusal> {
        // the checker of the labels (and FeynKit's reading of the DOT against the model)
        let dot_labels = if check_labels {
            Some(
                label_probe::check_dot(text, &self.model, self.labels.as_ref(), false)
                    .map_err(|e| probe_refusal(e, "?"))?,
            )
        } else {
            None
        };
        let parsed = dot::parse(text).map_err(|e| refuse("dot", "?", e.to_string()))?;
        let graph = parsed
            .graph
            .get("feynkit_name")
            .cloned()
            .ok_or_else(|| refuse("dot", "?", "no feynkit_name"))?;
        let g = graph.as_str();
        if !graph.starts_with(&format!("{class}-")) {
            return Err(refuse("class", g, format!("the graph id is not of class {class}")));
        }
        let model_fingerprint = parsed
            .graph
            .get("model_fingerprint")
            .cloned()
            .ok_or_else(|| refuse("dot", g, "no model_fingerprint"))?;
        let block = self.block();
        // vertices
        let mut vertex_of_node: BTreeMap<String, (i64, String)> = BTreeMap::new();
        for (node, at) in &parsed.nodes {
            let Some(rule) = at.get("interaction") else { continue };
            let id = int_attr(at, "id", g)?;
            if !self.vm.rule_legs.contains_key(rule) {
                return Err(refuse("unknown_rule", g, format!("vertex {id}: rule {rule}")));
            }
            vertex_of_node.insert(node.clone(), (id, rule.clone()));
        }
        let ids: BTreeSet<i64> = vertex_of_node.values().map(|(i, _)| *i).collect();
        if ids.len() != vertex_of_node.len() {
            return Err(refuse("dot", g, "two vertices with one id"));
        }
        // class legs: the sign pattern of the class (incoming first, then outgoing: Scheme::process)
        let tuples = self
            .scheme
            .component_tuples(fields)
            .map_err(|e| refuse("class", g, e.to_string()))?;
        let tuple_set: BTreeSet<&Vec<String>> = tuples.iter().collect();
        let first = tuples.first().ok_or_else(|| refuse("class", g, "no component tuple"))?;
        let (_, _, position) = self
            .scheme
            .process(first)
            .map_err(|e| refuse("class", g, e.to_string()))?;
        let signs: Vec<bool> = first.iter().map(|p| self.scheme.particles[p].pdg > 0).collect();
        for t in &tuples {
            if t.iter().map(|p| self.scheme.particles[p].pdg > 0).collect::<Vec<_>>() != signs {
                return Err(refuse("class", g, format!("the tuples of class {class} differ in PDG signs")));
            }
        }
        // edges -> half-edges
        let mut bound: BTreeMap<(i64, usize), HalfEdge> = BTreeMap::new();
        let mut externals: BTreeMap<u32, (i64, String, String, i64, usize, String)> = BTreeMap::new(); // index -> (edge id, state, edge particle, vertex, slot, leg particle)
        let mut internal: Vec<InternalEdge> = Vec::new(); // (edge idx, source end, target end)
        let anti = |p: &str| -> Result<String, NetRefusal> {
            self.scheme
                .particles
                .get(p)
                .map(|i| i.antiname.clone())
                .ok_or_else(|| refuse("edge_particle", g, format!("unknown particle {p}")))
        };
        let bind = |v: i64, slot: usize, he: HalfEdge, bound: &mut BTreeMap<(i64, usize), HalfEdge>| {
            if bound.insert((v, slot), he).is_some() {
                Err(refuse("leg_bound_twice", g, format!("vertex {v} slot {slot}")))
            } else {
                Ok(())
            }
        };
        let rule_of = |v: i64| -> &str {
            vertex_of_node
                .values()
                .find(|(i, _)| *i == v)
                .map(|(_, r)| r.as_str())
                .expect("vertex")
        };
        let check_leg = |v: i64, slot: usize, particle: &str| -> Result<(), NetRefusal> {
            let rule = rule_of(v);
            let legs = &self.vm.rule_legs[rule];
            let have = legs
                .get(slot)
                .ok_or_else(|| refuse("slot_out_of_range", g, format!("vertex {v} ({rule}) has no leg {slot}")))?;
            if have != particle {
                return Err(refuse(
                    "edge_particle",
                    g,
                    format!("vertex {v} ({rule}) leg {slot} is {have}, the edge brings {particle}"),
                ));
            }
            Ok(())
        };
        for (k, (a, b, at)) in parsed.edges.iter().enumerate() {
            let particle = at
                .get("particle")
                .cloned()
                .ok_or_else(|| refuse("dot", g, format!("edge {k} without particle")))?;
            let directed = match at.get("directed").map(String::as_str) {
                Some("true") => true,
                Some("false") => false,
                _ => return Err(refuse("dot", g, format!("edge {k}: directed not true/false"))),
            };
            let antip = anti(&particle)?;
            if !directed && antip != particle {
                return Err(refuse("edge_particle", g, format!("undirected edge of {particle}, not self-conjugate")));
            }
            let mut source_slot = int_attr(at, "source_slot", g)? as usize;
            let target_slot = int_attr(at, "target_slot", g)? as usize;
            let external = at.get("external").filter(|s| s.as_str() != "null");
            let va = vertex_of_node.get(a).map(|x| x.0);
            let vb = vertex_of_node.get(b).map(|x| x.0);
            if self.plant == Plant::SourceSlotOffByOne
                && let Some(v) = va
            {
                // PLANT: source_slot read off by one, modulo the leg count of the vertex's rule
                let n = self.vm.rule_legs[rule_of(v)].len();
                source_slot = (source_slot + 1) % n;
            }
            match external {
                Some(ext) => {
                    let e: Value = serde_json::from_str(ext)
                        .map_err(|e| refuse("dot", g, format!("edge {k}: external: {e}")))?;
                    let index = e
                        .get("index")
                        .and_then(Value::as_u64)
                        .ok_or_else(|| refuse("leg_join", g, format!("edge {k}: external without index")))?
                        as u32;
                    let state = e.get("state").and_then(Value::as_str).unwrap_or("").to_owned();
                    let (v, slot, leg_particle) = match (state.as_str(), va, vb) {
                        ("incoming", None, Some(v)) => (v, target_slot, particle.clone()),
                        ("outgoing", Some(v), None) => (v, source_slot, if directed { antip.clone() } else { particle.clone() }),
                        _ => {
                            return Err(refuse(
                                "leg_join",
                                g,
                                format!("edge {k}: external state {state:?} on an edge {a} -> {b}"),
                            ));
                        }
                    };
                    check_leg(v, slot, &leg_particle)?;
                    let edge_id = int_attr(at, "id", g)?;
                    if externals
                        .insert(index, (edge_id, state, particle.clone(), v, slot, leg_particle.clone()))
                        .is_some()
                    {
                        return Err(refuse("leg_join", g, format!("two external edges with index {index}")));
                    }
                }
                None => {
                    let (Some(u), Some(v)) = (va, vb) else {
                        return Err(refuse("dot", g, format!("internal edge {k} without two vertices")));
                    };
                    let src_particle = if directed { antip.clone() } else { particle.clone() };
                    check_leg(u, source_slot, &src_particle)?;
                    check_leg(v, target_slot, &particle)?;
                    bind(u, source_slot, HalfEdge { particle: src_particle, class_leg: None }, &mut bound)?;
                    bind(v, target_slot, HalfEdge { particle: particle.clone(), class_leg: None }, &mut bound)?;
                    internal.push((k, (u, source_slot), (v, target_slot)));
                }
            }
        }
        // the external legs onto the class
        let n = fields.len();
        if externals.len() != n || externals.keys().copied().ne(0..n as u32) {
            return Err(refuse(
                "leg_join",
                g,
                format!("external indices {:?}, the class has {n} legs", externals.keys().collect::<Vec<_>>()),
            ));
        }
        let mut tuple = vec![String::new(); n];
        let mut legs: Vec<Option<ClassLeg>> = vec![None; n];
        for (&index, (edge_id, state, edge_particle, v, slot, leg_particle)) in &externals {
            let pos = position[index as usize];
            let incoming = state == "incoming";
            if incoming != signs[pos] {
                return Err(refuse(
                    "leg_join",
                    g,
                    format!("external index {index} is {state}, class leg {} has the other PDG sign", pos + 1),
                ));
            }
            tuple[pos] = leg_particle.clone();
            let slots = self
                .particle_slots(leg_particle)
                .ok_or_else(|| refuse("leg_join", g, format!("particle {leg_particle} not covered by the block")))?;
            legs[pos] = Some(ClassLeg {
                leg: pos as u32 + 1,
                particle: leg_particle.clone(),
                state: state.clone(),
                external_index: index,
                slots: slots.iter().map(|s| self.slot_info(s)).collect(),
                graph: Some(GraphJoin {
                    edge: *edge_id,
                    edge_particle: edge_particle.clone(),
                    vertex: *v,
                    vertex_slot: *slot as u32,
                }),
                record: None,
            });
            bind(
                *v,
                *slot,
                HalfEdge {
                    particle: leg_particle.clone(),
                    class_leg: Some(pos as u32 + 1),
                },
                &mut bound,
            )?;
        }
        if !tuple_set.contains(&tuple) {
            return Err(refuse(
                "leg_join",
                g,
                format!("the legs {tuple:?} are not a component tuple of class {class}"),
            ));
        }
        let legs: Vec<ClassLeg> = legs.into_iter().map(|l| l.expect("every leg")).collect();
        // every leg of every vertex bound
        let mut vertices: Vec<(i64, String)> = vertex_of_node.values().cloned().collect();
        vertices.sort();
        if self.plant == Plant::IdenticalLegsSwapped {
            // PLANT (rung C): the first two legs of one particle at each vertex exchange their half-edges
            for (v, rule) in &vertices {
                let legs = &self.vm.rule_legs[rule];
                if let Some((a, b)) = (0..legs.len())
                    .flat_map(|a| (a + 1..legs.len()).map(move |b| (a, b)))
                    .find(|(a, b)| legs[*a] == legs[*b])
                    && let (Some(x), Some(y)) = (bound.remove(&(*v, a)), bound.remove(&(*v, b)))
                {
                    bound.insert((*v, a), y);
                    bound.insert((*v, b), x);
                    // the edges follow their half-edges
                    for (_, src, tgt) in internal.iter_mut() {
                        for end in [src, tgt] {
                            if *end == (*v, a) {
                                *end = (*v, b);
                            } else if *end == (*v, b) {
                                *end = (*v, a);
                            }
                        }
                    }
                }
            }
        }
        for (v, rule) in &vertices {
            for slot in 0..self.vm.rule_legs[rule].len() {
                if !bound.contains_key(&(*v, slot)) {
                    return Err(refuse("unbound_leg", g, format!("vertex {v} ({rule}) leg {slot}")));
                }
            }
        }
        // loops of a connected graph: internal edges - vertices + 1
        let loops = (internal.len() as i64) - (vertices.len() as i64) + 1;
        if loops < 0 {
            return Err(refuse("dot", g, "negative loop count"));
        }
        // labels of the half-edges: open for external legs, summed for internal ones
        let mut next_sum = 0u32;
        let mut fresh = || {
            next_sum += 1;
            next_sum
        };
        let mut he_labels: BTreeMap<(i64, usize), Vec<Label>> = BTreeMap::new();
        for ((v, slot), he) in &bound {
            let spaces = self
                .particle_slots(&he.particle)
                .ok_or_else(|| refuse("edge_particle", g, format!("particle {} not covered by the block", he.particle)))?;
            let labels = (0..spaces.len())
                .map(|s| match he.class_leg {
                    Some(leg) => Label::Open(OpenLabel { leg, slot: s as u32 }),
                    None => Label::Summed(fresh()),
                })
                .collect();
            he_labels.insert((*v, *slot), labels);
        }
        // the propagators: delta[S](x_source, x_target), S the target end's slot space (a metric replaces it)
        let mut propagators: Vec<ExplicitFactor> = Vec::new();
        for (k, src, tgt) in &internal {
            let ps = &bound[src].particle;
            let pt = &bound[tgt].particle;
            let (ss, st) = (self.particle_slots(ps).expect("covered"), self.particle_slots(pt).expect("covered"));
            if ss.len() != st.len() {
                return Err(refuse("propagator_slots", g, format!("edge {k}: {ps} and {pt} differ in slot count")));
            }
            for s in 0..st.len() {
                if self.dual(&st[s]).as_deref() != Some(ss[s].as_str()) {
                    return Err(refuse(
                        "propagator_slots",
                        g,
                        format!("edge {k} slot {s}: {} and {} are not dual", ss[s], st[s]),
                    ));
                }
                let (xs, xt) = (he_labels[src][s], he_labels[tgt][s]);
                let metric = self
                    .block()
                    .index_spaces
                    .iter()
                    .find(|x| x.name == st[s])
                    .and_then(|x| x.metric.clone());
                propagators.push(ExplicitFactor {
                    head: match metric {
                        Some(m) => Head::Tensor(m),
                        None => Head::Delta(st[s].clone()),
                    },
                    args: vec![xs, xt],
                });
            }
        }
        // the rows per vertex, instantiated
        let mut per_vertex: Vec<VertexRows> = Vec::new();
        for (v, rule) in &vertices {
            let nlegs = self.vm.rule_legs[rule].len();
            let rows: Vec<(Option<u64>, ExplicitNetwork)> = match block.rules.get(rule) {
                Some(entry) => {
                    let mut out = Vec::new();
                    let mut sums: BTreeMap<u32, u32> = BTreeMap::new();
                    for (r, row) in entry.rows.iter().enumerate() {
                        let net = self
                            .vm
                            .row_explicit(rule, r)
                            .map_err(|e| refuse("row_binding", g, format!("{rule} row {r}: {e}")))?;
                        let mut inst = ExplicitNetwork::default();
                        for t in &net.terms {
                            let mut factors = Vec::new();
                            for f in &t.factors {
                                let mut args = Vec::new();
                                for a in &f.args {
                                    args.push(match a {
                                        Label::Open(o) => {
                                            let leg = o.leg as usize;
                                            if leg == 0 || leg > nlegs {
                                                return Err(refuse("row_binding", g, format!("{rule}: leg {leg}")));
                                            }
                                            *he_labels[&(*v, leg - 1)].get(o.slot as usize).ok_or_else(|| {
                                                refuse("row_binding", g, format!("{rule}: leg {leg} slot {}", o.slot))
                                            })?
                                        }
                                        Label::Summed(n) => Label::Summed(*sums.entry(*n).or_insert_with(&mut fresh)),
                                    });
                                }
                                if self.plant == Plant::TransposeGenerator
                                    && self.plant_rule.as_deref() == Some(rule.as_str())
                                    && args.len() == 3
                                    && matches!(&f.head, Head::Tensor(t) if self.block().groups.iter().flatten().any(|g| {
                                        g.heads.as_ref().and_then(|h| h.generator.as_deref()) == Some(t.as_str())
                                    }))
                                {
                                    args.swap(1, 2); // PLANT (rung C): the generator's row and column exchanged
                                }
                                factors.push(ExplicitFactor {
                                    head: f.head.clone(),
                                    args,
                                });
                            }
                            inst.terms.push(ExplicitTerm {
                                coef: t.coef.clone(),
                                params: t.params.clone(),
                                dims: t.dims.clone(),
                                factors,
                            });
                        }
                        out.push((row.label, inst));
                    }
                    if entry.rows.len() > 1 && out.iter().any(|(l, _)| l.is_none()) {
                        return Err(refuse("label_rows_disagree", g, format!("{rule}: a row without label")));
                    }
                    out
                }
                None => {
                    // a rule without an entry: legs without slots, the network 1
                    for slot in 0..nlegs {
                        if !he_labels[&(*v, slot)].is_empty() {
                            return Err(refuse(
                                "rule_without_entry",
                                g,
                                format!("{rule} has legs with slots and no index_model.rules entry"),
                            ));
                        }
                    }
                    vec![(
                        None,
                        ExplicitNetwork {
                            terms: vec![ExplicitTerm {
                                coef: Qi::one(),
                                params: Default::default(),
                                dims: DimFactor::default(),
                                factors: Vec::new(),
                            }],
                        },
                    )]
                }
            };
            per_vertex.push((*v, rule.clone(), rows));
        }
        // the DOT's labels equal the rows
        let mut wanted: BTreeMap<i64, (String, BTreeSet<i64>)> = BTreeMap::new();
        for (v, rule, rows) in &per_vertex {
            if rows.len() > 1 {
                wanted.insert(*v, (rule.clone(), rows.iter().map(|(l, _)| l.expect("labelled") as i64).collect()));
            }
        }
        if let Some(dot_labels) = &dot_labels
            && wanted != dot_labels.occurrences
        {
            return Err(refuse(
                "label_rows_disagree",
                g,
                format!("rows {wanted:?}, DOT labels {:?}", dot_labels.occurrences),
            ));
        }
        // multidegree: the sum of the occurrences' rule maps
        let mut multidegree = Multidegree::default();
        for (_, rule, _) in &per_vertex {
            let md = &self.rule_orders[rule];
            for (o, k) in &md.physical {
                *multidegree.physical.entry(o.clone()).or_insert(0) += k;
            }
            for (o, k) in &md.bookkeeping {
                *multidegree.bookkeeping.entry(o.clone()).or_insert(0) += k;
            }
        }
        // decorations
        let choices: Vec<usize> = per_vertex.iter().map(|(_, _, rows)| rows.len()).collect();
        let total: usize = choices.iter().product();
        let mut decorations = Vec::with_capacity(total);
        let mut index = vec![0usize; per_vertex.len()];
        for _ in 0..total {
            let mut chosen = index.clone();
            if self.plant == Plant::SwapTwoDecorations {
                // PLANT: the first two labelled occurrences of one rule exchange their rows
                let labelled: Vec<usize> = (0..per_vertex.len()).filter(|&k| choices[k] > 1).collect();
                if let Some((&a, &b)) = labelled
                    .iter()
                    .flat_map(|a| labelled.iter().map(move |b| (a, b)))
                    .find(|(a, b)| a < b && per_vertex[**a].1 == per_vertex[**b].1)
                {
                    chosen.swap(a, b);
                }
            }
            let mut terms = vec![ExplicitTerm {
                coef: Qi::one(),
                params: Default::default(),
                dims: DimFactor::default(),
                factors: propagators.clone(),
            }];
            let mut occurrences = Vec::new();
            let mut labels: Monomial = Vec::new();
            for (k, (v, rule, rows)) in per_vertex.iter().enumerate() {
                let (label, _) = &rows[index[k]];
                occurrences.push(Occurrence {
                    vertex: *v,
                    rule: rule.clone(),
                    row: index[k],
                    label: *label,
                });
                if rows.len() > 1 {
                    labels.push((label.expect("labelled"), *v));
                }
                let net = &rows[chosen[k]].1;
                let mut next = Vec::with_capacity(terms.len() * net.terms.len());
                for t in &terms {
                    for u in &net.terms {
                        let mut params = t.params.clone();
                        for (p, e) in &u.params {
                            *params.entry(p.clone()).or_insert(0) += e;
                        }
                        let dims = t
                            .dims
                            .mul(&u.dims)
                            .ok_or_else(|| refuse("overflow", g, "dimension factor overflow"))?;
                        let mut factors = t.factors.clone();
                        factors.extend(u.factors.iter().cloned());
                        next.push(ExplicitTerm {
                            coef: t.coef.mul(&u.coef),
                            params,
                            dims,
                            factors,
                        });
                    }
                }
                terms = next;
            }
            labels.sort();
            let network = ExplicitNetwork { terms };
            let canonical = self.vm.canonical(&network).map_err(|e| NetRefusal {
                name: format!("canonical.{}", e.name()),
                graph: graph.clone(),
                labels: Some(labels.clone()),
                detail: e.context.clone(),
            })?;
            decorations.push(Decoration {
                labels,
                occurrences,
                network,
                canonical,
            });
            // next index (odometer)
            for k in (0..index.len()).rev() {
                index[k] += 1;
                if index[k] < choices[k] {
                    break;
                }
                index[k] = 0;
            }
        }
        decorations.sort_by(|a, b| a.labels.cmp(&b.labels));
        Ok(GraphNets {
            graph: graph.clone(),
            class: class.to_owned(),
            loops: loops as u32,
            model_fingerprint,
            legs,
            multidegree,
            decorations,
            vertices: per_vertex.iter().map(|(v, r, rows)| (*v, r.clone(), rows.len())).collect(),
        })
    }
}

/// The `networks.jsonl` lines of a graph.
pub fn networks_lines(m: &NetModel, g: &GraphNets) -> Vec<NetworksLine> {
    g.decorations
        .iter()
        .map(|d| NetworksLine {
            class: g.class.clone(),
            graph: g.graph.clone(),
            loops: g.loops,
            model_fingerprint: g.model_fingerprint.clone(),
            model_file_sha256: m.scheme.model_sha256.clone(),
            index_model_sha256: m.fingerprint.clone(),
            labels: d.labels.clone(),
            occurrences: d.occurrences.clone(),
            legs: g.legs.clone(),
            multidegree: g.multidegree.clone(),
            network: network_json(&d.canonical),
        })
        .collect()
}

/// The JSON of a canonical network.
pub fn network_json(c: &CanonicalNetwork) -> NetworkJson {
    let label = |l: &Label| match l {
        Label::Open(o) => LabelRef::Open { leg: o.leg, slot: o.slot },
        Label::Summed(n) => LabelRef::Sum(*n),
    };
    NetworkJson {
        zero: c.is_zero(),
        sha256: c.sha256(),
        canonical: String::from_utf8(c.to_bytes()).expect("utf-8"),
        terms: c
            .terms
            .iter()
            .map(|t| {
                let mut content = BTreeMap::new();
                let factors = t
                    .factors
                    .iter()
                    .map(|f| match &f.head {
                        Head::Tensor(name) => {
                            *content.entry(name.clone()).or_insert(0u32) += 1;
                            NetFactor {
                                head: name.clone(),
                                space: None,
                                args: f.args.iter().map(label).collect(),
                            }
                        }
                        Head::Delta(s) => NetFactor {
                            head: "delta".into(),
                            space: Some(s.clone()),
                            args: f.args.iter().map(label).collect(),
                        },
                    })
                    .collect();
                NetTerm {
                    coef: t.coef.clone(),
                    params: t.params.clone(),
                    dims_number: t.dims.number,
                    dims_symbols: t.dims.symbols.clone(),
                    factors,
                    content,
                }
            })
            .collect(),
    }
}
