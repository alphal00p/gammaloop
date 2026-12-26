//! The reader of record sets as GammaLoop's `renormalize` command writes them
//! (record schema [`RECORD_SCHEMA`]): the class data of order `l >= 1`,
//! graphs with inserted vertices of lower orders included, through the
//! port's one record reader ([`RecordSource`]).
//!
//! # Layout read
//!
//! A back-end work directory (the oracle driver's `gammaloop_order<l>/`):
//! exactly one written model file `model_<digest>.json` (the file the graphs
//! were generated from and the engine evaluated), and `sets/<hash>/` with
//! `records.jsonl` (one record per graph: `id`, `status`, `loops`, `keys` as
//! a list of `{r, k, value}`, `legs` (edge, half-edge, momentum, flow,
//! particle), `checks`, `key_form`, the run fields) and `dots/<id>.dot` (the
//! generated graph; its external edges carry their external index, the class
//! leg). Several work directories (one per class run) are read together;
//! their model files must be the same bytes.
//!
//! # What the reader does
//!
//! Every graph (a `dots/<id>.dot`) must have exactly one record of status
//! `ok` (two different records of one id, a record without its graph, a
//! graph without its record: refused); its class is the fields of its
//! external legs in the order of their external index (the written model's
//! reverse map: particle -> field; an outgoing leg (the dot's `external`
//! state `outgoing`, its stub the edge's target) is the incoming
//! antiparticle: the field and component of the edge particle's `antiname`);
//! its legs are the record's, each with the class leg of its edge (the
//! particle of the record's leg and of the graph's edge must agree, and the
//! record's `flow` must be the graph's direction: `sink` (the momentum enters
//! the graph, as the engine's writer states it) for an incoming leg, `source`
//! for an outgoing one; the momentum's sign is read from `flow`). The records become a bundle of [`RecordSource`]
//! (`graphs.json` per class, one record per graph) that carries the record's
//! id, its loop count and the order of the read: [`RecordSource`] translates
//! every key in the canonical form of summed labels
//! ([`crate::summed_labels`]; the engine's key forms `bmhv_canonical/1`,
//! `raw_dummies_renamed/1` and `raw` are canonicalised when read, the form
//! [`crate::summed_labels::KEY_FORM`] must already be it) and in the units of
//! the order ([`crate::forest_keys::package_keys_at`]: a graph of `L` loops
//! with inserted vertices of total loop order `l - L`).
//!
//! Refused by name with the record's id, never skipped: a record of another schema, a status other than `ok`, run
//! fields other than the ones the oracle's back-end runs with ([`RUN_FIELDS`]), engine checks missing or raised
//! (`logarithm` alone, `master_constant`, `float`: the port decides none of them on canonical values;
//! `auxiliary_mass`, alone or with `logarithm`, is read under C9: [`crate::forest_keys::split_nonlocal`], every
//! mass-dependent coefficient decided zero when the class is read, a survivor refuses the class), a key form it
//! does not know, a key listed twice, a loop count outside `1..=l`, records of different binaries, a leg that
//! disagrees with the graph, a declared constant at a key THE raw rule does not admit (every key whatever the
//! flags say: `forest_keys::raw_key_check` under the class's ghost number and the graph's loops). The engine's
//! records carry no witness C12 (no key with `r >= 1` on an ordinary graph): it is a witness, not a refusal (the
//! project's rule for engine records: record it when cheap, do not refuse on it); the source accepts its absence
//! with that reason ([`RecordSource::accept_absent_c12`]) and the reader reports it.

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    path::{Path, PathBuf},
};

use sha2::{Digest, Sha256};

use crate::{
    direct_completion::journal_path,
    records_read::{read_records_file, scheme_of_files},
    forest_keys::{BLOCKS_KEY_FORM, C9_FLAG, C9_WITH, KeyError, RecordSource},
    model_equivalence::{ModelAdmission, RecordRules, VertexLeg, VertexRule},
    native_enumeration::{
        NativeCompleteness, NativeContext, RecordFacts, check_class_native, dot_content,
        dot_sha256, relabelling_of,
    },
    spec::Model,
    summed_labels::KEY_FORM,
};

/// The record schema the reader reads.
pub const RECORD_SCHEMA: &str = "gammaloop.renormalize.record/1";

/// The run fields of a record and their required values (the oracle's
/// `gammaloop_backend.RUN_FIELDS`); `depth_margin` absent counts as `0`. How the
/// record writes couplings depends on its key form ([`coupling_field`]).
pub const RUN_FIELDS: [(&str, &str); 3] = [
    ("lorentz_scheme", "\"bmhv\""),
    ("record_level", "\"elements\""),
    ("depth_margin", "0"),
];

/// The coupling field a record of key form `form` must carry and its value: the new engine
/// (`BLOCKS_KEY_FORM`) writes every coupling in the model's input parameters before the forest
/// (`couplings` = `input_parameters`; it refuses `--symbolic-couplings`); the older forms
/// ([`ENGINE_KEY_FORMS`], [`KEY_FORM`]) were read with the coupling symbols kept
/// (`symbolic_couplings` = true). The direct form ([`crate::direct::DIRECT_KEY_FORM`]) is refused
/// by name (`DirectOnComponentRoute`: the direct mode is deleted on the component route). Any other
/// form is refused, never routed by a fallback.
///
/// # Errors
///
/// `DirectOnComponentRoute`; a key form the reader does not know.
pub fn coupling_field(form: &str) -> Result<(&'static str, &'static str), String> {
    if form == crate::direct::DIRECT_KEY_FORM {
        Err(crate::direct::DirectError::DirectOnComponentRoute { what: "the engine sets' coupling field".into() }
            .to_string())
    } else if form == BLOCKS_KEY_FORM {
        Ok(("couplings", "\"input_parameters\""))
    } else if form == KEY_FORM || ENGINE_KEY_FORMS.contains(&form) {
        Ok(("symbolic_couplings", "true"))
    } else {
        Err(format!("key form {form:?}, not one the reader knows"))
    }
}

/// The engine's flags of a record's pole keys (all must be present and false).
pub const CHECK_FLAGS: [&str; 4] = ["auxiliary_mass", "logarithm", "master_constant", "float"];

/// The key forms of the engine's records that the reader canonicalises.
pub const ENGINE_KEY_FORMS: [&str; 3] = ["bmhv_canonical/1", "raw_dummies_renamed/1", "raw"];

/// The loop ratio `m/c` of the engine's records: GammaLoop's default normalisation (no additional
/// normalisation in the run's settings).
pub const ENGINE_LOOP_RATIO: &str = "-1";

/// Why a missing C12 witness is accepted.
pub const ABSENT_C12: &str = "records of schema gammaloop.renormalize.record/1 carry no C12 witness; \
     C12 (no key with r >= 1 on an ordinary graph) is a witness recorded when cheap, not a refusal";

/// One class of the sets.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct EngineClass {
    /// The record ids in position order.
    pub ids: Vec<String>,
    /// Loop count -> number of graphs.
    pub loops: BTreeMap<u32, usize>,
    /// Component tuples (one particle per leg) -> number of graphs.
    pub tuples: BTreeMap<Vec<String>, usize>,
}

/// Record sets read for one order.
#[derive(Clone, Debug)]
pub struct EngineSets {
    /// The order of the data.
    pub order: u32,
    /// The written model file (text) the records were made with.
    pub model_json: String,
    /// Its sha256.
    pub model_sha256: String,
    /// The binary of every record (`gammaloop_id`).
    pub gammaloop_id: String,
    /// The key forms of the records as written, with their counts.
    pub key_forms: BTreeMap<String, usize>,
    /// Class (fields in leg order) -> its graphs.
    pub classes: BTreeMap<Vec<String>, EngineClass>,
    /// The class data as a bundle of records (crate-private: what the
    /// admission and the completeness decided on is what
    /// [`EngineSets::source`] serves; read it with [`EngineSets::bundle`]).
    pub(crate) bundle: BTreeMap<String, BTreeMap<String, String>>,
    /// Record id -> the vertex rule of every vertex of its graph (the dot's
    /// `interaction`, `interaction_id`), or why the graph does not show them
    /// ([`vertex_rules`]).
    pub(crate) record_rules: BTreeMap<String, RecordRules>,
    /// Record id -> the names its keys' values use (`UFO::{}::<name>`,
    /// [`value_names`]): the admission checks the couplings among them
    /// against the rules the record's graph names.
    pub(crate) record_couplings: BTreeMap<String, BTreeSet<String>>,
    /// Record id -> the graph of its dot at slot level ([`record_graph`]), or
    /// why it cannot be read.
    pub(crate) record_graphs: BTreeMap<String, Result<RecordGraph, String>>,
    /// Record id -> what the native completeness check reads of it (class,
    /// tuple, loops, the sha256 of its own DOT in canonical form, its
    /// relabelling and, for a relabelled record, its DOT's content).
    pub(crate) record_facts: BTreeMap<String, RecordFacts>,
    /// A group record's pseudo-id -> its members' ids (their facts are in
    /// [`EngineSets::record_facts`]): the completeness of a group is that of
    /// its members.
    pub(crate) group_members: BTreeMap<String, Vec<String>>,
    /// Class -> its completeness record ([`EngineSets::check_completeness`],
    /// against the native generator); at order `>= 2` [`EngineSets::source`]
    /// refuses every class without it.
    pub(crate) completeness: BTreeMap<Vec<String>, NativeCompleteness>,
}

/// A generated graph read from its dot at slot level: its vertices with the
/// rule each was built from, its lines as pairs of (vertex, slot) (the slot is
/// the leg position in the rule's particle list, the dot's `source_slot` and
/// `target_slot`), its external legs as (external index, (vertex, slot)).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordGraph {
    /// Vertex name and rule, in the order of the node statements.
    pub vertices: Vec<(String, String)>,
    /// Lines: (source end, target end), each (vertex position, slot).
    pub lines: Vec<((usize, usize), (usize, usize))>,
    /// External legs: (external index, (vertex position, slot)).
    pub externals: Vec<(usize, (usize, usize))>,
}

/// The slot-level graph of a generated graph (`dot`): every node statement
/// with `interaction` is a vertex; every edge between two vertices is a line
/// (its `source_slot`, `target_slot` required); every edge from an invisible
/// stub carries `external` with its index and ends on a vertex slot.
///
/// # Errors
///
/// What cannot be read, named (a vertex without its rule, an edge without
/// its slots, an endpoint that is no node).
pub fn record_graph(dot: &str) -> Result<RecordGraph, String> {
    let mut vertices: Vec<(String, String)> = Vec::new();
    let mut stubs: BTreeSet<String> = BTreeSet::new();
    let mut edges: Vec<&str> = Vec::new();
    for line in dot.lines() {
        let t = line.trim();
        let head = t.split('[').next().unwrap_or_default();
        if head.contains("->") {
            edges.push(t);
            continue;
        }
        let name = head.trim();
        if !t.contains('[') || name.is_empty() || matches!(name, "graph" | "node" | "edge") {
            continue;
        }
        if attribute(t, "style").as_deref() == Some("invis") {
            stubs.insert(name.to_owned());
            continue;
        }
        let rule = attribute(t, "interaction")
            .filter(|r| !r.is_empty())
            .ok_or_else(|| format!("vertex {name} without its rule"))?;
        vertices.push((name.to_owned(), rule));
    }
    let pos = |v: &str| vertices.iter().position(|(n, _)| n == v);
    let mut lines = Vec::new();
    let mut externals = Vec::new();
    for t in edges {
        let head = t.split('[').next().unwrap_or_default();
        let (a, b) = head.split_once("->").unwrap_or_default();
        let (a, b) = (a.trim(), b.trim());
        let slot = |n: &str| -> Result<usize, String> {
            attribute(t, n)
                .and_then(|x| x.parse().ok())
                .ok_or_else(|| format!("edge {a} -> {b} without {n}"))
        };
        match (pos(a), pos(b), stubs.contains(a), stubs.contains(b)) {
            (Some(i), Some(j), _, _) => {
                lines.push(((i, slot("source_slot")?), (j, slot("target_slot")?)));
            }
            (None, Some(j), true, _) | (Some(j), None, _, true) => {
                let ext = attribute(t, "external").unwrap_or_default();
                let doc: serde_json::Value = serde_json::from_str(&ext)
                    .map_err(|e| format!("edge {a} -> {b}: external {ext}: {e}"))?;
                let index = doc["index"]
                    .as_u64()
                    .ok_or_else(|| format!("edge {a} -> {b}: external without an index"))?
                    as usize;
                let s = if pos(b).is_some() {
                    slot("target_slot")?
                } else {
                    slot("source_slot")?
                };
                externals.push((index, (j, s)));
            }
            _ => {
                return Err(format!(
                    "edge {a} -> {b}: an endpoint that is no vertex or stub"
                ));
            }
        }
    }
    if vertices.is_empty() {
        return Err("no vertex".into());
    }
    externals.sort_unstable();
    Ok(RecordGraph {
        vertices,
        lines,
        externals,
    })
}

impl EngineSets {
    /// The class data as read (`bundle[class dir][file]`).
    pub fn bundle(&self) -> &BTreeMap<String, BTreeMap<String, String>> {
        &self.bundle
    }

    /// Record id -> the vertex rules of its graph ([`vertex_rules`]).
    pub fn record_rules(&self) -> &BTreeMap<String, RecordRules> {
        &self.record_rules
    }

    /// Record id -> the names its keys' values use ([`value_names`]).
    pub fn record_couplings(&self) -> &BTreeMap<String, BTreeSet<String>> {
        &self.record_couplings
    }

    /// Record id -> its graph at slot level ([`record_graph`]).
    pub fn record_graphs(&self) -> &BTreeMap<String, Result<RecordGraph, String>> {
        &self.record_graphs
    }

    /// Class -> its completeness record ([`EngineSets::check_completeness`]).
    pub fn completeness(&self) -> &BTreeMap<Vec<String>, NativeCompleteness> {
        &self.completeness
    }

    /// A CONTROL: a copy of the sets with every key of the class `class`
    /// negated (the graphs, the admission and the completeness unchanged),
    /// for tests that must see an identity fail. Nothing else of the data can
    /// be changed after reading.
    ///
    /// # Errors
    ///
    /// A class the sets do not hold; a record that cannot be read.
    pub fn control_negated(&self, class: &[String]) -> Result<Self, KeyError> {
        let mut out = self.clone();
        let files = out
            .bundle
            .get_mut(&class.join("_"))
            .ok_or_else(|| rec_err(format!("control: no class {}", class.join(" "))))?;
        for (f, t) in files.iter_mut() {
            if f == "graphs.json" {
                continue;
            }
            let mut v: serde_json::Value =
                serde_json::from_str(t).map_err(|e| rec_err(format!("control: {f}: {e}")))?;
            for (_, x) in v["keys"]
                .as_object_mut()
                .ok_or_else(|| rec_err(format!("control: {f}: no keys")))?
                .iter_mut()
            {
                *x = serde_json::json!(format!("-({})", x.as_str().unwrap_or("0")));
            }
            *t = v.to_string();
        }
        Ok(out)
    }

    /// The number of records read.
    pub fn records(&self) -> usize {
        self.classes.values().map(|c| c.ids.len()).sum()
    }

    /// The port's record source of the sets: [`RecordSource::from_bundle`]
    /// with the engine's loop ratio and the absent C12 witness accepted with
    /// its reason ([`ABSENT_C12`]). The records must have been made with the
    /// loop's own insertion model of their order, `own_model_json` (the text
    /// of the loop's `models/order<L>.json`), or with a file that is the same
    /// model by value, rule by rule: records of another model are refused by
    /// name, never read ([`crate::order_loop::records_of_own_model`]).
    ///
    /// # Errors
    ///
    /// Records of another model; the model file's errors.
    pub fn source<'m>(
        &self,
        model: &'m Model,
        own_model_json: &str,
    ) -> Result<RecordSource<'m>, KeyError> {
        self.admission(own_model_json)?;
        if self.order >= 2 {
            let open: Vec<String> = self
                .classes
                .keys()
                .filter(|c| !self.completeness.contains_key(*c))
                .map(|c| c.join(" "))
                .collect();
            if !open.is_empty() {
                return Err(rec_err(format!(
                    "engine sets of order {}: the completeness of the class(es) {} against their \
                     graph enumeration is not checked (EngineSets::check_completeness); a class \
                     is never read without it",
                    self.order,
                    open.join(", ")
                )));
            }
        }
        let mut src =
            RecordSource::from_admitted_bundle(model, &self.model_json, self.bundle.clone())?
                .with_loop_ratio(ENGINE_LOOP_RATIO)?;
        src.accept_absent_c12(ABSENT_C12);
        // a class read in its records' leg order: the sign of that order against the model's canonical
        // order of the class, the one rule [`crate::forest_keys::leg_order_sign`]
        // ([`RecordSource::set_leg_order`]); the native generator writes the class in the order the run
        // asked for (the plan's, the model's canonical order: the identity, sign +1)
        for class in self.completeness.keys() {
            let canonical = crate::classes::canonical(model, class);
            let map = leg_map(class, &canonical).map_err(rec_err)?;
            src.set_leg_order(class, &map)?;
        }
        Ok(src)
    }
}

/// The map of a record's leg list `record` (fields per external index) onto
/// the model's order `canonical` of the same fields: `map[k]` is the
/// canonical leg carrying `record[k]`'s field. Refused: different fields, and
/// a map that is not unique (a field on several legs in different places).
///
/// # Errors
///
/// As above, naming both lists.
pub fn leg_map(record: &[String], canonical: &[String]) -> Result<Vec<usize>, String> {
    let bad = |why: &str| {
        format!(
            "the records' legs ({}) and the model's order ({}): {why}",
            record.join(" "),
            canonical.join(" ")
        )
    };
    let mut a = record.to_vec();
    let mut b = canonical.to_vec();
    a.sort();
    b.sort();
    if a != b {
        return Err(bad("not the same fields"));
    }
    let mut map = Vec::with_capacity(record.len());
    for (k, f) in record.iter().enumerate() {
        let at: Vec<usize> = (0..canonical.len())
            .filter(|&j| &canonical[j] == f)
            .collect();
        if at.len() > 1 {
            let mine: Vec<usize> = (0..record.len()).filter(|&j| &record[j] == f).collect();
            if mine != at {
                return Err(bad(&format!(
                    "the field {f} is on several legs in different places: the map is not unique"
                )));
            }
            map.push(k);
        } else {
            map.push(at[0]);
        }
    }
    Ok(map)
}

impl EngineSets {
    /// The admission of the sets' model against the loop's own insertion
    /// model of the order, `own_model_json`
    /// ([`crate::model_equivalence::admit_records_model`]): the same model by
    /// value, or a superset model whose extra rules no record uses (checked
    /// record by record from [`EngineSets::record_rules`]).
    ///
    /// # Errors
    ///
    /// The refusal, every violated condition named.
    pub fn admission(&self, own_model_json: &str) -> Result<ModelAdmission, KeyError> {
        crate::model_equivalence::admit_records_model(
            own_model_json,
            &self.model_json,
            &self.record_rules,
            &self.record_couplings,
        )
        .map_err(|e| KeyError::Record(e.to_string()))
    }
}

impl EngineSets {
    /// The record source WITHOUT the completeness check of order `>= 2`
    /// (the admission of the records' model is still decided): only for
    /// tests of the record translation on synthetic graphs that have no
    /// enumeration. What it serves is not admitted class data; the
    /// hand-over of the order loop reads sets through [`EngineSets::source`].
    ///
    /// # Errors
    ///
    /// As [`EngineSets::source`] without the completeness refusal.
    #[doc(hidden)]
    pub fn source_without_completeness<'m>(
        &self,
        model: &'m Model,
        own_model_json: &str,
    ) -> Result<RecordSource<'m>, KeyError> {
        self.admission(own_model_json)?;
        let mut src =
            RecordSource::from_admitted_bundle(model, &self.model_json, self.bundle.clone())?
                .with_loop_ratio(ENGINE_LOOP_RATIO)?;
        src.accept_absent_c12(ABSENT_C12);
        Ok(src)
    }

    /// The completeness of every class of the sets against the NATIVE
    /// generator ([`crate::native_enumeration::check_class_native`]): the
    /// graphs of each class generated in process from the records' own model
    /// file (`ctx`, built from [`EngineSets::model_json`]: the same bytes) with
    /// the port's selection, after the check of the generator identity against
    /// the run's plan. Every class of the sets is checked; the records are
    /// stored in [`EngineSets::completeness`] only when every class passes.
    ///
    /// # Errors
    ///
    /// A context of another model; every refused class, by name.
    pub fn check_completeness(
        &mut self,
        ctx: &NativeContext,
    ) -> Result<Vec<NativeCompleteness>, KeyError> {
        if ctx.scheme.model_sha256 != self.model_sha256 {
            return Err(rec_err(format!(
                "the native enumeration was asked of the model {}, the records' model is {}: refused",
                ctx.scheme.model_sha256, self.model_sha256
            )));
        }
        if ctx.order != self.order {
            return Err(rec_err(format!(
                "the native enumeration of order {}, the sets are of order {}",
                ctx.order, self.order
            )));
        }
        // the classes in parallel (rayon's pool; within a class the tuples one after the other)
        use rayon::prelude::*;
        let results: Vec<Result<NativeCompleteness, String>> = self
            .classes
            .par_iter()
            .map(|(class, c)| {
                // a group record stands for its members
                let ids: Vec<&String> = c
                    .ids
                    .iter()
                    .flat_map(|id| match self.group_members.get(id) {
                        Some(m) => m.iter().collect::<Vec<_>>(),
                        None => vec![id],
                    })
                    .collect();
                let facts: BTreeMap<String, RecordFacts> = ids
                    .iter()
                    .filter_map(|id| {
                        self.record_facts
                            .get(*id)
                            .map(|f| ((*id).clone(), f.clone()))
                    })
                    .collect();
                if facts.len() != ids.len() {
                    return Err(format!(
                        "class {}: {} of {} records without their facts (or listed twice)",
                        class.join(" "),
                        ids.len() - facts.len(),
                        ids.len()
                    ));
                }
                check_class_native(ctx, class, &facts)
            })
            .collect();
        let mut out = Vec::new();
        let mut refused = Vec::new();
        for r in results {
            match r {
                Ok(x) => out.push(x),
                Err(e) => refused.push(e),
            }
        }
        if !refused.is_empty() {
            return Err(rec_err(refused.join(" | ")));
        }
        for r in &out {
            self.completeness.insert(r.class.clone(), r.clone());
        }
        Ok(out)
    }

    /// What the completeness check reads of each record.
    pub fn record_facts(&self) -> &BTreeMap<String, RecordFacts> {
        &self.record_facts
    }
}

/// The vertices of a generated graph (`dot`) and the vertex rule each was
/// built from: every endpoint of an edge that is not an invisible external
/// stub (`style=invis`) is a vertex; its node statement must carry
/// `interaction="<rule>"` (and may carry `interaction_id`). A vertex without
/// a node statement or without `interaction`: the graph does not show its
/// rules (`Err`, with the vertex named). Every line end at a vertex is one of
/// its legs ([`VertexLeg`]: the line's `particle`, its `source_slot` or
/// `target_slot`); a line end without them: `Err`, named.
pub fn vertex_rules(dot: &str) -> RecordRules {
    let mut nodes: BTreeMap<String, String> = BTreeMap::new();
    let mut endpoints: BTreeSet<String> = BTreeSet::new();
    let mut edges: Vec<(String, String, &str)> = Vec::new();
    for line in dot.lines() {
        let t = line.trim();
        let head = t.split('[').next().unwrap_or_default();
        if let Some((a, b)) = head.split_once("->") {
            endpoints.insert(a.trim().to_owned());
            endpoints.insert(b.trim().to_owned());
            edges.push((a.trim().to_owned(), b.trim().to_owned(), t));
            continue;
        }
        let name = head.trim();
        if !t.contains('[') || name.is_empty() || matches!(name, "graph" | "node" | "edge") {
            continue;
        }
        if nodes.insert(name.to_owned(), t.to_owned()).is_some() {
            return Err(format!("node {name} declared twice"));
        }
    }
    let mut out = Vec::new();
    for v in &endpoints {
        let Some(stmt) = nodes.get(v) else {
            return Err(format!("vertex {v} has no node statement"));
        };
        if attribute(stmt, "style").as_deref() == Some("invis") {
            continue;
        }
        let rule = attribute(stmt, "interaction")
            .filter(|r| !r.is_empty())
            .ok_or_else(|| format!("vertex {v} without its rule (no interaction attribute)"))?;
        let index = match attribute(stmt, "interaction_id") {
            None => None,
            Some(i) => Some(
                i.parse::<usize>()
                    .map_err(|_| format!("vertex {v}: interaction_id {i}"))?,
            ),
        };
        let mut legs = Vec::new();
        for (a, b, t) in &edges {
            for (end, ends_here, slot_name) in [(a, false, "source_slot"), (b, true, "target_slot")]
            {
                if end != v {
                    continue;
                }
                let particle = attribute(t, "particle")
                    .filter(|p| !p.is_empty())
                    .ok_or_else(|| format!("edge {a} -> {b} at vertex {v} without its particle"))?;
                let slot = attribute(t, slot_name)
                    .and_then(|x| x.parse::<usize>().ok())
                    .ok_or_else(|| {
                        format!("edge {a} -> {b} at vertex {v} without its {slot_name}")
                    })?;
                legs.push(VertexLeg {
                    slot,
                    particle,
                    ends_here,
                });
            }
        }
        out.push(VertexRule {
            vertex: v.clone(),
            rule,
            index,
            legs,
        });
    }
    if out.is_empty() {
        return Err("no vertex".into());
    }
    Ok(out)
}

/// The names a record's keys' values use as `UFO::{}::<name>` (couplings
/// and parameters of the records' model; the admission keeps the couplings).
pub fn value_names(rec: &serde_json::Value) -> BTreeSet<String> {
    const HEAD: &str = "UFO::{}::";
    let mut out = BTreeSet::new();
    for k in rec["keys"].as_array().into_iter().flatten() {
        let Some(v) = k["value"].as_str() else {
            continue;
        };
        let mut rest = v;
        while let Some(i) = rest.find(HEAD) {
            rest = &rest[i + HEAD.len()..];
            let end = rest
                .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
                .unwrap_or(rest.len());
            if end > 0 {
                out.insert(rest[..end].to_owned());
            }
            rest = &rest[end..];
        }
    }
    out
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .fold(String::new(), |mut s, b| {
            let _ = write!(s, "{b:02x}");
            s
        })
}

fn rec_err(text: impl Into<String>) -> KeyError {
    KeyError::Record(text.into())
}

/// An external edge of a generated graph: external index, the particle of
/// the edge, whether the leg is incoming (the dot's `external` state
/// `incoming`: the stub is the edge's source) or outgoing (`outgoing`: the
/// stub is the edge's target).
#[derive(Clone, Debug, PartialEq, Eq)]
struct External {
    index: usize,
    particle: String,
    incoming: bool,
}

/// The value of `name="..."` (a quoted attribute with `\"` escapes) or
/// `name=...` (up to `,` or `]`) in a dot attribute list.
fn attribute(line: &str, name: &str) -> Option<String> {
    let mut search = 0;
    while let Some(at) = line[search..].find(name) {
        let start = search + at;
        search = start + name.len();
        let before = line[..start].chars().last();
        if !matches!(before, Some('[' | ' ' | ',')) || !line[search..].starts_with('=') {
            continue;
        }
        let rest = &line[search + 1..];
        if let Some(q) = rest.strip_prefix('"') {
            let mut out = String::new();
            let mut chars = q.chars();
            while let Some(c) = chars.next() {
                match c {
                    '\\' => out.push(chars.next()?),
                    '"' => return Some(out),
                    c => out.push(c),
                }
            }
            return None;
        }
        let end = rest.find([',', ']']).unwrap_or(rest.len());
        return Some(rest[..end].trim().to_owned());
    }
    None
}

/// The external edges of a dot file: edge id -> (external index, particle,
/// direction). The direction is the `external` attribute's `state`
/// (`incoming` or `outgoing`, anything else refused) and must agree with the
/// side of the edge the invisible stub `ext<index>` is on: `ext -> v` for an
/// incoming leg, `v -> ext` for an outgoing one.
fn externals(dot: &str, id: &str) -> Result<BTreeMap<i64, External>, String> {
    let mut out = BTreeMap::new();
    let mut indices = BTreeSet::new();
    for line in dot.lines() {
        let Some(ext) = attribute(line, "external") else {
            continue;
        };
        if ext == "null" {
            continue;
        }
        let doc: serde_json::Value =
            serde_json::from_str(&ext).map_err(|e| format!("graph {id}: external {ext}: {e}"))?;
        let index = doc["index"]
            .as_u64()
            .ok_or_else(|| format!("graph {id}: external without an index: {ext}"))?
            as usize;
        let incoming = match doc["state"].as_str() {
            Some("incoming") => true,
            Some("outgoing") => false,
            _ => {
                return Err(format!(
                    "graph {id}: external {index} in state {} (incoming or outgoing)",
                    doc["state"]
                ));
            }
        };
        let stub = doc["name"]
            .as_str()
            .ok_or_else(|| format!("graph {id}: external {index} without a name"))?;
        let head = line.split('[').next().unwrap_or_default();
        let (a, b) = head
            .split_once("->")
            .map(|(a, b)| (a.trim(), b.trim()))
            .ok_or_else(|| format!("graph {id}: external {index} on a line without an edge"))?;
        if (incoming && a != stub) || (!incoming && b != stub) {
            return Err(format!(
                "graph {id}: external {index} in state {} on the edge {a} -> {b} (the stub {stub} must be its {})",
                doc["state"],
                if incoming { "source" } else { "target" }
            ));
        }
        let edge: i64 = attribute(line, "id")
            .and_then(|x| x.parse().ok())
            .ok_or_else(|| format!("graph {id}: external {index} without an edge id"))?;
        let particle = attribute(line, "particle")
            .ok_or_else(|| format!("graph {id}: external {index} without a particle"))?;
        if !indices.insert(index)
            || out
                .insert(
                    edge,
                    External {
                        index,
                        particle,
                        incoming,
                    },
                )
                .is_some()
        {
            return Err(format!("graph {id}: external {index} or edge {edge} twice"));
        }
    }
    if out.is_empty() {
        return Err(format!("graph {id}: no external edge"));
    }
    if indices.iter().copied().ne(0..indices.len()) {
        return Err(format!("graph {id}: external indices {indices:?}"));
    }
    Ok(out)
}

/// The field `external_space` of a record of [`BLOCKS_KEY_FORM`]: absent or
/// `d_dimensional` is read; `four_dimensional` (the external legs taken in four
/// dimensions: the hatted dependence on the external momenta is not in the keys)
/// is refused by name, since the fits need the full dependence; any other value is
/// refused.
fn external_space(rec: &serde_json::Value) -> Result<(), String> {
    match rec.get("external_space").and_then(|v| v.as_str()) {
        None if rec
            .get("external_space")
            .is_none_or(serde_json::Value::is_null) =>
        {
            Ok(())
        }
        Some("d_dimensional") => Ok(()),
        Some("four_dimensional") => Err(
            "external_space four_dimensional: the keys lack the hatted dependence on the external \
             momenta that the fits need (refused, not read)"
                .to_owned(),
        ),
        _ => Err(format!("external_space {}", rec["external_space"])),
    }
}

/// What one record becomes: (class, component tuple, loops, record for the bundle).
type Converted = (Vec<String>, Vec<String>, u32, serde_json::Value);

/// One record of the sets as a record of [`RecordSource`] (without its
/// position), or why it is refused.
fn convert(
    rec: &serde_json::Value,
    dot: &str,
    (particle_field, antiname, ghosts): (&BTreeMap<String, String>, &BTreeMap<String, String>, &BTreeMap<String, i64>),
    order: u32,
) -> Result<Converted, String> {
    let id = rec["id"].as_str().unwrap_or("?");
    if rec["schema"].as_str() != Some(RECORD_SCHEMA) {
        return Err(format!("schema {}, not {RECORD_SCHEMA}", rec["schema"]));
    }
    if rec["status"].as_str() != Some("ok") {
        return Err(format!(
            "status {} ({})",
            rec["status"],
            rec.get("refusal")
                .or_else(|| rec.get("error"))
                .map(|v| v.to_string())
                .unwrap_or_default()
        ));
    }
    let form = rec["key_form"].as_str().unwrap_or("raw");
    // the direct form is refused by name (the direct mode is deleted on the component route); a tagged record
    // carrying a direct field likewise
    if form == crate::direct::DIRECT_KEY_FORM {
        return Err(crate::direct::DirectError::DirectOnComponentRoute { what: format!("engine record {id}") }
            .to_string());
    }
    if let Some(f) = crate::direct_admission::DIRECT_FIELDS
        .iter()
        .find(|f| rec.get(**f).is_some())
    {
        return Err(crate::direct::DirectError::DirectFieldOnTaggedRecord {
            form: form.to_owned(),
            field: (*f).to_owned(),
        }
        .to_string());
    }
    let (coupling_name, coupling_value) = coupling_field(form)?;
    for (name, want) in RUN_FIELDS
        .into_iter()
        .map(|(n, v)| (n, v.to_owned()))
        .chain([(coupling_name, coupling_value.to_owned())])
    {
        let got = match rec.get(name) {
            None if name == "depth_margin" => "0".to_owned(),
            None => "null".to_owned(),
            Some(v) => v.to_string(),
        };
        if got != want {
            return Err(format!("run field {name} = {got}, the reader reads {want}"));
        }
    }
    let mut flags = serde_json::Map::new();
    let mut raised = Vec::new();
    for f in CHECK_FLAGS {
        match rec["checks"][f].as_bool() {
            Some(v) => {
                flags.insert(f.to_owned(), serde_json::Value::Bool(v));
                if v {
                    raised.push(f);
                }
            }
            None => return Err(format!("engine check {f} missing")),
        }
    }
    // C9: a record flagged `auxiliary_mass` (with or without `logarithm`) is read; its keys are split
    // and every mass-dependent coefficient decided zero when the class is read
    // (forest_keys::RecordSource, `local_keys`); every other raised flag refuses
    let c9 = raised.contains(&C9_FLAG) && raised.iter().all(|f| *f == C9_FLAG || *f == C9_WITH);
    if !raised.is_empty() && !c9 {
        return Err(format!(
            "the engine flags the pole keys with {}",
            raised.join(", ")
        ));
    }
    flags.insert("clean".into(), serde_json::Value::Bool(raised.is_empty()));
    let key_form = if form == KEY_FORM {
        KEY_FORM
    } else if form == BLOCKS_KEY_FORM {
        // the new engine's building blocks: kept, the source reads them in their own units
        // (forest_keys::package_keys_blocks)
        external_space(rec)?;
        BLOCKS_KEY_FORM
    } else if ENGINE_KEY_FORMS.contains(&form) {
        // every key not written in KEY_FORM is canonicalised by the source when read
        "canonical"
    } else {
        return Err(format!("key form {form:?}, not one the reader knows"));
    };
    let loops = rec["loops"]
        .as_u64()
        .filter(|l| (1..=u64::from(order)).contains(l))
        .ok_or_else(|| format!("loop count {} at order {order}", rec["loops"]))?
        as u32;
    let mut keys = serde_json::Map::new();
    for k in rec["keys"].as_array().ok_or_else(|| "no keys".to_owned())? {
        let (Some(r), Some(kk), Some(v)) = (k["r"].as_i64(), k["k"].as_i64(), k["value"].as_str())
        else {
            return Err(format!("key {k}"));
        };
        if keys
            .insert(format!("{r},{kk}"), serde_json::Value::String(v.to_owned()))
            .is_some()
        {
            return Err(format!("key ({r}, {kk}) twice"));
        }
    }
    let (fields, particles, legs) = class_legs(&rec["legs"], dot, id, particle_field, antiname)?;
    // THE raw per-key check, before anything is summed and whatever the flags or `clean` say (a tagged record: the
    // direct form is refused above), under the class's ghost number (the sum over the entering particles of the
    // written model's `ghost_number`, the definition of `matching::ghost_number`) and the GRAPH's loops (never the
    // order)
    let ghost = || -> Result<i64, String> {
        particles
            .iter()
            .map(|p| {
                ghosts
                    .get(p)
                    .copied()
                    .ok_or_else(|| format!("particle {p} without a ghost number in the written model"))
            })
            .sum()
    };
    crate::forest_keys::raw_key_check(
        keys.iter().filter_map(|(k, v)| Some((k.as_str(), v.as_str()?))),
        ghost,
        loops,
    )?;
    let out = serde_json::json!({
        "id": id,
        "status": "ok",
        "engine_checks": flags,
        "engine_c12": {"recorded": false},
        "key_form": key_form,
        "engine_key_form": form,
        "loops": loops,
        "order": order,
        "loop_ratio": ENGINE_LOOP_RATIO,
        "keys": keys,
        "legs": legs,
        "particles": particles,
        "gammaloop_id": rec["gammaloop_id"],
    });
    Ok((fields, particles, loops, out))
}

/// The class (fields in the order of the external index), the component tuple and
/// the record legs (each with its class leg `leg`) of a record whose `legs` are
/// read against the graph `dot` (module documentation).
type ClassLegs = (Vec<String>, Vec<String>, Vec<serde_json::Value>);

fn class_legs(
    rec_legs: &serde_json::Value,
    dot: &str,
    id: &str,
    particle_field: &BTreeMap<String, String>,
    antiname: &BTreeMap<String, String>,
) -> Result<ClassLegs, String> {
    let ext = externals(dot, id)?;
    let n = ext.len();
    let mut fields = vec![String::new(); n];
    let mut particles = vec![String::new(); n];
    for e in ext.values() {
        // an outgoing particle is the incoming antiparticle: the class field and the
        // component are its antiparticle's (the model's `antiname`)
        let entering = if e.incoming {
            e.particle.clone()
        } else {
            antiname.get(&e.particle).cloned().ok_or_else(|| {
                format!(
                    "outgoing particle {} without an antiparticle in the written model",
                    e.particle
                )
            })?
        };
        fields[e.index] = particle_field
            .get(&entering)
            .cloned()
            .ok_or_else(|| format!("particle {entering} not in the written model"))?;
        particles[e.index] = entering;
    }
    let mut legs = Vec::new();
    let mut seen = BTreeSet::new();
    for l in rec_legs.as_array().ok_or_else(|| "no legs".to_owned())? {
        let edge = l["edge"]
            .as_i64()
            .ok_or_else(|| format!("leg {l} without an edge"))?;
        let e = ext
            .get(&edge)
            .ok_or_else(|| format!("leg {l}: edge {edge} is not an external edge of the graph"))?;
        if l["particle"].as_str() != Some(e.particle.as_str()) {
            return Err(format!(
                "leg {l}: particle of the graph's edge {edge} is {}",
                e.particle
            ));
        }
        // the engine's record states the direction of a leg's momentum in `flow`
        // (gammaloop-api `renormalize`, `legs`: `sink`: the momentum enters the graph)
        let sink = match l["flow"].as_str() {
            Some("sink") => true,
            Some("source") => false,
            _ => return Err(format!("leg {l}: flow {}", l["flow"])),
        };
        if sink != e.incoming {
            return Err(format!(
                "leg {l}: flow {} but the graph's external {} is {}",
                l["flow"],
                e.index,
                if e.incoming { "incoming" } else { "outgoing" }
            ));
        }
        seen.insert(e.index);
        let mut leg = l.clone();
        leg["leg"] = serde_json::json!(e.index);
        legs.push(leg);
    }
    if seen.len() != n || legs.len() != n {
        return Err(format!(
            "{} record legs for {n} external edges of the graph",
            legs.len()
        ));
    }
    Ok((fields, particles, legs))
}

/// Reads the record sets of the back-end work directories `dirs` as the class
/// data of order `order` (module documentation).
///
/// # Errors
///
/// A directory without exactly one model file, model files that differ, a
/// set that cannot be read, and every refused record (all of them, each by
/// its id and reason, in one error).
pub fn read_engine_sets(dirs: &[PathBuf], order: u32) -> Result<EngineSets, KeyError> {
    if order < 1 {
        return Err(rec_err("engine sets: order >= 1"));
    }
    if dirs.is_empty() {
        return Err(rec_err("engine sets: no work directory"));
    }
    let mut model_json: Option<(String, String, PathBuf)> = None;
    for d in dirs {
        let files: Vec<PathBuf> = std::fs::read_dir(d)
            .map_err(|e| rec_err(format!("engine sets: {}: {e}", d.display())))?
            .flatten()
            .map(|e| e.path())
            .filter(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.starts_with("model_") && n.ends_with(".json"))
            })
            .collect();
        let [file] = files.as_slice() else {
            return Err(rec_err(format!(
                "engine sets: {}: {} model files (exactly one expected)",
                d.display(),
                files.len()
            )));
        };
        let text = std::fs::read_to_string(file)
            .map_err(|e| rec_err(format!("engine sets: {}: {e}", file.display())))?;
        let sha = sha256(text.as_bytes());
        match &model_json {
            None => model_json = Some((text, sha, file.clone())),
            Some((_, s, first)) if *s != sha => {
                return Err(rec_err(format!(
                    "engine sets: model files differ: {} ({s}) and {} ({sha})",
                    first.display(),
                    file.display()
                )));
            }
            Some(_) => {}
        }
        if let Ok(settings) = std::fs::read_to_string(d.join("settings.toml"))
            && settings
                .lines()
                .filter_map(|l| l.split_once('='))
                .any(|(k, _)| k.contains("normali"))
        {
            return Err(rec_err(format!(
                "engine sets: {}/settings.toml sets a normalisation (the reader reads GammaLoop's default, loop ratio {ENGINE_LOOP_RATIO})",
                d.display()
            )));
        }
    }
    let (model_json, model_sha256, _) = model_json.expect("one directory at least");
    let model_fingerprint = admission_fingerprint(&model_json)?;
    let (particle_field, antiname, ghosts) = model_maps(&model_json)?;
    // every graph and every record, by id
    let mut dots: BTreeMap<String, (PathBuf, String)> = BTreeMap::new();
    let mut records: BTreeMap<String, (PathBuf, serde_json::Value)> = BTreeMap::new();
    let mut refused: Vec<String> = Vec::new();
    // The sets' records files are read as ONE load, whose scheme is read from EVERY file's journal (its `begin` line)
    // before any record; a set with neither a records file nor a journal holds no run and is skipped
    let mut set_dirs = Vec::new();
    for d in dirs {
        let sets = d.join("sets");
        let mut entries: Vec<PathBuf> = std::fs::read_dir(&sets)
            .map_err(|e| rec_err(format!("engine sets: {}: {e}", sets.display())))?
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.is_dir())
            .collect();
        entries.sort();
        set_dirs.push(entries);
    }
    let run_files: Vec<PathBuf> = set_dirs
        .iter()
        .flatten()
        .map(|set| set.join("records.jsonl"))
        .filter(|file| std::fs::symlink_metadata(file).is_ok() || std::fs::symlink_metadata(journal_path(file)).is_ok())
        .collect();
    let scheme = if run_files.is_empty() {
        None
    } else {
        Some(scheme_of_files(&run_files).map_err(|refusal| rec_err(format!("engine sets: REFUSED {refusal}")))?)
    };
    for entries in set_dirs {
        for set in entries {
            if let Ok(it) = std::fs::read_dir(set.join("dots")) {
                let mut names: Vec<PathBuf> = it.flatten().map(|e| e.path()).collect();
                names.sort();
                for p in names {
                    let Some(id) = p
                        .file_name()
                        .and_then(|n| n.to_str())
                        .and_then(|n| n.strip_suffix(".dot"))
                    else {
                        continue;
                    };
                    let text = std::fs::read_to_string(&p)
                        .map_err(|e| rec_err(format!("engine sets: {}: {e}", p.display())))?;
                    if let Some((other, t)) = dots.get(id) {
                        if *t != text {
                            refused.push(format!(
                                "{id}: two different graphs ({} and {})",
                                other.display(),
                                p.display()
                            ));
                        }
                        continue;
                    }
                    dots.insert(id.to_owned(), (p.clone(), text));
                }
            }
            let file = set.join("records.jsonl");
            if !run_files.contains(&file) {
                continue;
            }
            // the file through its journal's scheme: a direct run's checked complete before any line is parsed, every
            // record agreeing with the journal
            let read = read_records_file(&file).map_err(|refusal| rec_err(format!("engine sets: REFUSED {refusal}")))?;
            if Some(read.scheme) != scheme {
                return Err(rec_err(format!(
                    "engine sets: REFUSED MixedSchemeLoad: '{}' is {}, the load is not",
                    file.display(),
                    read.scheme.name()
                )));
            }
            for (number, rec) in read.records {
                let n = number - 1;
                // A record is class data only through THE admission function (raw records, labelled or not, and
                // records of another index model are refused by name)
                if let Err(e) = crate::record_admission::admit_record(model_fingerprint.as_deref(), &rec) {
                    refused.push(format!("{} line {}: {e}", file.display(), n + 1));
                    continue;
                }
                let Some(id) = rec["id"].as_str().map(str::to_owned) else {
                    refused.push(format!(
                        "{} line {}: a record without an id",
                        file.display(),
                        n + 1
                    ));
                    continue;
                };
                if let Some((other, r)) = records.get(&id) {
                    if *r != rec {
                        refused.push(format!(
                            "{id}: two different records ({} and {})",
                            other.display(),
                            file.display()
                        ));
                    }
                    continue;
                }
                records.insert(id, (file.clone(), rec));
            }
        }
    }
    for id in records.keys() {
        if !dots.contains_key(id) {
            refused.push(format!("{id}: a record without its graph (no dot file)"));
        }
    }
    let mut binaries: BTreeSet<String> = BTreeSet::new();
    let mut key_forms: BTreeMap<String, usize> = BTreeMap::new();
    // class -> (id, (component tuple, loops, record))
    type ByClass = BTreeMap<Vec<String>, Vec<(String, (Vec<String>, u32, serde_json::Value))>>;
    let mut per_class: ByClass = BTreeMap::new();
    let mut record_rules: BTreeMap<String, RecordRules> = BTreeMap::new();
    let mut record_couplings: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut record_graphs: BTreeMap<String, Result<RecordGraph, String>> = BTreeMap::new();
    let mut record_facts: BTreeMap<String, RecordFacts> = BTreeMap::new();
    // the scheme of the model, read only when a record is relabelled (its DOT's content is compared)
    let mut scheme: Option<Result<crate::group_graphs::Scheme, String>> = None;
    for (id, (_, dot)) in &dots {
        let Some((_, rec)) = records.get(id) else {
            refused.push(format!("{id}: a graph without its record"));
            continue;
        };
        match convert(rec, dot, (&particle_field, &antiname, &ghosts), order) {
            Ok((fields, tuple, loops, out)) => {
                if let Err(e) = crate::forest_keys::converted_form(&out) {
                    refused.push(format!("{id}: {e}"));
                    continue;
                }
                let relabelled = match relabelling_of(rec) {
                    Ok(r) => r,
                    Err(why) => {
                        refused.push(format!("{id}: {why}"));
                        continue;
                    }
                };
                let content = relabelled.as_ref().map(|_| {
                    let sc = scheme.get_or_insert_with(|| {
                        crate::group_graphs::Scheme::from_text(&model_json)
                            .map_err(|e| e.to_string())
                    });
                    match sc {
                        Ok(sc) => dot_content(dot, sc),
                        Err(e) => Err(e.clone()),
                    }
                });
                record_facts.insert(
                    id.clone(),
                    RecordFacts {
                        class: fields.clone(),
                        tuple: tuple.clone(),
                        loops,
                        dot_sha256: dot_sha256(dot),
                        relabelled,
                        content,
                    },
                );
                record_rules.insert(id.clone(), vertex_rules(dot));
                record_couplings.insert(id.clone(), value_names(rec));
                record_graphs.insert(id.clone(), record_graph(dot));
                binaries.insert(rec["gammaloop_id"].as_str().unwrap_or("?").to_owned());
                *key_forms
                    .entry(rec["key_form"].as_str().unwrap_or("raw").to_owned())
                    .or_insert(0) += 1;
                per_class
                    .entry(fields)
                    .or_default()
                    .push((id.clone(), (tuple, loops, out)));
            }
            Err(why) => refused.push(format!("{id}: {why}")),
        }
    }
    if binaries.len() > 1 {
        refused.push(format!("records of different binaries {binaries:?}"));
    }
    if !refused.is_empty() {
        return Err(rec_err(format!(
            "engine sets: {} refused (never skipped): {}",
            refused.len(),
            refused.join("; ")
        )));
    }
    let mut classes = BTreeMap::new();
    let mut bundle = BTreeMap::new();
    for (fields, recs) in per_class {
        let dir = fields.join("_");
        let mut files = BTreeMap::new();
        let mut class = EngineClass::default();
        let mut list = Vec::new();
        for (pos, (id, (tuple, loops, mut out))) in recs.into_iter().enumerate() {
            out["position"] = serde_json::json!(pos);
            files.insert(format!("{pos:05}.json"), out.to_string());
            list.push(serde_json::json!({"position": pos, "multiplet_key": id}));
            class.ids.push(id);
            *class.loops.entry(loops).or_insert(0) += 1;
            *class.tuples.entry(tuple).or_insert(0) += 1;
        }
        files.insert(
            "graphs.json".into(),
            serde_json::json!({"fields": fields, "graphs": list}).to_string(),
        );
        if bundle.insert(dir.clone(), files).is_some() {
            return Err(rec_err(format!(
                "engine sets: two classes with the directory name {dir}"
            )));
        }
        classes.insert(fields, class);
    }
    Ok(EngineSets {
        order,
        model_json,
        model_sha256,
        gammaloop_id: binaries.into_iter().next().unwrap_or_default(),
        key_forms,
        classes,
        bundle,
        record_rules,
        record_couplings,
        record_graphs,
        record_facts,
        group_members: BTreeMap::new(),
        completeness: BTreeMap::new(),
    })
}

/// [`read_engine_sets`] of one directory.
///
/// # Errors
///
/// As [`read_engine_sets`].
pub fn read_engine_set(dir: &Path, order: u32) -> Result<EngineSets, KeyError> {
    read_engine_sets(&[dir.to_owned()], order)
}

/// The written model's particle -> field map (its reverse map) and particle -> antiparticle map. Particle -> field,
/// and particle -> antiparticle. The written model's maps: particle -> field (reverse map), particle -> antiparticle,
/// particle -> ghost number (the writer's `ghost_number`, the field's).
type ModelMaps = (BTreeMap<String, String>, BTreeMap<String, String>, BTreeMap<String, i64>);

fn model_maps(model_json: &str) -> Result<ModelMaps, KeyError> {
    let doc: serde_json::Value = serde_json::from_str(model_json)
        .map_err(|e| rec_err(format!("engine sets: model file: {e}")))?;
    let particle_field: BTreeMap<String, String> =
        doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
            .as_object()
            .ok_or_else(|| rec_err("engine sets: model file without a reverse map of particles"))?
            .iter()
            .filter_map(|(p, r)| Some((p.clone(), r["field"].as_str()?.to_owned())))
            .collect();
    let antiname: BTreeMap<String, String> = doc["particles"]
        .as_array()
        .ok_or_else(|| rec_err("engine sets: model file without particles"))?
        .iter()
        .filter_map(|p| {
            Some((
                p["name"].as_str()?.to_owned(),
                p["antiname"].as_str()?.to_owned(),
            ))
        })
        .collect();
    let ghosts: BTreeMap<String, i64> = doc["particles"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|p| Some((p["name"].as_str()?.to_owned(), p["ghost_number"].as_i64()?)))
        .collect();
    Ok((particle_field, antiname, ghosts))
}

/// The schema of the engine's group record (`renormalize --group-record`).
pub const GROUP_SCHEMA: &str = "gammaloop.renormalize.group/1";

/// Reads ONE group record of the new engine (`group`, schema [`GROUP_SCHEMA`],
/// key form [`BLOCKS_KEY_FORM`]): the sum over the graphs of one component tuple
/// of `(-1)^(order - L_G)` times each graph's keys, `L_G` the graph's loop count.
/// With the port's units of a graph of `L` loops at order `l`
/// (`-keys / c^L (-i)^(l - L) (16 pi^2)^(l - L)`, `c = -i/(16 pi^2)`) the class
/// sum of the port is `-(16 pi^2)^l i^l` times the group's sum, which is the
/// port's factor of ONE record of `l` loops without insertion: the group is
/// read as that record ([`crate::forest_keys::package_keys_blocks`] with
/// `loops = order`).
///
/// The group is admitted only with its members: every member named by the group
/// has its graph in `dots` (`<id>.dot`) and its record in `records` (one JSON
/// record per line, the per-graph records of the same run), with status `ok`,
/// clean engine checks, the group's key form, the loop count the group states,
/// the weight `(-1)^(order - L)`, and the class and component tuple of the
/// group's legs (read against each member's graph). The rules of the members'
/// graphs are the group's rules (the admission of its model,
/// [`EngineSets::admission`]). Refused by name, never skipped: another schema
/// or key form, a member without its graph or record, a member that disagrees,
/// a group without members, a key listed twice, an order that does not fit
/// `u32`, a member whose OWN keys fail THE graph-local check under its own loop
/// count ([`crate::member_check::check_graph_keys`]); the class check of the
/// group's sum is kept.
///
/// # Errors
///
/// As described; the model file's errors.
pub fn read_group_record(
    group: &Path,
    records: &Path,
    dots: &Path,
    model: &Path,
) -> Result<EngineSets, KeyError> {
    let read = |p: &Path| {
        std::fs::read_to_string(p).map_err(|e| rec_err(format!("group: {}: {e}", p.display())))
    };
    let model_json = read(model)?;
    let model_sha256 = sha256(model_json.as_bytes());
    let (particle_field, antiname, ghosts) = model_maps(&model_json)?;
    let model_fingerprint = admission_fingerprint(&model_json)?;
    // The couplings and parameters of the written model that carry a constant, for the members' own check below (a
    // constant entering a key through a coupling is checked at the member's key)
    let carriers = serde_json::from_str::<serde_json::Value>(&model_json)
        .map_err(|e| rec_err(format!("group: model file: {e}")))
        .and_then(|doc| {
            crate::member_check::ConstantCarriers::of_written_model(&doc)
                .map_err(|e| rec_err(format!("group: model file: {e}")))
        })?;
    let doc: serde_json::Value = serde_json::from_str(&read(group)?)
        .map_err(|e| rec_err(format!("group: {}: {e}", group.display())))?;
    if doc["schema"].as_str() != Some(GROUP_SCHEMA) {
        return Err(rec_err(format!(
            "group: schema {}, not {GROUP_SCHEMA}",
            doc["schema"]
        )));
    }
    if doc["key_form"].as_str() != Some(BLOCKS_KEY_FORM) {
        return Err(rec_err(format!(
            "group: key form {}, not {BLOCKS_KEY_FORM}",
            doc["key_form"]
        )));
    }
    external_space(&doc).map_err(|e| rec_err(format!("group: {e}")))?;
    // The order narrowed exactly (4294967299 was read as 3), refused by name
    let order: u32 = crate::exact_int::narrow(
        "engine_sets::read_group_record",
        "the group's order",
        doc["order"]
            .as_u64()
            .filter(|o| *o >= 1)
            .ok_or_else(|| rec_err(format!("group: order {}", doc["order"])))?,
    )
    .map_err(|e| rec_err(format!("group: {e}")))?;
    let members = doc["graphs"]
        .as_array()
        .filter(|m| !m.is_empty())
        .ok_or_else(|| rec_err("group: no member graphs"))?;
    let mut by_id: BTreeMap<String, serde_json::Value> = BTreeMap::new();
    // The records file through its journal's scheme (its `begin` line), a direct run's checked complete before any
    // line is parsed, every record agreeing with the journal
    let read_records =
        read_records_file(records).map_err(|refusal| rec_err(format!("group: REFUSED {refusal}")))?;
    for (number, rec) in read_records.records {
        let n = number - 1;
        crate::record_admission::admit_record(model_fingerprint.as_deref(), &rec)
            .map_err(|e| rec_err(format!("group: {} line {}: {e}", records.display(), n + 1)))?;
        if let Some(id) = rec["id"].as_str() {
            by_id.insert(id.to_owned(), rec);
        }
    }
    let mut refused = Vec::new();
    let mut rules: Vec<crate::model_equivalence::VertexRule> = Vec::new();
    let mut class: Option<ClassLegs> = None;
    let mut ids = Vec::new();
    let mut binaries = BTreeSet::new();
    let mut member_facts: BTreeMap<String, RecordFacts> = BTreeMap::new();
    for m in members {
        let id = m["id"].as_str().unwrap_or("?").to_owned();
        let (Some(loops), Some(weight)) = (m["loops"].as_u64(), m["weight"].as_i64()) else {
            refused.push(format!("{id}: member without loops or weight"));
            continue;
        };
        if loops < 1 || loops > u64::from(order) {
            refused.push(format!("{id}: {loops} loops at order {order}"));
            continue;
        }
        let want = if (u64::from(order) - loops) % 2 == 0 {
            1
        } else {
            -1
        };
        if weight != want {
            refused.push(format!(
                "{id}: weight {weight}, (-1)^(order - loops) = {want}"
            ));
            continue;
        }
        let Ok(dot) = std::fs::read_to_string(dots.join(format!("{id}.dot"))) else {
            refused.push(format!("{id}: a member without its graph"));
            continue;
        };
        let Some(rec) = by_id.get(&id) else {
            refused.push(format!("{id}: a member without its record"));
            continue;
        };
        if rec["status"].as_str() != Some("ok") {
            refused.push(format!("{id}: record status {}", rec["status"]));
            continue;
        }
        if rec["loops"].as_u64() != Some(loops) {
            refused.push(format!(
                "{id}: the record has {} loops, the group says {loops}",
                rec["loops"]
            ));
            continue;
        }
        if rec["key_form"].as_str() != Some(BLOCKS_KEY_FORM) {
            refused.push(format!("{id}: record key form {}", rec["key_form"]));
            continue;
        }
        if let Some(f) = CHECK_FLAGS
            .iter()
            .find(|f| rec["checks"][**f].as_bool() != Some(false))
        {
            refused.push(format!("{id}: engine check {f} raised or missing"));
            continue;
        }
        binaries.insert(rec["gammaloop_id"].as_str().unwrap_or("?").to_owned());
        match class_legs(&doc["legs"], &dot, &id, &particle_field, &antiname) {
            Ok(c) => {
                // EVERY member's own keys before the group's sum is read, whatever its flags say: tagged, the class's
                // ghost number (the sum over its entering particles of the written model's `ghost_number`) and the
                // MEMBER's loops, never the group's order (two illegal parts that cancel in the sum are refused here)
                let member_loops = loops as u32;
                let ghost = || -> Result<i64, String> {
                    c.1.iter()
                        .map(|p| {
                            ghosts.get(p).copied().ok_or_else(|| {
                                format!("particle {p} without a ghost number in the written model")
                            })
                        })
                        .sum()
                };
                let rule = || {
                    crate::member_check::GraphRule::bind(
                        crate::constants::Scheme::Tagged,
                        ghost()?,
                        None,
                        member_loops,
                    )
                };
                if let Err(why) = crate::member_check::check_graph_keys(&rec["keys"], rule, &carriers) {
                    refused.push(format!("{id} ({loops} loops): {why}"));
                }
                member_facts.insert(
                    id.clone(),
                    RecordFacts {
                        class: c.0.clone(),
                        tuple: c.1.clone(),
                        loops: loops as u32,
                        dot_sha256: dot_sha256(&dot),
                        relabelled: None,
                        content: None,
                    },
                );
                match &class {
                    None => class = Some(c),
                    Some(first) if first.0 != c.0 || first.1 != c.1 => refused.push(format!(
                        "{id}: class {:?} / tuple {:?}, the group's {:?} / {:?}",
                        c.0, c.1, first.0, first.1
                    )),
                    Some(_) => {}
                }
            }
            Err(why) => refused.push(format!("{id}: the group's legs on its graph: {why}")),
        }
        match vertex_rules(&dot) {
            Ok(v) => rules.extend(v.into_iter().map(|mut r| {
                r.vertex = format!("{id}:{}", r.vertex);
                r
            })),
            Err(why) => refused.push(format!("{id}: {why}")),
        }
        ids.push(id);
    }
    if binaries.len() > 1 {
        refused.push(format!("members of different binaries {binaries:?}"));
    }
    if !refused.is_empty() {
        return Err(rec_err(format!(
            "group: {} refused (never skipped): {}",
            refused.len(),
            refused.join("; ")
        )));
    }
    let (fields, particles, legs) = class.ok_or_else(|| rec_err("group: no member read"))?;
    let mut keys = serde_json::Map::new();
    for k in doc["keys"]
        .as_array()
        .ok_or_else(|| rec_err("group: no keys"))?
    {
        let (Some(r), Some(kk), Some(v)) = (k["r"].as_i64(), k["k"].as_i64(), k["value"].as_str())
        else {
            return Err(rec_err(format!("group: key {k}")));
        };
        if keys
            .insert(format!("{r},{kk}"), serde_json::Value::String(v.to_owned()))
            .is_some()
        {
            return Err(rec_err(format!("group: key ({r}, {kk}) twice")));
        }
    }
    let gid = format!("group:{}", particles.join("_"));
    let out = serde_json::json!({
        "id": gid,
        "status": "ok",
        "engine_checks": {"auxiliary_mass": false, "logarithm": false, "master_constant": false,
                          "float": false, "clean": true},
        "engine_c12": {"recorded": false},
        "key_form": BLOCKS_KEY_FORM,
        "engine_key_form": BLOCKS_KEY_FORM,
        "loops": order,
        "order": order,
        "loop_ratio": ENGINE_LOOP_RATIO,
        "keys": keys,
        "legs": legs,
        "particles": particles,
        "gammaloop_id": doc["gammaloop_id"],
        "position": 0,
        "members": ids,
    });
    let dir = fields.join("_");
    let mut files = BTreeMap::new();
    files.insert("00000.json".to_owned(), out.to_string());
    files.insert(
        "graphs.json".into(),
        serde_json::json!({"fields": fields, "graphs": [{"position": 0, "multiplet_key": gid}]})
            .to_string(),
    );
    let mut bundle = BTreeMap::new();
    bundle.insert(dir, files);
    let mut eclass = EngineClass::default();
    eclass.ids.push(gid.clone());
    eclass.loops.insert(order, 1);
    eclass.tuples.insert(particles.clone(), 1);
    let mut classes = BTreeMap::new();
    classes.insert(fields, eclass);
    let mut key_forms = BTreeMap::new();
    key_forms.insert(BLOCKS_KEY_FORM.to_owned(), 1);
    let mut record_rules = BTreeMap::new();
    record_rules.insert(gid.clone(), Ok(rules));
    let mut record_couplings = BTreeMap::new();
    record_couplings.insert(gid.clone(), value_names(&doc));
    let mut record_graphs = BTreeMap::new();
    record_graphs.insert(
        gid.clone(),
        Err("a group record: its members' graphs, not one graph".to_owned()),
    );
    let mut group_members = BTreeMap::new();
    group_members.insert(gid, member_facts.keys().cloned().collect::<Vec<_>>());
    Ok(EngineSets {
        order,
        model_json,
        model_sha256,
        gammaloop_id: binaries.into_iter().next().unwrap_or_default(),
        key_forms,
        classes,
        bundle,
        record_rules,
        record_couplings,
        record_graphs,
        record_facts: member_facts,
        group_members,
        completeness: BTreeMap::new(),
    })
}

/// The index-model sha256 of a written model file for THE admission function (`None` without the block).
fn admission_fingerprint(model_json: &str) -> Result<Option<String>, KeyError> {
    let doc: serde_json::Value = serde_json::from_str(model_json)
        .map_err(|e| rec_err(format!("engine sets: model file: {e}")))?;
    Ok(crate::index_model::model_fingerprint(&doc))
}
