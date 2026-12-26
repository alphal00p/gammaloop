//! The completeness of a record set against the NATIVE generator: the only
//! authority for the list of graphs of a class ("a graph without a generated
//! diagram", "the class list of a run").
//!
//! # The enumeration: generated here, in process
//!
//! The graphs of a class are the graphs [`crate::group_graphs::for_each_graph`]
//! makes, per component tuple ([`Scheme::component_tuples`], one GROUP per
//! tuple) and per loop count, from the RECORDS' OWN model file (its bytes: the
//! model sha256 is the same by construction) with the port's selection
//! ([`crate::group_graphs::options`], stated as [`SELECTION`]). No enumeration
//! file is read, no other model is admitted by value, no record is placed by
//! content: a record id of the native generator (`<class>-<16 hex>`, the
//! sha256 of its canonical DOT and of the model) names its graph.
//!
//! # What is checked, per class
//!
//! 1. The generator identity, BEFORE any set is compared
//!    ([`check_generator`]): the run's selection text (its plan) must be
//!    [`SELECTION`] and its model the records' model; a difference is ONE
//!    refusal. When the build's generator commit is not the run's, the id sets
//!    are still compared, and a difference is ONE refusal ("the generator of
//!    this build is not the run's"), never a list of missing graphs; equal id
//!    sets are the test that the two commits generate the same ids for the
//!    class at hand (recorded).
//! 2. Per component tuple of the class: the records of the tuple are exactly
//!    the generated graphs (every generated id has its record, no record id
//!    outside them), and each record's own DOT is the generated graph's
//!    (sha256 of [`canonical_dot`]); the loop counts agree.
//! 3. A tuple whose records are RELABELLED from a representative tuple of the
//!    same class (one representative per orbit under permutations of identical
//!    legs; record field `relabelled_from`, [`Relabelling`]): the tuple is
//!    generated natively as well; the relabelled records' ids must be exactly
//!    its native ids and each record's DOT must have the content of the native
//!    graph of its id ([`content_key`], vertex slots included: the DOT of a
//!    relabelled record is not the generator's text); the permutation must
//!    carry the representative's legs onto legs of the same field and the
//!    representative's tuple onto this tuple; the representative's records must
//!    be complete (2).
//! 4. A tuple without any generated graph (an EMPTY GROUP) is admitted only
//!    with a proof of vanishing re-run here from the model's vertex rules
//!    ([`crate::empty_groups::prove_empty`]); a class all of whose tuples are
//!    empty is an EMPTY CLASS with one proof per tuple. A record on an empty
//!    tuple, a tuple with neither records nor a proof, is refused.
//!
//! Refused by name: a record that is not a graph the generator makes for its
//! tuple (a foreign record, a record of another model or of another group),
//! a generated graph without its record, a record whose DOT is not its graph,
//! a record id listed twice, a relabelling that does not carry legs of one
//! field onto each other or whose records are not the tuple's native graphs.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_model::Model;
use serde_json::{Value, json};

use crate::empty_groups::{EmptyProof, RuleSet, Su2Premise, prove_empty};
use crate::group_graphs::{
    Content, GroupRequest, Legs, Scheme, canonical_dot, content_key, dot, for_each_graph,
    sha256_hex,
};

/// The selection of the graphs of a group, as the plan of a run states it
/// (`feynkit_renorm::group_graphs::options`; written by `group_plan`).
pub const SELECTION: &str = "per group: loops L=1..order separately; 1PI; self loops; total loop order = order; \
     breaking vertices = ghost number; ct_singular = 0; bookkeeping-A rules vetoed \
     (feynkit_renorm::group_graphs::options)";

/// The note every native completeness record carries.
pub const NATIVE_NOTE: &str = "enumeration: generated in process by the native generator \
     (feynkit_renorm::group_graphs::for_each_graph, per component tuple and loop count) from the records' own \
     model file with the port's selection; no enumeration file, no by-value admission of another model, no \
     placement by content";

/// The generator of this build: its commit (stated by the caller, as the plan
/// states its tool commit) and its selection ([`SELECTION`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GeneratorIdentity {
    /// The commit the port was built from.
    pub commit: String,
    /// The selection text.
    pub selection: String,
}

impl GeneratorIdentity {
    /// The identity of this build at `commit`.
    pub fn of_build(commit: &str) -> Self {
        Self {
            commit: commit.to_owned(),
            selection: SELECTION.to_owned(),
        }
    }
}

/// The generator a run recorded (its plan's header).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunGenerator {
    /// The plan's format.
    pub format: String,
    /// The plan's `tool_commit`.
    pub tool_commit: String,
    /// The plan's `tool_binary_sha256`.
    pub tool_binary_sha256: String,
    /// The plan's `selection`.
    pub selection: String,
    /// The plan's `model.sha256`.
    pub model_sha256: String,
    /// The plan's `order`.
    pub order: u32,
    /// sha256 of the plan's text.
    pub plan_sha256: String,
}

impl RunGenerator {
    /// The generator recorded in a plan of a run (`gamma5-twoloop-plan/N`).
    ///
    /// # Errors
    ///
    /// Not a plan, a plan with a vertex cut (`VertexCutAlone`: it is no plan of the whole order), or a header field
    /// missing (named).
    pub fn from_plan(text: &str) -> Result<Self, String> {
        let doc = crate::group_plan::vertex_cut::whole_order_plan(text, "the run's plan")?;
        let s = |k: &str| -> Result<String, String> {
            doc.pointer(k)
                .and_then(Value::as_str)
                .filter(|x| !x.is_empty())
                .map(str::to_owned)
                .ok_or_else(|| format!("the run's plan: no {k}"))
        };
        let format = s("/format")?;
        if !format.starts_with("gamma5-twoloop-plan/") {
            return Err(format!(
                "the run's plan: format {format:?}, not a plan of a run"
            ));
        }
        Ok(Self {
            format,
            tool_commit: s("/tool_commit")?,
            tool_binary_sha256: s("/tool_binary_sha256")?,
            selection: s("/selection")?,
            model_sha256: s("/model/sha256")?,
            order: doc["order"]
                .as_u64()
                .and_then(|o| u32::try_from(o).ok())
                .ok_or("the run's plan: no order")?,
            plan_sha256: sha256_hex(text.as_bytes()),
        })
    }

    /// As JSON (for the completeness record).
    pub fn to_json(&self) -> Value {
        json!({
            "plan_format": self.format, "plan_sha256": self.plan_sha256,
            "tool_commit": self.tool_commit, "tool_binary_sha256": self.tool_binary_sha256,
            "selection": self.selection, "model_sha256": self.model_sha256, "order": self.order,
        })
    }
}

/// The identity check before any set is compared (module docs, 1): the
/// selection and the model must be the run's, the order the plan's. Returns
/// whether the commits agree.
///
/// # Errors
///
/// ONE refusal naming what differs.
pub fn check_generator(
    ours: &GeneratorIdentity,
    run: &RunGenerator,
    records_model_sha256: &str,
    order: u32,
) -> Result<bool, String> {
    if ours.selection != run.selection {
        return Err(format!(
            "the generator of this build is not the run's: selection {:?}, the run's plan states {:?} (refused before any set is compared)",
            ours.selection, run.selection
        ));
    }
    if run.model_sha256 != records_model_sha256 {
        return Err(format!(
            "the run's plan was made with the model {}, the records' model is {} (refused before any set is compared)",
            run.model_sha256, records_model_sha256
        ));
    }
    if run.order != order {
        return Err(format!(
            "the run's plan is of order {}, the records of order {order}",
            run.order
        ));
    }
    Ok(ours.commit == run.tool_commit)
}

/// One natively generated graph.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NativeGraph {
    /// Its loop count.
    pub loops: usize,
    /// sha256 of its DOT (as handed on, `feynkit_name` = its id) in canonical
    /// form ([`dot_sha256`]).
    pub dot_sha256: String,
    /// Its content ([`content_key`]), when asked for.
    pub content: Option<Content>,
}

/// The native enumeration of one component tuple of a class.
#[derive(Clone, Debug)]
pub struct TupleEnumeration {
    /// The tuple (particles in class leg order).
    pub tuple: Vec<String>,
    /// Graphs per loop count (every loop count `1..=order`).
    pub per_loops: BTreeMap<usize, usize>,
    /// id -> graph.
    pub graphs: BTreeMap<String, NativeGraph>,
    /// The rules the selection vetoed (bookkeeping A).
    pub vetoed_rules: Vec<String>,
}

/// sha256 of a DOT text in canonical form ([`canonical_dot`]).
pub fn dot_sha256(dot_text: &str) -> String {
    sha256_hex(canonical_dot(dot_text).as_bytes())
}

/// The content of a DOT text read against `scheme` (rule names as written).
///
/// # Errors
///
/// A DOT that does not parse or names a rule or particle the model lacks.
pub fn dot_content(dot_text: &str, scheme: &Scheme) -> Result<Content, String> {
    let g = dot::parse(dot_text).map_err(|e| e.to_string())?;
    content_key(&g, scheme, &|r| Ok(r.to_owned())).map_err(|e| e.to_string())
}

/// The graphs the native generator makes for ONE component tuple of `class`
/// at total order `order` (streaming; only ids, loop counts, DOT hashes and,
/// with `contents`, the contents are kept). An empty tuple is returned as such:
/// its zero is decided by its proof, never here.
///
/// # Errors
///
/// The generator's refusal (by name).
pub fn enumerate_tuple(
    model: &Arc<Model>,
    scheme: &Scheme,
    order: usize,
    class: &[String],
    tuple: &[String],
    contents: bool,
) -> Result<TupleEnumeration, String> {
    let request = GroupRequest {
        order,
        legs: Legs::ClassTuple {
            fields: class.to_vec(),
            particles: tuple.to_vec(),
        },
        empty_reason: Some(
            "enumerated for the port's completeness: an empty tuple is admitted only with its proof (empty_groups)"
                .into(),
        ),
        one_particle_irreducible: true,
    };
    let mut graphs = BTreeMap::new();
    let group = for_each_graph(model, scheme, &request, &mut |g| {
        let content = if contents {
            Some(dot_content(&g.dot, scheme).map_err(crate::group_graphs::GroupError::Dot)?)
        } else {
            None
        };
        graphs.insert(
            g.id.clone(),
            NativeGraph {
                loops: g.loops,
                dot_sha256: dot_sha256(&g.dot),
                content,
            },
        );
        Ok(())
    })
    .map_err(|e| e.to_string())?;
    Ok(TupleEnumeration {
        tuple: tuple.to_vec(),
        per_loops: group.per_loops,
        graphs,
        vetoed_rules: group.vetoed_rules,
    })
}

/// A record relabelled from a representative's record (the record's
/// `relabelled_from`: `{"id", "permutation", "sign"}`): leg `i` of this
/// record is leg `permutation[i]` of the representative's record `id`, with
/// the Grassmann sign `sign`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relabelling {
    /// The representative's record id.
    pub from: String,
    /// Leg `i` of this record is the representative's leg `permutation[i]`.
    pub permutation: Vec<usize>,
    /// The sign of the permutation of Grassmann-odd legs (`+1` or `-1`).
    pub sign: i64,
}

/// The record's relabelling, if it states one.
///
/// # Errors
///
/// A `relabelled_from` without its id, permutation or sign.
pub fn relabelling_of(rec: &Value) -> Result<Option<Relabelling>, String> {
    let r = &rec["relabelled_from"];
    if r.is_null() {
        return Ok(None);
    }
    let from = r["id"]
        .as_str()
        .ok_or("relabelled_from without id")?
        .to_owned();
    let permutation = r["permutation"]
        .as_array()
        .ok_or("relabelled_from without permutation")?
        .iter()
        .map(|x| x.as_u64().map(|x| x as usize))
        .collect::<Option<Vec<_>>>()
        .ok_or("relabelled_from: permutation entries")?;
    let sign = r["sign"].as_i64().ok_or("relabelled_from without sign")?;
    Ok(Some(Relabelling {
        from,
        permutation,
        sign,
    }))
}

/// What the check reads of one record (the sets reader fills it,
/// [`crate::engine_sets::EngineSets`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RecordFacts {
    /// The class (fields per external index).
    pub class: Vec<String>,
    /// The component tuple (particles per external index).
    pub tuple: Vec<String>,
    /// Loop count.
    pub loops: u32,
    /// sha256 of the record's own DOT in canonical form.
    pub dot_sha256: String,
    /// The record's relabelling, if any.
    pub relabelled: Option<Relabelling>,
    /// The content of the record's DOT, read for relabelled records only.
    pub content: Option<Result<Content, String>>,
}

/// The outcome of one component tuple of a class.
#[derive(Clone, Debug, PartialEq)]
pub enum TupleOutcome {
    /// Records = generated graphs, DOT by DOT.
    Computed {
        /// The tuple.
        tuple: Vec<String>,
        /// Generated graphs per loop count.
        per_loops: BTreeMap<usize, usize>,
    },
    /// Records relabelled from a representative tuple; ids and contents =
    /// the tuple's native graphs.
    Relabelled {
        /// The tuple.
        tuple: Vec<String>,
        /// The representative's tuple.
        representative: Vec<String>,
        /// Leg `i` is the representative's leg `permutation[i]`.
        permutation: Vec<usize>,
        /// The sign stated.
        sign: i64,
        /// Generated graphs per loop count.
        per_loops: BTreeMap<usize, usize>,
    },
    /// No graph generated; the zero proven (re-run here).
    ProvenEmpty {
        /// The tuple.
        tuple: Vec<String>,
        /// The proof.
        proof: EmptyProof,
    },
}

impl TupleOutcome {
    /// As JSON.
    pub fn to_json(&self) -> Value {
        let pl = |m: &BTreeMap<usize, usize>| -> Value {
            m.iter()
                .map(|(l, n)| (l.to_string(), json!(n)))
                .collect::<serde_json::Map<_, _>>()
                .into()
        };
        match self {
            TupleOutcome::Computed { tuple, per_loops } => {
                json!({"tuple": tuple, "outcome": "records = native graphs", "graphs": pl(per_loops)})
            }
            TupleOutcome::Relabelled {
                tuple,
                representative,
                permutation,
                sign,
                per_loops,
            } => {
                json!({"tuple": tuple, "outcome": "relabelled records = native graphs (by id and content)",
                "representative": representative, "permutation": permutation, "sign": sign, "graphs": pl(per_loops)})
            }
            TupleOutcome::ProvenEmpty { tuple, proof } => {
                json!({"tuple": tuple, "outcome": "no graph; zero proven (re-run)", "proof": proof.to_json()})
            }
        }
    }
}

/// The native completeness record of one class.
#[derive(Clone, Debug, PartialEq)]
pub struct NativeCompleteness {
    /// The class (fields in leg order).
    pub class: Vec<String>,
    /// The order.
    pub order: u32,
    /// Ghost number.
    pub ghost: i64,
    /// [`NATIVE_NOTE`].
    pub note: String,
    /// sha256 of the records' model (= the model generated from).
    pub model_sha256: String,
    /// This build's generator.
    pub generator: GeneratorIdentity,
    /// The run's recorded generator.
    pub run: RunGenerator,
    /// How the commits were compared.
    pub generator_note: String,
    /// The rules the selection vetoed.
    pub vetoed_rules: Vec<String>,
    /// One outcome per component tuple of the class.
    pub tuples: Vec<TupleOutcome>,
    /// Records of the class.
    pub records: usize,
    /// Generated graphs of the class.
    pub graphs: usize,
}

impl NativeCompleteness {
    /// Whether no tuple has a graph (an empty class, proven tuple by tuple).
    pub fn is_empty_class(&self) -> bool {
        self.tuples
            .iter()
            .all(|t| matches!(t, TupleOutcome::ProvenEmpty { .. }))
    }

    /// As JSON.
    pub fn to_json(&self) -> Value {
        let count = |f: &dyn Fn(&TupleOutcome) -> bool| self.tuples.iter().filter(|t| f(t)).count();
        json!({
            "class": self.class, "order": self.order, "ghost_number": self.ghost,
            "enumeration": self.note, "model_sha256": self.model_sha256,
            "generator": {"commit": self.generator.commit, "selection": self.generator.selection},
            "run_generator": self.run.to_json(), "generator_note": self.generator_note,
            "vetoed_rules": self.vetoed_rules,
            "records": self.records, "graphs": self.graphs,
            "tuples_total": self.tuples.len(),
            "tuples_computed": count(&|t| matches!(t, TupleOutcome::Computed { .. })),
            "tuples_relabelled": count(&|t| matches!(t, TupleOutcome::Relabelled { .. })),
            "tuples_proven_empty": count(&|t| matches!(t, TupleOutcome::ProvenEmpty { .. })),
            "empty_class": self.is_empty_class(),
            "tuples": self.tuples.iter().map(TupleOutcome::to_json).collect::<Vec<_>>(),
        })
    }
}

/// What the native check of a set needs: the records' model (FeynKit's
/// reading, the scheme, its rules for the empty proofs), the order, the
/// build's and the run's generator.
pub struct NativeContext {
    /// FeynKit's model.
    pub model: Arc<Model>,
    /// The scheme's data of the same file.
    pub scheme: Scheme,
    /// The rules for the proofs of empty tuples.
    pub rules: RuleSet,
    /// The order.
    pub order: u32,
    /// This build's generator.
    pub ours: GeneratorIdentity,
    /// The run's generator.
    pub run: RunGenerator,
    /// The premise of the proof kind "rigid SU(2) invariance" (`crate::rigid_su2::premise_check`),
    /// called when the context is made (at admission); `Err` with the reason when it fails or
    /// cannot be made: the tuples that rest on the symmetry then stay undecided and their classes
    /// refused.
    pub su2_premise: Result<Su2Premise, String>,
}

impl NativeContext {
    /// From the records' model text; the rigid SU(2) premise checked against the port model
    /// `port_model` ([`Su2Premise::check`]).
    ///
    /// # Errors
    ///
    /// A model FeynKit or the scheme's reader refuses, or that they read
    /// differently.
    pub fn new(
        model_text: &str,
        order: u32,
        ours: GeneratorIdentity,
        run: RunGenerator,
        port_model: &str,
    ) -> Result<Self, String> {
        let scheme = Scheme::from_text(model_text).map_err(|e| e.to_string())?;
        let model = Model::from_json(model_text)
            .map_err(|e| format!("the records' model: FeynKit does not load it: {e}"))?;
        scheme.check_model(&model).map_err(|e| e.to_string())?;
        let rules = RuleSet::from_text(model_text)?;
        Ok(Self {
            model: Arc::new(model),
            scheme,
            rules,
            order,
            ours,
            run,
            su2_premise: Su2Premise::check(model_text, port_model),
        })
    }
}

/// The native completeness of `class` (fields in the records' leg order) for
/// its records `records` (id -> facts; every record of the class, none other).
/// `records` may be empty: the class is then admitted only as an EMPTY CLASS
/// (every tuple without a graph, each proven).
///
/// # Errors
///
/// Every refusal of the module docs, by name, in one text.
pub fn check_class_native(
    ctx: &NativeContext,
    class: &[String],
    records: &BTreeMap<String, RecordFacts>,
) -> Result<NativeCompleteness, String> {
    let name = class.join(" ");
    let same_commit = check_generator(&ctx.ours, &ctx.run, &ctx.scheme.model_sha256, ctx.order)
        .map_err(|e| format!("class {name}: {e}"))?;
    let tuples = ctx
        .scheme
        .component_tuples(class)
        .map_err(|e| format!("class {name}: no component tuple: {e}"))?;
    let ghosts: BTreeSet<i64> = tuples
        .iter()
        .map(|t| ctx.scheme.ghost_number(t))
        .collect::<Result<_, _>>()
        .map_err(|e| format!("class {name}: {e}"))?;
    let ghost = match ghosts.into_iter().collect::<Vec<_>>().as_slice() {
        [g] => *g,
        other => return Err(format!("class {name}: tuples of ghost numbers {other:?}")),
    };
    let mut refused: Vec<String> = Vec::new();
    // id differences (missing / foreign), kept apart: one refusal when the commits differ
    let mut id_diffs: Vec<String> = Vec::new();
    let tuple_set: BTreeSet<&Vec<String>> = tuples.iter().collect();
    let mut by_tuple: BTreeMap<Vec<String>, Vec<(&String, &RecordFacts)>> = BTreeMap::new();
    for (id, f) in records {
        if f.class != class {
            refused.push(format!(
                "record {id}: of the class {}, checked with {name}",
                f.class.join(" ")
            ));
            continue;
        }
        if !tuple_set.contains(&f.tuple) {
            refused.push(format!(
                "record {id}: its tuple {:?} is not a component tuple of {name}",
                f.tuple
            ));
            continue;
        }
        by_tuple.entry(f.tuple.clone()).or_default().push((id, f));
    }
    let mut outcomes = Vec::new();
    let mut graphs_total = 0usize;
    let mut vetoed = Vec::new();
    // representatives first: a relabelled tuple needs its representative complete
    let mut complete: BTreeSet<Vec<String>> = BTreeSet::new();
    let mut deferred = Vec::new();
    for tuple in &tuples {
        let recs = by_tuple.get(tuple).cloned().unwrap_or_default();
        let relabelled = recs.iter().filter(|(_, f)| f.relabelled.is_some()).count();
        if relabelled > 0 {
            if relabelled != recs.len() {
                refused.push(format!(
                    "tuple {tuple:?} of {name}: {relabelled} of {} records relabelled (a tuple is computed or relabelled, never both)",
                    recs.len()
                ));
                continue;
            }
            deferred.push((tuple.clone(), recs));
            continue;
        }
        let en = match enumerate_tuple(
            &ctx.model,
            &ctx.scheme,
            ctx.order as usize,
            class,
            tuple,
            false,
        ) {
            Ok(e) => e,
            Err(e) => {
                refused.push(format!(
                    "tuple {tuple:?} of {name}: the generator refused: {e}"
                ));
                continue;
            }
        };
        vetoed = en.vetoed_rules.clone();
        graphs_total += en.graphs.len();
        if en.graphs.is_empty() {
            if !recs.is_empty() {
                refused.push(format!(
                    "tuple {tuple:?} of {name}: the generator makes no graph, but {} record(s) are there ({}): foreign records",
                    recs.len(),
                    recs.iter().map(|(i, _)| i.as_str()).collect::<Vec<_>>().join(", ")
                ));
                continue;
            }
            match prove_empty(
                &ctx.rules,
                &ctx.scheme,
                ctx.order as usize,
                ghost,
                class,
                tuple,
                ctx.su2_premise.as_ref().map_err(String::as_str),
            ) {
                Ok(proof) => outcomes.push(TupleOutcome::ProvenEmpty {
                    tuple: tuple.clone(),
                    proof,
                }),
                Err(why) => refused.push(format!(
                    "tuple {tuple:?} of {name}: no graph generated and its zero is not proven ({why}): never assumed zero"
                )),
            }
            continue;
        }
        let ok_before = refused.len() + id_diffs.len();
        let have: BTreeMap<&String, &RecordFacts> = recs.iter().map(|(i, f)| (*i, *f)).collect();
        for (gid, g) in &en.graphs {
            match have.get(gid) {
                None => id_diffs.push(format!(
                    "graph {gid} ({} loops) of tuple {tuple:?} has no record",
                    g.loops
                )),
                Some(f) => {
                    if f.dot_sha256 != g.dot_sha256 {
                        refused.push(format!(
                            "record {gid}: its DOT is not the generated graph's (canonical DOT sha256 {} vs {})",
                            f.dot_sha256, g.dot_sha256
                        ));
                    }
                    if f.loops as usize != g.loops {
                        refused.push(format!(
                            "record {gid}: {} loops, the generated graph has {}",
                            f.loops, g.loops
                        ));
                    }
                }
            }
        }
        for (id, _) in &recs {
            if !en.graphs.contains_key(*id) {
                id_diffs.push(format!(
                    "record {id}: not a graph the native generator makes for tuple {tuple:?} of {name} (a foreign record: another model, another group, or no graph)"
                ));
            }
        }
        if refused.len() + id_diffs.len() == ok_before {
            complete.insert(tuple.clone());
        }
        outcomes.push(TupleOutcome::Computed {
            tuple: tuple.clone(),
            per_loops: en.per_loops,
        });
    }
    for (tuple, recs) in deferred {
        // the representative and the permutation, the same for every record of the tuple
        let rels: Vec<(Vec<usize>, i64)> = recs
            .iter()
            .filter_map(|(_, f)| f.relabelled.as_ref())
            .map(|r| (r.permutation.clone(), r.sign))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        if rels.len() != 1 {
            refused.push(format!(
                "tuple {tuple:?} of {name}: its records state {} different (permutation, sign)",
                rels.len()
            ));
            continue;
        }
        let (perm, sign) = rels.into_iter().next().expect("one");
        if sign != 1 && sign != -1 {
            refused.push(format!(
                "tuple {tuple:?} of {name}: sign {sign}, not +1 or -1"
            ));
            continue;
        }
        let n = class.len();
        let mut seen = vec![false; n];
        let bijection = perm.len() == n
            && perm
                .iter()
                .all(|&j| j < n && !std::mem::replace(&mut seen[j], true));
        if !bijection {
            refused.push(format!(
                "tuple {tuple:?} of {name}: the permutation {perm:?} is not a bijection of the {n} legs"
            ));
            continue;
        }
        if let Some(i) = (0..n).find(|&i| class[i] != class[perm[i]]) {
            refused.push(format!(
                "tuple {tuple:?} of {name}: the permutation {perm:?} carries leg {} ({}) onto a leg of {} (only legs of one field may be permuted)",
                perm[i], class[perm[i]], class[i]
            ));
            continue;
        }
        let rep: Vec<String> = {
            // tuple[i] = rep[perm[i]]
            let mut r = vec![String::new(); n];
            for i in 0..n {
                r[perm[i]] = tuple[i].clone();
            }
            r
        };
        if !complete.contains(&rep) {
            refused.push(format!(
                "tuple {tuple:?} of {name}: relabelled from {rep:?}, which is not a complete computed tuple of the class"
            ));
            continue;
        }
        for (id, f) in &recs {
            let from = &f.relabelled.as_ref().expect("relabelled").from;
            match records.get(from) {
                Some(r) if r.tuple == rep && r.relabelled.is_none() => {}
                _ => refused.push(format!(
                    "record {id}: relabelled from {from}, which is not a computed record of the representative {rep:?}"
                )),
            }
        }
        let en = match enumerate_tuple(
            &ctx.model,
            &ctx.scheme,
            ctx.order as usize,
            class,
            &tuple,
            true,
        ) {
            Ok(e) => e,
            Err(e) => {
                refused.push(format!(
                    "tuple {tuple:?} of {name}: the generator refused: {e}"
                ));
                continue;
            }
        };
        graphs_total += en.graphs.len();
        let have: BTreeMap<&String, &RecordFacts> = recs.iter().map(|(i, f)| (*i, *f)).collect();
        for (gid, g) in &en.graphs {
            match have.get(gid) {
                None => id_diffs.push(format!(
                    "graph {gid} ({} loops) of the relabelled tuple {tuple:?} has no relabelled record",
                    g.loops
                )),
                Some(f) => match (&f.content, &g.content) {
                    (Some(Ok(a)), Some(b)) if a == b => {}
                    (Some(Ok(a)), Some(b)) => refused.push(format!(
                        "relabelled record {gid}: its DOT's content is not the native graph's (symmetry factor {} vs {}, sign {:?} vs {:?}, loops {} vs {}, slot key equal: {})",
                        a.symmetry_factor, b.symmetry_factor, a.sign, b.sign, a.loops, b.loops, a.slot_key == b.slot_key
                    )),
                    (Some(Err(e)), _) => refused.push(format!("relabelled record {gid}: its DOT: {e}")),
                    _ => refused.push(format!("relabelled record {gid}: no content read")),
                },
            }
        }
        for (id, _) in &recs {
            if !en.graphs.contains_key(*id) {
                id_diffs.push(format!(
                    "relabelled record {id}: its id is not a native graph of tuple {tuple:?} of {name}"
                ));
            }
        }
        outcomes.push(TupleOutcome::Relabelled {
            tuple,
            representative: rep,
            permutation: perm,
            sign,
            per_loops: en.per_loops,
        });
    }
    let generator_note = if same_commit {
        format!(
            "the build's generator commit is the run's ({})",
            ctx.run.tool_commit
        )
    } else if id_diffs.is_empty() {
        format!(
            "the build's generator commit {} is not the run's {}: the id sets of this class are equal (the test that both generate the same ids for this class)",
            ctx.ours.commit, ctx.run.tool_commit
        )
    } else {
        String::new()
    };
    if !id_diffs.is_empty() {
        if same_commit {
            refused.extend(id_diffs);
        } else {
            refused.insert(
                0,
                format!(
                    "the generator of this build (commit {}) is not the run's (commit {}): the ids of the class differ ({} differences); not reported as missing records",
                    ctx.ours.commit,
                    ctx.run.tool_commit,
                    id_diffs.len()
                ),
            );
        }
    }
    if !refused.is_empty() {
        return Err(format!(
            "class {name} refused (completeness against the native generator): {}",
            refused.join("; ")
        ));
    }
    Ok(NativeCompleteness {
        class: class.to_vec(),
        order: ctx.order,
        ghost,
        note: NATIVE_NOTE.to_owned(),
        model_sha256: ctx.scheme.model_sha256.clone(),
        generator: ctx.ours.clone(),
        run: ctx.run.clone(),
        generator_note,
        vetoed_rules: vetoed,
        tuples: outcomes,
        records: records.len(),
        graphs: graphs_total,
    })
}

/// The derivation that a class with a BRST source leg of a field whose BRST image is zero is zero
/// by structure (the classes the plan refuses before generation: no written particle carries the
/// source): per source leg of `class`, the image `s(field)` of the field it is the source of
/// ([`crate::brst::Brst::variation`]) and the leg classes of the tree action with its sources and of
/// the breaking functional that carry the source. Zero by structure when, for some source leg, the
/// image is zero and no monomial of either functional carries it (then no vertex of any order has
/// that leg). Returns the derivation as JSON.
///
/// # Errors
///
/// The derivation as JSON text when it does not show the zero (or cannot be made).
pub fn zero_by_structure(port: &crate::spec::Model, class: &[String]) -> Result<Value, String> {
    use crate::brst::Brst;
    let brst = Brst::new(port);
    let fields = port.fields();
    let mut legs = Vec::new();
    let mut zero = false;
    for f in class.iter().collect::<BTreeSet<_>>() {
        let Some(info) = fields.get(f) else {
            legs.push(json!({"field": f, "port_model": "no such field"}));
            continue;
        };
        let Some(of) = info.source_of.clone() else {
            continue;
        };
        let image = crate::groups::builders::slot_labels(fields, &of)
            .map_err(|e| e.to_string())
            .and_then(|l| brst.variation(&of, &l).map_err(|e| e.to_string()))
            .map(|d| d.is_zero());
        let carried =
            |what: &str, lf: Result<&crate::functional::LocalFunctional, String>| -> Value {
                match lf.and_then(|x| x.leg_classes(fields).map_err(|e| e.to_string())) {
                    Ok(cs) => {
                        let with: Vec<String> = cs
                            .iter()
                            .filter(|c| c.contains(f))
                            .map(|c| c.join(" "))
                            .collect();
                        json!({"functional": what, "classes_with_the_source": with})
                    }
                    Err(e) => json!({"functional": what, "error": e}),
                }
            };
        let s0 = carried(
            "S_0 (classical + gauge fixing + sources)",
            brst.action().map_err(|e| e.to_string()),
        );
        let br = carried(
            "the breaking functional (Delta)",
            brst.breaking().map_err(|e| e.to_string()),
        );
        let none = |v: &Value| {
            v["classes_with_the_source"]
                .as_array()
                .is_some_and(Vec::is_empty)
        };
        let structural = image == Ok(true) && none(&s0) && none(&br);
        zero |= structural;
        legs.push(json!({
            "source": f, "source_of": of,
            "brst_image_of_the_field_is_zero": match &image { Ok(z) => json!(z), Err(e) => json!(e) },
            "s0": s0, "breaking": br,
            "no_vertex_carries_the_source": structural,
        }));
    }
    let out = json!({"class": class, "legs": legs, "zero_by_structure": zero,
        "statement": if zero { "zero by structure: the source multiplies a field whose BRST image is zero, so no monomial of S_0 with its sources nor of the breaking carries it: no vertex of any order has this leg" } else { "not shown" }});
    if zero { Ok(out) } else { Err(out.to_string()) }
}

/// The classes of the run's plan WITHOUT records in the sets whose every group has no graph (or
/// that the plan refuses before generation), each with its explicit record "computed zero" and the
/// reason (C10 (b): a listed class is never an absence): an empty class every tuple of which is
/// proven empty here ([`check_class_native`] with no record), or a class zero by structure
/// ([`zero_by_structure`]). The second list: the classes that could not be shown zero, with the
/// reason (they stay refused wherever they are taken).
pub fn computed_zero_classes(
    ctx: &NativeContext,
    port: &crate::spec::Model,
    plan_text: &str,
    in_sets: &BTreeSet<Vec<String>>,
) -> Result<(Vec<Value>, Vec<String>), String> {
    let plan = crate::group_plan::vertex_cut::whole_order_plan(plan_text, "the run's plan")?;
    let mut by_class: BTreeMap<Vec<String>, (bool, bool)> = BTreeMap::new(); // (all empty, refused)
    for g in plan["groups"].as_array().into_iter().flatten() {
        let class: Vec<String> = g["class_id"]
            .as_str()
            .unwrap_or_default()
            .split_whitespace()
            .map(str::to_owned)
            .collect();
        let refused = g["legs"].as_array().is_none_or(Vec::is_empty);
        let empty = refused || g["graphs"]["total"].as_u64() == Some(0);
        let e = by_class.entry(class).or_insert((true, false));
        e.0 &= empty;
        e.1 |= refused;
    }
    let sorted = |c: &[String]| -> Vec<String> {
        let mut c = c.to_vec();
        c.sort();
        c
    };
    let sets: BTreeSet<Vec<String>> = in_sets.iter().map(|c| sorted(c)).collect();
    let mut zero = Vec::new();
    let mut undecided = Vec::new();
    for (class, (all_empty, refused)) in by_class {
        if !all_empty || sets.contains(&sorted(&class)) {
            continue;
        }
        if refused {
            match zero_by_structure(port, &class) {
                Ok(d) => zero.push(
                    json!({"class": class.join(" "), "computed zero": "zero by structure",
                    "derivation": d}),
                ),
                Err(e) => undecided.push(format!(
                    "{}: refused before generation, not zero by structure: {e}",
                    class.join(" ")
                )),
            }
            continue;
        }
        match check_class_native(ctx, &class, &BTreeMap::new()) {
            Ok(r) if r.is_empty_class() => zero.push(json!({"class": class.join(" "),
                "computed zero": "no graph: every tuple proven empty (re-run here)", "completeness": r.to_json()})),
            Ok(_) => undecided.push(format!("{}: has graphs", class.join(" "))),
            Err(e) => undecided.push(e),
        }
    }
    Ok((zero, undecided))
}
