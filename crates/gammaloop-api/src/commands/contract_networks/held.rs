//! The words of the gate on the retained groups of a class: `held_groups.tsv` of the gate that let the class pass, by
//! the digest in its verdict.
//!
//! The table has a line for every retained group of every graph of the class, with what the second decider's program says
//! of it, by its terms alone or with the momentum conservation of its element. The word of the other program is no column:
//! the gate lets a class pass only if both say zero of every group, the engine's reader and the second decider in a graph
//! with a group of its own constant, the checker of the graphs and the second decider's program at elements
//! (`packed::closing::held_lack`, `packed::element`). So a line counts here only if the verdict lets the class pass.
//! Nothing is decided anew.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use eyre::Result;
use feynkit_renorm::direct_admission::{ERASED_GROUPS_FIELD, RECORD_LOCATION};
use feynkit_renorm::mu_ladder::binding::{ERASED_GROUP_DECIDERS, ErasureWay, GATE_ELEMENT_DECIDERS, GateWord};
use gammaloop_renorm::packed::closing::HELD_GROUPS;
use gammaloop_renorm::packed::element::ZERO_BY_CONSERVATION;
use gammaloop_renorm::packed::flags::{Group, State};
use gammaloop_renorm::packed::gate::{GATE_SCHEMA, Verdict, one_line};
use serde_json::Value;

use super::erasure::{Decided, Retained, second_decider_sha256};
use super::gated::{MODEL, document, no, pinned};

/// The gate's table, beside its verdict.
const TABLE: &str = "held_groups.tsv";
/// What the second decider says of a group whose terms add up to zero.
const ZERO: &str = "zero";

/// A held graph of the class.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Graph {
    /// The sha256 of its record's line with the newline.
    record_sha256: String,
    state: State,
    /// Its groups, each with how the second decider's program finds it zero; `None`: neither way.
    groups: BTreeMap<Group, Option<ErasureWay>>,
}

/// The held graphs of a class that passed.
#[derive(Clone, Debug)]
pub struct HeldGroups {
    verdict_sha256: String,
    table_sha256: String,
    /// The model file of the run.
    pub model_sha256: String,
    graphs: BTreeMap<String, Graph>,
}

impl HeldGroups {
    /// What the gate with the verdict `verdict` (its path and sha256) says of the class `class`.
    ///
    /// # Errors
    ///
    /// `OtherFile`, `OtherForm`; `TrialVerdict`; `ClassNotPassed`, also for a class that the gate did not judge;
    /// `OtherDecider`: the second decider of the gate is not the one of this build; `HeldGroups`: a table that does not
    /// read, a group twice, a graph with two records or states, a zero by conservation where the gate was told no proof.
    pub fn read(verdict: &(PathBuf, String), class: &str) -> Result<Self> {
        let said: Verdict = document(verdict, GATE_SCHEMA)?;
        if let Some(why) = &said.trial {
            return Err(no("TrialVerdict", why));
        }
        if !said.clean.contains_key(class) || said.not_passed.contains_key(class) {
            return Err(no("ClassNotPassed", format!("the gate does not let {class} pass")));
        }
        let member = |of: Option<&String>, what: &str| of.cloned().ok_or_else(|| no("OtherForm", format!("the verdict names no {what}")));
        let table_sha256 = member(said.files.get(TABLE), TABLE)?;
        let model_sha256 = member(said.runs.first().and_then(|run| run.inputs.get(MODEL)), MODEL)?;
        let text = String::from_utf8(pinned(&verdict.0.with_file_name(TABLE), &table_sha256)?)?;
        let rows = text.strip_prefix(HELD_GROUPS).ok_or_else(|| no("HeldGroups", format!("{TABLE} has another head line")))?;
        let mut graphs: BTreeMap<String, Graph> = BTreeMap::new();
        for row in rows.split_terminator('\n') {
            let bad = |why: &str| no("HeldGroups", format!("{why}: {row:?}"));
            let [of, graph, location, mass_state, r, k, factor, terms_sha256, record_sha256, state, second, conservation, _] =
                row.split('\t').collect::<Vec<_>>()[..]
            else {
                return Err(bad("another number of columns"));
            };
            if of != class {
                continue;
            }
            let number = |text: &str| text.parse::<u64>().map_err(|_| bad("a key that is no number"));
            let group = Group {
                location: location.to_owned(),
                r: number(r)?,
                k: number(k)?,
                mass_state: mass_state.to_owned(),
                factor: factor.to_owned(),
                terms_sha256: terms_sha256.to_owned(),
            };
            let state = serde_json::from_value(serde_json::json!(state)).map_err(|_| bad("an unknown state"))?;
            let way = match (second, conservation) {
                (ZERO, _) => Some(ErasureWay::TermsAlone),
                (_, ZERO_BY_CONSERVATION) if said.conservation.is_none() => return Err(bad("a proof the gate was not told to count")),
                (_, ZERO_BY_CONSERVATION) => Some(ErasureWay::ElementConservation),
                _ => None,
            };
            let held = graphs.entry(graph.to_owned()).or_insert_with(|| Graph {
                record_sha256: record_sha256.to_owned(),
                state,
                groups: BTreeMap::new(),
            });
            if held.record_sha256 != record_sha256 || held.state != state {
                return Err(bad("a graph with two records or states"));
            }
            if held.groups.insert(group, way).is_some() {
                return Err(bad("a group twice"));
            }
        }
        let decider = second_decider_sha256();
        if !graphs.is_empty() && said.second_decider.as_ref() != Some(&decider) {
            return Err(no("OtherDecider", format!("the gate heard the second decider {:?}, this build has {decider}", said.second_decider)));
        }
        Ok(Self { verdict_sha256: verdict.1.clone(), table_sha256, model_sha256, graphs })
    }

    /// Whether the table has a group of `graph`.
    pub fn holds(&self, graph: &str) -> bool {
        self.graphs.contains_key(graph)
    }

    /// The words on the retained groups `groups`, all of the record of `graph` whose line has with its newline
    /// the sha256 `record_sha256`.
    ///
    /// # Errors
    ///
    /// The reason, its name first: `gate_graph_missing`, `gate_other_record`; `gate_group_missing`, `gate_group_twice`,
    /// `gate_group_foreign`: the groups of the record and of the table are not the same, each once; `reader_not_zero`,
    /// `gate_not_zero`: a group that not both programs find zero; `gate_own_group`: a group of the graph's own constant
    /// in a graph that passed by the words on its elements, or one that needs their conservation.
    pub(super) fn decide(&self, graph: &str, record_sha256: &str, groups: &[Retained<'_>]) -> std::result::Result<Vec<Decided>, String> {
        let held = self.graphs.get(graph).ok_or_else(|| format!("gate_graph_missing: {TABLE} has no group of {graph}"))?;
        if held.record_sha256 != record_sha256 {
            return Err(format!("gate_other_record: the gate judged the record {}, this one is {record_sha256}", held.record_sha256));
        }
        let own_constant = held.state == State::OwnConstant;
        let mut seen = BTreeSet::new();
        let mut decided = Vec::with_capacity(groups.len());
        for retained in groups {
            let (c, name) = (&retained.content, retained.content.name());
            let group = Group {
                location: c.location.clone(),
                r: c.r,
                k: c.k,
                mass_state: one_line(&c.mass_state),
                factor: one_line(&retained.factor),
                terms_sha256: c.terms_sha256.clone(),
            };
            let way = *held.groups.get(&group).ok_or_else(|| format!("gate_group_missing: {TABLE} has no line of the group {name}"))?;
            if !seen.insert(group) {
                return Err(format!("gate_group_twice: the record holds the group {name} twice"));
            }
            let way = way.ok_or_else(|| format!("gate_not_zero: the second decider's program does not find the group {name} zero"))?;
            let deciders = if own_constant {
                if way != ErasureWay::TermsAlone {
                    return Err(format!("gate_own_group: {graph} holds a group of its own constant, and {name} needs the conservation of an element"));
                }
                if retained.group["reader_outcome"] != "zero" {
                    return Err(format!("reader_not_zero: the retained group {name} has the reader_outcome {}", retained.group["reader_outcome"]));
                }
                ERASED_GROUP_DECIDERS
            } else {
                if c.location == RECORD_LOCATION {
                    return Err(format!("gate_own_group: {name} is of the graph's own constant, which no word at an element covers"));
                }
                GATE_ELEMENT_DECIDERS
            };
            decided.push(Decided {
                deciders,
                second_decider_sha256: second_decider_sha256(),
                file_sha256: self.table_sha256.clone(),
                gate: Some(GateWord { verdict_sha256: self.verdict_sha256.clone(), way }),
            });
        }
        match held.groups.keys().find(|group| !seen.contains(*group)) {
            Some(other) => Err(format!("gate_group_foreign: {TABLE} has the group {other:?} of {graph}, its record has not")),
            None => Ok(decided),
        }
    }
}

/// Every erased group of the contracted line `line` rests on the gate that the sum is under, `verdict_sha256`, or without
/// a gate on none.
///
/// # Errors
///
/// `OtherGate`.
pub(super) fn of_gate(graph: &str, line: &Value, verdict_sha256: Option<&str>) -> Result<()> {
    let erased = line[ERASED_GROUPS_FIELD].as_array().into_iter().flatten();
    match erased.map(|entry| entry["gate"]["verdict_sha256"].as_str()).find(|of| *of != verdict_sha256) {
        Some(other) => {
            let gate = |of: Option<&str>| of.map_or("no gate".to_owned(), |of| format!("the gate {of}"));
            Err(no("OtherGate", format!("{graph}: a group is erased by {}, the class is under {}", gate(other), gate(verdict_sha256))))
        }
        None => Ok(()),
    }
}
