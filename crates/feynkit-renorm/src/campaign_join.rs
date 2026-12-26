//! THE JOIN of two campaigns of one order (formats).
//!
//! Campaign A holds the graphs whose vertices all have loop order 0 ([`crate::group_plan::vertex_cut`]) and ran on its
//! own model file. Campaign B holds every other graph and ran on the final model. Before two sums of a class are added,
//! the join proves that campaign A computed exactly the graphs the final model still lacks:
//!
//! | check | module | says |
//! |---|---|---|
//! | inputs | [`bind`], [`packs`] | every file is the one the campaign's gate verdict, or its class verdict, leads to |
//! | classes of B | [`crate::run_class_verdict`] | every class of B passed its checks; a missing check is named |
//! | (a) | [`rules`] | every rule a graph of A names is the same in the final model, with all its value is made of |
//! | (b) | [`graphs`] | the graphs of A are the graphs of the final model under the same cut, with weights and signs |
//! | (c) | [`class_bases`] | both write a class in the same basis |
//! | (d) | [`Run`] | settings, external space, option, port, order and stage scope are equal |
//! | (e) | [`Run`] | the engine is the same binary, or a pinned decision names both |
//! | sample | [`sample`], [`computation`] | the engine makes equal values of a drawn part of the graphs |
//!
//! Every check returns its evidence or a refusal by name; none returns "not equal, but", with one exception that the
//! document names and counts: a pair of the sample may differ in the counter of harmless open contractions and in
//! nothing else ([`sample::PairOutcome::EqualOtherCount`]). The document ([`JOIN_FORMAT`]) is written only when all
//! hold, so it has no field that says "passed" and no reader has to trust one.

pub mod assemble;
pub mod bind;
pub mod class_bases;
pub mod computation;
pub mod graphs;
#[cfg(feature = "native")]
pub mod packs;
pub mod rules;
pub mod sample;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// The format of the document.
pub const JOIN_FORMAT: &str = "gamma5-campaign-join/4";
/// Stands for the digest of the rank table of a campaign that computes without one ([`packs`]).
pub const NOT_AN_INPUT: &str = "not an input of campaign A";
/// The refusal of two runs with different settings (the name of the setting follows).
pub const JOIN_SETTINGS_DIFFER: &str = "JoinSettingsDiffer";
/// The refusal of two runs of different engines without a decision that names both.
pub const JOIN_ENGINE_DIFFERS: &str = "JoinEngineDiffers";
/// The refusal of a document that cannot be read, or whose rows do not agree with each other.
pub const JOIN_MALFORMED: &str = "JoinMalformed";

/// The programs that made a run's values, by the names of the frozen identity: the engine and the contraction tool.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Engine {
    pub engine_commit: String,
    pub engine_sha256: String,
    pub contraction_tool_commit: String,
    pub contraction_tool_sha256: String,
}

/// What a run states about itself, as far as the join compares it (made by [`bind::bind`]).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Run {
    /// The engine.
    pub engine: Engine,
    /// Every setting that must be equal, by name ([`SETTINGS`]).
    pub settings: BTreeMap<String, Value>,
}

/// The settings a [`Run`] must state; one that is missing on both sides would otherwise compare equal.
pub const SETTINGS: [&str; 7] =
    ["settings_sha256", "row_form", "external_space", "direct_option", "port_model", "order", "stage_scope"];

/// The decision on two different engines: it names both.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EngineDecision {
    /// The engine of campaign A.
    pub campaign_a: Engine,
    /// The engine of campaign B.
    pub campaign_b: Engine,
    /// Where the evidence by value is, in words.
    pub evidence: String,
}

/// Checks (d) and (e): the `settings` and `engine` objects of the document. `decision`: the decision file's sha256 and
/// content.
///
/// # Errors
///
/// [`JOIN_SETTINGS_DIFFER`], [`JOIN_ENGINE_DIFFERS`].
pub fn compare_runs(a: &Run, b: &Run, decision: Option<(&str, &EngineDecision)>) -> Result<(Value, Value), String> {
    for name in SETTINGS {
        match (a.settings.get(name), b.settings.get(name)) {
            (Some(x), Some(y)) if x == y && !x.is_null() => {}
            (x, y) => {
                return Err(format!("{JOIN_SETTINGS_DIFFER}: {name}: campaign A {x:?}, campaign B {y:?} (refused)"));
            }
        }
    }
    if a.settings != b.settings {
        return Err(format!("{JOIN_SETTINGS_DIFFER}: {:?} and {:?} (refused)", a.settings, b.settings));
    }
    let engine = match decision {
        None if a.engine == b.engine => json!({"equal": a.engine}),
        Some((sha256, d)) if a.engine != b.engine && d.campaign_a == a.engine && d.campaign_b == b.engine => {
            json!({"decided": {"sha256": sha256, "decision": d}})
        }
        _ => {
            return Err(format!(
                "{JOIN_ENGINE_DIFFERS}: campaign A ran on {:?}, campaign B on {:?}; {} (refused)",
                a.engine,
                b.engine,
                if decision.is_some() { "the decision does not name these two, or they are one" } else { "no decision was given" }
            ));
        }
    };
    Ok((json!(a.settings), engine))
}

/// The document. Its rows are the evidence of the checks; that it exists says that all held.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Join {
    /// [`JOIN_FORMAT`].
    pub format: String,
    /// The full commit of the tool.
    pub tool_commit: String,
    /// sha256 of every input file, by its name in the format of the join.
    pub inputs: BTreeMap<String, String>,
    /// The checks of campaign B's records that its class verdict names as missing ([`crate::run_class_verdict`]). Not
    /// empty: only a trial may be made of the join.
    pub not_checked: BTreeSet<String>,
    /// Check (a).
    pub rules: Value,
    /// Check (b), per class.
    pub graphs: Vec<ClassCount>,
    /// Check (c): the content digest of the common basis, per class with graphs in either campaign.
    pub class_bases: BTreeMap<String, String>,
    /// Check (d).
    pub settings: Value,
    /// Check (e).
    pub engine: Value,
    /// The sample, per class with graphs in campaign A.
    pub sample: Vec<SampleCount>,
    /// The pairs of the sample with another count, of all classes.
    pub sample_other_counts: OtherCounts,
}

/// A row of `graphs`: campaign A's graphs, those of the final model under the same cut, the matched pairs, and the
/// graphs of campaign B (a class with 0 there has no sum there, and that is a statement of its plan).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClassCount {
    pub class: String,
    pub a: usize,
    #[serde(rename = "final")]
    pub final_model: usize,
    pub matched: usize,
    pub b: usize,
}

/// A row of `sample`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SampleCount {
    pub class: String,
    pub drawn: usize,
    pub equal: usize,
    pub equal_zero: usize,
    /// Equal by value, and only the counter `open_contractions.harmless` is another one.
    pub equal_other_count: usize,
}

/// How many pairs of the sample have another count, and the digest of the list that names them, `other_counts` of the
/// sample comparison ([`sample::other_counts_sha256`]).
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OtherCounts {
    pub number: usize,
    pub list_sha256: String,
}

/// The inputs a document must name, each with its sha256. `graphs_a`: the manifest of the frozen networks, or the chunk
/// table of the sealed graphs. `rank_table_a` can be [`NOT_AN_INPUT`]. `sample_computation` ([`computation`]) and the two
/// after it are as the sample comparison states them; the join does not read these files.
pub const INPUTS: [&str; 18] = [
    "model_a", "model_final", "plan_a", "plan_b", "rank_table_a", "rank_table_final", "settings_a", "settings_b",
    "class_bases_a", "class_bases_b", "verdict_a", "verdict_b", "class_verdict_b", "graphs_a",
    "sample_comparison", "sample_computation", "sample_records_a", "sample_records_final",
];

/// Whether `s` is a digest or a commit: `n` hexadecimal digits, in small letters.
fn is_hex(s: &str, n: usize) -> bool {
    s.len() == n && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

impl Join {
    /// Reads a document and checks that its rows agree: every input named, every class matched in full, a basis and a
    /// decided sample for exactly the classes with graphs.
    ///
    /// # Errors
    ///
    /// [`JOIN_MALFORMED`].
    pub fn read(text: &str) -> Result<Self, String> {
        let bad = |t: String| format!("{JOIN_MALFORMED}: {t} (refused)");
        let j: Self = serde_json::from_str(text).map_err(|e| bad(e.to_string()))?;
        j.check().map_err(bad)?;
        Ok(j)
    }

    fn check(&self) -> Result<(), String> {
        if self.format != JOIN_FORMAT {
            return Err(format!("the format is {:?}", self.format));
        }
        if !is_hex(&self.tool_commit, 40) {
            return Err("tool_commit is no full commit".into());
        }
        let mut wanted = INPUTS.to_vec();
        wanted.sort_unstable();
        let stated = |(name, s): (&String, &String)| is_hex(s, 64) || (name == "rank_table_a" && s == NOT_AN_INPUT);
        if !self.inputs.keys().map(String::as_str).eq(wanted) || !self.inputs.iter().all(stated) {
            return Err(format!("the inputs are not the {} files with their sha256", INPUTS.len()));
        }
        let mut with_graphs = BTreeMap::new();
        let mut with_sums = std::collections::BTreeSet::new();
        for r in &self.graphs {
            if r.a != r.final_model || r.a != r.matched {
                return Err(format!("the class {}: {} and {} graphs, {} matched", r.class, r.a, r.final_model, r.matched));
            }
            if r.a > 0 || r.b > 0 {
                with_sums.insert(&r.class);
            }
            if with_graphs.insert(&r.class, r.a).is_some() {
                return Err(format!("the class {} stands twice in graphs", r.class));
            }
        }
        with_graphs.retain(|_, n| *n > 0);
        if with_graphs.is_empty() {
            return Err("no class has a graph".into());
        }
        if !self.class_bases.keys().eq(with_sums) {
            return Err("class_bases are not of the classes with graphs".into());
        }
        let mut sampled = BTreeMap::new();
        for r in &self.sample {
            let all = with_graphs.get(&r.class).copied().unwrap_or(0);
            let decided = [r.equal, r.equal_zero, r.equal_other_count].into_iter().try_fold(0, usize::checked_add);
            if r.drawn == 0 || r.drawn > all || decided != Some(r.drawn) {
                return Err(format!(
                    "the sample of the class {}: {} drawn of {all}, {} equal, {} equal and zero, {} equal with another count",
                    r.class, r.drawn, r.equal, r.equal_zero, r.equal_other_count
                ));
            }
            if sampled.insert(&r.class, r.drawn).is_some() {
                return Err(format!("the class {} stands twice in sample", r.class));
            }
        }
        if !sampled.keys().eq(with_graphs.keys()) {
            return Err("the sample does not have every class with graphs".into());
        }
        let OtherCounts { number, list_sha256 } = &self.sample_other_counts;
        let counted = self.sample.iter().map(|r| r.equal_other_count).try_fold(0, usize::checked_add);
        let empty = *list_sha256 == sample::other_counts_sha256(&[]);
        if counted != Some(*number) || !is_hex(list_sha256, 64) || empty != (*number == 0) {
            return Err(format!("sample_other_counts: {number} pairs and the list {list_sha256}, the classes have {counted:?}"));
        }
        if self.rules["used"].as_array().is_none_or(Vec::is_empty) {
            return Err("rules names no used rule".into());
        }
        let engine = self.engine.as_object().filter(|o| o.len() == 1);
        if engine.is_none_or(|o| !(o.contains_key("equal") || o.contains_key("decided"))) {
            return Err("engine is neither equal nor decided".into());
        }
        Ok(())
    }
}
