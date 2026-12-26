//! The sample of the join: about one graph in 1,000 of campaign A, with every class present, computed on the final
//! model too and compared by value.
//!
//! Checks (a) to (c) say that the inputs of the two campaigns are the same. The sample says that the engine makes the
//! same value of them: an element that is zero but not recognised as zero can be written with either sign under
//! another model file, so the comparison is by value (exact reduction), not by bytes.
//!
//! The draw is a rule. Nobody chooses a graph, and a drawn graph without a decided comparison refuses.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use super::is_hex;
use crate::direct_admission::key_coordinate;
use crate::group_graphs::sha256_hex;

/// The name of the rule; part of the digest, so another rule draws other graphs.
pub const SAMPLE_RULE: &str = "gamma5-join-sample/1";
/// One graph in this many, besides the one per class.
pub const SAMPLE_MODULUS: u64 = 1000;
/// The refusal of a pair whose values differ.
pub const JOIN_SAMPLE_DIFFERS: &str = "JoinSampleDiffers";
/// The refusal of a pair in which a side has no value: a refused record or a time limit. Two such sides are not equal.
pub const JOIN_SAMPLE_UNDECIDED: &str = "JoinSampleUndecided";
/// The refusal of a compared list that is not the drawn one.
pub const JOIN_SAMPLE_NOT_DRAWN: &str = "JoinSampleNotTheDrawn";
/// The refusal of a list of other counts that is not that of the pairs with this outcome.
pub const JOIN_SAMPLE_OTHER_COUNTS: &str = "JoinSampleOtherCounts";

/// The refusal of an outcome that the evidence of its own pair contradicts.
pub const JOIN_SAMPLE_EVIDENCE: &str = "JoinSampleEvidence";
/// The counter that follows the model file, as a pointer into a record. A pair's evidence has a member of this name if
/// the counters of the two records differ: both numbers, campaign A's first.
pub const HARMLESS: &str = "/open_contractions/harmless";

/// The rule of a key whose difference has no coordinate after the exact reduction.
pub const EXACT_REDUCTION: &str = "difference_zero_by_exact_reduction";
/// The rules by which the comparison decides a key equal; their names are those of `compare_records::Verdict`.
pub const EQUALITY_RULES: [&str; 4] =
    ["expanded_difference_zero", "equal_up_to_summed_labels", "difference_zero_in_scheme_canonical_form", EXACT_REDUCTION];

/// The number the rule gives the graph `id` of the plan `plan_sha256`.
#[must_use]
pub fn draw_number(plan_sha256: &str, id: &str) -> u64 {
    let d = Sha256::digest(format!("{SAMPLE_RULE}\0{plan_sha256}\0{id}").as_bytes());
    u64::from_be_bytes(d[..8].try_into().expect("eight bytes"))
}

/// The drawn graphs of a class: every graph whose number is a multiple of [`SAMPLE_MODULUS`], and the graph with the
/// smallest number (so that a class with graphs has at least one).
#[must_use]
pub fn draw<'a>(plan_sha256: &str, ids: impl IntoIterator<Item = &'a String>) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let mut least: Option<(u64, &String)> = None;
    for id in ids {
        let n = draw_number(plan_sha256, id);
        if n % SAMPLE_MODULUS == 0 {
            out.insert(id.clone());
        }
        if least.is_none_or(|l| (n, id) < l) {
            least = Some((n, id));
        }
    }
    out.extend(least.map(|(_, id)| id.clone()));
    out
}

/// How one pair compared.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PairOutcome {
    /// Both sides have a value and the values are equal.
    Equal,
    /// Both sides have a value, equal, and it is zero (no key).
    EqualZero,
    /// Both sides have a value and the values are equal, but the records are not: the counter
    /// `open_contractions.harmless` differs, and nothing else that is compared. The counter tells how the engine went,
    /// and it follows the model file; `open_contractions.finished` beside it must be the same. Never counted as equal:
    /// [`SampleComparison::other_counts`] names every such pair with both counts.
    EqualOtherCount,
    /// Both sides have a value and the values differ.
    Different,
    /// At least one side has no value.
    Undecided,
}

/// The format of the comparison of the drawn pairs (`gammaloop-compare-records join-sample`).
pub const SAMPLE_COMPARISON_FORMAT: &str = "gamma5-join-sample-comparison/4";

/// The comparison of the drawn pairs, as the join reads it. Every digest is of the bytes that the comparison itself read;
/// it holds them against the document of the computation ([`super::computation`]) and is written only if they agree. The
/// code with which the comparing program ended is in the receipt of its unit; here the outcomes decide.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SampleComparison {
    /// [`SAMPLE_COMPARISON_FORMAT`].
    pub format: String,
    /// The full commit of the tool.
    pub tool_commit: String,
    /// sha256 of the program that made the comparison.
    pub program_sha256: String,
    /// sha256 of the list of the pairs that the draw wrote.
    pub pairs_sha256: String,
    /// sha256 of the table of the graph files that the draw wrote.
    pub dots_tsv_sha256: String,
    /// sha256 of the document of the computation.
    pub computation_sha256: String,
    /// sha256 of the final model file.
    pub model_final_sha256: String,
    /// The digest of that model's index block, which every compared record on the final model states (`index_model`).
    pub index_model_final: String,
    /// sha256 of the settings and of the engine of the computation, as its document states them.
    pub settings_sha256: String,
    pub engine_final_sha256: String,
    /// The engine commit every compared record of campaign A states; the join compares it with the run's.
    pub engine_a: String,
    /// The engine commit every compared record on the final model states.
    pub engine_final: String,
    /// sha256 over the sorted sha256 of the records files of each side.
    pub records_a_sha256: String,
    /// The same of the records on the final model.
    pub records_final_sha256: String,
    /// The pairs, in the order of `a`, each graph once.
    pub pairs: Vec<ComparedPair>,
    /// The pairs with the outcome [`PairOutcome::EqualOtherCount`], in the order of `pairs`.
    pub other_counts: Vec<OtherCount>,
}

impl SampleComparison {
    /// Checks that the document agrees with itself: the pairs stand in the order of `a`, each graph once;
    /// `other_counts` names exactly the pairs with that outcome, each with two different counts; and no accepted pair
    /// has an outcome that its evidence contradicts ([`ComparedPair::check_evidence`]). Whether the evidence is true,
    /// only the comparison itself can say.
    ///
    /// # Errors
    ///
    /// [`JOIN_SAMPLE_NOT_DRAWN`], [`JOIN_SAMPLE_OTHER_COUNTS`], [`JOIN_SAMPLE_EVIDENCE`].
    pub fn check(&self) -> Result<(), String> {
        let of_all = [
            ("program_sha256", &self.program_sha256), ("pairs_sha256", &self.pairs_sha256), ("dots_tsv_sha256", &self.dots_tsv_sha256),
            ("computation_sha256", &self.computation_sha256), ("model_final_sha256", &self.model_final_sha256),
            ("index_model_final", &self.index_model_final), ("settings_sha256", &self.settings_sha256),
            ("engine_final_sha256", &self.engine_final_sha256), ("records_a_sha256", &self.records_a_sha256),
            ("records_final_sha256", &self.records_final_sha256),
        ];
        let of_pairs = self.pairs.iter().flat_map(|p| [("dot_sha256", &p.dot_sha256), ("dot_canonical_sha256", &p.dot_canonical_sha256)]);
        if let Some((name, digest)) = of_all.into_iter().chain(of_pairs).find(|(_, d)| !is_hex(d, 64)) {
            return Err(format!("{JOIN_SAMPLE_NOT_DRAWN}: {name} is {digest:?}, no sha256 (refused)"));
        }
        if let Some((x, y)) = self.pairs.iter().zip(self.pairs.iter().skip(1)).find(|(x, y)| x.a >= y.a) {
            let what = if x.a == y.a { "is compared twice" } else { "stands before a smaller one" };
            return Err(format!("{JOIN_SAMPLE_NOT_DRAWN}: the graph {} {what}: {} (refused)", x.a, y.a));
        }
        let with = self.pairs.iter().filter(|p| p.outcome == PairOutcome::EqualOtherCount);
        let of_pairs: Vec<_> = with.map(|p| (&p.class, &p.a, &p.final_model)).collect();
        let listed: Vec<_> = self.other_counts.iter().map(|c| (&c.class, &c.a, &c.final_model)).collect();
        if of_pairs != listed {
            return Err(format!("{JOIN_SAMPLE_OTHER_COUNTS}: the pairs are {of_pairs:?}, the list has {listed:?} (refused)"));
        }
        if let Some(c) = self.other_counts.iter().find(|c| c.harmless_a == c.harmless_final) {
            return Err(format!("{JOIN_SAMPLE_OTHER_COUNTS}: the pair {}: {} on both sides (refused)", c.a, c.harmless_a));
        }
        let mut listed = self.other_counts.iter().map(|c| [c.harmless_a, c.harmless_final]);
        self.pairs.iter().try_for_each(|p| {
            p.check_evidence(if p.outcome == PairOutcome::EqualOtherCount { listed.next() } else { None })
        })
    }
}

/// A pair whose values are equal and whose counter `open_contractions.harmless` is not.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct OtherCount {
    /// The class.
    pub class: String,
    /// The ID on campaign A's model.
    pub a: String,
    /// The ID on the final model.
    #[serde(rename = "final")]
    pub final_model: String,
    /// The counter in campaign A's record.
    pub harmless_a: u64,
    /// The counter in the record on the final model.
    pub harmless_final: u64,
}

/// The sha256 of a list of other counts: one line per pair, its five fields in their order, by tabs. Of the file it is
/// `jq -r '.other_counts[] | [.class, .a, .final, .harmless_a, .harmless_final] | @tsv' FILE | sha256sum`.
#[must_use]
pub fn other_counts_sha256(list: &[OtherCount]) -> String {
    let line = |c: &OtherCount| format!("{}\t{}\t{}\t{}\t{}\n", c.class, c.a, c.final_model, c.harmless_a, c.harmless_final);
    sha256_hex(list.iter().map(line).collect::<String>().as_bytes())
}

/// One compared pair.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ComparedPair {
    /// The class.
    pub class: String,
    /// The ID on campaign A's model.
    pub a: String,
    /// The sha256 of campaign A's record of the graph, its line without the newline. `None` (written as `null`, never
    /// left out): there is no record.
    #[serde(deserialize_with = "Option::deserialize")]
    pub a_record_sha256: Option<String>,
    /// The ID on the final model.
    #[serde(rename = "final")]
    pub final_model: String,
    /// The sha256 of the graph's file on the final model, which the engine read, and of its text in canonical form, which
    /// is the same for every process that generates the graph ([`super::computation::GraphFile`]).
    pub dot_sha256: String,
    pub dot_canonical_sha256: String,
    /// The outcome.
    pub outcome: PairOutcome,
    /// What decided it: per list of keys the rule of each key and, if they differ, both counts ([`HARMLESS`]); or the
    /// fields that differ, the two statuses, the two certificates of the constant.
    pub evidence: Value,
}

/// Whether a list of keys in the evidence says of itself that its values are equal: the coordinates `(r, k)` ascend, each
/// once; at least one record has the key; and it is decided equal by one of [`EQUALITY_RULES`], by [`EXACT_REDUCTION`]
/// exactly with a reduction that was not refused and left no coordinate of the difference.
fn all_equal(keys: &Value) -> bool {
    let decided = |k: &Value| {
        let (Some(new), Some(old), Some(rule)) = (k["in_new"].as_bool(), k["in_old"].as_bool(), k["rule"].as_str()) else { return false };
        let reduced = match k.get("exact_reduction") {
            Some(r) => rule == EXACT_REDUCTION && r.get("refused").is_none() && r["coordinates_difference"].as_u64() == Some(0),
            None => rule != EXACT_REDUCTION,
        };
        k["status"] == "equal" && (new || old) && EQUALITY_RULES.contains(&rule) && reduced
    };
    let Some(keys) = keys.as_array() else { return false };
    let at: Vec<_> = keys.iter().map(key_coordinate).collect();
    at.iter().all(Option::is_some) && at.is_sorted_by(|x, y| x < y) && keys.iter().all(decided)
}

impl ComparedPair {
    /// Holds an accepted outcome against the pair's evidence. `counts`: the two numbers of `other_counts`, for a pair
    /// that stands there. The evidence has the same two numbers, and none for another outcome; every key of every list
    /// is decided equal ([`all_equal`]); and the graph has no key exactly if the outcome says zero. The record of campaign
    /// A is named by its digest. A pair that is not accepted may have any evidence.
    fn check_evidence(&self, counts: Option<[u64; 2]>) -> Result<(), String> {
        let zero = match self.outcome {
            PairOutcome::Equal => Some(false),
            PairOutcome::EqualZero => Some(true),
            PairOutcome::EqualOtherCount => None,
            PairOutcome::Different | PairOutcome::Undecided => return Ok(()),
        };
        let (a, sha256) = (&self.a, &self.a_record_sha256);
        if !sha256.as_ref().is_some_and(|s| is_hex(s, 64)) {
            return Err(format!("{JOIN_SAMPLE_NOT_DRAWN}: the graph {a}: equal, and campaign A's record is {sha256:?} (refused)"));
        }
        let not = |t: String| Err(format!("{JOIN_SAMPLE_EVIDENCE}: the pair {a} is {:?}, its evidence {t} (refused)", self.outcome));
        let Some(evidence) = self.evidence.as_object() else {
            return not(format!("is {}", self.evidence));
        };
        let stated = evidence.get(HARMLESS);
        if stated != counts.map(|c| json!(c)).as_ref() {
            return Err(format!("{JOIN_SAMPLE_OTHER_COUNTS}: the pair {a}: the evidence has {stated:?}, the list {counts:?} (refused)"));
        }
        if let Some((name, keys)) = evidence.iter().find(|(name, keys)| *name != HARMLESS && !all_equal(keys)) {
            return not(format!("has {name}: {keys}"));
        }
        match (evidence.get("keys").and_then(Value::as_array), zero) {
            (None, _) => not("has no keys of the graph".into()),
            (Some(keys), Some(zero)) if keys.is_empty() != zero => not(format!("has {} keys of the graph", keys.len())),
            _ => Ok(()),
        }
    }
}

/// The sample of one class.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ClassSample {
    /// Graphs drawn, all compared.
    pub drawn: usize,
    /// Pairs equal by value with at least one key.
    pub equal: usize,
    /// Pairs equal by value and zero.
    pub equal_zero: usize,
    /// Pairs equal by value with another count ([`PairOutcome::EqualOtherCount`]).
    pub equal_other_count: usize,
}

impl ClassSample {
    /// A row of the proof's `sample`.
    #[must_use]
    pub fn to_json(&self, class: &str) -> Value {
        json!({"class": class, "drawn": self.drawn, "equal": self.equal, "equal_zero": self.equal_zero,
            "equal_other_count": self.equal_other_count})
    }
}

/// The sample of a class: `outcomes` (by the ID of campaign A) must be exactly the drawn graphs, all equal by value.
///
/// # Errors
///
/// [`JOIN_SAMPLE_NOT_DRAWN`], [`JOIN_SAMPLE_DIFFERS`], [`JOIN_SAMPLE_UNDECIDED`], each naming the graphs.
pub fn check_sample(
    class: &str,
    drawn: &BTreeSet<String>,
    outcomes: &BTreeMap<String, PairOutcome>,
) -> Result<ClassSample, String> {
    let compared: BTreeSet<&String> = outcomes.keys().collect();
    let wanted: BTreeSet<&String> = drawn.iter().collect();
    if compared != wanted {
        return Err(format!(
            "{JOIN_SAMPLE_NOT_DRAWN}: the class {class}: drawn and not compared {:?}, compared and not drawn {:?} \
             (refused)",
            wanted.difference(&compared).collect::<Vec<_>>(),
            compared.difference(&wanted).collect::<Vec<_>>(),
        ));
    }
    let with = |o: PairOutcome| outcomes.iter().filter(move |(_, x)| **x == o).map(|(id, _)| id).collect::<Vec<_>>();
    for (o, name, what) in [
        (PairOutcome::Different, JOIN_SAMPLE_DIFFERS, "differ by value"),
        (PairOutcome::Undecided, JOIN_SAMPLE_UNDECIDED, "have no value on at least one side"),
    ] {
        let ids = with(o);
        if !ids.is_empty() {
            return Err(format!("{name}: the class {class}: the pairs {ids:?} {what} (refused)"));
        }
    }
    Ok(ClassSample {
        drawn: drawn.len(),
        equal: with(PairOutcome::Equal).len(),
        equal_zero: with(PairOutcome::EqualZero).len(),
        equal_other_count: with(PairOutcome::EqualOtherCount).len(),
    })
}
