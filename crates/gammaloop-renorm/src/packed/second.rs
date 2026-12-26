//! The verdicts of the second decider on the retained groups of held graphs ([`super::flags`]).
//!
//! The engine's own reader called every group of such a graph zero. The class passes only when an independent program
//! says the same of every group: `zside`, exact, in components, without the engine's algebra. It writes one file for the
//! records it was given; the gate reads the file of a class from `RUN/checks/second_decider/<class>.jsonl`. It counts only
//! as a whole: from the decider whose source the gate was told, with one outcome per group. Verdicts are found by the
//! graph, the place of the group and the sha256 of its terms, so a verdict on another text is none on this one.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::flags::{Group, State};

/// The form of the file and the name its decider has in it.
const SCHEMA: &str = "zside/1";
const DECIDER: &str = "second_decider";

/// Texts of the second decider whose verdicts count for nothing any more, whichever the gate was told, with the reason.
const WITHDRAWN: [(&str, &str); 1] = [(
    "25ef4dda90e43ec2be5128ed7c2844005b0f4edcec1cf834fe5584b9cb1547a1",
    "it has no rule E7, which a class at three loops needs (a later text is needed)",
)];

/// Why the verdicts of the second decider with the source `sha256` count for nothing any more, if they do not.
#[must_use]
pub fn withdrawn(sha256: &str) -> Option<&'static str> {
    WITHDRAWN.iter().find(|(text, _)| *text == sha256).map(|(_, why)| *why)
}

/// A graph with retained groups.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Held {
    pub record_sha256: String,
    /// Whether the graph's own constant has groups; else only an element of it.
    pub own: bool,
    /// Whether every group is zero for the engine's reader.
    pub zero: bool,
    pub groups: BTreeSet<Group>,
}

impl Held {
    #[must_use]
    pub fn state(&self) -> State {
        State::of(self.own, self.zero)
    }
}

/// Where the verdicts on the held graphs of a class lie.
#[must_use]
pub fn verdicts_path(run_dir: &Path, class: &str) -> PathBuf {
    run_dir.join("checks").join(DECIDER).join(format!("{class}.jsonl"))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Head {
    schema: String,
    decider: String,
    decider_sha256: String,
    header: bool,
    #[serde(rename = "inputs")]
    _inputs: Vec<Value>,
    #[serde(rename = "tool")]
    _tool: String,
    #[serde(rename = "tool_version")]
    _tool_version: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Line {
    schema: String,
    decider: String,
    decider_sha256: String,
    graph: String,
    location: String,
    r: u64,
    k: u64,
    mass_state: String,
    factor: String,
    terms_sha256: String,
    outcome: String,
    detail: String,
}

/// The outcomes of one file by graph and group.
#[derive(Debug, Default, PartialEq)]
pub struct Verdicts(BTreeMap<(String, Group), (String, String)>);

impl Verdicts {
    /// The file at `path`, written by the decider whose source has the sha256 `decider`; or why it counts for nothing.
    ///
    /// # Errors
    ///
    /// A file that is there and cannot be read.
    pub fn read(path: &Path, decider: &str) -> Result<Result<Verdicts, String>> {
        match std::fs::read_to_string(path) {
            Ok(text) => Ok(Verdicts::of(&text, decider)),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Err("no verdicts of the second decider".into())),
            Err(e) => Err(e).wrap_err_with(|| format!("reading {}", path.display())),
        }
    }

    fn of(text: &str, decider: &str) -> Result<Verdicts, String> {
        // the decider ends every line; a file cut behind a whole line cannot be told, a group without a verdict can
        let body = text.strip_suffix('\n').ok_or("verdicts whose last line has no end")?;
        let mut lines = body.split('\n');
        let head: Head = serde_json::from_str(lines.next().unwrap_or_default()).map_err(|e| format!("verdicts without their first line: {e}"))?;
        if !head.header || head.schema != SCHEMA || head.decider != DECIDER {
            return Err(format!("verdicts of the form {} by {}, not {SCHEMA} by {DECIDER}", head.schema, head.decider));
        }
        if let Some(why) = withdrawn(&head.decider_sha256) {
            return Err(format!("[Withdrawn] verdicts of the second decider {}: {why}", head.decider_sha256));
        }
        if head.decider_sha256 != decider {
            return Err(format!("verdicts of another second decider: {}, not {decider}", head.decider_sha256));
        }
        let mut out = BTreeMap::new();
        for (n, line) in lines.enumerate() {
            let l: Line = serde_json::from_str(line).map_err(|e| format!("verdict {}: {e}", n + 1))?;
            if l.schema != SCHEMA || l.decider != DECIDER || l.decider_sha256 != decider {
                return Err(format!("verdict {} is not of the decider of its file", n + 1));
            }
            let group = Group { location: l.location, r: l.r, k: l.k, mass_state: l.mass_state, factor: l.factor, terms_sha256: l.terms_sha256 };
            let said = (l.outcome, l.detail);
            // a graph with two attempts of the same text has the same verdict twice
            if let Some(before) = out.insert((l.graph.clone(), group), said.clone())
                && before != said
            {
                return Err(format!("two verdicts on one group of {}: {} and {}", l.graph, before.0, said.0));
            }
        }
        Ok(Verdicts(out))
    }

    /// The outcome and its detail for the group `g` of `graph`.
    #[must_use]
    pub fn said(&self, graph: &str, g: &Group) -> Option<(&str, &str)> {
        self.0.get(&(graph.to_owned(), g.clone())).map(|(outcome, detail)| (outcome.as_str(), detail.as_str()))
    }

    /// Why `graph` is not zero in every group for the second decider.
    #[must_use]
    pub fn lacks(&self, graph: &str, held: &Held) -> Option<String> {
        if held.groups.is_empty() {
            return Some("held without a group".into());
        }
        let mut kinds: BTreeMap<&str, (usize, &str)> = BTreeMap::new();
        for g in &held.groups {
            let (kind, detail) = match self.said(graph, g) {
                None => ("without a verdict", ""),
                Some(("zero", "")) => continue,
                Some(said) => said,
            };
            kinds.entry(kind).or_insert((0, detail)).0 += 1;
        }
        let said: Vec<String> = kinds.into_iter().map(|(kind, (n, detail))| format!("{n} {kind} {detail:?}")).collect();
        (!said.is_empty()).then(|| format!("not every one of its {} groups is zero for the second decider: {}", held.groups.len(), said.join(", ")))
    }
}

#[cfg(test)]
pub(super) mod tests {
    use serde_json::json;

    use super::*;

    /// The verdicts of a decider: graph, group, outcome, detail.
    pub(in crate::packed) fn verdicts(of: &[(&str, &Group, &str, &str)]) -> Verdicts {
        Verdicts(of.iter().map(|(graph, g, o, d)| (((*graph).to_owned(), (*g).clone()), ((*o).to_owned(), (*d).to_owned()))).collect())
    }

    fn group(terms: &str) -> Group {
        Group { location: "record".into(), r: 0, k: 0, mass_state: "identified".into(), factor: "log(m)".into(), terms_sha256: terms.into() }
    }

    fn head() -> Value {
        json!({"decider": DECIDER, "decider_sha256": "d", "header": true, "inputs": [], "schema": SCHEMA, "tool": "zside", "tool_version": "0.1.0"})
    }

    fn line(graph: &str, terms: &str, outcome: &str, detail: &str) -> Value {
        json!({"schema": SCHEMA, "graph": graph, "location": "record", "r": 0, "k": 0, "mass_state": "identified", "factor": "log(m)",
            "terms_sha256": terms, "decider": DECIDER, "decider_sha256": "d", "outcome": outcome, "detail": detail})
    }

    fn text(lines: &[Value]) -> String {
        lines.iter().map(|l| format!("{l}\n")).collect()
    }

    #[test]
    fn every_group_needs_a_zero_of_the_named_decider() {
        let held = Held { record_sha256: "r".into(), own: true, zero: true, groups: BTreeSet::from([group("a"), group("b")]) };
        let of = |lines: &[Value]| Verdicts::of(&text(lines), "d");
        let zero = [head(), line("g", "a", "zero", ""), line("g", "b", "zero", ""), line("h", "a", "nonzero", "w"), line("g", "a", "zero", "")];
        assert_eq!(of(&zero).unwrap().lacks("g", &held), None);
        for (lines, why) in [
            (vec![head()], "2 without a verdict"),
            (vec![head(), line("g", "a", "zero", ""), line("h", "b", "zero", "")], "1 without a verdict"),
            (vec![head(), line("g", "a", "zero", ""), line("g", "c", "zero", "")], "1 without a verdict"),
            (vec![head(), line("g", "a", "zero", ""), line("g", "b", "nonzero", "w")], "1 nonzero \"w\""),
            (vec![head(), line("g", "a", "refused", "Slot"), line("g", "b", "refused", "Slot")], "2 refused \"Slot\""),
            (vec![head(), line("g", "a", "zero", "yes, but"), line("g", "b", "zero", "")], "1 zero \"yes, but\""),
        ] {
            let l = of(&lines).unwrap().lacks("g", &held).unwrap();
            assert!(l.contains("its 2 groups") && l.contains(why), "{why}: {l}");
        }
        assert!(of(&zero).unwrap().lacks("g", &Held { groups: BTreeSet::new(), ..held.clone() }).is_some());
    }

    #[test]
    fn a_withdrawn_text_of_the_decider_counts_for_nothing() {
        let (old, _) = WITHDRAWN[0];
        let by = |text: &str| {
            let mut lines = [head(), line("g", "a", "zero", "")];
            lines.iter_mut().for_each(|l| l["decider_sha256"] = json!(text));
            super::Verdicts::of(&lines.iter().map(|l| format!("{l}\n")).collect::<String>(), text)
        };
        assert!(by(old).unwrap_err().starts_with("[Withdrawn]"));
        assert!(by("1111111111111111111111111111111111111111111111111111111111111111").is_ok());
    }

    #[test]
    fn a_file_counts_only_as_a_whole() {
        let good = [head(), line("g", "a", "zero", "")];
        assert!(Verdicts::of(&text(&good), "d").is_ok());
        assert!(Verdicts::of(&text(&good), "e").unwrap_err().contains("another second decider: d, not e"));
        let with = |at: usize, key: &str, v: Value| {
            let mut l = good.clone();
            l[at][key] = v;
            text(&l)
        };
        for (bad, why) in [
            (String::new(), "has no end"),
            (text(&good).trim_end().to_owned(), "has no end"),
            (text(&good[1..]), "without their first line"),
            (with(0, "schema", json!("zside/2")), "zside/2"),
            (with(0, "header", json!(false)), "of the form"),
            (with(1, "decider_sha256", json!("e")), "not of the decider of its file"),
            (with(1, "more", json!(1)), "verdict 1"),
            (text(&[head(), line("g", "a", "zero", ""), line("g", "a", "refused", "x")]), "two verdicts on one group of g"),
        ] {
            let e = Verdicts::of(&bad, "d").unwrap_err();
            assert!(e.contains(why), "{why}: {e}");
        }
    }
}
