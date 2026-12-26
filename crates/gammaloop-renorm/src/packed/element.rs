//! The word of two programs on the retained groups at the elements of a graph.
//!
//! At an element, a subgraph's counterterm, terms can stand that vanish only by the momentum conservation of that
//! element, which the engine's reader does not use. A graph whose groups stand at elements only passes if for every group
//! both programs say zero:
//! - the checker, in `RUN/checks/element_groups/<class>.jsonl`, of the program and with the table of accepted runs whose
//!   answers count for the gate;
//! - `zside`: its second decider without any relation ([`super::second`]) or, for a group which that leaves, its command
//!   `conserve` in `RUN/checks/conservation/<class>.jsonl`, of the source whose sha256 the gate was told.
//!
//! Both speak of the graph's record and of its DOT file by sha256: the checker names the record with and without the end
//! of its line, `zside` without. A line about another text is none on this one. A group that one of them does not have,
//! leaves or refuses keeps its class waiting; one that is not zero for either is named `[GroupNotZero]`. A group in the
//! graph's own final value is not covered, whatever stands here.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr};
use serde::Deserialize;
use serde::de::DeserializeOwned;
use serde_json::Value;

use super::closing::Checker;
use super::flags::Group;
use super::second::{Held, Verdicts};

/// The forms of the two files.
const GROUPS: &str = "gamma5.graphcheck.element-groups/1";
const CONSERVED: &str = "zside-conservation/1";
const CONSERVATION: &str = "conservation";
/// What `zside conserve` says of a group in which nothing is left.
pub const ZERO_BY_CONSERVATION: &str = "zero by the element's conservation";
/// What a program says of a group that is certainly not zero: the checker, the second decider.
const NOT_ZERO: [&str; 2] = ["not_zero", "nonzero"];

/// Where the checker's list of the groups of a class lies.
#[must_use]
pub fn groups_path(run_dir: &Path, class: &str) -> PathBuf {
    run_dir.join("checks/element_groups").join(format!("{class}.jsonl"))
}

/// Where the answers of `zside conserve` on the groups of a class lie.
#[must_use]
pub fn conserved_path(run_dir: &Path, class: &str) -> PathBuf {
    run_dir.join("checks").join(CONSERVATION).join(format!("{class}.jsonl"))
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GroupsHead {
    schema: String,
    program_sha256: String,
    #[serde(deserialize_with = "Option::deserialize")]
    accepted_sha256: Option<String>,
    graphs: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GroupsLine {
    graph: String,
    record_sha256: String,
    line_sha256: String,
    dot_sha256: String,
    location: String,
    r: u64,
    k: u64,
    mass_state: String,
    factor: String,
    terms_sha256: String,
    outcome: String,
    detail: String,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConservedHead {
    schema: String,
    decider: String,
    decider_sha256: String,
    #[serde(rename = "list_sha256")]
    _list_sha256: String,
    graphs: usize,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConservedLine {
    schema: String,
    decider: String,
    decider_sha256: String,
    graph: String,
    record_sha256: String,
    dot_sha256: String,
    location: String,
    r: u64,
    k: u64,
    mass_state: String,
    factor: String,
    terms_sha256: String,
    #[serde(rename = "relation")]
    _relation: Value,
    outcome: String,
    detail: String,
}

/// What a program says of one group, and of which texts.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Said {
    /// The record's line with its end; `zside` does not name it.
    record: Option<String>,
    /// The record's line without its end.
    line: String,
    dot: String,
    outcome: String,
    detail: String,
}

type Lines = BTreeMap<(String, Group), Said>;

/// The two lists of a class, or why one of them counts for nothing.
#[derive(Debug)]
pub struct ElementWords {
    checker: Result<Lines, String>,
    conserved: Result<Lines, String>,
}

/// The lines behind the first one of a file whose lines all have an end, and that first line.
fn read<H: DeserializeOwned, L: DeserializeOwned>(path: &Path, whose: &str) -> Result<Result<(H, Vec<L>), String>> {
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Err(format!("no list of {whose}"))),
        Err(e) => return Err(e).wrap_err_with(|| format!("reading {}", path.display())),
    };
    let parsed = || -> Result<(H, Vec<L>), String> {
        let mut lines = text.strip_suffix('\n').ok_or("its last line has no end")?.split('\n').enumerate();
        let first = lines.next().map_or("", |(_, l)| l);
        let head = serde_json::from_str(first).map_err(|e| format!("its first line: {e}"))?;
        let rest = lines.map(|(n, l)| serde_json::from_str(l).map_err(|e| format!("line {}: {e}", n + 1))).collect::<Result<_, _>>()?;
        Ok((head, rest))
    };
    Ok(parsed().map_err(|why| format!("the list of {whose} is none: {why}")))
}

/// The lines by graph and group. `graphs`: how many graphs the first line speaks of; a file cut behind a line has fewer.
fn by_group(whose: &str, graphs: usize, lines: impl Iterator<Item = (String, Group, Said)>) -> Result<Lines, String> {
    let mut out = Lines::new();
    for (graph, group, said) in lines {
        if out.insert((graph.clone(), group), said).is_some() {
            return Err(format!("the list of {whose} has a group of {graph} twice"));
        }
    }
    let there = out.keys().map(|(graph, _)| graph).collect::<BTreeSet<_>>().len();
    if there == graphs { Ok(out) } else { Err(format!("the list of {whose} has {there} graphs, its first line says {graphs}")) }
}

impl ElementWords {
    /// The lists of `class` in the run `run_dir`: that of one of the `checkers`, and that of the `zside conserve` whose
    /// source has the sha256 `conservation`.
    ///
    /// # Errors
    ///
    /// A file that is there and cannot be read.
    pub fn read(run_dir: &Path, class: &str, checkers: &BTreeMap<String, Checker>, conservation: &str) -> Result<ElementWords> {
        let (theirs, ours) = ("the checker", "zside conserve");
        let checker = read::<GroupsHead, GroupsLine>(&groups_path(run_dir, class), theirs)?.and_then(|(head, lines)| {
            let by = Checker { program_sha256: head.program_sha256, accepted_sha256: head.accepted_sha256 };
            if head.schema != GROUPS || !checkers.values().any(|c| *c == by) {
                return Err(format!("the list of {theirs} is of the form {} and by {by:?}, not {GROUPS} by a checker whose answers count", head.schema));
            }
            let line = |l: GroupsLine| {
                let group = Group { location: l.location, r: l.r, k: l.k, mass_state: l.mass_state, factor: l.factor, terms_sha256: l.terms_sha256 };
                (l.graph, group, Said { record: Some(l.record_sha256), line: l.line_sha256, dot: l.dot_sha256, outcome: l.outcome, detail: l.detail })
            };
            by_group(theirs, head.graphs, lines.into_iter().map(line))
        });
        let conserved = read::<ConservedHead, ConservedLine>(&conserved_path(run_dir, class), ours)?.and_then(|(head, lines)| {
            let is = |schema: &str, decider: &str, sha256: &str| schema == CONSERVED && decider == CONSERVATION && sha256 == conservation;
            let all = lines.iter().all(|l| is(&l.schema, &l.decider, &l.decider_sha256));
            if !is(&head.schema, &head.decider, &head.decider_sha256) || !all {
                return Err(format!("the list of {ours} is of the form {} and by {}, not {CONSERVED} by {conservation}", head.schema, head.decider_sha256));
            }
            let line = |l: ConservedLine| {
                let group = Group { location: l.location, r: l.r, k: l.k, mass_state: l.mass_state, factor: l.factor, terms_sha256: l.terms_sha256 };
                (l.graph, group, Said { record: None, line: l.record_sha256, dot: l.dot_sha256, outcome: l.outcome, detail: l.detail })
            };
            by_group(ours, head.graphs, lines.into_iter().map(line))
        });
        Ok(ElementWords { checker, conserved })
    }

    /// What `zside conserve` says of the group `g` of `graph`, if it was asked.
    #[must_use]
    pub fn conserved(&self, graph: &str, g: &Group) -> Option<(&str, &str)> {
        let said = self.conserved.as_ref().ok()?.get(&(graph.to_owned(), g.clone()))?;
        Some((said.outcome.as_str(), said.detail.as_str()))
    }

    /// Why `graph`, with the groups of `held` at its elements and the DOT file `dot_sha256`, does not pass: a sentence for
    /// what waits and one for what is not zero. `second`: the verdicts of the second decider on the class.
    #[must_use]
    pub fn lacks(&self, graph: &str, held: &Held, dot_sha256: &str, second: &Result<Verdicts, String>) -> Vec<String> {
        if held.groups.is_empty() {
            return vec!["held without a group".into()];
        }
        let (mut waits, mut not_zero) = (BTreeMap::<String, usize>::new(), BTreeMap::<String, usize>::new());
        for g in &held.groups {
            let key = (graph.to_owned(), g.clone());
            let mut say = |outcome: &str, what: String| *if NOT_ZERO.contains(&outcome) { &mut not_zero } else { &mut waits }.entry(what).or_default() += 1;
            if !g.location.starts_with("element:") {
                say("", "in the graph's own value, which no proof at an element covers".into());
                continue;
            }
            let theirs = self.checker.as_ref().map(|lines| lines.get(&key));
            match &theirs {
                Err(why) => say("", (*why).clone()),
                Ok(None) => say("", "without a line of the checker".into()),
                Ok(Some(s)) if s.record.as_ref() != Some(&held.record_sha256) => say("", "with a line of the checker about another record".into()),
                Ok(Some(s)) if s.dot != dot_sha256 => say("", "with a line of the checker about another DOT file".into()),
                Ok(Some(s)) if s.outcome == "zero" && s.detail.is_empty() => {}
                Ok(Some(s)) => say(&s.outcome, format!("{} for the checker {:?}", s.outcome, s.detail)),
            }
            let plain = second.as_ref().ok().and_then(|v| v.said(graph, g));
            match plain {
                Some(("zero", "")) => continue,
                Some((o, d)) if NOT_ZERO.contains(&o) => {
                    say(o, format!("{o} for the second decider {d:?}"));
                    continue;
                }
                _ => {}
            }
            match self.conserved.as_ref().map(|lines| lines.get(&key)) {
                Err(why) => say("", why.clone()),
                Ok(None) => say("", "without a line of zside conserve".into()),
                // the checker's line says that both digests are of one record
                Ok(Some(s)) if theirs.as_ref().ok().copied().flatten().is_some_and(|t| t.line != s.line) => {
                    say("", "with a line of zside conserve about another record".into());
                }
                Ok(Some(s)) if s.dot != dot_sha256 => say("", "with a line of zside conserve about another DOT file".into()),
                Ok(Some(s)) if s.outcome == ZERO_BY_CONSERVATION && s.detail.is_empty() => {}
                Ok(Some(s)) => say(&s.outcome, format!("{} for zside conserve {:?}", s.outcome, s.detail)),
            }
        }
        let told = |kinds: BTreeMap<String, usize>| kinds.into_iter().map(|(kind, n)| format!("{n} {kind}")).collect::<Vec<_>>().join(", ");
        let mut out = Vec::new();
        if !not_zero.is_empty() {
            out.push(format!("[GroupNotZero] of its {} groups {}", held.groups.len(), told(not_zero)));
        }
        if !waits.is_empty() {
            out.push(format!("of its {} groups {}", held.groups.len(), told(waits)));
        }
        out
    }
}

#[cfg(test)]
pub(super) mod tests {
    use serde_json::json;

    use super::*;
    use crate::packed::second::tests::verdicts;

    pub(in crate::packed) fn group(location: &str, terms: &str) -> Group {
        Group { location: location.into(), r: 0, k: 0, mass_state: "identified".into(), factor: "l".into(), terms_sha256: terms.into() }
    }

    /// The two files of a class: a zero of both programs for each of the groups of `graph`, whose record has the sha256
    /// `record` with and `line` without the end of its line.
    pub(in crate::packed) fn both_zero(graph: &str, record: &str, dot: &str, groups: &[Group]) -> [Vec<Value>; 2] {
        let line = |g: &Group, more: Value| {
            let mut out = serde_json::to_value(g).unwrap();
            out.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            out
        };
        let mut checker = vec![json!({"schema": GROUPS, "program_sha256": "program", "accepted_sha256": "table", "graphs": 1})];
        checker.extend(groups.iter().map(|g| {
            line(g, json!({"graph": graph, "record_sha256": record, "line_sha256": "line", "dot_sha256": dot, "outcome": "zero", "detail": ""}))
        }));
        let mut conserved = vec![json!({"schema": CONSERVED, "decider": CONSERVATION, "decider_sha256": "source", "list_sha256": "x", "graphs": 1})];
        conserved.extend(groups.iter().map(|g| {
            line(g, json!({"graph": graph, "record_sha256": "line", "dot_sha256": dot, "schema": CONSERVED, "decider": CONSERVATION,
                "decider_sha256": "source", "relation": "Q(9) = - P(0)", "outcome": ZERO_BY_CONSERVATION, "detail": ""}))
        }));
        [checker, conserved]
    }

    pub(in crate::packed) fn write(run: &Path, class: &str, files: &[Vec<Value>; 2]) {
        for (path, lines) in [groups_path(run, class), conserved_path(run, class)].iter().zip(files) {
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(path, lines.iter().map(|l| format!("{l}\n")).collect::<String>()).unwrap();
        }
    }

    #[test]
    fn a_group_at_an_element_needs_the_zero_of_both_programs() {
        let dir = tempfile::tempdir().unwrap();
        let groups = [group("element:2", "a"), group("element:2", "b")];
        let held = Held { record_sha256: "record".into(), own: false, zero: false, groups: groups.iter().cloned().collect() };
        let checkers = BTreeMap::from([("graph".to_owned(), "program,table".parse().unwrap())]);
        let none = || Err::<Verdicts, String>("none".into());
        let lacks_by = |held: &Held, second: &Result<Verdicts, String>| {
            ElementWords::read(dir.path(), "C", &checkers, "source").unwrap().lacks("g", held, "dot", second)
        };
        let lacks = || lacks_by(&held, &none());
        assert_eq!(lacks(), ["of its 2 groups 2 no list of the checker, 2 no list of zside conserve"]);
        let good = both_zero("g", "record", "dot", &groups);
        write(dir.path(), "C", &good);
        assert_eq!(lacks(), [""; 0]);
        // a change of one member in one line of one of the two files
        for (file, line, member, value, why) in [
            (0, 0, "schema", json!("other/1"), "2 the list of the checker is of the form"),
            (0, 0, "program_sha256", json!("another"), "2 the list of the checker is of the form"),
            (0, 0, "accepted_sha256", json!(null), "2 the list of the checker is of the form"),
            (0, 0, "graphs", json!(2), "2 the list of the checker has 1 graphs, its first line says 2"),
            (0, 1, "graph", json!("h"), "2 the list of the checker has 2 graphs, its first line says 1"),
            (0, 1, "record_sha256", json!("line"), "1 with a line of the checker about another record"),
            (0, 1, "line_sha256", json!("another"), "1 with a line of zside conserve about another record"),
            (0, 1, "dot_sha256", json!("another"), "1 with a line of the checker about another DOT file"),
            (0, 1, "terms_sha256", json!("c"), "1 without a line of the checker"),
            (0, 1, "location", json!("element:3"), "1 without a line of the checker"),
            (0, 1, "terms_sha256", json!("b"), "2 the list of the checker has a group of g twice"),
            (0, 1, "outcome", json!("undecided"), "1 undecided for the checker \"\""),
            (0, 1, "detail", json!("but"), "1 zero for the checker \"but\""),
            (0, 1, "more", json!(1), "2 the list of the checker is none: line 2: unknown field"),
            (1, 0, "schema", json!("other/1"), "2 the list of zside conserve is of the form"),
            (1, 0, "decider_sha256", json!("another"), "2 the list of zside conserve is of the form"),
            (1, 1, "decider_sha256", json!("another"), "2 the list of zside conserve is of the form"),
            (1, 0, "graphs", json!(0), "2 the list of zside conserve has 1 graphs, its first line says 0"),
            (1, 1, "record_sha256", json!("record"), "1 with a line of zside conserve about another record"),
            (1, 1, "dot_sha256", json!("another"), "1 with a line of zside conserve about another DOT file"),
            (1, 1, "terms_sha256", json!("c"), "1 without a line of zside conserve"),
            (1, 1, "outcome", json!("left"), "1 left for zside conserve \"\""),
            (1, 1, "outcome", json!("refused"), "1 refused for zside conserve \"\""),
            (1, 1, "outcome", json!("zero"), "1 zero for zside conserve \"\""),
            (1, 1, "detail", json!("but"), "for zside conserve \"but\""),
        ] {
            let mut bad = good.clone();
            bad[file][line][member] = value.clone();
            write(dir.path(), "C", &bad);
            let l = lacks();
            assert!(l.len() == 1 && l[0].starts_with("of its 2 groups ") && l[0].contains(why), "{file} {line} {member} {value}: {l:?}");
        }
        // a group left out of one list, a list that is cut in a line
        for file in [0, 1] {
            let mut bad = good.clone();
            bad[file].pop();
            write(dir.path(), "C", &bad);
            assert!(lacks()[0].contains(["1 without a line of the checker", "1 without a line of zside conserve"][file]), "{:?}", lacks());
            write(dir.path(), "C", &good);
            let path = [groups_path, conserved_path][file](dir.path(), "C");
            let text = std::fs::read_to_string(&path).unwrap();
            std::fs::write(&path, text.trim_end()).unwrap();
            assert!(lacks()[0].contains("its last line has no end"), "{:?}", lacks());
        }
        // not zero, for one or the other
        let mut bad = good.clone();
        bad[0][1]["outcome"] = json!("not_zero");
        write(dir.path(), "C", &bad);
        assert_eq!(lacks(), ["[GroupNotZero] of its 2 groups 1 not_zero for the checker \"\""]);
        write(dir.path(), "C", &good);
        let nonzero = Ok(verdicts(&[("g", &groups[0], "nonzero", "w")]));
        assert_eq!(lacks_by(&held, &nonzero), ["[GroupNotZero] of its 2 groups 1 nonzero for the second decider \"w\""]);
        // the plain zero of the second decider needs no conservation; what it refuses does
        let half = both_zero("g", "record", "dot", &groups[1..]);
        write(dir.path(), "C", &[good[0].clone(), half[1].clone()]);
        for (outcome, detail, passes) in [("zero", "", true), ("zero", "but", false), ("refused", "Slot", false)] {
            let l = lacks_by(&held, &Ok(verdicts(&[("g", &groups[0], outcome, detail)])));
            assert_eq!(l.is_empty(), passes, "{outcome} {detail}: {l:?}");
        }
        // a group in the graph's own value is not covered, also where both lists have it
        let own = [group("record", "a"), group("element:2", "b")];
        write(dir.path(), "C", &both_zero("g", "record", "dot", &own));
        let mixed = Held { own: true, groups: own.iter().cloned().collect(), ..held.clone() };
        assert_eq!(lacks_by(&mixed, &none()), ["of its 2 groups 1 in the graph's own value, which no proof at an element covers"]);
        assert_eq!(lacks_by(&Held { groups: BTreeSet::new(), ..held.clone() }, &none()), ["held without a group"]);
    }
}
