//! The acceptance of an engine over a sample of graphs (`gammaloop-compare-records acceptance`): a packed run of the
//! sample with the engine to be accepted, against the sealed single runs of the accepted one.
//!
//! The denominator is the run's packed index: every graph of it gets one [`Place`], and the reference must hold exactly
//! the same graphs. A graph passes when its record is equal to the reference's by bytes or by value
//! ([`super::same_graph`]), or when it differs only in what the list of meant differences names ([`Meant`]); equal
//! values with another text of a final key, another degree or another flag are such a difference. Everything else makes
//! the verdict negative: a graph that did not run, was refused, was cut, could not be compared or shows a missing
//! subtraction; a meant difference that did not occur; a kind of warning the reference does not have.
//!
//! The comparison proves itself in every run: a changed final key, a changed value of an element, a refused graph and a
//! missing graph are planted into records that are equal, and each has to be found.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use eyre::{Result, WrapErr, eyre};
use gammaloop_renorm::packed::container::{GraphState, Pack};
use gammaloop_renorm::packed::flags::Flags;
use gammaloop_renorm::packed::session::warning_kinds;
use gammaloop_renorm::packed::source::Index;
use gammaloop_renorm::packed::unit::{run_again, warnings_of};
use serde_json::{Value, json};

use super::load_model;
use super::same_graph::{compare_lines, lines_of};

/// The schema of the verdict.
pub const SCHEMA: &str = "gammaloop.compare_records.acceptance/1";

/// The inputs of [`accept`].
#[derive(Clone, Debug)]
pub struct Inputs {
    /// The reference: a folder per graph, `<id>/records.jsonl` with its journal and the engine's log `eng.log`.
    pub reference: PathBuf,
    /// The packed run of the engine to be accepted.
    pub run: PathBuf,
    /// The run's packed index.
    pub index: PathBuf,
    pub model: PathBuf,
    /// The meant differences, as [`Meant::read`] takes them.
    pub meant: Option<PathBuf>,
    pub tool_commit: String,
}

/// The document, its table and the verdict.
#[derive(Clone, Debug)]
pub struct Outcome {
    pub document: Value,
    /// Per stage and class, and in all: the number of graphs in each place.
    pub table: String,
    pub pass: bool,
}

/// What became of a graph.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Place {
    EqualBytes,
    EqualByValue,
    /// Different, and every difference named in the list.
    Meant,
    Different,
    /// No difference found, but a value could not be compared; or a graph the reference has no value of.
    NotCompared,
    /// Refused or failed by the engine.
    Refused,
    /// Cut by a limit, dead, or not started.
    Cut,
    /// No pack of its unit, or not in it.
    NotRun,
}

impl Place {
    const ALL: [Place; 8] = [
        Place::EqualBytes,
        Place::EqualByValue,
        Place::Meant,
        Place::Different,
        Place::NotCompared,
        Place::Refused,
        Place::Cut,
        Place::NotRun,
    ];

    fn name(self) -> &'static str {
        match self {
            Place::EqualBytes => "equal_bytes",
            Place::EqualByValue => "equal_by_value",
            Place::Meant => "meant",
            Place::Different => "different",
            Place::NotCompared => "not_compared",
            Place::Refused => "refused",
            Place::Cut => "cut",
            Place::NotRun => "not_run",
        }
    }

    fn passes(self) -> bool {
        matches!(self, Place::EqualBytes | Place::EqualByValue | Place::Meant)
    }
}

/// What the run has of a graph.
#[derive(Debug, Clone, PartialEq)]
enum Own {
    /// The record's line.
    Record(String),
    Open { state: GraphState, detail: String },
}

/// The differences that are meant: lines `graph TAB field TAB reason`; `*` for every graph, which then needs a field;
/// `*` for every field of a named graph. A field is the head of a difference as [`super::same_graph`] writes it. An entry
/// that no graph uses is an expectation that was not met.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Meant(Vec<(String, String, String)>);

impl Meant {
    pub fn read(text: &str) -> Result<Meant> {
        let mut out = Vec::new();
        for l in text.lines().filter(|l| !l.starts_with('#') && !l.is_empty()) {
            let f: Vec<&str> = l.split('\t').collect();
            let [graph, field, reason] = f[..] else { return Err(eyre!("meant differences: {l:?} has not three fields")) };
            if graph.is_empty() || field.is_empty() || reason.trim().is_empty() || (graph == "*" && field == "*") {
                return Err(eyre!("meant differences: {l:?} names no graph and field, or gives no reason"));
            }
            out.push((graph.to_owned(), field.to_owned(), reason.to_owned()));
        }
        Ok(Meant(out))
    }

    /// The entries that cover every one of the differences, or `None`.
    fn covers(&self, graph: &str, differences: &[String]) -> Option<BTreeSet<usize>> {
        differences
            .iter()
            .map(|d| {
                self.0.iter().position(|(g, f, _)| {
                    let rest = d.strip_prefix(f.as_str());
                    let field = f == "*" || rest.is_some_and(|r| r.is_empty() || r.starts_with(['[', '.', ':', ' ']));
                    (g == "*" || g == graph) && field
                })
            })
            .collect()
    }
}

/// One graph judged.
#[derive(Debug, Clone, PartialEq)]
struct Judged {
    place: Place,
    /// What the verdict's document says of a graph that is not equal by bytes.
    detail: Value,
    meant: BTreeSet<usize>,
}

type Compare<'a> = &'a dyn Fn(&str, &str, &str) -> Result<Value>;

fn judge(id: &str, reference: Option<&String>, own: Option<&Own>, meant: &Meant, compare: Compare) -> Result<Judged> {
    let at = |place, detail: Value| Judged { place, detail, meant: BTreeSet::new() };
    let Some(own) = own else { return Ok(at(Place::NotRun, json!("no pack holds it"))) };
    let line = match own {
        Own::Open { state, detail } => {
            let place = if matches!(state, GraphState::Refused | GraphState::Failed) { Place::Refused } else { Place::Cut };
            return Ok(at(place, json!({"state": state, "detail": detail})));
        }
        Own::Record(line) => line,
    };
    let Some(reference) = reference else { return Ok(at(Place::NotCompared, json!("the reference has no value of it"))) };
    let record: Value = serde_json::from_str(line)?;
    if let Some(why) = Flags::of(&record).stop() {
        return Ok(at(Place::Different, json!({"stops_its_class": why})));
    }
    let v = compare(id, reference, line)?;
    let mut out = at(Place::NotCompared, json!({"by_value": v["by_value"], "account": v["account"], "undecided": v["undecided"], "differences": v["differences"]}));
    out.place = match v["result"].as_str() {
        Some("equal_bytes") => Place::EqualBytes,
        Some("equal_by_value") => Place::EqualByValue,
        Some("undecided") => Place::NotCompared,
        Some("different" | "equal_values_other_account") => {
            let mut named: Vec<String> = serde_json::from_value(v["differences"].clone())?;
            named.extend(serde_json::from_value::<Vec<String>>(v["account"].clone())?);
            // a value that could not be compared beside a meant difference stays open
            match meant.covers(id, &named).filter(|_| v["undecided"].as_array().is_some_and(Vec::is_empty)) {
                Some(entries) => {
                    out.detail["reasons"] = entries.iter().map(|i| meant.0[*i].2.as_str()).collect();
                    out.meant = entries;
                    Place::Meant
                }
                None => Place::Different,
            }
        }
        other => return Err(eyre!("graph {id}: the comparison says {other:?}")),
    };
    Ok(out)
}

/// The first digit of a text raised by one (9 becomes 1).
fn other_number(text: &str) -> Option<String> {
    let at = text.find(|c: char| c.is_ascii_digit())?;
    let d = text.as_bytes()[at];
    let to = if d == b'9' { '1' } else { (d + 1) as char };
    Some(format!("{}{to}{}", &text[..at], &text[at + 1..]))
}

/// The record with the first number of one value changed: of the first final key, or of the first element with a value.
fn planted(line: &str, element: bool) -> Option<String> {
    let mut r: Value = serde_json::from_str(line).ok()?;
    let entry = if element {
        r["elements"].as_array_mut()?.iter_mut().find_map(|e| e["value"].as_array_mut()?.iter_mut().find(|v| other_number(v["value"].as_str().unwrap_or("")).is_some()))?
    } else {
        r["keys"].as_array_mut()?.iter_mut().find(|v| other_number(v["value"].as_str().unwrap_or("")).is_some())?
    };
    let text = other_number(entry["value"].as_str()?)?;
    entry["value"] = json!(text);
    serde_json::to_string(&r).ok()
}

/// The four planted differences, each in the first graph of `equal` that can carry it: `(kind, graph, place found)`.
fn plants(equal: &[&String], reference: &BTreeMap<String, String>, own: &BTreeMap<String, Own>, compare: Compare) -> Result<Vec<(&'static str, String, Option<Place>)>> {
    let mut out = Vec::new();
    for kind in ["key", "element", "refused", "missing"] {
        let made = equal.iter().find_map(|id| {
            let Some(Own::Record(line)) = own.get(*id) else { return None };
            let own = match kind {
                "missing" => None,
                "refused" => Some(Own::Open { state: GraphState::Refused, detail: "planted".into() }),
                _ => Some(Own::Record(planted(line, kind == "element")?)),
            };
            Some((*id, own))
        });
        let Some((id, own)) = made else {
            out.push((kind, String::new(), None));
            continue;
        };
        let place = judge(id, reference.get(id.as_str()), own.as_ref(), &Meant::default(), compare)?.place;
        out.push((kind, id.clone(), Some(place)));
    }
    Ok(out)
}

fn plant_found(kind: &str, place: Option<Place>) -> bool {
    place
        == Some(match kind {
            "refused" => Place::Refused,
            "missing" => Place::NotRun,
            _ => Place::Different,
        })
}

/// The verdict from everything read. `classes`: graph -> (stage, class), the denominator.
fn verdict(
    classes: &BTreeMap<String, (String, String)>,
    reference: &BTreeMap<String, String>,
    own: &BTreeMap<String, Own>,
    warnings: [&BTreeMap<String, usize>; 2],
    meant: &Meant,
    compare: Compare,
) -> Result<Outcome> {
    let mut named = BTreeMap::new();
    let mut counts: BTreeMap<(String, String), BTreeMap<Place, usize>> = BTreeMap::new();
    let mut equal = Vec::new();
    let mut used = BTreeSet::new();
    for (id, (stage, class)) in classes {
        let j = judge(id, reference.get(id), own.get(id), meant, compare).wrap_err_with(|| format!("graph {id}"))?;
        for key in [(stage.clone(), class.clone()), (stage.clone(), "all".into()), ("all".into(), "all".into())] {
            *counts.entry(key).or_default().entry(j.place).or_default() += 1;
        }
        used.extend(j.meant);
        if j.place == Place::EqualBytes {
            equal.push(id);
        } else {
            named.insert(id, json!({"place": j.place.name(), "class": class, "stage": stage, "detail": j.detail}));
        }
    }
    let foreign: Vec<&String> = reference.keys().chain(own.keys()).filter(|id| !classes.contains_key(*id)).collect();
    let new_kinds: BTreeMap<&String, usize> =
        warnings[1].iter().filter(|(k, _)| !warnings[0].contains_key(*k)).map(|(k, n)| (k, *n)).collect();
    let unmet: Vec<String> = (0..meant.0.len())
        .filter(|i| !used.contains(i))
        .map(|i| format!("{} {}: {}", meant.0[i].0, meant.0[i].1, meant.0[i].2))
        .collect();
    let plants = plants(&equal, reference, own, compare)?;
    let mut table = format!("stage\tclass\tgraphs\t{}\n", Place::ALL.map(Place::name).join("\t"));
    for ((stage, class), n) in &counts {
        let cells = Place::ALL.map(|p| n.get(&p).copied().unwrap_or(0).to_string());
        table += &format!("{stage}\t{class}\t{}\t{}\n", n.values().sum::<usize>(), cells.join("\t"));
    }
    let mut against = Vec::new();
    let all = counts.get(&("all".to_owned(), "all".to_owned())).cloned().unwrap_or_default();
    for (p, n) in all.iter().filter(|(p, _)| !p.passes()) {
        against.push(format!("{n} graphs {}", p.name()));
    }
    if classes.is_empty() {
        against.push("no graph".to_owned());
    }
    for (what, n) in [
        ("graphs of the reference or the run that are not of the sample", foreign.len()),
        ("kinds of warnings the reference does not have", new_kinds.len()),
        ("meant differences that did not occur", unmet.len()),
        ("planted differences not found", plants.iter().filter(|(k, _, p)| !plant_found(k, *p)).count()),
    ] {
        if n > 0 {
            against.push(format!("{n} {what}"));
        }
    }
    let pass = against.is_empty();
    let document = json!({
        "schema": SCHEMA,
        "pass": pass,
        "against": against,
        "graphs": classes.len(),
        "counts": all.iter().map(|(p, n)| (p.name(), *n)).collect::<BTreeMap<_, _>>(),
        "named": named,
        "foreign": foreign,
        "warnings": {"reference": warnings[0], "own": warnings[1], "new": new_kinds},
        "meant_not_met": unmet,
        "plants": plants.iter().map(|(kind, id, place)| json!({"kind": kind, "graph": id,
            "place": place.map(Place::name), "found": plant_found(kind, *place)})).collect::<Vec<_>>(),
    });
    Ok(Outcome { document, table, pass })
}

fn add(to: &mut BTreeMap<String, usize>, from: BTreeMap<String, usize>) {
    for (k, n) in from {
        *to.entry(k).or_default() += n;
    }
}

/// The verdict over a packed run (module documentation).
///
/// # Errors
///
/// The tool commit, the model, the index, a pack or a reference that cannot be read whole.
pub fn accept(inputs: &Inputs) -> Result<Outcome> {
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(&inputs.tool_commit).map_err(|e| eyre!(e))?;
    let model = load_model(&inputs.model)?;
    let meant = match &inputs.meant {
        Some(p) => Meant::read(&std::fs::read_to_string(p).wrap_err_with(|| format!("reading {}", p.display()))?)?,
        None => Meant::default(),
    };
    let index = Index::read(&inputs.index)?;
    let (mut classes, mut own, mut kinds_own) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    let (mut packs, mut again, mut engines) = (0usize, BTreeMap::new(), BTreeSet::new());
    for (class, entry) in &index.classes {
        for unit in &index.units[class] {
            let ids: Vec<String> = index.graphs(class, unit.unit)?.into_iter().map(|g| g.id).collect();
            for id in &ids {
                classes.insert(id.clone(), (entry.stage.clone(), class.clone()));
            }
            let path = inputs.run.join("packs").join(class).join(format!("c{}.pack.zst", unit.unit));
            if !path.exists() {
                continue;
            }
            let pack = Pack::read(&path)?;
            if !pack.index.graphs.iter().map(|g| &g.id).eq(&ids) {
                return Err(eyre!("{}: its graphs are not the unit's", path.display()));
            }
            packs += 1;
            add(&mut kinds_own, warnings_of(&pack)?);
            again.extend(run_again(&pack)?);
            engines.extend(pack.index.identity.get("engine_sha256").cloned());
            for g in &pack.index.graphs {
                let v = match (g.state, g.records) {
                    (GraphState::Ok, Some(span)) => {
                        Own::Record(std::str::from_utf8(pack.span("records", span)?)?.trim_end_matches('\n').to_owned())
                    }
                    _ => Own::Open { state: g.state, detail: g.detail.clone() },
                };
                own.insert(g.id.clone(), v);
            }
        }
    }
    let (mut reference, mut kinds) = (BTreeMap::new(), BTreeMap::new());
    for entry in std::fs::read_dir(&inputs.reference).wrap_err_with(|| format!("reading {}", inputs.reference.display()))? {
        let dir = entry?.path();
        let id = dir.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_owned();
        if !classes.contains_key(&id) {
            // not compared: the verdict names it as foreign
            reference.insert(id, String::new());
            continue;
        }
        reference.extend(lines_of("reference", &dir)?);
        let log = dir.join("eng.log");
        let file = std::fs::File::open(&log).wrap_err_with(|| format!("reading {}", log.display()))?;
        add(&mut kinds, warning_kinds(std::io::BufReader::new(file))?);
    }
    let mut out = verdict(&classes, &reference, &own, [&kinds, &kinds_own], &meant, &|id, a, b| compare_lines(&model, id, a, b))?;
    for (k, v) in [
        ("tool_commit", json!(tool_commit)),
        ("model_sha256", json!(feynkit_renorm::group_graphs::sha256_hex(&std::fs::read(&inputs.model)?))),
        ("seal_sha256", json!(index.seal_sha256)),
        ("engine_sha256", json!(engines)),
        ("packs", json!(packs)),
        ("graphs_run_again", json!(again)),
    ] {
        out.document[k] = v;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(key: &str, element: &str) -> String {
        json!({"id": "g", "status": "ok", "checks": {"auxiliary_mass": false, "logarithm": false},
            "coloured_elements_clean": true, "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [],
            "keys": [{"r": 0, "k": 0, "value": key}], "elements": [{"value": [{"r": 0, "k": 0, "value": element}]}]})
        .to_string()
    }

    /// Equal texts are equal by bytes, texts equal up to case by value, `?` is undecided.
    fn stub(_: &str, a: &str, b: &str) -> Result<Value> {
        let none: [&str; 0] = [];
        let (x, y): (Value, Value) = (serde_json::from_str(a)?, serde_json::from_str(b)?);
        let mut account = none.to_vec();
        let (result, undecided, differences) = if a == b {
            ("equal_bytes", vec![], vec![])
        } else if x["elements"] == y["elements"] && x["keys"].to_string().eq_ignore_ascii_case(&y["keys"].to_string()) {
            account.push("keys");
            ("equal_values_other_account", vec![], vec![])
        } else if x["keys"] != y["keys"] {
            ("different", vec![], vec!["keys"])
        } else if b.contains('?') {
            ("undecided", vec!["elements[0].value"], vec![])
        } else if a.eq_ignore_ascii_case(b) {
            ("equal_by_value", vec![], vec![])
        } else {
            ("different", vec![], vec!["elements[0].value (0, 0) value: another value (null)"])
        };
        Ok(json!({"result": result, "account": account, "undecided": undecided, "differences": differences, "by_value": none}))
    }

    fn own(line: String) -> Own {
        Own::Record(line)
    }

    /// Three graphs of two classes, equal on both sides.
    fn sides() -> (BTreeMap<String, (String, String)>, BTreeMap<String, String>, BTreeMap<String, Own>) {
        let ids = ["A-1", "A-2", "B-1"];
        let classes = ids.map(|i| (i.to_owned(), ("1".to_owned(), i[..1].to_owned()))).into();
        let line = |i: &str| record("3/7*g^2", &format!("5*x({i})"));
        (classes, ids.map(|i| (i.to_owned(), line(i))).into(), ids.map(|i| (i.to_owned(), own(line(i)))).into())
    }

    fn run(edit: impl Fn(&mut BTreeMap<String, String>, &mut BTreeMap<String, Own>), meant: &str) -> Outcome {
        let (classes, mut reference, mut own) = sides();
        edit(&mut reference, &mut own);
        let kinds = BTreeMap::from([("WARN x".to_owned(), 2)]);
        verdict(&classes, &reference, &own, [&kinds, &kinds], &Meant::read(meant).unwrap(), &stub).unwrap()
    }

    #[test]
    fn equal_graphs_pass_and_the_four_plants_are_found() {
        let o = run(|_, _| (), "");
        assert!(o.pass, "{}", o.document);
        let plants = o.document["plants"].as_array().unwrap();
        assert!(plants.len() == 4 && plants.iter().all(|p| p["found"] == true), "{plants:?}");
        assert!(o.table.contains("1\tA\t2\t2\t0") && o.table.contains("all\tall\t3\t3\t0"), "{}", o.table);
        // a spelling is no difference, and is named
        let o = run(|_, own_| drop(own_.insert("A-1".into(), own(record("3/7*g^2", "5*X(A-1)")))), "");
        assert!(o.pass && o.document["named"]["A-1"]["place"] == "equal_by_value", "{}", o.document);
    }

    #[test]
    fn whatever_is_not_shown_equal_makes_the_verdict_negative() {
        let put = |line: String| move |_: &mut BTreeMap<String, String>, o: &mut BTreeMap<String, Own>| drop(o.insert("A-1".into(), own(line.clone())));
        let open = |state| {
            move |_: &mut BTreeMap<String, String>, o: &mut BTreeMap<String, Own>| {
                drop(o.insert("A-1".into(), Own::Open { state, detail: "why".into() }));
            }
        };
        let place = |o: &Outcome| (o.pass, o.document["named"]["A-1"]["place"].as_str().unwrap_or("-").to_owned());
        let no = |p: &str| (false, p.to_owned());
        assert_eq!(place(&run(put(record("4/7*g^2", "5*x(A-1)")), "")), no("different"));
        assert_eq!(place(&run(put(record("3/7*g^2", "6*x(A-1)")), "")), no("different"));
        assert_eq!(place(&run(put(record("3/7*g^2", "?")), "")), no("not_compared"));
        // an equal value, but the text of the final key is another
        assert_eq!(place(&run(put(record("3/7*G^2", "5*x(A-1)")), "")), no("different"));
        assert_eq!(place(&run(put(record("3/7*G^2", "5*x(A-1)")), "A-1\tkeys\tthe order of the terms\n")), (true, "meant".to_owned()));
        assert_eq!(place(&run(open(GraphState::Refused), "")), no("refused"));
        assert_eq!(place(&run(open(GraphState::TimedOut), "")), no("cut"));
        assert_eq!(place(&run(|_, o| drop(o.remove("A-1")), "")), no("not_run"));
        assert_eq!(place(&run(|r, _| drop(r.remove("A-1")), "")), no("not_compared"));
        // the mass in a final key, the same on both sides
        let bad = record("log(mUV)", "5");
        let o = run(|r, o| { r.insert("A-1".into(), bad.clone()); o.insert("A-1".into(), own(bad.clone())); }, "");
        assert_eq!(place(&o), no("different"));
        // a graph of the reference that is not of the sample
        assert!(!run(|r, _| drop(r.insert("C-1".into(), record("1", "1"))), "").pass);
        // a new kind of warning
        let (classes, reference, own) = sides();
        let (old, new) = (BTreeMap::new(), BTreeMap::from([("ERROR y".to_owned(), 1)]));
        let o = verdict(&classes, &reference, &own, [&old, &new], &Meant::default(), &stub).unwrap();
        assert!(!o.pass && o.document["warnings"]["new"]["ERROR y"] == 1);
        // nothing to compare is not equal
        assert!(!verdict(&BTreeMap::new(), &BTreeMap::new(), &BTreeMap::new(), [&old, &old], &Meant::default(), &stub).unwrap().pass);
    }

    #[test]
    fn a_meant_difference_is_named_with_its_reason_and_must_occur() {
        let change = |_: &mut BTreeMap<String, String>, o: &mut BTreeMap<String, Own>| drop(o.insert("A-1".into(), own(record("4/7*g^2", "5*x(A-1)"))));
        for meant in ["A-1\t*\tthe repair\n", "A-1\tkeys\tthe repair\n", "*\tkeys\tthe repair\n"] {
            let o = run(change, meant);
            assert!(o.pass && o.document["named"]["A-1"]["detail"]["reasons"] == json!(["the repair"]), "{meant}: {}", o.document);
        }
        assert!(!run(change, "A-1\telements\tthe repair\n").pass, "another field");
        assert!(!run(change, "A-2\t*\tthe repair\n").pass, "another graph");
        let o = run(|_, _| (), "A-1\t*\tthe repair\n");
        assert!(!o.pass && o.document["meant_not_met"][0].as_str().unwrap().contains("the repair"));
        for bad in ["*\t*\tall\n", "A-1\t*\t \n", "A-1\t*\n"] {
            assert!(Meant::read(bad).is_err(), "{bad:?}");
        }
    }
}
