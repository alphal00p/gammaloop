//! What the engine left standing in a record, a logarithm or the auxiliary mass, and what its class makes of it.
//!
//! A complete subtraction leaves neither in a pole. In the constant a sum can stand that is zero only by identities of
//! four dimensions, which the algebra does not use: the engine then raises the flag, keeps the terms as a *retained
//! group* and says what its own exact reader found of their sum. The rules for a graph's own final keys:
//!
//! - (a) a logarithm or the auxiliary mass in a key other than (0,0): the class stops ([`Own::Pole`]);
//! - (b) at (0,0) only, every such term in a retained group and every group zero for the reader: the graph is *held*
//!   ([`Own::Held`]). Its class passes only when the second decider calls every group of the record zero as well
//!   ([`super::second`]);
//! - (c) anything else, another raised flag, a flag nothing explains, a term outside of the groups, a group that is not
//!   zero: the class stops ([`Own::Other`]).
//!
//! That the groups are all there is, is not believed: the terms of the final key that show a logarithm or the auxiliary
//! mass must be exactly the terms of the groups, text by text. A flag at an element, a subgraph's counterterm, stops
//! nothing ([`Flags::elements`]). Retained groups there do: [`State`] says which word the graph waits for.
//!
//! ```
//! use gammaloop_renorm::packed::flags::{Flags, Own};
//!
//! let group = serde_json::json!({"graph": "g", "r": 0, "k": 0, "mass_state": "identified", "factor": "log(mUV^(-2))",
//!     "terms": "a*log(mUV^(-2))-b*log(mUV^(-2))", "reader_outcome": "zero"});
//! let mut record = serde_json::json!({"id": "g", "checks": {"logarithm": true, "auxiliary_mass": true},
//!     "keys": [{"r": 0, "k": 0, "value": "3/7*g^2+a*log(mUV^(-2))-b*log(mUV^(-2))"}, {"r": 0, "k": 1, "value": "g^2"}],
//!     "retained_constant_groups": [group]});
//! assert_eq!(Flags::of(&record).own, Own::Held);
//! record["keys"][1]["value"] = "g^2*log(mUV^(-2))".into();
//! assert!(matches!(Flags::of(&record).own, Own::Pole(_)));
//! ```

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::fsutil::sha256_hex;

/// The flags that a retained group can explain.
const EXPLAINABLE: [&str; 2] = ["auxiliary_mass", "logarithm"];
/// Where an element has its flags, by mass state as in [`STATES`].
const CHECKS: [&str; 2] = ["checks", "checks_before_mass_identification"];
/// The flags that the engine states of an element, raised or not.
const STATED: [&str; 4] = ["auxiliary_mass", "float", "logarithm", "master_constant"];
/// How the engine writes what they stand for: both auxiliary masses (`mUV`, `mUVexp`) and every logarithm.
const MARKS: [&str; 2] = ["mUV", "log("];
/// The mass states of a value: that of the final keys, and before the masses are set equal.
const STATES: [(&str, &str); 2] = [("identified", "value"), ("before_mass_identification", "value_before_mass_identification")];

/// A retained group as the second decider names it in its verdict.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(deny_unknown_fields)]
pub struct Group {
    /// `record`, or `element:<place>`.
    pub location: String,
    pub r: u64,
    pub k: u64,
    pub mass_state: String,
    pub factor: String,
    pub terms_sha256: String,
}

/// Where the retained groups of a graph stand and what the reader says of them. Each state passes, if at all, by
/// another word.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
#[serde(rename_all = "snake_case")]
pub enum State {
    /// In the graph's own constant, rule (b), and every group of the record zero for the reader: the second decider's zero.
    OwnConstant,
    /// At elements only, every group zero for the reader: the zero of two programs ([`super::element`]).
    ElementZero,
    /// At an element, with a group that is not zero for the reader, who takes the outer momenta of the element as
    /// independent. If it is zero, then by their conservation, which two programs must show ([`super::element`]).
    ElementNotZero,
}

impl State {
    /// `own`: the graph's own constant has groups. `zero`: every group of the record is zero for the reader.
    #[must_use]
    pub fn of(own: bool, zero: bool) -> State {
        match (own, zero) {
            (_, false) => State::ElementNotZero,
            (true, true) => State::OwnConstant,
            (false, true) => State::ElementZero,
        }
    }
}

/// What a graph's own flags and final keys mean for its class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Own {
    /// No flag, and nothing in a final key that would need one.
    Clear,
    /// Rule (b).
    Held,
    /// Rule (a), with the keys.
    Pole(String),
    /// Rule (c), with every reason.
    Other(String),
}

/// What a record says of what the engine left in it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Flags {
    pub own: Own,
    /// Every retained group of the record, its own and those of its elements.
    pub groups: BTreeSet<Group>,
    /// Whether every one of them is zero for the engine's reader.
    pub zero: bool,
    /// The elements with a flag raised in one of the mass states: `<place>: <flags>`.
    pub elements: Vec<String>,
    /// Those of them whose flags no retained groups explain, whatever the reader says of the groups.
    pub unexplained: Vec<String>,
    /// Nothing is left in the record: its own flags are clear, it has no retained group, and every coloured element states
    /// all its flags in both mass states and raises none. A graph with a value is clean, or held, or has a flag that
    /// needs a proof of its own.
    pub clean: bool,
}

/// The names of the flags raised in `checks`.
fn raised(checks: &Value) -> Vec<&str> {
    checks.as_object().into_iter().flatten().filter(|(_, v)| **v == true).map(|(k, _)| k.as_str()).collect()
}

fn list(v: &Value) -> &[Value] {
    v.as_array().map_or(&[], Vec::as_slice)
}

fn is_marked(text: &str) -> bool {
    MARKS.iter().any(|m| text.contains(m))
}

/// The terms of a sum as the engine writes it: a `+` or `-` outside of all brackets begins one, unless it stands behind
/// `*`, `^` or `/`. A `-` stays with its term, a `+` does not.
fn terms(sum: &str) -> Vec<&str> {
    let (mut out, mut depth, mut from, mut last) = (Vec::new(), 0i64, 0, b'+');
    for (i, c) in sum.bytes().enumerate() {
        match c {
            b'(' | b'{' | b'[' => depth += 1,
            b')' | b'}' | b']' => depth -= 1,
            b'+' | b'-' if depth == 0 && i > from && !b"*^/".contains(&last) => {
                out.push(&sum[from..i]);
                from = i + usize::from(c == b'+');
            }
            _ => {}
        }
        last = c;
    }
    out.push(&sum[from..]);
    out
}

/// Whether the engine's reader found a group to be zero.
fn is_zero(group: &Value) -> bool {
    group["reader_outcome"] == "zero"
}

/// The place of a key or of a group.
fn place(v: &Value) -> Option<(u64, u64)> {
    Some((v["r"].as_u64()?, v["k"].as_u64()?))
}

/// The marked terms of the keys, sorted, by place; places without one are left out. An error: a key that is none.
fn marked_terms(keys: &Value) -> Result<BTreeMap<(u64, u64), Vec<&str>>, String> {
    let mut out: BTreeMap<(u64, u64), Vec<&str>> = BTreeMap::new();
    for k in list(keys) {
        let (Some(at), Some(value)) = (place(k), k["value"].as_str()) else {
            return Err("a key without r, k and a text as its value".into());
        };
        // a sum without a mark has no marked term, and most are
        if is_marked(value) {
            out.entry(at).or_default().extend(terms(value).into_iter().filter(|t| is_marked(t)));
        }
    }
    out.values_mut().for_each(|t| t.sort_unstable());
    Ok(out)
}

/// Whether the groups of one mass state are exactly the marked terms of the keys, or why not.
fn explain(keys: &Value, groups: &[&Value]) -> Result<(), String> {
    let marked = marked_terms(keys)?;
    let mut grouped: BTreeMap<(u64, u64), Vec<&str>> = BTreeMap::new();
    for g in groups {
        let (Some(at), Some(sum)) = (place(g), g["terms"].as_str()) else {
            return Err("a retained group without r, k and its terms".into());
        };
        grouped.entry(at).or_default().extend(terms(sum));
    }
    grouped.values_mut().for_each(|t| t.sort_unstable());
    if marked == grouped {
        return Ok(());
    }
    let places: BTreeSet<_> = marked.keys().chain(grouped.keys()).filter(|at| marked.get(*at) != grouped.get(*at)).collect();
    let n = |m: &BTreeMap<_, Vec<&str>>, at| m.get(at).map_or(0, Vec::len);
    let differ: Vec<String> = places.into_iter().map(|at| format!("{at:?} {} and {}", n(&marked, at), n(&grouped, at))).collect();
    Err(format!("the terms with a logarithm or the auxiliary mass are not those of the retained groups: at {}", differ.join(", ")))
}

fn own(record: &Value) -> Own {
    let raised = raised(&record["checks"]);
    let groups: Vec<&Value> = list(&record["retained_constant_groups"]).iter().collect();
    let marked = match marked_terms(&record["keys"]) {
        Ok(m) => m,
        Err(why) => return Own::Other(why),
    };
    let poles: Vec<String> = marked.iter().filter(|(at, _)| **at != (0, 0)).map(|((r, k), t)| format!("(r,k) = ({r},{k}) in {} terms", t.len())).collect();
    if !poles.is_empty() {
        return Own::Pole(format!("a logarithm or the auxiliary mass in the final key {}; raised: {raised:?}", poles.join(", ")));
    }
    if raised.is_empty() && marked.is_empty() && groups.is_empty() {
        return Own::Clear;
    }
    let mut why = Vec::new();
    let others: Vec<&&str> = raised.iter().filter(|f| !EXPLAINABLE.contains(*f)).collect();
    if !others.is_empty() {
        why.push(format!("raised: {others:?}"));
    }
    if others.len() == raised.len() && !(marked.is_empty() && groups.is_empty()) {
        why.push("neither auxiliary_mass nor logarithm is raised".to_owned());
    }
    if marked.is_empty() && others.len() < raised.len() {
        why.push(format!("raised: {raised:?}, and no final key shows it"));
    }
    if groups.iter().any(|g| g["mass_state"] != STATES[0].0) {
        why.push(format!("a retained group of the graph that is not {}", STATES[0].0));
    }
    why.extend(groups.iter().find(|g| !is_zero(g)).map(|g| format!("a retained group is {} for the reader", g["reader_outcome"])));
    why.extend(explain(&record["keys"], &groups).err());
    if why.is_empty() { Own::Held } else { Own::Other(why.join("; ")) }
}

/// The checks of an element in the two mass states.
fn checks_of(element: &Value) -> [&Value; 2] {
    CHECKS.map(|c| &element[c])
}

/// Whether an element is clean in both mass states; one that is not coloured and has no checks has nothing to state.
fn is_clean(element: &Value) -> bool {
    let coloured = element["prescription"] == "ColouredPolePart" || CHECKS.iter().any(|c| element.get(*c).is_some());
    let clean = |checks: &Value| raised(checks).is_empty() && STATED.iter().all(|f| checks[*f] == false);
    !coloured || checks_of(element).into_iter().all(clean)
}

/// Whether the flags of an element are explained by its groups in both mass states.
fn explained(element: &Value) -> bool {
    let groups = list(&element["retained_constant_groups"]);
    checks_of(element).into_iter().flat_map(raised).all(|f| EXPLAINABLE.contains(&f))
        && !groups.is_empty()
        && STATES.iter().all(|(state, field)| {
            let of: Vec<&Value> = groups.iter().filter(|g| g["mass_state"] == *state).collect();
            element[*field].is_array() && explain(&element[*field], &of).is_ok()
        })
        && groups.iter().all(|g| STATES.iter().any(|(s, _)| g["mass_state"] == *s))
}

impl Flags {
    #[must_use]
    pub fn of(record: &Value) -> Flags {
        let elements = list(&record["elements"]);
        let (mut groups, mut twice, mut zero) = (BTreeSet::new(), Vec::new(), true);
        let lists = std::iter::once(("record".to_owned(), record)).chain(elements.iter().enumerate().map(|(i, e)| (format!("element:{i}"), e)));
        for (location, part) in lists {
            for g in list(&part["retained_constant_groups"]) {
                zero &= is_zero(g);
                let text = |k: &str| g[k].as_str().unwrap_or_default();
                let n = |k: &str| g[k].as_u64().unwrap_or(u64::MAX);
                let group = Group {
                    location: location.clone(),
                    r: n("r"),
                    k: n("k"),
                    mass_state: text("mass_state").to_owned(),
                    factor: text("factor").to_owned(),
                    terms_sha256: sha256_hex(text("terms").as_bytes()),
                };
                if !groups.insert(group) {
                    twice.push(location.as_str().to_owned());
                }
            }
        }
        let flags = |e| checks_of(e).into_iter().flat_map(raised).collect::<BTreeSet<_>>().into_iter().collect::<Vec<_>>().join(", ");
        let flagged: Vec<(usize, &Value, String)> =
            elements.iter().enumerate().map(|(i, e)| (i, e, flags(e))).filter(|(_, _, f)| !f.is_empty()).collect();
        let name = |(i, _, f): &(usize, &Value, String)| format!("{i}: {f}");
        // whoever counts the groups by what they are would count one of the two
        let own = match own(record) {
            Own::Pole(why) => Own::Pole(why),
            _ if !twice.is_empty() => Own::Other(format!("a retained group stands twice at {twice:?}")),
            own => own,
        };
        Flags {
            // the elements one by one, and what the engine says of them all
            clean: own == Own::Clear && groups.is_empty() && elements.iter().all(is_clean) && record["coloured_elements_clean"] != false,
            own,
            groups,
            zero,
            elements: flagged.iter().map(name).collect(),
            unexplained: flagged.iter().filter(|(_, e, _)| !explained(e)).map(name).collect(),
        }
    }

    /// The state of a graph that has retained groups and does not stop its class.
    #[must_use]
    pub fn state(&self) -> Option<State> {
        (self.stop().is_none() && !self.groups.is_empty()).then(|| State::of(self.own == Own::Held, self.zero))
    }

    /// Why the record stops its class, whatever its status: rule (a) or (c), by its name.
    #[must_use]
    pub fn stop(&self) -> Option<String> {
        match &self.own {
            Own::Clear | Own::Held => None,
            Own::Pole(why) => Some(format!("[InAPole] {why}")),
            Own::Other(why) => Some(format!("[FlagNotExplained] {why}")),
        }
    }
}

/// How many records of a class are of which kind: each is of one of the first six.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Count {
    pub records: usize,
    /// Nothing in the final keys and no retained group.
    pub clear: usize,
    /// Of these: no flag at an element either ([`Flags::clean`]).
    pub clean: usize,
    /// Rule (a) and rule (c).
    pub in_a_pole: usize,
    pub not_explained: usize,
    /// The three states.
    pub own_constant: usize,
    pub element_zero: usize,
    pub element_not_zero: usize,
    /// Of those that do not stop their class: a flag at an element that no groups explain.
    pub element_not_explained: usize,
    /// Retained groups in all.
    pub groups: usize,
}

impl Count {
    pub fn add(&mut self, f: &Flags) {
        self.records += 1;
        *match (&f.own, f.state()) {
            (Own::Pole(_), _) => &mut self.in_a_pole,
            (Own::Other(_), _) => &mut self.not_explained,
            (_, None) => &mut self.clear,
            (_, Some(State::OwnConstant)) => &mut self.own_constant,
            (_, Some(State::ElementZero)) => &mut self.element_zero,
            (_, Some(State::ElementNotZero)) => &mut self.element_not_zero,
        } += 1;
        self.clean += usize::from(f.clean);
        self.element_not_explained += usize::from(f.stop().is_none() && !f.unexplained.is_empty());
        self.groups += f.groups.len();
    }
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    use super::*;

    /// A record of the engine with retained groups at the constant and at its one element (a graph with a planted numerator).
    const RECORD: &str = include_str!("../../../zside/tests/vectors/record_zero.json");

    #[test]
    fn a_sum_is_split_where_the_engine_begins_a_term() {
        assert_eq!(terms("a"), ["a"]);
        assert_eq!(terms("-1/2*a*(b-c)+x^-2*{d+e}-f(-1)"), ["-1/2*a*(b-c)", "x^-2*{d+e}", "-f(-1)"]);
        assert_eq!(terms("(-5𝑖/33)*a*-b+c"), ["(-5𝑖/33)*a*-b", "c"]);
    }

    #[test]
    fn a_record_is_held_and_any_change_of_it_stops_the_class() {
        let record: Value = serde_json::from_str(RECORD).unwrap();
        let f = Flags::of(&record);
        assert_eq!((&f.own, f.stop(), f.state()), (&Own::Held, None, Some(State::OwnConstant)));
        let own = f.groups.iter().filter(|g| g.location == "record").count();
        assert_eq!(own, record["retained_constant_groups"].as_array().unwrap().len());
        assert!(own > 0 && f.unexplained.is_empty(), "{:?}", f.unexplained);
        // held at its own constant, and yet no zero of the second decider can let it pass
        let mut r = record.clone();
        r["elements"][0]["retained_constant_groups"] = json!([{"reader_outcome": "not_zero"}]);
        assert_eq!((Flags::of(&r).own, Flags::of(&r).state()), (Own::Held, Some(State::ElementNotZero)));
        let of = |change: &dyn Fn(&mut Value)| {
            let mut r = record.clone();
            change(&mut r);
            Flags::of(&r).own
        };
        let constant = record["keys"].as_array().unwrap().iter().position(|k| place(k) == Some((0, 0))).unwrap();
        // (a): the same terms one power of 1/eps higher
        assert!(matches!(of(&|r| r["keys"][constant]["k"] = json!(1)), Own::Pole(w) if w.contains("(r,k) = (0,1)")));
        // (c)
        let more = |r: &mut Value| {
            let v = r["keys"][constant]["value"].as_str().unwrap().to_owned();
            r["keys"][constant]["value"] = json!(v + "+7*log(x)");
        };
        for (change, why) in [
            (&more as &dyn Fn(&mut Value), "are not those of the retained groups"),
            (&|r| r["retained_constant_groups"][0]["reader_outcome"] = json!("not_zero"), "for the reader"),
            (&|r| drop(r["retained_constant_groups"].as_array_mut().unwrap().remove(0)), "are not those of the retained groups"),
            (&|r| r["checks"]["float"] = json!(true), "float"),
            (&|r| {
                let g = r["retained_constant_groups"][0].clone();
                r["elements"][0]["retained_constant_groups"] = json!([g, g]);
            }, "stands twice at [\"element:0\"]"),
            (&|r| r["checks"] = json!({}), "is raised"),
            (&|r| r["keys"][constant]["value"] = json!("1"), "no final key shows it"),
            (&|r| r["keys"][constant]["value"] = json!(1), "a key without"),
            (&|r| r["retained_constant_groups"][0]["mass_state"] = json!("before_mass_identification"), "that is not identified"),
        ] {
            assert!(matches!(of(change), Own::Other(w) if w.contains(why)), "{why}: {:?}", of(change));
        }
    }

    #[test]
    fn a_flag_at_an_element_stops_nothing_and_is_explained_or_named() {
        let clear = json!({"id": "g", "checks": {"logarithm": false}, "retained_constant_groups": [],
            "keys": [{"r": 0, "k": 0, "value": "3/7*g^2"}],
            // the logarithm of healthy graphs of ghost number zero, gone in the final keys
            "keys_before_mass_identification": [{"r": 0, "k": 1, "value": "log(mUV^-2)-log(mUV^-2)"}],
            "elements": [{"checks": {"logarithm": false}}, {}]});
        let f = Flags::of(&clear);
        assert_eq!((f.state(), f.own, f.groups.len(), f.elements.len()), (None, Own::Clear, 0, 0));
        let group = |state: &str, outcome: &str| {
            json!({"r": 0, "k": 1, "mass_state": state, "factor": "log(m)", "terms": "a*log(m)-b*log(m)", "reader_outcome": outcome})
        };
        let mut r = clear.clone();
        r["elements"][1] = json!({"checks": {"logarithm": true}, "checks_before_mass_identification": {"logarithm": true},
            "value": [{"r": 0, "k": 1, "value": "a*log(m)+c-b*log(m)"}],
            "value_before_mass_identification": [{"r": 0, "k": 1, "value": "-b*log(m)+a*log(m)"}],
            "retained_constant_groups": [group("identified", "zero"), group("before_mass_identification", "zero")]});
        let f = Flags::of(&r);
        assert_eq!((&f.own, f.groups.len(), &f.elements, f.unexplained.len()), (&Own::Clear, 2, &vec!["1: logarithm".to_owned()], 0));
        assert!(f.groups.iter().all(|g| g.location == "element:1"));
        assert!(!f.clean);
        let mut n = Count::default();
        n.add(&Flags::of(&clear));
        for (change, state, unexplained) in [
            (json!([group("identified", "zero"), group("before_mass_identification", "zero")]), Some(State::ElementZero), 0),
            (json!([group("identified", "not_zero"), group("before_mass_identification", "zero")]), Some(State::ElementNotZero), 0),
            (json!([group("identified", "zero")]), Some(State::ElementZero), 1),
            (json!([]), None, 1),
        ] {
            r["elements"][1]["retained_constant_groups"] = change;
            let f = Flags::of(&r);
            assert_eq!((f.state(), f.unexplained.len(), f.stop()), (state, unexplained, None));
            n.add(&f);
        }
        let count = Count { records: 5, clear: 2, element_zero: 2, element_not_zero: 1, element_not_explained: 2, groups: 5, ..Count::default() };
        assert_eq!(n, count);
        // beside an element whose groups explain its flag, one that raises a flag before the masses are set equal, and only then
        r["elements"][1]["retained_constant_groups"] = json!([group("identified", "zero"), group("before_mass_identification", "zero")]);
        assert!(Flags::of(&r).unexplained.is_empty());
        r["elements"][0]["checks_before_mass_identification"] = json!({"logarithm": true});
        let f = Flags::of(&r);
        assert_eq!((f.state(), f.elements.len(), f.unexplained), (Some(State::ElementZero), 2, vec!["0: logarithm".to_owned()]));
    }

    #[test]
    fn a_record_is_clean_when_every_coloured_element_says_so_in_both_mass_states() {
        let none = json!({"auxiliary_mass": false, "float": false, "logarithm": false, "master_constant": false});
        let record = json!({"checks": none, "keys": [{"r": 0, "k": 1, "value": "g^2"}], "retained_constant_groups": [],
            "elements": [{"prescription": "PolePart", "value": []},
                {"prescription": "ColouredPolePart", "checks": none, "checks_before_mass_identification": none, "retained_constant_groups": []}]});
        let of = |change: &dyn Fn(&mut Value)| {
            let mut r = record.clone();
            change(&mut r);
            Flags::of(&r).clean
        };
        assert!(of(&|_| {}) && of(&|r| r["elements"] = json!([])));
        for state in CHECKS {
            let without = |v: &mut Value, name: &str| v.as_object_mut().unwrap().remove(name).is_some();
            assert!(!of(&|r| assert!(without(&mut r["elements"][1][state], "float"))), "{state}: a flag missing");
            assert!(!of(&|r| assert!(without(&mut r["elements"][1], state))), "{state}: missing");
            assert!(!of(&|r| r["elements"][0][state] = none.clone()), "{state}: one mass state alone");
            assert!(!of(&|r| r["elements"][1][state]["master_constant"] = json!(true)), "{state}: raised");
            assert!(!of(&|r| r["elements"][1][state]["another"] = json!(true)), "{state}: raised by another name");
            assert!(!of(&|r| r["elements"][1][state]["float"] = json!("no")), "{state}: neither yes nor no");
            assert!(!of(&|r| r["elements"][1][state] = Value::Null), "{state}: not stated");
        }
        // an element that has checks is looked at, whatever its prescription is
        let checked = |r: &mut Value, before: &Value| {
            r["elements"][0]["checks"] = none.clone();
            r["elements"][0]["checks_before_mass_identification"] = before.clone();
        };
        assert!(of(&|r| checked(r, &none)));
        assert!(!of(&|r| checked(r, &json!({"auxiliary_mass": false, "float": false, "logarithm": true, "master_constant": false}))));
        assert!(!of(&|r| r["checks"]["float"] = json!(true)));
        assert!(!of(&|r| r["coloured_elements_clean"] = json!(false)) && of(&|r| r["coloured_elements_clean"] = json!(true)));
        assert!(!of(&|r| r["elements"][1]["retained_constant_groups"] = json!([{"reader_outcome": "zero"}])));
    }
}
