//! The momenta that an element's value is written in, by the conservation of the graph and of the element.
//!
//! The engine records the value of an element, the counterterm of a subgraph, in the momenta of the graph's lines
//! (`Q(e, ..)`, and `qbar(e, ..)`, `qhat(e, ..)` in the building blocks). It reads the flags of the value, and writes the
//! retained groups, with the momenta of the EXTERNAL lines in the graph's independent external momenta (evaluation.rs
//! `independent_element_keys`): the terms of a group that holds one are no terms of the recorded text. Here the momentum
//! of an external line gets the name of its leg, `P(i, ..)`, `pbar(i, ..)`, `phat(i, ..)`; the one of the leg that the
//! record eliminates is the sum of the others, what flows in less what flows out. The momentum of an internal line stays.
//!
//! **The conservation of the element** ([`Lines`]). Between the momenta of the lines that end at an element there is
//! one more relation for each of its connected parts: what flows in flows out again. The engine does not use it, so
//! that terms which cancel only with it stay in the value and raise a flag. At `(0, 0)` they are retained groups, on
//! which the gate has the words of two programs. In a pole the engine names no group, and of the gate's two programs
//! one alone (the checker of the graphs) has judged them. The second word is given here ([`Lines::close`]): the
//! relations come from the lines of the graph's DOT file and their directions, and from nothing of the gate's programs;
//! every term with a mark, at every key, must cancel exactly, else the graph is refused.
//!
//! No value is written with these momenta. They are read, for the retained groups and the flags, and dropped: the element
//! records do not go into a contracted line.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

use feynkit_renorm::campaign::ClosedTerms;
use feynkit_renorm::group_graphs::dot;
use gammalooprs::model::Model;
use gammalooprs::utils::GS;
use gammalooprs::uv::blocks::{pbar_symbol, phat_symbol, qbar_symbol, qhat_symbol};
use gammalooprs::uv::evaluation::LaurentKeys;
use gammalooprs::uv::exact_zero::{MassState, is_exactly_zero, vocabulary_of};
use gammalooprs::uv::external_space::{ExternalSpace, projector_of_legs, refuse_on_ghost_zero};
use gammalooprs::uv::admission::AdmissionContext;
use gammalooprs::uv::lorentz::canonical_keys_of;
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

use super::erasure::direct_settings_of;

/// The heads of a line's momentum, each with the head of the same momentum of a leg.
fn heads() -> [(Symbol, Symbol); 3] {
    [(GS.emr_mom, GS.external_mom), (qbar_symbol(), pbar_symbol()), (qhat_symbol(), phat_symbol())]
}

/// The line whose momentum `part` is, with its head and the head for a leg.
fn momentum_of_line(heads: &[(Symbol, Symbol); 3], part: AtomView<'_>) -> Option<(usize, (Symbol, Symbol))> {
    let AtomView::Fun(f) = part else { return None };
    let head = heads.iter().find(|(line, _)| *line == f.get_symbol())?;
    let line = f.iter().next().and_then(|first| usize::try_from(first).ok())?;
    Some((line, *head))
}

/// A momentum that stays as it is.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Momentum {
    /// `P(i)`, of a leg.
    Leg(usize),
    /// `Q(e)`, of a line of the graph along its direction.
    Line(usize),
}

impl fmt::Display for Momentum {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Leg(index) => write!(f, "P({index})"),
            Self::Line(edge) => write!(f, "Q({edge})"),
        }
    }
}

/// A sum of momenta, each with its factor, none of them zero.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct Sum(BTreeMap<Momentum, i64>);

impl Sum {
    fn of(momentum: Momentum) -> Self {
        Self([(momentum, 1)].into())
    }

    fn add(&mut self, other: &Self, times: i64) {
        for (momentum, factor) in &other.0 {
            *self.0.entry(*momentum).or_default() += factor * times;
        }
        self.0.retain(|_, factor| *factor != 0);
    }

    /// Whether the sum is one momentum under another name.
    fn is_a_name(&self) -> bool {
        self.0.len() == 1 && self.0.values().all(|factor| *factor == 1)
    }
}

impl fmt::Display for Sum {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.is_empty() {
            return write!(f, "0");
        }
        for (n, (momentum, factor)) in self.0.iter().enumerate() {
            let sign = if *factor < 0 { "-" } else if n > 0 { "+" } else { "" };
            let times = if factor.abs() == 1 { String::new() } else { format!("{}*", factor.abs()) };
            write!(f, "{sign}{times}{momentum}")?;
        }
        Ok(())
    }
}

/// The momenta of lines by their edge, each as a sum of those that stay.
#[derive(Clone, Debug, Default)]
struct Momenta(BTreeMap<usize, Sum>);

impl Momenta {
    fn of(&self, edge: usize) -> Sum {
        self.0.get(&edge).cloned().unwrap_or_else(|| Sum::of(Momentum::Line(edge)))
    }

    /// The relation that `flow` is zero, solved for the line with the largest edge in it and put into every sum. Gives it as
    /// a text; `None`: `flow` is zero already.
    ///
    /// # Errors
    ///
    /// No line is left in `flow`, or the last one not with the factor one.
    fn solve(&mut self, mut flow: Sum) -> std::result::Result<Option<String>, String> {
        let (line, factor) = match flow.0.last_key_value() {
            None => return Ok(None),
            Some((Momentum::Line(line), factor)) if factor.abs() == 1 => (*line, *factor),
            Some(_) => return Err(format!("no momentum of a line can be taken from {flow} = 0")),
        };
        flow.0.remove(&Momentum::Line(line));
        let mut sum = Sum::default();
        sum.add(&flow, -factor);
        for other in self.0.values_mut() {
            if let Some(times) = other.0.remove(&Momentum::Line(line)) {
                other.add(&sum, times);
            }
        }
        let relation = format!("{} = {sum}", Momentum::Line(line));
        self.0.insert(line, sum);
        Ok(Some(relation))
    }

    /// `keys` with these momenta put in for every occurrence, whatever its slot.
    fn put_into(&self, keys: &LaurentKeys) -> LaurentKeys {
        let heads = heads();
        let put = |value: &Atom| {
            value.replace_map(|part, _, out| {
                let (AtomView::Fun(f), Some((line, (of_line, of_leg)))) = (part, momentum_of_line(&heads, part)) else {
                    return;
                };
                let Some(sum) = self.0.get(&line) else { return };
                let terms: Vec<Atom> = sum
                    .0
                    .iter()
                    .map(|(momentum, factor)| {
                        let (head, index) = match momentum {
                            Momentum::Leg(index) => (of_leg, index),
                            Momentum::Line(index) => (of_line, index),
                        };
                        let named = FunctionBuilder::new(head).add_arg(Atom::num(*index as i64));
                        f.iter().skip(1).fold(named, |named, argument| named.add_arg(argument)).finish() * Atom::num(*factor)
                    })
                    .collect();
                **out = Atom::add_many(&terms);
            })
        };
        keys.iter().map(|(rk, value)| (*rk, put(value))).collect()
    }
}

/// An external line of a graph as the record's `legs` state it.
#[derive(Clone, Copy, Debug)]
struct Leg {
    /// The index `i` of its momentum `P(i)`.
    momentum: usize,
    hedge: i64,
    /// Its momentum flows into the graph.
    inflow: bool,
}

/// The external lines of a graph by their edge, and the momentum that the record eliminates (`None`: none).
#[derive(Clone, Debug)]
struct Legs {
    of: BTreeMap<usize, Leg>,
    eliminated: Option<usize>,
}

impl Legs {
    /// The external lines of `record`, by its `legs` and `momentum_eliminated`.
    ///
    /// # Errors
    ///
    /// `element_momenta_refused: ...`: they do not read.
    fn of(record: &Value) -> std::result::Result<Self, String> {
        let no = |why: String| format!("element_momenta_refused: {why}");
        let index = |value: &Value| value.as_u64().and_then(|n| usize::try_from(n).ok());
        let legs = record["legs"].as_array().ok_or_else(|| no("the record has no legs".into()))?;
        let eliminated = match record.get("momentum_eliminated") {
            Some(Value::Null) => None,
            Some(stated) => {
                let momentum = index(stated).filter(|momentum| *momentum < legs.len());
                Some(momentum.ok_or_else(|| no(format!("momentum_eliminated {stated} of {} legs", legs.len())))?)
            }
            None => return Err(no("the record does not state momentum_eliminated".into())),
        };
        let (mut of, mut momenta) = (BTreeMap::new(), BTreeSet::new());
        for leg in legs {
            let (Some(edge), Some(momentum)) = (index(&leg["edge"]), index(&leg["momentum"])) else {
                return Err(no(format!("a leg without an edge or a momentum: {leg}")));
            };
            let inflow = match leg["flow"].as_str() {
                Some("sink") => true,
                Some("source") => false,
                _ => return Err(no(format!("a leg without a flow: {leg}"))),
            };
            let hedge = leg["hedge"].as_i64().ok_or_else(|| no(format!("a leg without a half-edge: {leg}")))?;
            let one = of.insert(edge, Leg { momentum, hedge, inflow }).is_none() && momenta.insert(momentum);
            if momentum >= legs.len() || !one {
                return Err(no(format!("the legs do not carry the momenta 0..{} on one edge each: {leg}", legs.len())));
            }
        }
        Ok(Self { of, eliminated })
    }

    /// The momenta of the external lines on the conservation of the graph.
    fn momenta(&self) -> Momenta {
        let sign = |leg: &Leg| if leg.inflow { 1 } else { -1 };
        let named = |leg: &Leg| {
            if Some(leg.momentum) != self.eliminated {
                return Sum::of(Momentum::Leg(leg.momentum));
            }
            let mut sum = Sum::default();
            for other in self.of.values().filter(|other| other.momentum != leg.momentum) {
                sum.add(&Sum::of(Momentum::Leg(other.momentum)), -sign(leg) * sign(other));
            }
            sum
        };
        Momenta(self.of.iter().map(|(edge, leg)| (*edge, named(leg))).collect())
    }

    /// `keys` as the engine writes the keys of `record`: its key writer's canonical form, and only where the record's
    /// external space is four-dimensional (a graph of ghost number one) without the terms with a hatted external momentum
    /// or index.
    fn written(&self, keys: &LaurentKeys, record: &Value, model: &Model) -> std::result::Result<LaurentKeys, String> {
        let no = |why: String| format!("engine_context_refused: the keys of an element: {why}");
        let settings = direct_settings_of(record)?;
        let keys = canonical_keys_of(&settings, model, keys).map_err(|e| no(format!("{e:#}")))?;
        let space = settings.lorentz_scheme.bmhv_settings().map(|bmhv| bmhv.external_space).unwrap_or_default();
        if space == ExternalSpace::DDimensional {
            return Ok(keys);
        }
        let ghost = AdmissionContext::replay_record(record, model).map_err(|e| no(e.to_string()))?.ghost().number();
        refuse_on_ghost_zero(space, true, ghost).map_err(|e| no(e.to_string()))?;
        let edges = self.of.keys().map(|edge| *edge as i64).collect();
        let hedges = self.of.values().map(|leg| leg.hedge).collect();
        let projector = projector_of_legs(&settings, model, edges, hedges).map_err(|e| no(format!("{e:#}")))?;
        Ok(projector.project_keys(&keys).map_err(|e| no(format!("{e:#}")))?.0)
    }
}

/// The lines of a graph by its DOT file: the edge of each and the vertices it goes from and to, `None` at the free end of
/// an external line. A line's momentum `Q(e)` flows along it.
pub(super) struct Lines {
    of: BTreeMap<usize, [Option<String>; 2]>,
    legs: Legs,
}

impl Lines {
    /// The lines of the graph of `record` by the text `dot` of its DOT file.
    ///
    /// # Errors
    ///
    /// `element_momenta_refused: ...`: a text that does not read, or that is not this graph's: another name, other external
    /// lines than the record's legs, or one with another direction.
    pub(super) fn of(dot: &str, record: &Value) -> std::result::Result<Self, String> {
        let no = |why: String| format!("element_momenta_refused: the DOT file: {why}");
        let graph = dot::parse(dot).map_err(|e| no(e.to_string()))?;
        let name = graph.graph.get("feynkit_name").map(String::as_str);
        if name.is_none() || name != record["id"].as_str() {
            return Err(no(format!("it is of the graph {name:?}, the record of {}", record["id"])));
        }
        let vertices: BTreeSet<&String> =
            graph.nodes.iter().filter(|(_, attributes)| attributes.contains_key("interaction")).map(|(name, _)| name).collect();
        let mut of = BTreeMap::new();
        for (from, to, attributes) in &graph.edges {
            let edge = attributes.get("id").and_then(|id| id.parse::<usize>().ok());
            let edge = edge.ok_or_else(|| no(format!("the line {from} -> {to} has no id")))?;
            let ends = [from, to].map(|end| vertices.contains(end).then(|| end.clone()));
            if ends == [None, None] || of.insert(edge, ends).is_some() {
                return Err(no(format!("the line {edge} is there twice, or ends at no vertex")));
            }
        }
        let legs = Legs::of(record)?;
        let external: BTreeMap<usize, bool> =
            of.iter().filter(|(_, ends)| ends.contains(&None)).map(|(edge, [_, to])| (*edge, to.is_some())).collect();
        let stated: BTreeMap<usize, bool> = legs.of.iter().map(|(edge, leg)| (*edge, leg.inflow)).collect();
        if external != stated {
            return Err(no(format!("its external lines (edge, flowing in) are {external:?}, the record's {stated:?}")));
        }
        Ok(Self { of, legs })
    }

    /// The momenta on the conservation of the graph and of the element with the lines `support`, and the relations of the
    /// element.
    fn of_element(&self, support: &BTreeSet<usize>) -> std::result::Result<(Momenta, Vec<String>), String> {
        // the connected parts: each vertex of the element with the number of its part
        let mut part: BTreeMap<&String, usize> = BTreeMap::new();
        for (n, edge) in support.iter().enumerate() {
            let Some([Some(from), Some(to)]) = self.of.get(edge) else {
                return Err(format!("its line {edge} is no internal line of the graph"));
            };
            let one = *part.entry(from).or_insert(n);
            let other = *part.entry(to).or_insert(one);
            part.values_mut().filter(|of| **of == other).for_each(|of| *of = one);
        }
        let mut momenta = self.legs.momenta();
        let mut relations = Vec::new();
        for of in part.values().copied().collect::<BTreeSet<usize>>() {
            // what flows in, less what flows out; a line with both ends in the part does neither
            let mut flow = Sum::default();
            for (edge, ends) in self.of.iter().filter(|(edge, _)| !support.contains(edge)) {
                let [out, into] = [0, 1].map(|end| i64::from(ends[end].as_ref().and_then(|end| part.get(end)) == Some(&of)));
                flow.add(&momenta.of(*edge), into - out);
            }
            relations.extend(momenta.solve(flow)?);
        }
        Ok((momenta, relations))
    }

    /// Whether what is left of an element's value `keys` in the mass state `state`, once its retained groups are erased,
    /// is free of every mark on the conservation of the element with the lines `support`: the sum of the marked terms of
    /// every key is zero in the engine's canonical form, or else by its exact reduction in four dimensions. Gives the
    /// relations and the terms that cancel. A hatted external momentum is zero only where the record's external space is
    /// four-dimensional ([`Legs::written`]). A term without a mark is not touched, and `keys` are not changed.
    ///
    /// # Errors
    ///
    /// Why not: a marked term at `(0, 0)`, which no retained group has; a floating-point number; lines that are not the
    /// graph's; the terms that are left.
    pub(super) fn close(
        &self,
        keys: &LaurentKeys,
        state: MassState,
        admission: Option<AdmissionContext>,
        support: &BTreeSet<usize>,
        (record, model): (&Value, &Model),
    ) -> std::result::Result<(Vec<String>, Vec<ClosedTerms>), String> {
        let marks = |rk: (u32, u32), value: Atom| state.checks(&LaurentKeys::from([(rk, value)]), true, admission);
        let (mut marked, mut terms) = (LaurentKeys::new(), BTreeMap::new());
        for (rk, value) in keys {
            let expanded = value.expand();
            let all: Vec<AtomView<'_>> = match expanded.as_view() {
                AtomView::Add(sum) => sum.iter().collect(),
                one => vec![one],
            };
            let (with, without): (Vec<_>, Vec<_>) = all.into_iter().partition(|term| !marks(*rk, term.to_owned()).is_clean());
            let (with, count) = (Atom::add_many(&with), with.len());
            if marks(*rk, with.clone()).float || !marks(*rk, Atom::add_many(&without)).is_clean() {
                return Err(format!("the key ({}, {}) has a mark that is of no term, or a floating-point number", rk.0, rk.1));
            }
            if count > 0 && rk.1 == 0 {
                return Err(format!("{count} marked terms at ({}, 0) are in no retained group", rk.0));
            }
            if count > 0 {
                marked.insert(*rk, with);
                terms.insert(*rk, count);
            }
        }
        let (momenta, relations) = self.of_element(support)?;
        let left = self.legs.written(&momenta.put_into(&marked), record, model)?;
        let vocabulary = vocabulary_of(&direct_settings_of(record)?, model).map_err(|e| e.to_string())?;
        let mut closed = Vec::new();
        for (rk, terms) in terms {
            let reduced = match left.get(&rk) {
                None => false,
                Some(rest) if matches!(is_exactly_zero(&vocabulary, rest), Ok(true)) => true,
                Some(rest) => {
                    return Err(format!(
                        "of {terms} marked terms at ({}, {}) {} are left with {}: {:.200}",
                        rk.0,
                        rk.1,
                        gammalooprs::uv::blocks::term_count(rest),
                        if relations.is_empty() { "no relation".to_owned() } else { relations.join(", ") },
                        rest.to_canonical_string()
                    ));
                }
            };
            closed.push(ClosedTerms { mass_state: state.as_str().to_owned(), r: rk.0, k: rk.1, terms, reduced });
        }
        Ok((relations, closed))
    }
}

/// The keys of an element of `record` in the momenta that its retained groups are written in (module doc). Where every
/// external line only gets the name of its leg, the terms stay as they are written; a sum in the place of the eliminated
/// momentum is brought into the form in which the engine wrote the groups. A value without the momentum of a line is
/// returned as it is.
///
/// The names and the sum are proved by what follows: every group is subtracted term by term, exactly
/// ([`super::erasure::erase_atom`]), so that a wrong one leaves its terms standing and refuses the graph.
///
/// # Errors
///
/// `element_momenta_refused: ...`; `engine_context_refused: ...`.
pub(super) fn in_external_momenta(keys: LaurentKeys, record: &Value, model: &Model) -> std::result::Result<LaurentKeys, String> {
    let (heads, mut held) = (heads(), BTreeSet::new());
    for value in keys.values() {
        value.as_view().visitor(&mut |part| {
            held.extend(momentum_of_line(&heads, part).map(|(line, _)| line));
            true
        });
    }
    if held.is_empty() {
        return Ok(keys);
    }
    let legs = Legs::of(record)?;
    let momenta = legs.momenta();
    let put = momenta.put_into(&keys);
    if held.iter().filter_map(|line| momenta.0.get(line)).all(Sum::is_a_name) {
        return Ok(put);
    }
    legs.written(&put, record, model)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use symbolica::symbol;

    /// `head(index, slot)`.
    fn momentum(head: Symbol, index: usize) -> Atom {
        FunctionBuilder::new(head).add_arg(Atom::num(index as i64)).add_arg(Atom::var(symbol!("slot"))).finish()
    }

    /// Two legs whose momenta flow in on the edges 4 and 0, one that flows out on the edge 2.
    fn record(eliminated: Value) -> Value {
        let leg = |edge: usize, flow: &str, momentum: usize| json!({"edge": edge, "flow": flow, "hedge": edge, "momentum": momentum});
        json!({"legs": [leg(4, "sink", 0), leg(0, "sink", 1), leg(2, "source", 2)], "momentum_eliminated": eliminated})
    }

    /// The momentum of an external line is that of its leg, the eliminated one the sum of the others with the sign of
    /// their flow, under every head; the momentum of an internal line and every other factor stay.
    #[test]
    fn the_eliminated_momentum_is_the_sum_of_the_others() {
        gammalooprs::initialisation::test_initialise().expect("the engine");
        let put = |eliminated: Value, edge: usize| {
            heads().map(|(of_line, of_leg)| {
                let keys = LaurentKeys::from([((0, 1), momentum(of_line, edge) * momentum(of_line, 7))]);
                let put = Legs::of(&record(eliminated.clone())).expect("legs").momenta().put_into(&keys);
                (put[&(0, 1)].expand(), of_line, of_leg)
            })
        };
        // the eliminated leg, the line, and the factor of each leg's momentum in it
        let cases = [(json!(2), 2, [1, 1, 0]), (json!(0), 4, [0, -1, 1]), (json!(2), 4, [1, 0, 0]), (Value::Null, 2, [0, 0, 1])];
        for (eliminated, edge, factors) in cases {
            for (put, of_line, of_leg) in put(eliminated.clone(), edge) {
                let sum = factors.iter().enumerate().fold(Atom::Zero, |sum, (leg, factor)| sum + momentum(of_leg, leg) * Atom::num(*factor));
                assert_eq!(put, (sum * momentum(of_line, 7)).expand(), "{edge}, eliminated {eliminated}");
            }
        }
    }

    /// The relations of an element: one for each of its connected parts, less what the conservation of the graph gives; a
    /// line with both ends in the part is in none, one that turns round changes its sign. The DOT file is the record's.
    #[test]
    fn an_element_conserves_its_momenta() {
        const DOT: &str = r#"digraph feynkit {
  graph [feynkit_name="g"];
  v0 [id=0, interaction="a"];
  v1 [id=1, interaction="a"];
  v2 [id=2, interaction="a"];
  v3 [id=3, interaction="a"];
  ext0 [style=invis];
  ext0 -> v0 [id=4];
  ext1 [style=invis];
  ext1 -> v1 [id=0];
  ext2 [style=invis];
  v3 -> ext2 [id=2];
  v0 -> v1 [id=1];
  v0 -> v1 [id=3];
  v1 -> v2 [id=5];
  v2 -> v3 [id=6];
  v2 -> v3 [id=7];
  v0 -> v3 [id=8];
}
"#;
        let mut record = record(json!(2));
        record["id"] = json!("g");
        let relations = |dot: &str, support: &[usize]| {
            Lines::of(dot, &record)?.of_element(&support.iter().copied().collect()).map(|(_, relations)| relations)
        };
        let one = ["Q(8) = P(0)+P(1)-Q(5)".to_owned()];
        for support in [&[1, 3][..], &[6, 7], &[1, 3, 6, 7]] {
            assert_eq!(relations(DOT, support).as_deref(), Ok(&one[..]), "{support:?}");
        }
        assert_eq!(relations(DOT, &[1, 3, 5, 6, 7, 8]).as_deref(), Ok(&[][..]), "the whole graph");
        let turned = DOT.replace("v1 -> v2 [id=5]", "v2 -> v1 [id=5]");
        assert_eq!(relations(&turned, &[1, 3]).as_deref(), Ok(&["Q(8) = P(0)+P(1)+Q(5)".to_owned()][..]));
        for support in [2, 9] {
            assert!(relations(DOT, &[support]).unwrap_err().contains("is no internal line of the graph"));
        }
        for (old, new, why) in [
            ("feynkit_name=\"g\"", "feynkit_name=\"h\"", "it is of the graph"),
            ("ext0 -> v0", "v0 -> ext0", "its external lines"),
            ("[id=8]", "[id=7]", "the line 7 is there twice"),
            ("v3 [id=3, interaction=\"a\"]", "v3 [id=3]", "the line 2 is there twice, or ends at no vertex"),
        ] {
            let why_not = relations(&DOT.replace(old, new), &[1, 3]).unwrap_err();
            assert!(why_not.starts_with("element_momenta_refused: the DOT file: ") && why_not.contains(why), "{why_not}");
        }
    }
}
