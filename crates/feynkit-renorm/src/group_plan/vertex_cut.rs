//! THE VERTEX CUT of a plan `/3`: a run of the graphs whose vertices all have loop order 0, that is the graphs of order
//! `L` with `L` integration loops: tree vertices and, at ghost number one, exactly one `Delta1`.
//!
//! The value of such a graph depends on no counterterm of any order, so the run needs no pre-use record of a
//! counterterm composition ([`crate::pre_use_route::admit`]). That holds only while no other vertex occurs, so the cut
//! is not a statement of the header alone. Each of these places checks it and refuses:
//! - the generator: it makes the `L`-loop graphs only and checks every one ([`VertexCut::check_dot`]);
//! - the plan's reader: a class counts graphs with `L` loops only;
//! - the runner: its own configuration states the same cut as the plan; every graph file is checked before the engine
//!   gets it;
//! - the end gate: every graph of the frozen networks is checked against the run model, and the verdict states the cut;
//! - the closing: a plan or a verdict with a cut is refused by name ([`VERTEX_CUT_ALONE`]), because its class sums lack
//!   the graphs with a counterterm vertex. It takes them only with the complementary run and the proof of the join
//!   ([`crate::campaign_join`]).
//!
//! A plan of either run states its own selection and status rule ([`VertexCut::selection`], [`VertexCut::status_rule`]),
//! not those of a complete order, and every reader that takes a plan's rows without the plan's own reader goes through
//! [`whole_order_plan`], which refuses the cut by name.
//!
//! The complementary run (campaign B) holds every other graph: at least one vertex has loop order 1 or more (a
//! counterterm, or a breaking vertex built from one), so there are fewer than `L` integration loops. It states [`MIN_VERTEX_LOOP_ORDER_FIELD`] 1 at the same places, is checked per graph the
//! same way, needs the pre-use record as every run of its order does, and is refused alone too ([`COMPLEMENT_ALONE`]).
//! Every graph of the order is in exactly one of the two.
//!
//! Without the option nothing changes: no key is written and every document keeps its bytes.

use std::ops::RangeInclusive;

use serde::{Deserialize, Deserializer, Serialize, Serializer};
use serde_json::{Value, json};

use super::generator_dot::{self, GENERATOR_FORM, Graph};
use crate::group_graphs::{Bookkeeping, Role, Scheme};

/// The key of the cut in a plan `/3`, a count file, a gate verdict, a run's status and a run's `[backend]` table: the
/// highest loop order a vertex may have. Absent: no cut.
pub const MAX_VERTEX_LOOP_ORDER_FIELD: &str = "max_vertex_loop_order";

/// The `selection` of a plan with the cut: which graphs its counts hold, and which of the order they do not.
pub const CUT_SELECTION: &str = "per group: loops L=order only; every vertex of loop order 0 and none a counterterm \
     (max_vertex_loop_order = 0): the order's graphs with a counterterm vertex are NOT in this plan; 1PI; self loops; \
     breaking vertices = ghost number; bookkeeping-A rules vetoed (feynkit_renorm::group_graphs::options, \
     feynkit_renorm::group_plan::vertex_cut)";

/// The `status_rule` of a plan of the graphs with vertices of loop order 0: the statuses are those of the graphs of the
/// plan's selection, and a class outside the plan's stage scope may stay pending in a complete plan.
pub const CUT_STATUS_RULE: &str = "of the graphs of this plan's selection only, never of the whole order: generated: \
     graphs counted > 0 and the class's line of class_bases.jsonl (mu_networks, ClassBasisLine::read) says generated \
     with the same graph count and legs; proved empty: no graph and a proof re-run on this model and embedded (route \
     no-vertex / no-loop-vertex / charge of feynkit_renorm::empty_groups, or zero-by-structure of \
     feynkit_renorm::native_enumeration::zero_by_structure checked against this model's rules; rigid SU(2) never; an \
     empty enumeration of the generator alone never); refused: by name (refusal_names); null: pending (counts or class \
     bases missing): the plan is complete only when no class of its stage scope is pending; a class outside the stage \
     scope may stay pending, and this plan then says nothing about it";

/// The `status_rule` of the plan of the complementary run: [`CUT_STATUS_RULE`] with the proof for a class whose graphs
/// are all in the other run.
pub const COMPLEMENT_STATUS_RULE: &str = "of the graphs of this plan's selection only, never of the whole order: \
     generated: graphs counted > 0 and the class's line of class_bases.jsonl (mu_networks, ClassBasisLine::read) says \
     generated with the same graph count and legs; proved empty: no graph and a proof re-run on this model and embedded \
     (route no-vertex / no-loop-vertex / charge of feynkit_renorm::empty_groups, or zero-by-structure of \
     feynkit_renorm::native_enumeration::zero_by_structure checked against this model's rules, or at order 2 \
     one-loop-cycle of feynkit_renorm::one_loop_route: no one-loop 1PI graph with one vertex of loop order 1 by the \
     route's own enumeration; rigid SU(2) never; an empty enumeration of the generator alone never); refused: by name \
     (refusal_names); null: pending (counts or class bases missing): the plan is complete only when no class of its \
     stage scope is pending; a class outside the stage scope may stay pending, and this plan then says nothing about it";

/// The `selection` of the plan of the complementary run.
pub const COMPLEMENT_SELECTION: &str = "per group: loops 1..order-1; at least one vertex of loop order 1 or \
     more (min_vertex_loop_order = 1), the loops and the vertices' loop orders together = order: the order's graphs whose \
     vertices all have loop order 0 are NOT in this plan; 1PI; self loops; breaking vertices = ghost number; bookkeeping-A rules \
     vetoed (feynkit_renorm::group_graphs::options, feynkit_renorm::group_plan::vertex_cut)";

/// The key of the complementary run at the same places: the lowest loop order the highest vertex of a graph may have.
pub const MIN_VERTEX_LOOP_ORDER_FIELD: &str = "min_vertex_loop_order";

/// The refusal of a stated cut other than `max_vertex_loop_order` 0 or `min_vertex_loop_order` 1, or of both.
pub const UNKNOWN_VERTEX_CUT: &str = "UnknownVertexCut";
/// The refusal of a graph whose vertices are not connected by its lines, or whose loops are not those it states: they
/// would be counted wrongly.
pub const NOT_ONE_GRAPH: &str = "NotOneGraph";
/// The refusal of a graph with a vertex above the cut, or one that is never inserted (a singular counterterm, a rule of
/// bookkeeping A), or with another number of integration loops than the order.
pub const VERTEX_ABOVE_CUT: &str = "VertexAboveCut";
/// The refusal of a graph with another number of breaking vertices than its class's ghost number, or with another
/// breaking operator than [`BREAKING_OPERATOR`] or its composites.
pub const BREAKING_COUNT: &str = "BreakingCount";
/// The breaking operator of loop order 0. The one of loop order `l`, built from a counterterm, is `a<l>`.
pub const BREAKING_OPERATOR: &str = "Delta1";
/// The refusal of a plan or verdict with a cut where a complete order is needed (the closing).
pub const VERTEX_CUT_ALONE: &str = "VertexCutAlone";
/// The refusal of a graph of the complementary run without a counterterm vertex: it belongs to the other run.
pub const VERTEX_CUT_OVERLAP: &str = "VertexCutOverlap";
/// The refusal of a complementary plan or verdict where a complete order is needed.
pub const COMPLEMENT_ALONE: &str = "ComplementAlone";
/// The refusal of a verdict of another cut than the campaign it is given for (a joined order names both).
pub const WRONG_CAMPAIGN: &str = "WrongCampaign";

/// Which graphs a run holds, by the loop orders of their vertices (module documentation).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum VertexCut {
    /// Every graph of the order.
    #[default]
    Uncut,
    /// Every vertex has loop order 0 and none is a counterterm.
    LoopOrderZero,
    /// At least one vertex has loop order 1 or more: the complement of [`VertexCut::LoopOrderZero`].
    Counterterms,
}

/// A vertex of a graph: its rule, and what the model says of the rule.
#[derive(Clone, Copy, Debug)]
pub struct Vertex<'r> {
    pub rule: &'r str,
    pub loop_order: u64,
    pub role: Role,
    pub operator: &'r str,
}

impl VertexCut {
    /// The key and the value that state the cut (`None`: no cut).
    #[must_use]
    pub fn key(self) -> Option<(&'static str, u32)> {
        match self {
            VertexCut::Uncut => None,
            VertexCut::LoopOrderZero => Some((MAX_VERTEX_LOOP_ORDER_FIELD, 0)),
            VertexCut::Counterterms => Some((MIN_VERTEX_LOOP_ORDER_FIELD, 1)),
        }
    }

    /// The cut in words, for a refusal.
    #[must_use]
    pub fn describe(self) -> String {
        self.key().map_or_else(|| "no vertex cut".to_owned(), |(key, value)| format!("{key} {value}"))
    }

    /// The refusal of a graph outside the cut.
    #[must_use]
    pub fn outside(self) -> &'static str {
        if self == VertexCut::Counterterms { VERTEX_CUT_OVERLAP } else { VERTEX_ABOVE_CUT }
    }

    /// The refusal of a document under this cut where a complete order is needed.
    #[must_use]
    pub fn alone(self) -> &'static str {
        if self == VertexCut::Counterterms { COMPLEMENT_ALONE } else { VERTEX_CUT_ALONE }
    }

    /// The plan's text for which graphs its counts hold (`None`: that of a complete order).
    #[must_use]
    pub fn selection(self) -> Option<&'static str> {
        match self {
            VertexCut::Uncut => None,
            VertexCut::LoopOrderZero => Some(CUT_SELECTION),
            VertexCut::Counterterms => Some(COMPLEMENT_SELECTION),
        }
    }

    /// The plan's status rule (`None`: that of a complete order).
    #[must_use]
    pub fn status_rule(self) -> Option<&'static str> {
        match self {
            VertexCut::Uncut => None,
            VertexCut::LoopOrderZero => Some(CUT_STATUS_RULE),
            VertexCut::Counterterms => Some(COMPLEMENT_STATUS_RULE),
        }
    }

    /// Whether graphs are left out.
    #[must_use]
    pub fn is_cut(self) -> bool {
        self != VertexCut::Uncut
    }

    /// The highest loop order of a vertex the cut admits (`None`: any).
    #[must_use]
    pub fn max(self) -> Option<u32> {
        (self == VertexCut::LoopOrderZero).then_some(0)
    }

    /// The cut that the values of the two keys state, each absent, or readable as an integer or not.
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`] for every value but `max_vertex_loop_order` 0 and `min_vertex_loop_order` 1, and for both.
    fn of_keys<S: std::fmt::Display>(max: Option<(Option<u64>, S)>, min: Option<(Option<u64>, S)>) -> Result<Self, String> {
        match (max, min) {
            (None, None) => Ok(VertexCut::Uncut),
            (Some((Some(0), _)), None) => Ok(VertexCut::LoopOrderZero),
            (None, Some((Some(1), _))) => Ok(VertexCut::Counterterms),
            (max, min) => {
                let say = |v: Option<(Option<u64>, S)>| v.map_or_else(|| "absent".to_owned(), |(_, s)| s.to_string());
                Err(format!(
                    "{UNKNOWN_VERTEX_CUT}: {MAX_VERTEX_LOOP_ORDER_FIELD} is {}, {MIN_VERTEX_LOOP_ORDER_FIELD} is {}; a cut \
                     is the first one alone with 0 or the second one alone with 1, and a run without a cut states \
                     neither (refused)",
                    say(max),
                    say(min)
                ))
            }
        }
    }

    /// The cut of a configuration's two numbers.
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`].
    pub fn of_numbers(max: Option<u64>, min: Option<u64>) -> Result<Self, String> {
        Self::of_keys(max.map(|n| (Some(n), n)), min.map(|n| (Some(n), n)))
    }

    /// The cut of a command line's two values.
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`] for anything but `0` and `1` as in the documents.
    pub fn parse(max: Option<&str>, min: Option<&str>) -> Result<Self, String> {
        let read = |want: &'static str, value: u64| move |t: &str| ((t == want).then_some(value), format!("{t:?}"));
        Self::of_keys(max.map(read("0", 0)), min.map(read("1", 1)))
    }

    /// The cut a document states ([`MAX_VERTEX_LOOP_ORDER_FIELD`], [`MIN_VERTEX_LOOP_ORDER_FIELD`]; both absent: none).
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`]; `null` is a value and refused.
    pub fn read_stamp(doc: &Value) -> Result<Self, String> {
        let read = |key: &str| doc.get(key).map(|v| (v.as_u64(), v.to_string()));
        Self::of_keys(read(MAX_VERTEX_LOOP_ORDER_FIELD), read(MIN_VERTEX_LOOP_ORDER_FIELD))
    }

    /// [`VertexCut::read_stamp`] of a run's `[backend]` table.
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`].
    pub fn read_table(backend: &toml::Table) -> Result<Self, String> {
        let read = |key: &str| {
            backend.get(key).map(|v| (v.as_integer().and_then(|i| u64::try_from(i).ok()), v.to_string()))
        };
        Self::of_keys(read(MAX_VERTEX_LOOP_ORDER_FIELD), read(MIN_VERTEX_LOOP_ORDER_FIELD))
    }

    /// Writes the cut into the object `doc`; nothing without a cut.
    pub fn stamp(self, doc: &mut Value) {
        if let (Some((key, value)), Some(o)) = (self.key(), doc.as_object_mut()) {
            o.insert(key.to_owned(), json!(value));
        }
    }

    /// The numbers of integration loops of the graphs of order `order`: vertices of loop order 0 leave `order`
    /// integration loops, a counterterm vertex leaves fewer.
    #[must_use]
    pub fn loops(self, order: usize) -> RangeInclusive<usize> {
        match self {
            VertexCut::Uncut => 1..=order,
            VertexCut::LoopOrderZero => order..=order,
            VertexCut::Counterterms => 1..=order.saturating_sub(1),
        }
    }

    /// The order of a cut plan: at order 1 every graph has tree vertices only, so a cut there would be a second form of
    /// the same plan, or of an empty one.
    ///
    /// # Errors
    ///
    /// [`UNKNOWN_VERTEX_CUT`] for a cut below order 2.
    pub fn check_order(self, order: usize) -> Result<(), String> {
        if self.is_cut() && order < 2 {
            return Err(format!("{UNKNOWN_VERTEX_CUT}: a cut at order {order} separates nothing (refused)"));
        }
        Ok(())
    }

    /// One graph against the cut: its integration loops, the ghost number of its class and its vertices. A counterterm
    /// is one whatever loop order the model states for it. A singular one is in no graph of either run (the engine makes
    /// the subtractions), and a graph has as many breaking vertices as its ghost number: the generator's selection
    /// (`crate::group_graphs::options`), checked again on every file.
    ///
    /// # Errors
    ///
    /// [`VERTEX_ABOVE_CUT`], [`VERTEX_CUT_OVERLAP`] or [`BREAKING_COUNT`], naming the graph and the rule, the loops or
    /// the breaking vertices.
    pub fn check_graph<'r>(
        self,
        graph: &str,
        order: usize,
        loops: usize,
        ghost: i64,
        vertices: impl IntoIterator<Item = Vertex<'r>>,
    ) -> Result<(), String> {
        if !self.is_cut() {
            return Ok(());
        }
        let (name, cut) = (self.outside(), self.describe());
        let (mut inserted, mut breaking) = (0, Vec::new());
        for v in vertices {
            let Vertex { rule, loop_order, role, .. } = v;
            if role == Role::CtSingular {
                return Err(format!(
                    "{VERTEX_ABOVE_CUT}: the graph {graph} has the vertex {rule}, a singular counterterm, which is never inserted (refused)"
                ));
            }
            let counterterm = role == Role::CtFinite;
            if self == VertexCut::LoopOrderZero && (loop_order > 0 || counterterm) {
                return Err(format!(
                    "{name}: the graph {graph} has the vertex {rule} of loop order {loop_order}{}, outside {cut} (refused)",
                    if counterterm { ", a counterterm" } else { "" }
                ));
            }
            if role == Role::Breaking {
                breaking.push(v);
            }
            inserted += loop_order;
        }
        // the order of a graph is its integration loops and the loop orders of its vertices together
        if !self.loops(order).contains(&loops) || loops as u64 + inserted != order as u64 {
            return Err(format!(
                "{name}: the graph {graph} has {loops} integration loops and vertices of loop order {inserted} together \
                 at order {order} under {cut} (refused)"
            ));
        }
        let known = |v: &Vertex| if v.loop_order == 0 { v.operator == BREAKING_OPERATOR } else { v.operator == format!("a{}", v.loop_order) };
        if i64::try_from(breaking.len()) != Ok(ghost) || !breaking.iter().all(known) {
            let breaking: Vec<_> = breaking.iter().map(|v| (v.operator, v.loop_order)).collect();
            return Err(format!("{BREAKING_COUNT}: the graph {graph} at ghost number {ghost} has the breaking vertices {breaking:?} (refused)"));
        }
        Ok(())
    }

    /// [`VertexCut::check_graph`] on a graph's DOT text, which must be in the generator's form
    /// ([`generator_dot::read`]): the loop orders are the model's (`scheme`), the integration loops are counted from the
    /// lines and vertices of the text. `ghost`: the ghost number of its class. Nothing is read without a cut.
    ///
    /// # Errors
    ///
    /// [`GENERATOR_FORM`], [`NOT_ONE_GRAPH`], those of [`VertexCut::check_graph`]; a rule the model does not have.
    pub fn check_dot(self, graph: &str, text: &str, scheme: &Scheme, order: usize, ghost: i64) -> Result<(), String> {
        if !self.is_cut() {
            return Ok(());
        }
        self.read_dot(graph, text, scheme, order, ghost).map(|_| ())
    }

    /// [`VertexCut::check_dot`], also without a cut, and the graph it has read.
    pub(super) fn read_dot<'t>(self, graph: &str, text: &'t str, scheme: &Scheme, order: usize, ghost: i64) -> Result<Graph<'t>, String> {
        let g = generator_dot::read(text).map_err(|e| format!("{GENERATOR_FORM}: the graph {graph}: {e} (refused)"))?;
        let loops = loops(&g).map_err(|e| format!("{NOT_ONE_GRAPH}: the graph {graph}: {e} (refused)"))?;
        let mut vertices = Vec::with_capacity(g.vertices.len());
        for (_, name) in &g.vertices {
            let rule = scheme.rules.get(&**name).ok_or_else(|| format!("the graph {graph}: rule {name} not in the model"))?;
            if rule.bookkeeping == Bookkeeping::A {
                return Err(format!(
                    "{VERTEX_ABOVE_CUT}: the graph {graph} has the vertex {name} of bookkeeping A, which is never inserted (refused)"
                ));
            }
            vertices.push(Vertex { rule: name, loop_order: rule.loop_order, role: rule.role, operator: &rule.operator });
        }
        self.check_graph(graph, order, loops, ghost, vertices)?;
        Ok(g)
    }

    /// A document for a consumer that needs a complete order.
    ///
    /// # Errors
    ///
    /// [`VERTEX_CUT_ALONE`] or [`COMPLEMENT_ALONE`] under a cut.
    pub fn require_uncut(self, what: &str) -> Result<(), String> {
        let lack = match self {
            VertexCut::Uncut => return Ok(()),
            VertexCut::LoopOrderZero => "with a counterterm vertex",
            VertexCut::Counterterms => "without a counterterm vertex",
        };
        Err(format!(
            "{}: {what} states {}: its class sums lack every graph {lack}. They are used only with the complementary run \
             and the proof of the join, not alone (refused)",
            self.alone(),
            self.describe()
        ))
    }
}

/// The number of integration loops of a graph whose vertices are connected: its inner lines minus its vertices plus one,
/// and as many as its lines with a loop momentum.
fn loops(g: &Graph) -> Result<usize, String> {
    // `part[v]` leads to the vertex that stands for the part of `v`
    let mut part: Vec<usize> = (0..g.vertices.len()).collect();
    let root = |part: &[usize], mut v: usize| {
        while part[v] != v {
            v = part[v];
        }
        v
    };
    let mut lines = 0;
    for (a, b) in g.lines.iter().filter_map(|l| l.from.zip(l.to)) {
        lines += 1;
        let (a, b) = (root(&part, a), root(&part, b));
        part[a] = b;
    }
    match part.iter().enumerate().filter(|(v, p)| v == *p).count() {
        // connected: at least `part.len() - 1` lines
        1 if lines + 1 - part.len() == g.loop_lines => Ok(g.loop_lines),
        1 => Err(format!("it has {} loops and {} lines with a loop momentum", lines + 1 - part.len(), g.loop_lines)),
        n => Err(format!("its vertices make {n} parts")),
    }
}

/// The JSON of a plan `text` (`what` names it) for a reader that takes its rows, counts or statuses as those of the whole
/// order and does not use the plan's own reader.
///
/// # Errors
///
/// A text that is not JSON or writes a name twice in one object; [`VERTEX_CUT_ALONE`] for a plan with a cut, [`UNKNOWN_VERTEX_CUT`] for a malformed one.
pub fn whole_order_plan(text: &str, what: &str) -> Result<Value, String> {
    let doc: Value = json_strict::parse(text).map_err(|e| format!("{what}: {e}"))?;
    VertexCut::read_stamp(&doc).and_then(|cut| cut.require_uncut(what))?;
    Ok(doc)
}

/// As the value of [`MAX_VERTEX_LOOP_ORDER_FIELD`], for a table that has this key alone: `0`. The other two have no such
/// value and are refused.
impl Serialize for VertexCut {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let none = || serde::ser::Error::custom(format!("{} is no value of {MAX_VERTEX_LOOP_ORDER_FIELD}", self.describe()));
        self.max().ok_or_else(none)?.serialize(s)
    }
}

impl<'de> Deserialize<'de> for VertexCut {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        Self::of_numbers(Some(u64::deserialize(d)?), None).map_err(serde::de::Error::custom)
    }
}

#[cfg(test)]
mod tests;
