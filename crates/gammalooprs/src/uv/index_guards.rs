//! Refusals against two summed indices of one name.
//!
//! The engine names the indices that it sums over by several counters. Two different sums of one term with the same
//! name make a wrong term. The algebra refuses a label that stands three times or more in a product that it reads as a
//! whole; the guards stand where it does not see the whole product, or where the term is gone before it reads it:
//!
//! 1. [`leftover_names`]: a finished node value holds a `dummy(N)` that stood neither in the node's integrand nor was
//!    given by the counter of the process in this node. The parser of the vacuum integration counts its names from the
//!    same number ([`PARSER_START`]) in every node, so the value of a disjoint sibling can hold the same one.
//! 2. [`SplitProduct`]: the Taylor step sets the closed factors of a product aside and contracts only the open ones. An
//!    index in a factor of each kind (`p(x)^2`, `g(x, y)^2` set aside, `x` in an open factor too), or in two factors set
//!    aside (`p(x)^2 q(x)^2`), is never counted. An index that is summed inside a closed sum is compared as well.
//! 3. An antisymmetric tensor with two equal labels is zero for Symbolica as soon as it is built, so the names are
//!    compared where they are given out ([`fresh_names`]: standing in the value already, or given twice) or put in
//!    ([`restored_labels`], [`label_into_epsilon`]). The components of a vector below a power share one name between
//!    the copies ([`component_names`]).
//!
//! The detectors of [`idenso::index_watch`] look for the case itself where an expression is rewritten below a power: a
//! name given by that place in the base of a power stands in every copy, so more than twice when the power is written
//! out. Their places: the tensor rules of the BMHV algebra and the reduction behind them, the embedding of loop momenta,
//! the split into barred and hatted parts, Spenso's writing in components, the rows of the vacuum tables, the finished
//! value of a node. The physical projection reads the base of a power once: a full or hatted index of a tensor there is
//! summed over the copies and taken for an open one. At the entry of the algebra and of the writing in components the
//! powers of Dirac words are counted. What they find is taken over by [`pending`] and refuses the graph with its place,
//! node, label and term.
//!
//! [`multiplied_out`] and [`series`] stand before the steps outside the algebra that multiply a value out or expand it:
//! two sums over one name, `(p(x) q(x) + c)^2`, are two sums only as long as nobody does. A series also writes the
//! powers of a denominator, so no index may stand in one.
//!
//! [`whole_row`] and [`closed_apart`] read the rows of the vacuum tables, before the loop momenta and the squares of a row
//! are written as scalars.
//!
//! [`opposite_embedding`] stands where a key is brought to its form and where its blocks are joined: an embedding is read
//! there by its head, so its second slot has to stand in the space of the head. [`open_in_two_spaces`] stands before a key
//! or the text of a node is multiplied out, and before the blocks of a key are joined: a name that is open in `d` and in 4
//! or `dh` could be one index or two.
//!
//! [`no_index_below`] stands before five contractions: `integrated::simplify`, `TermRewrites::contract_metrics`,
//! `local_4d::contract_to_dots`, the canonical form of a key and `prefactor::reduced_table`. The root, `local_4d::t`, the dot
//! notation, the closed traces, the embedding of the loop momenta and the physical projection do not ask it. If the terms of
//! a sum below a negative power are one up to their names, `(p(x) q(x) + p(y) q(y))^-1`, and the product that Idenso makes of
//! them still sums an index, the power is written on each factor and the sum is lost. No name is used twice there, so no
//! other guard sees it. Texts of this form that would come out right are refused too.
//!
//! Beside them [`stored_projection`], a stored projected monomial that holds a Spenso dummy, one name for each reader,
//! and [`siblings`], one index in the values of two disjoint subgraphs.
//!
//! Labels are read below powers and inside every function. No guard changes a value: it lets it pass or refuses the
//! graph ([`LorentzError::IndexName`]). A refusal is also kept until the end of the node or of the graph
//! ([`pending`]), so that a caller which turns an error into another route cannot lose it. How often each guard was
//! asked goes to the workflow trace, one line `index_guards` per graph; no record holds it.
//!
//! Not seen from here: names that Idenso, Spenso and Symbolica give or put in themselves (canonical forms, metric
//! contractions); two labels of a table row that `integrated::restore_numerator` makes one and contracts away; the names `d_N` from 7,000,000 of
//! the key writer (`blocks::split_full`); squares that Symbolica expands, whose copies share their labels.

use std::{
    cell::RefCell,
    collections::{BTreeMap, HashMap, HashSet},
};

use eyre::Result;
use idenso::{
    dirac::{BMHV, BmhvSpaces},
    epsilon::EPSILON_SYMBOL,
    index_watch,
};
use serde::Serialize;
use spenso::{
    network::tags::SPENSO_TAG,
    structure::{
        representation::{BaseRepName, Minkowski},
        slot::DummyAind,
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::{LorentzError, approx::open_slots::is_concrete_slot_label};
use crate::{
    numerator::aind::{Aind, dummy_counter},
    utils::GS,
};

/// The number from which Spenso's parser counts its names in each expression.
const PARSER_START: i64 = 1_000_000;

/// The places that give a name `dummy(N)` from the counter of the process between the start of a node's integration and
/// its finished value. The first three are the names that [`leftover_names`] lets pass: each is the counter's, drawn in
/// this node, so no sibling holds it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Site {
    /// `open_contractions::readable`: a summed index whose label also stands in another space.
    TwoSpaces,
    /// `open_slots::freshen_colliding_internal_labels`: an index summed inside a stored result, with the name of an
    /// open label that is put back.
    RestoredLabel,
    /// `open_slots::freshen_colliding_bound_labels`: an index summed inside a reduced structure, with the name of a
    /// label of the factors beside it.
    Spectator,
    /// `prefactor::release_reserved_labels`: the pipeline's own labels, renamed when the node is finished.
    Release,
}

/// How often a guard was asked, and how much it had to decide on.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Counts {
    pub leftover: Leftover,
    pub split: Split,
    pub given: BTreeMap<Site, Given>,
    pub put_back: BTreeMap<Store, PutBack>,
    /// Metrics removed whose other label went into a Levi-Civita tensor.
    pub into_epsilon: u64,
    pub component: Component,
    pub stored: Stored,
    pub siblings: Siblings,
    /// How often [`multiplied_out`] was asked, by its place.
    pub multiplied_out: BTreeMap<&'static str, u64>,
    /// One label in two spaces of a term ([`two_spaces`]), by the place.
    pub two_spaces: BTreeMap<&'static str, InTwoSpaces>,
    /// The spaces of the open indices, of values that are multiplied ([`ports`]) and of single ones ([`port_spaces`]).
    pub ports: BTreeMap<&'static str, Ports>,
    /// The detectors of one name in the copies of a power ([`idenso::index_watch`]), by their place.
    pub copies: BTreeMap<&'static str, Copies>,
    /// The steps that change a value without a word if one name stands for two sums ([`silent`]), by their place.
    pub silent: BTreeMap<&'static str, Silent>,
    pub rounds: Rounds,
}

/// One place of [`silent`].
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Silent {
    pub asked: u64,
    /// Texts with a summed name; with one inside a sum or below a power, where two sums can meet.
    pub with_summed: u64,
    pub summed_in_a_bracket: u64,
    pub refused: u64,
}

/// The open indices at one place.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Ports {
    pub asked: u64,
    /// The labels that are open: in two of the factors, or in the single value.
    pub open: u64,
    /// Of these, by the spaces they stand in; for two factors only if the spaces differ.
    pub spaces: BTreeMap<String, u64>,
    /// The first label of each kind.
    pub first: BTreeMap<String, String>,
}

/// The values read at one place of [`two_spaces`].
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct InTwoSpaces {
    pub asked: u64,
    /// The labels that stand in a term in the barred and in the hatted space; in the full space and in one of these.
    pub barred_and_hatted: u64,
    pub full_and_part: u64,
    /// The two slots and the term of the first of each kind.
    pub first: BTreeMap<&'static str, String>,
}

/// One place of [`idenso::index_watch`]: its counts there.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Copies {
    pub asked: u64,
    pub powers_of_tensors: u64,
    pub powers_of_sums: u64,
    pub powers_of_words: u64,
    pub with_given: u64,
    pub found: u64,
    pub only_multiplied_out: u64,
}

impl From<&index_watch::Place> for Copies {
    fn from(place: &index_watch::Place) -> Self {
        Self {
            asked: place.asked,
            powers_of_tensors: place.powers_of_tensors,
            powers_of_sums: place.powers_of_sums,
            powers_of_words: place.powers_of_words,
            with_given: place.with_given,
            found: place.found,
            only_multiplied_out: place.only_multiplied_out,
        }
    }
}

/// Guard 1.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Leftover {
    /// Finished node values.
    pub asked: u64,
    /// Nodes whose integrand held names that it did not hold before the parser, and how many such names.
    pub nodes_with_parser_names: u64,
    pub parser_names: u64,
    /// Names of an integrand before the parser from its first number ([`PARSER_START`]) on; the parser passes over them.
    pub written_in_parser_range: u64,
    /// Finished values with a `dummy(N)`; their names from the integrand, from the sites, and the other ones that the
    /// counter of the process gave in this node (the spinor indices of `undo_trace` and `undo_chain`).
    pub values_with_names: u64,
    pub names_of_integrand: u64,
    pub names_of_sites: u64,
    pub names_of_process: u64,
}

/// Guard 2.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Split {
    /// Products split into factors set aside and open ones.
    pub asked: u64,
    /// Products with an index in a factor set aside; with one of each kind, so that there was something to compare.
    pub with_labels_aside: u64,
    pub compared: u64,
    /// Indices set aside; those below a power; those whose label also stands in an open factor, in another space (two
    /// indices for the algebra).
    pub labels_aside: u64,
    pub labels_aside_in_powers: u64,
    pub in_two_spaces: u64,
    /// Factors set aside with an index that is summed within each term of a sum only, so that the product does not show
    /// it (`p(x)^2 + q(x)^2`), and these indices.
    pub closed_sums_aside: u64,
    pub labels_inside: u64,
    /// Products with such an index of any factor, one of the factors being set aside, and another factor with an index;
    /// those indices that stand in another factor too: the name of two sums, one inside the other one's product.
    pub compared_inside: u64,
    pub inside_and_elsewhere: u64,
}

/// Guard 3, the names `dummy(N)`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Given {
    /// Times that at least one name was given; the names.
    pub asked: u64,
    pub names: u64,
    /// Times that the value held a Levi-Civita tensor, and that it held a slot below a power.
    pub with_epsilon: u64,
    pub with_labels_in_powers: u64,
}

/// The places that put the open labels back into a stored value for those of a chart ([`restored_labels`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum Store {
    /// `open_slots::restore_open_labels_signed`: the reduced Lorentz monomials.
    Monomial,
    /// `open_slots::prefactor_results`: the pairings of a prefactor.
    Prefactor,
    /// `open_slots::reduced_fallback`: the products contracted as a whole.
    Fallback,
}

/// Guard 3, known labels put back into a value.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct PutBack {
    /// Values with a label of the chart; the slots.
    pub asked: u64,
    pub slots: u64,
}

/// Guard 3, the names `component(N)`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Component {
    /// Values read; those that got a name; the names.
    pub asked: u64,
    pub with_names: u64,
    pub names: u64,
    /// Values that hold a tensor below a power beside a vector to be written in components.
    pub with_labels_in_powers: u64,
    /// What the values held as they came in, by the line that calls `compact_vectors_in_components`.
    pub by_caller: BTreeMap<String, Held>,
}

/// The tensors that are not linear in their arguments, in the values of one caller: the Levi-Civita tensor and the
/// embeddings `PiBar`, `PiHat`. "Vector": an argument that is no index, `q(mink(4))` or a dressed one; "dressed": a sum
/// or a multiple of a vector.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Held {
    pub values: u64,
    /// Values with an epsilon; with a vector in one; with a dressed one.
    pub epsilon: u64,
    pub epsilon_with_vector: u64,
    pub epsilon_dressed: u64,
    /// Values with two or more epsilons in one product, the copies of a power counted; with a vector in one of these;
    /// with a dressed one among these.
    pub two_epsilons: u64,
    pub two_epsilons_with_vector: u64,
    pub two_epsilons_dressed: u64,
    /// Values with a power of an epsilon; of one with a vector.
    pub power_of_epsilon: u64,
    pub power_of_epsilon_with_vector: u64,
    /// Values with an embedding; with a vector in one; with a dressed one; with a power of one with a vector.
    pub embedding: u64,
    pub embedding_with_vector: u64,
    pub embedding_dressed: u64,
    pub power_of_embedding_with_vector: u64,
}

impl Held {
    pub(super) fn of(value: AtomView<'_>) -> Self {
        let mut held = Self {
            values: 1,
            ..Self::default()
        };
        held.read(value, false);
        let most = index_watch::epsilons(value);
        held.epsilon = u64::from(most.all > 0);
        held.epsilon_with_vector = u64::from(most.with_vector > 0);
        held.epsilon_dressed = u64::from(most.dressed > 0);
        held.two_epsilons = u64::from(most.all > 1);
        held.two_epsilons_with_vector = u64::from(most.with_vector > 1);
        held.two_epsilons_dressed = u64::from(most.dressed > 1);
        held
    }

    /// Marks the embeddings, and the powers of both.
    fn read(&mut self, view: AtomView<'_>, power: bool) {
        match view {
            AtomView::Fun(f) => {
                let head = f.get_symbol();
                let vector = u64::from(f.iter().any(|part| !index_watch::is_slot(part)));
                let below = u64::from(power);
                if head == *EPSILON_SYMBOL {
                    self.power_of_epsilon |= below;
                    self.power_of_epsilon_with_vector |= below * vector;
                } else if head == BMHV.bar || head == BMHV.hat {
                    self.embedding = 1;
                    self.embedding_with_vector |= vector;
                    let dressed = f.iter().any(|part| !matches!(part, AtomView::Fun(_)));
                    self.embedding_dressed |= u64::from(dressed);
                    self.power_of_embedding_with_vector |= below * vector;
                }
                f.iter().for_each(|part| self.read(part, power));
            }
            AtomView::Mul(product) => product.iter().for_each(|part| self.read(part, power)),
            AtomView::Add(sum) => sum.iter().for_each(|part| self.read(part, power)),
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                self.read(base, true);
                self.read(exponent, power);
            }
            _ => {}
        }
    }

    fn add(&mut self, other: &Self) {
        self.values += other.values;
        self.epsilon += other.epsilon;
        self.epsilon_with_vector += other.epsilon_with_vector;
        self.epsilon_dressed += other.epsilon_dressed;
        self.two_epsilons += other.two_epsilons;
        self.two_epsilons_with_vector += other.two_epsilons_with_vector;
        self.two_epsilons_dressed += other.two_epsilons_dressed;
        self.power_of_epsilon += other.power_of_epsilon;
        self.power_of_epsilon_with_vector += other.power_of_epsilon_with_vector;
        self.embedding += other.embedding;
        self.embedding_with_vector += other.embedding_with_vector;
        self.embedding_dressed += other.embedding_dressed;
        self.power_of_embedding_with_vector += other.power_of_embedding_with_vector;
    }
}

/// The rounds of the BMHV algebra's scheduler ([`index_watch::Rounds`]).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Rounds {
    pub ended: u64,
    pub capped: u64,
    pub deferred: u64,
    pub deferred_with_epsilon: u64,
    pub deferred_with_two_epsilons: u64,
    pub two_epsilons_left: u64,
}

impl From<index_watch::Rounds> for Rounds {
    fn from(rounds: index_watch::Rounds) -> Self {
        Self {
            ended: rounds.ended,
            capped: rounds.capped,
            deferred: rounds.deferred,
            deferred_with_epsilon: rounds.deferred_with_epsilon,
            deferred_with_two_epsilons: rounds.deferred_with_two_epsilons,
            two_epsilons_left: rounds.two_epsilons_left,
        }
    }
}

/// The stored projections.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Stored {
    /// Values returned from the store; values computed; those of the computed ones that hold a Spenso dummy of their
    /// own; those of both that hold only dummies of their monomial.
    pub asked: u64,
    pub computed: u64,
    pub computed_with_dummy: u64,
    pub dummy_of_monomial: u64,
}

/// The values of disjoint subgraphs, before they are multiplied.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Siblings {
    /// Products; those with an index in at least two of their factors; the indices.
    pub asked: u64,
    pub with_indices_in_two: u64,
    pub indices: u64,
}

#[derive(Default)]
struct State {
    /// A [`Watch`] is on: only then somebody reads `pending`, and clears it before the next graph.
    watched: bool,
    graph: String,
    node: String,
    /// The names given in this node, by their site, and those of the parser.
    given: HashMap<Atom, Site>,
    parser: HashSet<Atom>,
    /// The other names that the unfolding of this node's integrand put in, and the counter of the process behind it.
    unfolded: HashSet<Atom>,
    first: i64,
    pending: Option<LorentzError>,
    counts: Counts,
}

thread_local! {
    static STATE: RefCell<State> = RefCell::default();
}

fn count(change: impl FnOnce(&mut Counts)) {
    STATE.with_borrow_mut(|state| change(&mut state.counts));
}

/// The first characters of `view`, for a message.
fn excerpt(view: AtomView<'_>) -> String {
    view.to_canonical_string().chars().take(400).collect()
}

/// The term of `value` that holds `label`.
fn term_with<'a>(value: AtomView<'a>, label: &Atom) -> AtomView<'a> {
    let holds = |term: &AtomView<'_>| {
        let mut found = false;
        term.visitor(&mut |part| {
            found |= part == label.as_view();
            !found
        });
        found
    };
    match value {
        AtomView::Add(sum) => sum.iter().find(holds).unwrap_or(value),
        _ => value,
    }
}

/// The refusal by `guard`, kept for [`pending`] as well.
fn refuse(guard: &'static str, label: &Atom, term: AtomView<'_>) -> LorentzError {
    STATE.with_borrow_mut(|state| {
        let error = LorentzError::IndexName {
            guard,
            graph: state.graph.clone(),
            node: state.node.clone(),
            label: label.to_canonical_string(),
            term: excerpt(term),
        };
        if state.watched {
            state.pending.get_or_insert_with(|| error.clone());
        }
        error
    })
}

/// The refusal of `part`, which `place` cannot write in `term`, for a place that hands no error on: [`pending`] and the
/// end of the watch return it.
pub(crate) fn refuse_later(place: &'static str, part: AtomView<'_>, term: AtomView<'_>) {
    refuse(place, &part.to_owned(), term);
}

/// What a detector found since the last call becomes the refusal of the node that was computed.
fn collect_found() {
    if let Some(found) = index_watch::take_found() {
        refuse(found.place, &found.slot, found.term.as_view());
    }
}

/// `value` is what `place` made: refused if a name that it gave, or any index, stands in more than two places of a
/// term, the copies of a power counted.
pub(crate) fn copies(
    place: &'static str,
    value: AtomView<'_>,
    given: &dyn Fn(AtomView<'_>) -> bool,
) -> Result<()> {
    index_watch::check(place, value, given);
    pending()
}

/// A failure of the BMHV algebra in `what`, or the refusal behind it if the algebra refused an index.
pub(crate) fn algebra(what: &str, error: impl std::fmt::Display) -> LorentzError {
    collect_found();
    STATE
        .with_borrow(|state| state.pending.clone())
        .unwrap_or_else(|| LorentzError::Bmhv(format!("{what}: {error}")))
}

/// The refusals of the closed traces that are taken before the integration. That step is an optional one: a text that it
/// refuses goes on as it was, and the algebra behind the integration reads what has become of it. No record shows it, so
/// it is counted here, for the process, and the first one of a graph with this name is written to the log.
pub mod early_traces {
    use std::{
        collections::BTreeMap,
        fmt::{Debug, Display},
        sync::Mutex,
    };

    /// How many texts were asked; the refusals by graph and by name.
    static SEEN: Mutex<(u64, BTreeMap<(String, String), u64>)> = Mutex::new((0, BTreeMap::new()));

    /// One more text is asked.
    pub(crate) fn asked() {
        SEEN.lock().unwrap().0 += 1;
    }

    /// The value of a step of this text, or `None` and a refusal more.
    pub(crate) fn left<T, E: Debug + Display>(step: Result<T, E>) -> Option<T> {
        let error = match step {
            Ok(value) => return Some(value),
            Err(error) => error,
        };
        let variant = format!("{error:?}");
        let end = variant.find(|c: char| !c.is_ascii_alphanumeric());
        let name = variant[..end.unwrap_or(variant.len())].to_owned();
        let graph = super::STATE.with_borrow(|state| state.graph.clone());
        let times = {
            let mut seen = SEEN.lock().unwrap();
            let times = seen.1.entry((graph.clone(), name.clone())).or_default();
            *times += 1;
            *times
        };
        if times == 1 {
            tracing::warn!("{}", warning(&name, &error, &graph));
        }
        None
    }

    /// The warning of a refusal. The check of a log knows a warning by its first 96 characters: the name of the refusal
    /// stands in them, and what differs from graph to graph behind them.
    #[must_use]
    pub fn warning(name: &str, error: &dyn Display, graph: &str) -> String {
        format!(
            "early closed traces, {name}: the text stays as it is, and the algebra behind the integration reads it; \
             {error}; graph '{graph}'"
        )
    }

    /// What the process has seen: the texts asked, and the refusals by graph and by name.
    #[must_use]
    pub fn seen() -> (u64, BTreeMap<(String, String), u64>) {
        SEEN.lock().unwrap().clone()
    }
}

/// A refusal of this graph that a caller did not hand on.
pub(crate) fn pending() -> Result<()> {
    collect_found();
    match STATE.with_borrow(|state| state.pending.clone()) {
        Some(error) => Err(error.into()),
        None => Ok(()),
    }
}

/// The guards of one forest evaluation on one thread, from [`Watch::start`] on: the graph's name for the refusals, and
/// the counts, written when the watch ends, early or not. An evaluation inside another one has its own.
pub(crate) struct Watch {
    outer: State,
    conditions: BTreeMap<String, u64>,
    outer_seen: Option<index_watch::Seen>,
    complete: bool,
}

impl Watch {
    pub(crate) fn start(graph: &str) -> Self {
        let inner = State {
            watched: true,
            graph: graph.to_owned(),
            node: "before the forest".to_owned(),
            ..State::default()
        };
        Self {
            outer: STATE.replace(inner),
            conditions: conditions(),
            outer_seen: index_watch::start(),
            complete: false,
        }
    }

    /// The end of the evaluation: no refusal was lost on the way.
    pub(crate) fn finish(mut self) -> Result<()> {
        pending()?;
        self.complete = true;
        Ok(())
    }
}

/// The counters of [`idenso::watch`] for the process, the two conditions, the hatted objects inside others, the
/// refusals of the fast table and the ports that change their space always named. A condition that does not hold ends the process with return code 86, so a finished graph found none.
fn conditions() -> BTreeMap<String, u64> {
    for name in [
        idenso::watch::BARRED,
        idenso::watch::POWER_OF_A_LEAF,
        crate::uv::external_space::HATTED,
        crate::uv::external_space::INSIDE,
    ]
    .into_iter()
    .chain(crate::uv::approx::fast_vacuum_tensor::repo_adapter::REFUSED.map(|(_, name)| name))
    .chain(crate::uv::approx::open_slots::PORT_IN_ANOTHER_SPACE)
    {
        idenso::watch::counter(name);
    }
    idenso::watch::counts()
}

impl Watch {
    /// How often each counter of [`conditions`] went up since the start of this evaluation (the largest numbers, which
    /// are no counts, are left out).
    pub(crate) fn asked_since_start(&self) -> BTreeMap<String, u64> {
        conditions()
            .into_iter()
            .filter(|(name, _)| !name.starts_with("largest: "))
            .map(|(name, now)| {
                let before = self.conditions.get(&name).copied().unwrap_or(0);
                (name, now - before)
            })
            .collect()
    }
}

impl Drop for Watch {
    fn drop(&mut self) {
        collect_found();
        index_watch::word_powers::finish();
        let seen = index_watch::stop(self.outer_seen.take());
        let mut own = STATE.replace(std::mem::take(&mut self.outer));
        own.counts.copies = seen
            .places
            .iter()
            .map(|(place, counts)| (*place, Copies::from(counts)))
            .collect();
        own.counts.rounds = seen.rounds.into();
        let line = serde_json::json!({
            "complete": self.complete,
            "refused": own.pending.map(|error| error.to_string()),
            "counts": own.counts,
            "conditions": self.asked_since_start(),
        });
        crate::uv::approx::prefactor::trace_line(
            "index_guards",
            0.0,
            (0, 0),
            (0, 0),
            None,
            line,
            -1,
        );
    }
}

/// The node that is computed next, for the refusals.
pub(crate) fn at_node(node: impl std::fmt::Display) {
    collect_found();
    index_watch::word_powers::at_node(&node.to_string());
    STATE.with_borrow_mut(|state| state.node = node.to_string());
}

/// The number of a name `dummy(N)`.
pub(crate) fn process_name(name: AtomView<'_>) -> Option<i64> {
    match name {
        AtomView::Fun(f) if f.get_symbol() == GS.dummyaind && f.get_nargs() == 1 => {
            i64::try_from(f.get(0)).ok()
        }
        _ => None,
    }
}

/// The names `dummy(N)` of an expression, below powers and inside functions too.
#[derive(Clone, Debug, Default)]
pub(crate) struct Names(HashSet<Atom>);

impl Names {
    pub(crate) fn of<'a>(values: impl IntoIterator<Item = AtomView<'a>>) -> Self {
        let mut names: HashSet<Atom> = HashSet::new();
        for value in values {
            value.visitor(&mut |part| {
                if matches!(part, AtomView::Fun(f) if f.get_symbol() == GS.dummyaind) {
                    names.insert(part.to_owned());
                    return false;
                }
                true
            });
        }
        Self(names)
    }

    #[cfg(test)]
    pub(crate) fn contains(&self, name: &Atom) -> bool {
        self.0.contains(name)
    }

    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.0.len()
    }
}

/// The integration of a node starts: `written` are the names of its integrand before the parser, `parsed` those behind
/// it. The names that the sites gave before stand in the integrand if they are still there.
pub(crate) fn node_starts(written: &Names, parsed: &Names) {
    let in_range = |name: &&Atom| process_name(name.as_view()).is_some_and(|n| n >= PARSER_START);
    let (parser, unfolded): (HashSet<Atom>, HashSet<Atom>) = parsed
        .0
        .difference(&written.0)
        .cloned()
        .partition(|name| in_range(&name));
    let in_range = written.0.iter().filter(in_range).count() as u64;
    STATE.with_borrow_mut(|state| {
        state.given.clear();
        state.counts.leftover.nodes_with_parser_names += u64::from(!parser.is_empty());
        state.counts.leftover.parser_names += parser.len() as u64;
        state.counts.leftover.written_in_parser_range += in_range;
        state.parser = parser;
        state.unfolded = unfolded;
        state.first = dummy_counter() as i64;
    });
}

/// Guard 1: every `dummy(N)` of the finished `value` stood in the node's integrand before the parser (`written`) or was
/// given in this node by the counter of the process, which no sibling can hold. Refused are the parser's names, one
/// that a site gave too (nobody can tell the two apart), and one of an earlier node, which a stored value brings back.
pub(crate) fn leftover_names(value: AtomView<'_>, written: &Names) -> Result<()> {
    let names = Names::of([value]);
    let leftover = STATE.with_borrow_mut(|state| {
        let counts = &mut state.counts.leftover;
        counts.asked += 1;
        counts.values_with_names += u64::from(!names.0.is_empty());
        let mut leftover: Option<&Atom> = None;
        for name in &names.0 {
            if written.0.contains(name) {
                counts.names_of_integrand += 1;
            } else if state.given.contains_key(name) && !state.parser.contains(name) {
                counts.names_of_sites += 1;
            } else if state.unfolded.contains(name)
                || process_name(name.as_view())
                    .is_some_and(|n| (state.first..PARSER_START).contains(&n))
            {
                counts.names_of_process += 1;
            } else if leftover.is_none_or(|known| name < known) {
                leftover = Some(name);
            }
        }
        leftover.cloned()
    });
    match leftover {
        Some(name) => Err(refuse("leftover_name", &name, term_with(value, &name)).into()),
        None => Ok(()),
    }
}

/// Guard 3: `count` new names `dummy(N)` of the process for `site`, to be put into `values`: none stands there already,
/// and none was given before in this node.
pub(crate) fn fresh_names<'a>(
    site: Site,
    count: usize,
    values: impl IntoIterator<Item = AtomView<'a>, IntoIter: Clone>,
) -> Result<Vec<Atom>> {
    let names: Vec<Atom> = (0..count).map(|_| next_name()).collect();
    if !names.is_empty() {
        admit(site, &names, values)?;
    }
    Ok(names)
}

/// The next `dummy(N)` of the counter of the process.
pub(crate) fn next_name() -> Atom {
    Atom::from(Aind::new_dummy())
}

/// [`fresh_names`] once the names are drawn.
pub(crate) fn admit<'a>(
    site: Site,
    names: &[Atom],
    values: impl IntoIterator<Item = AtomView<'a>, IntoIter: Clone>,
) -> Result<()> {
    let values = values.into_iter();
    let standing = Names::of(values.clone());
    let clash = STATE.with_borrow_mut(|state| {
        let counts = state.counts.given.entry(site).or_default();
        counts.asked += 1;
        counts.names += names.len() as u64;
        counts.with_epsilon += u64::from(
            values
                .clone()
                .any(|value| value.contains_symbol(*EPSILON_SYMBOL)),
        );
        counts.with_labels_in_powers += u64::from(values.clone().any(slot_in_power));
        let mut clash = None;
        for name in names {
            if standing.0.contains(name) || state.given.insert(name.clone(), site).is_some() {
                clash = clash.or(Some(name));
            }
        }
        clash.cloned()
    });
    match clash {
        Some(name) => {
            let value = values.clone().next().unwrap_or(name.as_view());
            Err(refuse("name_given_twice", &name, term_with(value, &name)).into())
        }
        None => Ok(()),
    }
}

/// Whether a slot stands below a power.
fn slot_in_power(value: AtomView<'_>) -> bool {
    let mut found = false;
    value.visitor(&mut |part| {
        if let AtomView::Pow(power) = part {
            let (base, _) = power.get_base_exp();
            base.visitor(&mut |part| {
                found |= is_slot(part);
                !found
            });
        }
        !found
    });
    found
}

/// `rep(dimension)`: the space of a vector that is written without an index.
fn is_compact_slot(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f)
        if f.get_nargs() == 1 && f.get_symbol().has_tag(&SPENSO_TAG.representation))
}

/// `rep(dimension, label)`.
pub(crate) fn is_slot(view: AtomView<'_>) -> bool {
    matches!(view, AtomView::Fun(f)
        if f.get_nargs() == 2 && f.get_symbol().has_tag(&SPENSO_TAG.representation))
}

/// Guard 3: the labels of a chart in `value` become `original` ones. One index must not stand in `value` already, nor
/// come from two labels of the chart. Read before they are put in.
pub(crate) fn restored_labels<'a>(
    store: Store,
    value: AtomView<'_>,
    original: impl Fn(AtomView<'_>) -> Option<AtomView<'a>>,
) -> Result<()> {
    let mut sources: HashMap<(Symbol, AtomView<'_>, AtomView<'_>), AtomView<'_>> = HashMap::new();
    let (mut slots, mut clash) = (0, None);
    // the names that Spenso drew: among those put back, and among those that stand in the stored value. Taken at the slot
    // itself: `sources` keeps one label for an index, so of two that meet there it knows only the first.
    let watching = index_watch::word_powers::is_on();
    let (mut back, mut standing) = (HashSet::new(), HashSet::new());
    value.visitor(&mut |part| {
        let AtomView::Fun(slot) = part else {
            return true;
        };
        if !is_slot(part) {
            return true;
        }
        let label = slot.get(1);
        let restored = original(label);
        if watching && let Some(name) = index_watch::spenso_dummy(restored.unwrap_or(label)) {
            if restored.is_some() {
                &mut back
            } else {
                &mut standing
            }
            .insert(name);
        }
        slots += u64::from(restored.is_some());
        let index = (slot.get_symbol(), slot.get(0), restored.unwrap_or(label));
        if *sources.entry(index).or_insert(label) != label {
            clash.get_or_insert_with(|| index.2.to_owned());
        }
        false
    });
    if slots > 0 {
        count(|counts| {
            let counts = counts.put_back.entry(store).or_default();
            counts.asked += 1;
            counts.slots += slots;
        });
        if watching {
            let place = match store {
                Store::Monomial => "labels put back, the monomial",
                Store::Prefactor => "labels put back, the prefactor",
                Store::Fallback => "labels put back, the fallback",
            };
            for (kind, asked) in [
                ("values", true),
                ("a name of Spenso put back", !back.is_empty()),
                ("a name of Spenso in the stored value", !standing.is_empty()),
                ("both", !back.is_empty() && !standing.is_empty()),
                (
                    "one name put back AND standing",
                    !back.is_disjoint(&standing),
                ),
                ("REFUSED", clash.is_some()),
            ] {
                if asked {
                    index_watch::word_powers::note(place, kind.to_owned(), value);
                }
            }
        }
    }
    match clash {
        Some(label) => Err(refuse("label_put_in_twice", &label, value).into()),
        None => Ok(()),
    }
}

/// Guard 3: a metric is removed and its other `label` goes into the Levi-Civita `tensor`. It stands `uses` times in the
/// whole product, in the metric too: at two the tensor may hold it already, and the zero is the contraction's.
pub(crate) fn label_into_epsilon(label: &Atom, uses: u64, tensor: AtomView<'_>) -> Result<()> {
    count(|counts| counts.into_epsilon += 1);
    if uses > 2 {
        return Err(refuse("label_put_in_twice", label, tensor).into());
    }
    Ok(())
}

/// Guard 3 for `lorentz::compact_vectors_in_components`: `split` says whether a function gets components of its own,
/// `component` is the head of their names. A function below a power is refused: it is rewritten once, and the copies
/// then sum over one name (below `-1`: the sum of the inverses).
pub(crate) struct ComponentNames {
    standing: HashSet<Atom>,
    clash: Option<Atom>,
    given: u64,
}

/// Whether the compact vectors of `argument` (`p(mink(4)) + q(mink(d))`) belong to more than one space.
fn in_two_dimensions(argument: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let mut dimensions = HashSet::new();
    argument.visitor(&mut |part| {
        if let AtomView::Fun(rep) = part
            && rep.get_symbol() == minkowski
            && rep.get_nargs() == 1
        {
            dimensions.insert(rep.get(0));
        }
        true
    });
    dimensions.len() > 1
}

#[track_caller]
pub(crate) fn component_names(
    value: AtomView<'_>,
    component: Symbol,
    split: &dyn Fn(AtomView<'_>) -> bool,
) -> Result<ComponentNames> {
    fn below_power<'a>(
        view: AtomView<'a>,
        power: Option<AtomView<'a>>,
        split: &dyn Fn(AtomView<'_>) -> bool,
    ) -> Option<AtomView<'a>> {
        match view {
            // its own vectors get their names once; what stands in its other arguments is not entered
            AtomView::Fun(_) if split(view) => power,
            AtomView::Fun(f) => f.iter().find_map(|part| below_power(part, power, split)),
            AtomView::Mul(product) => product
                .iter()
                .find_map(|part| below_power(part, power, split)),
            AtomView::Add(sum) => sum.iter().find_map(|part| below_power(part, power, split)),
            AtomView::Pow(p) => {
                let (base, exponent) = p.get_base_exp();
                // every copy of a power `n >= 2` has names of its own
                let apart = i64::try_from(exponent).is_ok_and(|n| n >= 2);
                let below = if apart { power } else { power.or(Some(view)) };
                below_power(base, below, split)
                    .or_else(|| below_power(exponent, power.or(Some(view)), split))
            }
            _ => None,
        }
    }
    let held = Held::of(value);
    let caller = std::panic::Location::caller().line();
    count(|counts| {
        counts.component.asked += 1;
        let callers = &mut counts.component.by_caller;
        callers
            .entry(format!("line {caller}"))
            .or_default()
            .add(&held);
    });
    if let Some(power) = below_power(value, None, split) {
        return Err(refuse("name_in_both_copies", &power.to_owned(), power).into());
    }
    let mut standing = HashSet::new();
    let mut mixed = None;
    value.visitor(&mut |part| {
        if matches!(part, AtomView::Fun(f) if f.get_symbol() == component) {
            standing.insert(part.to_owned());
            return false;
        }
        if mixed.is_none()
            && split(part)
            && let AtomView::Fun(head) = part
        {
            mixed = head.iter().find(|argument| in_two_dimensions(*argument));
        }
        true
    });
    if let Some(sum) = mixed {
        // the slot of the head can have one dimension only
        return Err(refuse("component_in_two_spaces", &sum.to_owned(), sum).into());
    }
    Ok(ComponentNames {
        standing,
        clash: None,
        given: 0,
    })
}

impl ComponentNames {
    /// A name was drawn for the value.
    pub(crate) fn drawn(&mut self, name: &Atom) {
        self.given += 1;
        if !self.standing.insert(name.clone()) {
            self.clash.get_or_insert_with(|| name.clone());
        }
    }

    /// Every name is drawn: `value` is the value before they were put in.
    pub(crate) fn finish(self, value: AtomView<'_>) -> Result<()> {
        if self.given > 0 {
            let in_powers = slot_in_power(value);
            count(|counts| {
                counts.component.with_names += 1;
                counts.component.names += self.given;
                counts.component.with_labels_in_powers += u64::from(in_powers);
            });
        }
        match self.clash {
            Some(name) => Err(refuse("name_given_twice", &name, term_with(value, &name)).into()),
            None => Ok(()),
        }
    }
}

/// Of a projected monomial: `stored` if it comes from the store, and then without a Spenso dummy that the monomial
/// itself does not hold (the store's key holds the monomial's own labels).
pub(crate) fn stored_projection(
    projected: AtomView<'_>,
    monomial: AtomView<'_>,
    stored: bool,
) -> Result<()> {
    let dummies = |view: AtomView<'_>| {
        let mut found: HashSet<Atom> = HashSet::new();
        view.visitor(&mut |part| {
            if index_watch::spenso_dummy(part).is_some() {
                found.insert(part.to_owned());
            }
            true
        });
        found
    };
    let held = dummies(projected);
    let written = if held.is_empty() {
        HashSet::new()
    } else {
        dummies(monomial)
    };
    let own = held.difference(&written).min().cloned();
    count(|counts| {
        let counts = &mut counts.stored;
        counts.asked += u64::from(stored);
        counts.computed += u64::from(!stored);
        counts.dummy_of_monomial += u64::from(!held.is_empty() && own.is_none());
        counts.computed_with_dummy += u64::from(!stored && own.is_some());
    });
    match own {
        Some(label) if stored => Err(refuse("stored_dummy", &label, monomial).into()),
        _ => Ok(()),
    }
}

/// An index: a slot's representation, dimension and label. The spinor and the colour index of one line share one label,
/// and one label in two spaces is two indices for the algebra (`open_contractions`).
type Label<'a> = (Symbol, AtomView<'a>, AtomView<'a>);

/// How often each index stands at the level of the product that `view` is a factor of, the copies of a power counted
/// `times`. A sum has the labels that stand once in a term of it; those summed within a term are the term's own.
fn product_labels<'a>(view: AtomView<'a>, times: u64, labels: &mut HashMap<Label<'a>, u64>) {
    match view {
        AtomView::Fun(slot) if is_slot(view) => {
            if !is_concrete_slot_label(slot.get(1)) {
                *labels
                    .entry((slot.get_symbol(), slot.get(0), slot.get(1)))
                    .or_default() += times;
            }
        }
        AtomView::Fun(function) => function
            .iter()
            .for_each(|part| product_labels(part, times, labels)),
        AtomView::Mul(product) => product
            .iter()
            .for_each(|part| product_labels(part, times, labels)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let copies = i64::try_from(exponent).map_or(2, i64::unsigned_abs);
            product_labels(base, times.saturating_mul(copies), labels);
            product_labels(exponent, times, labels);
        }
        AtomView::Add(sum) => {
            let mut open = HashSet::new();
            for term in sum.iter() {
                let mut own = HashMap::new();
                product_labels(term, 1, &mut own);
                open.extend(
                    own.into_iter()
                        .filter(|(_, n)| n % 2 == 1)
                        .map(|(label, _)| label),
                );
            }
            for label in open {
                *labels.entry(label).or_default() += times;
            }
        }
        _ => {}
    }
}

/// Every index that stands anywhere in `view`.
fn indices<'a>(view: AtomView<'a>, found: &mut HashSet<Label<'a>>) {
    match view {
        AtomView::Fun(slot) if is_slot(view) => {
            if !is_concrete_slot_label(slot.get(1)) {
                found.insert((slot.get_symbol(), slot.get(0), slot.get(1)));
            }
        }
        AtomView::Fun(function) => function.iter().for_each(|part| indices(part, found)),
        AtomView::Mul(product) => product.iter().for_each(|part| indices(part, found)),
        AtomView::Add(sum) => sum.iter().for_each(|part| indices(part, found)),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            indices(base, found);
            indices(exponent, found);
        }
        AtomView::Num(_) | AtomView::Var(_) => {}
    }
}

/// The open indices of `value` by representation and label, with the spaces each stands in, in any of its terms.
fn open_spaces(value: AtomView<'_>) -> HashMap<(Symbol, Atom), Vec<String>> {
    let mut found: HashMap<_, Vec<String>> = HashMap::new();
    for (representation, dimension, label) in idenso::copies::open_indices(value) {
        let spaces = found.entry((representation, label)).or_default();
        spaces.push(dimension.to_string());
        spaces.sort_unstable();
        spaces.dedup();
    }
    found
}

fn count_ports(place: &'static str, open: u64, kinds: Vec<(String, &Atom)>) {
    count(|counts| {
        let own = counts.ports.entry(place).or_default();
        own.asked += 1;
        own.open += open;
        for (kind, label) in kinds {
            *own.spaces.entry(kind.clone()).or_default() += 1;
            own.first
                .entry(kind)
                .or_insert_with(|| label.to_canonical_string());
        }
    });
}

/// `factors` are multiplied at `place`: how many labels are open in two of them, and how many of these in different
/// spaces, `q(mink(4, x))` beside `p(mink(d, x))`. Only counted: a term of the product then holds one name once in each.
pub(crate) fn ports<'a>(place: &'static str, factors: impl IntoIterator<Item = AtomView<'a>>) {
    let factors: Vec<_> = factors.into_iter().map(open_spaces).collect();
    let (mut open, mut kinds) = (0, Vec::new());
    for (position, one) in factors.iter().enumerate() {
        for other in &factors[position + 1..] {
            for (port, spaces) in one {
                let Some(others) = other.get(port) else {
                    continue;
                };
                open += 1;
                if spaces != others || spaces.len() > 1 {
                    let kind = format!("{} with {}", spaces.join(" and "), others.join(" and "));
                    kinds.push((kind, &port.1));
                }
            }
        }
    }
    count_ports(place, open, kinds);
}

/// The open indices of `value` at `place`, by the spaces they stand in in its terms.
pub(crate) fn port_spaces(place: &'static str, value: AtomView<'_>) {
    let spaces = open_spaces(value);
    let kinds = spaces
        .iter()
        .map(|(port, spaces)| {
            let representation = port.0.get_stripped_name();
            (
                format!("{representation} {}", spaces.join(" and ")),
                &port.1,
            )
        })
        .collect();
    count_ports(place, spaces.len() as u64, kinds);
}

/// `values` of disjoint subgraphs are multiplied: no index of one stands in another, open (a hedge belongs to one of
/// them) or summed (its two sums would have one name).
pub(crate) fn siblings<'a>(values: impl IntoIterator<Item = AtomView<'a>>) -> Result<()> {
    let values: Vec<_> = values.into_iter().collect();
    ports("siblings", values.iter().copied());
    let mut known: HashSet<Label<'a>> = HashSet::new();
    let (mut with_indices, mut clash) = (0u64, None);
    for value in values {
        let mut own = HashSet::new();
        indices(value, &mut own);
        with_indices += u64::from(!own.is_empty());
        if clash.is_none() {
            clash = own.intersection(&known).min().map(|label| (label.2, value));
        }
        known.extend(own);
    }
    count(|counts| {
        counts.siblings.asked += 1;
        counts.siblings.with_indices_in_two += u64::from(with_indices > 1);
        counts.siblings.indices += known.len() as u64;
    });
    match clash {
        Some((label, value)) => Err(refuse("siblings", &label.to_owned(), value).into()),
        None => Ok(()),
    }
}

/// `value`, which `place` multiplies out: no index stands more than twice in a term of the result.
pub(crate) fn multiplied_out(place: &'static str, value: AtomView<'_>) -> Result<()> {
    count(|counts| *counts.multiplied_out.entry(place).or_default() += 1);
    match idenso::copies::crowded_when_expanded(value) {
        Some(slot) => Err(refuse(place, &slot, term_with(value, &slot)).into()),
        None => Ok(()),
    }
}

/// One text at a `place` that would change it without a word if one name stood for two sums: whether a name is `summed`
/// in it, and inside a sum or below a power.
pub(crate) fn silent(place: &'static str, (summed, in_a_bracket): (bool, bool)) {
    count(|counts| {
        let own = counts.silent.entry(place).or_default();
        own.asked += 1;
        own.with_summed += u64::from(summed);
        own.summed_in_a_bracket += u64::from(in_a_bracket);
    });
}

/// The refusal at a place of [`silent`], counted there.
pub(crate) fn silent_refused(place: &'static str) {
    count(|counts| counts.silent.entry(place).or_default().refused += 1);
}

/// [`multiplied_out`] at a place of [`silent`].
pub(crate) fn silent_multiplied_out(place: &'static str, value: AtomView<'_>) -> Result<()> {
    multiplied_out(place, value).inspect_err(|_| silent_refused(place))
}

/// The names that `view`, which stands `copies` times in a product, gives to its indices, and how often each stands there:
/// `x` of a slot `mink(d, x)`, and `x`, `y` of Vakint's `k(1, x)`, `p(1, x)` and `g(x, y)`, which hold them without a
/// slot; the space `mink(d)` of a compact vector is none. A sum has a name as often as the term that has it most often.
fn names_of<'a>(view: AtomView<'a>, copies: u64, names: &mut HashMap<AtomView<'a>, u64>) {
    let vakint = &vakint::symbols::S;
    match view {
        AtomView::Fun(slot) if is_slot(view) => {
            *names.entry(slot.get(1)).or_default() += copies;
        }
        AtomView::Fun(function) => {
            let head = function.get_symbol();
            let momentum = [vakint.k, vakint.p].contains(&head);
            let metric = [vakint.g, vakint.metric].contains(&head);
            for (at, part) in function.iter().enumerate() {
                let bare = !is_slot(part) && !is_compact_slot(part);
                if (metric || momentum && at == 1) && bare {
                    *names.entry(part).or_default() += copies;
                } else {
                    names_of(part, copies, names);
                }
            }
        }
        AtomView::Mul(product) => product
            .iter()
            .for_each(|part| names_of(part, copies, names)),
        AtomView::Add(sum) => {
            let mut most: HashMap<AtomView<'a>, u64> = HashMap::new();
            for term in sum.iter() {
                let mut own = HashMap::new();
                names_of(term, copies, &mut own);
                for (name, times) in own {
                    let known = most.entry(name).or_default();
                    *known = times.max(*known);
                }
            }
            for (name, times) in most {
                *names.entry(name).or_default() += times;
            }
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let times = i64::try_from(exponent).map_or(2, i64::unsigned_abs);
            names_of(base, copies.saturating_mul(times), names);
        }
        _ => {}
    }
}

/// `row`, a term of a table, with the names given to its `slots`, at `place`: no name stands in more than two places of the
/// whole row, the copies of a power counted.
pub(crate) fn whole_row(place: &'static str, slots: &[Atom], row: AtomView<'_>) -> Result<()> {
    let mut names = HashMap::new();
    names_of(row, 1, &mut names);
    for slot in slots {
        *names.entry(slot.as_view()).or_default() += 1;
    }
    names.retain(|name, times| *times > 1 && !is_concrete_slot_label(*name));
    silent(place, (!names.is_empty(), false));
    let crowded = names.into_iter().filter(|(_, times)| *times > 2);
    match crowded.map(|(name, _)| name).min() {
        Some(name) => {
            silent_refused(place);
            Err(refuse(place, &name.to_owned(), row).into())
        }
        None => Ok(()),
    }
}

/// `closed`, a factor of the row `term` of a table, becomes a scalar by itself at `place`: the names summed in it stand
/// in none of the `others` and are given to none of the `slots`. `Q1(x)^2 Q2(x) Q3(x)` would be read as `Q1.Q1 Q2.Q3`, and
/// it is also what `Q1.Q2 Q1.Q3` with one name becomes.
pub(crate) fn closed_apart<'a>(
    place: &'static str,
    closed: AtomView<'_>,
    others: impl IntoIterator<Item = AtomView<'a>>,
    slots: &[Atom],
    term: AtomView<'_>,
) -> Result<()> {
    let mut own = HashMap::new();
    names_of(closed, 1, &mut own);
    silent(place, (!own.is_empty(), false));
    if own.is_empty() {
        return Ok(());
    }
    let mut elsewhere: HashMap<_, _> = slots.iter().map(|slot| (slot.as_view(), 1)).collect();
    for other in others {
        names_of(other, 1, &mut elsewhere);
    }
    match own
        .keys()
        .filter(|name| elsewhere.contains_key(*name))
        .min()
    {
        Some(name) => {
            silent_refused(place);
            Err(refuse(place, &name.to_owned(), term).into())
        }
        None => Ok(()),
    }
}

/// How many labels of `value`, which goes into `place`, stand in two spaces of one term, in the barred and the hatted
/// one, and in the full one and one of these: the rules that pair by the label alone take such two indices for one.
/// The first label of the first kind comes back with its term.
fn in_two_spaces<'a>(place: &'static str, value: AtomView<'a>) -> Option<(Atom, AtomView<'a>)> {
    let found = idenso::copies::in_two_dimensions(value);
    let full = Atom::var(GS.dim);
    let is_full =
        |slot: &Atom| matches!(slot.as_view(), AtomView::Fun(f) if f.get(0) == full.as_view());
    let (with_full, apart): (Vec<_>, Vec<_>) = found
        .into_iter()
        .partition(|(one, other)| is_full(one) || is_full(other));
    count(|counts| {
        let own = counts.two_spaces.entry(place).or_default();
        own.asked += 1;
        own.barred_and_hatted += apart.len() as u64;
        own.full_and_part += with_full.len() as u64;
        for (kind, pairs) in [("barred and hatted", &apart), ("full and part", &with_full)] {
            if let Some((one, other)) = pairs.first() {
                own.first.entry(kind).or_insert_with(|| {
                    let term = excerpt(term_with(value, one));
                    let (one, other) = (one.to_canonical_string(), other.to_canonical_string());
                    format!("{one} | {other} | {term}")
                });
            }
        }
    });
    let (label, _) = apart.into_iter().next()?;
    let term = term_with(value, &label);
    Some((label, term))
}

/// Counts the labels of `value` in two spaces, at the entrance of a step that reads the spaces.
pub(crate) fn count_two_spaces(place: &'static str, value: AtomView<'_>) {
    in_two_spaces(place, value);
}

/// `value`, whose slots `place` pairs by their labels: no label stands in the barred and in the hatted space of a term.
pub(crate) fn two_spaces(place: &'static str, value: AtomView<'_>) -> Result<()> {
    match in_two_spaces(place, value) {
        Some((slot, term)) => Err(refuse(place, &slot, term).into()),
        None => Ok(()),
    }
}

/// `value`, which `place` multiplies out or reads slot by slot: no name is open in `d` and in 4 or `dh` in one term, or in
/// one copy of the base of a power. The square of `p(mink(d, x)) q(mink(4, x)) + ..` would close such a name in each space,
/// and nothing says that two sums are meant. A pair in each of two spaces is right, and so is an open index in `d` beside a
/// pair in another space.
pub(crate) fn open_in_two_spaces(place: &'static str, value: AtomView<'_>) -> Result<()> {
    let full = Atom::var(GS.dim);
    match idenso::copies::open_in_two_dimensions(value, full.as_view()) {
        Some((slot, _)) => Err(refuse(place, &slot, term_with(value, &slot)).into()),
        None => Ok(()),
    }
}

/// `value`, in which `place` joins embeddings over their second slots: none of them has a second slot, or a compact vector
/// there, in the subspace opposite to its head, `PiHat(a, x) p(x)` with `x` in four dimensions. Such a tensor is zero, and
/// no writer means it. A second slot in `d` is right: the split of a full metric writes it.
pub(crate) fn opposite_embedding(
    place: &'static str,
    spaces: &BmhvSpaces,
    value: AtomView<'_>,
) -> Result<()> {
    match spaces.opposite_embedding(value) {
        Some(embedding) => Err(refuse(place, &embedding, term_with(value, &embedding)).into()),
        None => Ok(()),
    }
}

/// `value`, whose blocks [`written_blocks`](crate::uv::blocks::written_blocks) joins: [`opposite_embedding`],
/// [`two_spaces`] and [`open_in_two_spaces`].
pub(crate) fn before_the_blocks(spaces: &BmhvSpaces, value: AtomView<'_>) -> Result<()> {
    opposite_embedding("opposite embedding, written_blocks", spaces, value)?;
    two_spaces("written_blocks", value)?;
    open_in_two_spaces("open in two spaces, written_blocks", value)
}

/// `value.expand()` behind [`multiplied_out`].
pub(crate) fn expand(place: &'static str, value: AtomView<'_>) -> Result<Atom> {
    multiplied_out(place, value)?;
    Ok(value.expand())
}

/// `value`, which `place` expands in a series: [`multiplied_out`], and no index stands in a denominator.
pub(crate) fn series(place: &'static str, value: AtomView<'_>) -> Result<()> {
    multiplied_out(place, value)?;
    no_index_below(place, value)
}

/// `value`, in which no index stands in a denominator. The canonical form numbers the indices of every denominator, and
/// those of the text around it, from the same beginning; a contraction can write the power on each factor of the base,
/// `(p(x) q(x))^-1` as `p(x)^-1 q(x)^-1`.
pub(crate) fn no_index_below(place: &'static str, value: AtomView<'_>) -> Result<()> {
    match idenso::copies::in_a_denominator(value) {
        Some(slot) => Err(refuse(place, &slot, term_with(value, &slot)).into()),
        None => Ok(()),
    }
}

/// One factor of a [`SplitProduct`]: the indices that stand at the level of the product, and those that are summed
/// within the terms of a sum in it.
struct Factor<'a> {
    view: AtomView<'a>,
    labels: HashMap<Label<'a>, u64>,
    inside: HashSet<Label<'a>>,
}

impl<'a> Factor<'a> {
    fn holds(&self, label: &Label<'a>) -> bool {
        self.labels.contains_key(label) || self.inside.contains(label)
    }
}

/// Guard 2: the factors of one product, each as the Taylor step uses it.
#[derive(Default)]
pub(crate) struct SplitProduct<'a> {
    aside: Vec<Factor<'a>>,
    open: Vec<Factor<'a>>,
    /// A power of a sum with an index summed in it that was set aside: its slot, how often it stands, the factor.
    opened: Option<(Atom, u64, Atom)>,
}

impl<'a> SplitProduct<'a> {
    /// `factor` holds a slot; it is contracted with the open factors, or set aside.
    pub(crate) fn factor(&mut self, factor: AtomView<'a>, open: bool) {
        let (mut labels, mut inside) = (HashMap::new(), HashSet::new());
        product_labels(factor, 1, &mut labels);
        indices(factor, &mut inside);
        inside.retain(|label| !labels.contains_key(label));
        if !labels.is_empty() || !inside.is_empty() {
            if open {
                &mut self.open
            } else {
                &mut self.aside
            }
            .push(Factor {
                view: factor,
                labels,
                inside,
            });
        }
        if !open {
            // set aside as a whole, and expanded with the series: `(p(x) q(x) + ..)^2` too
            self.opened = self
                .opened
                .take()
                .or_else(|| index_watch::repeated(factor, index_watch::Reading::Given(&|_| true)));
        }
    }

    /// No index stands in a factor set aside and in another factor, open or set aside too, and none more than twice in
    /// a term of one that is set aside, expanded (`p(x)^4`, `(p(x) q(x) + ..)^2`).
    ///
    /// An index that is summed within the terms of a sum, `(p(x)^2 + q(x)^2) r(x) s(x)`, has a meaning of its own there,
    /// and the step does not multiply the sum out: its value is right as long as nobody does. The name stands twice
    /// nevertheless, so the graph is refused ([`pending`]) and the step goes on.
    pub(crate) fn check(&self) -> Result<()> {
        let elsewhere = |label: &&Label<'_>| {
            let same =
                |other: &Label<'_>| (other.0, other.2) == (label.0, label.2) && other.1 != label.1;
            self.open.iter().any(|other| other.labels.keys().any(same))
        };
        // of each pair of factors that are not both open: the indices of both, one of them inside
        let mut inside = Vec::new();
        for (position, aside) in self.aside.iter().enumerate() {
            for other in self.aside[position + 1..].iter().chain(&self.open) {
                let of_aside = aside.inside.iter().filter(|label| other.holds(label));
                let of_other = other
                    .inside
                    .iter()
                    .filter(|label| aside.labels.contains_key(*label));
                inside.extend(of_aside.chain(of_other).map(|label| (*label, aside, other)));
            }
        }
        count(|counts| {
            let split = &mut counts.split;
            split.asked += 1;
            let shown = |factors: &[Factor<'_>]| factors.iter().any(|f| !f.labels.is_empty());
            split.with_labels_aside += u64::from(shown(&self.aside));
            split.compared += u64::from(shown(&self.aside) && shown(&self.open));
            for Factor {
                view,
                labels,
                inside,
            } in &self.aside
            {
                split.labels_aside += labels.len() as u64;
                split.in_two_spaces += labels.keys().filter(elsewhere).count() as u64;
                if matches!(view, AtomView::Pow(_)) {
                    split.labels_aside_in_powers += labels.len() as u64;
                }
                split.closed_sums_aside += u64::from(!inside.is_empty());
                split.labels_inside += inside.len() as u64;
            }
            let any_inside = self
                .aside
                .iter()
                .chain(&self.open)
                .any(|f| !f.inside.is_empty());
            let factors = self.aside.len() + self.open.len();
            split.compared_inside += u64::from(any_inside && !self.aside.is_empty() && factors > 1);
            split.inside_and_elsewhere += inside
                .iter()
                .map(|(label, ..)| *label)
                .collect::<HashSet<_>>()
                .len() as u64;
        });
        if let Some((slot, _, factor)) = &self.opened {
            return Err(refuse("split_product", slot, factor.as_view()).into());
        }
        for (position, aside) in self.aside.iter().enumerate() {
            for other in self.aside[position + 1..].iter().chain(&self.open) {
                let both = aside.labels.keys();
                let both = both.filter(|label| other.labels.contains_key(*label));
                if let Some(label) = both.min() {
                    let product = aside.view.to_owned() * other.view;
                    return Err(
                        refuse("split_product", &label.2.to_owned(), product.as_view()).into(),
                    );
                }
            }
        }
        if let Some((label, aside, other)) = inside.into_iter().min_by_key(|(label, ..)| *label) {
            let product = aside.view.to_owned() * other.view;
            refuse(
                "split_product_inside",
                &label.2.to_owned(),
                product.as_view(),
            );
        }
        Ok(())
    }
}

/// The counts so far of the evaluation on this thread.
#[cfg(test)]
pub(crate) fn counts() -> Counts {
    STATE.with_borrow(|state| state.counts.clone())
}
