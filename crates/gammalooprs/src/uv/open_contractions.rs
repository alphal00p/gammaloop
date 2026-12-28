//! Lorentz indices that the algebra of the direct method leaves contracted in a value whose poles are about to be cut.
//!
//! Cutting `[1/eps]` commutes with the later contraction of a structure only if the structure hides no factor of
//! `d = 4 - 2 eps` or `dh = -2 eps`. The rule for one tensor monomial:
//!
//! - its WORDS are its open spinor lines and traces;
//! - a PATH is a maximal chain of two-slot objects (metrics, `PiBar`, `PiHat`) joined by repeated Lorentz indices; it is
//!   barred when one of its steps or slots is four-dimensional, and it ends at a gamma matrix, a vector, a slot of the
//!   Levi-Civita tensor or a free index;
//! - an EDGE is a path that is not barred and joins two gamma matrices.
//!
//! A dimension is hidden only by a closed path without a barred step and by an edge that closes a cycle of words (two
//! gammas of one word, two edges between the same two words, longer cycles). Everything else is harmless: a barred sum
//! is a number (4, or 0 with a hatted step), an open path sums over nothing, and the Clifford algebra pairs two slots of
//! ONE word, so it replaces two edges that end at a word by one edge between their other ends: words joined without a
//! cycle stay so, and a free sum over a dimension needs a cycle.
//!
//! The rule is sufficient for "harmless" and not necessary: the product of the antisymmetric parts of
//! `gammahat^a gammahat^b (x) gammahat_a gammahat_b` hides nothing and is still refused here.
//!
//! Two slots are the same index when label AND dimension agree, as for the algebra itself
//! (`has_repeated_lorentz_indices`): the engine's own dummies use one label in two spaces for two indices. A label that
//! stands exactly once in each of two spaces is no index of that kind and is refused.
//!
//! The Levi-Civita tensor is four-dimensional. Idenso's tensor has barred slots only; the written one
//! ([`blocks::levi_civita_symbol`]) also has full slots, each read as its barred part
//! ([`blocks::written_blocks`]). A path ends there and is barred.
//!
//! What the rule does not know (another representation or dimension, an unknown head with an index) is refused. So is a
//! word over the Lorentz space, `chain(mink(d, a), mink(d, b), ..)` or `trace(mink(d), ..)`: its sums have no index that
//! could be read here, and `trace(mink(d), PiHat(in, out), PiHat(out, in))` is `dh`.
//!
//! A written key holds no closed sum of two-slot objects at all, barred or not, in either BMHV scheme
//! ([`refuse_closed_sums`]): it is a number that nobody has written as one.

use std::{collections::HashMap, sync::LazyLock};

use eyre::Result;
use idenso::{
    dirac::{AGS, BMHV},
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
    tensor::AlgebraSettings,
};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    shadowing::{SYM, trace_parts},
    structure::representation::{LibraryRep, Lorentz, Minkowski},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol, representation::FunView},
    function,
    id::Replacement,
};

use super::{
    LorentzError,
    approx::{integrated::simplify, open_slots::is_concrete_slot_label},
    blocks,
    index_guards::{Site, fresh_names, pending},
    lorentz::{holds_tensor, tensor_monomials},
};
use crate::utils::GS;

/// What the repeated indices of one tensor monomial are.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Verdict {
    /// They hide no dimension.
    Harmless,
    /// They hide a dimension, or the monomial is outside what the rule reads: why.
    Open(String),
}

/// The surviving contractions of one forest evaluation, by tensor monomials.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpenContractions {
    /// Monomials with a repeated index that hides no dimension, kept as they are.
    pub harmless: u64,
    /// Monomials with a hidden dimension, contracted before the poles were cut.
    pub finished: u64,
}

impl OpenContractions {
    /// Whether no repeated index survived the algebra.
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }
}

thread_local! {
    static COUNTS: std::cell::Cell<OpenContractions> = const { std::cell::Cell::new(OpenContractions { harmless: 0, finished: 0 }) };
}

/// The counts of one forest evaluation, from [`Counting::start`] to [`Counting::finish`] on one thread. An evaluation
/// inside another one counts for itself; the outer counts go on after it, also when it returned early.
pub(crate) struct Counting {
    outer: OpenContractions,
}

impl Counting {
    pub(crate) fn start() -> Self {
        Self {
            outer: COUNTS.take(),
        }
    }

    pub(crate) fn finish(self) -> OpenContractions {
        COUNTS.get()
    }
}

impl Drop for Counting {
    fn drop(&mut self) {
        COUNTS.set(self.outer);
    }
}

/// The heads that the rule reads or refuses by name and that no symbol table holds.
struct Heads {
    /// Of the slots `head(dimension, label)`.
    minkowski: Symbol,
    bispinor: Symbol,
    lorentz: Symbol,
    /// Of the written blocks ([`blocks`]): `pbar`, `phat`, `qbar`, `qhat`, vectors with one slot.
    vectors: [Symbol; 4],
    gbar: Symbol,
    ghat: Symbol,
    levi_civita: Symbol,
}

static HEADS: LazyLock<Heads> = LazyLock::new(|| Heads {
    minkowski: LibraryRep::from(Minkowski {}).symbol(),
    bispinor: LibraryRep::from(Bispinor {}).symbol(),
    lorentz: LibraryRep::from(Lorentz {}).symbol(),
    vectors: [
        blocks::pbar_symbol(),
        blocks::phat_symbol(),
        blocks::qbar_symbol(),
        blocks::qhat_symbol(),
    ],
    gbar: blocks::gbar_symbol(),
    ghat: blocks::ghat_symbol(),
    levi_civita: blocks::levi_civita_symbol(),
});

/// Whether `function` is a word over the Lorentz space whose sums can hide a dimension: `chain(mink(d, a), mink(d, b), ..)`
/// with slots or vectors at its ends, or `trace(mink(d), ..)`. A Dirac word has bispinors there, and a word over the
/// barred space without embeddings hides nothing.
fn is_lorentz_word(function: FunView<'_>) -> bool {
    let ends = if function.get_symbol() == SPENSO_TAG.chain {
        2
    } else if function.get_symbol() == SPENSO_TAG.trace {
        1
    } else {
        return false;
    };
    let mut lorentz = false;
    let mut hides = false;
    let mut slot = |view: AtomView<'_>| {
        if let AtomView::Fun(slot) = view
            && [HEADS.minkowski, HEADS.lorentz].contains(&slot.get_symbol())
        {
            lorentz = true;
            hides |= slot.iter().next() != Some(Atom::num(4).as_view());
        }
    };
    for end in function.iter().take(ends) {
        slot(end);
        if let AtomView::Fun(vector) = end {
            vector.iter().for_each(&mut slot);
        }
    }
    // the letters are read last: a Dirac word is decided by its ends
    lorentz
        && (hides
            || [BMHV.bar, BMHV.hat]
                .iter()
                .any(|head| function.as_view().contains_symbol(*head)))
}

/// The first [word over the Lorentz space](is_lorentz_word) in `view`.
fn lorentz_word(view: AtomView<'_>) -> Option<Atom> {
    let mut found = None;
    view.visitor(&mut |part| {
        if found.is_none()
            && let AtomView::Fun(function) = part
            && is_lorentz_word(function)
        {
            found = Some(part.to_owned());
        }
        found.is_none()
    });
    found
}

/// Whether one label stands in two Lorentz slots of one term, in whatever spaces: the quick test in front of the rule.
/// It sees all that `has_repeated_lorentz_indices` sees and also a label used once in each of two spaces, and a word over
/// the Lorentz space, whose summed indices have no label. The terms of a sum are alternatives; an index inside a power
/// counts as repeated.
fn repeats_a_label(value: AtomView<'_>) -> bool {
    fn read<'a>(view: AtomView<'a>, labels: &mut Vec<AtomView<'a>>) -> bool {
        match view {
            AtomView::Fun(slot)
                if slot.get_nargs() == 2
                    && [HEADS.minkowski, HEADS.lorentz].contains(&slot.get_symbol()) =>
            {
                let label = slot.get(1);
                if is_concrete_slot_label(label) {
                    return false;
                }
                let known = labels.contains(&label);
                labels.push(label);
                known
            }
            AtomView::Fun(function) => {
                is_lorentz_word(function) || function.iter().any(|argument| read(argument, labels))
            }
            AtomView::Mul(product) => product.iter().any(|factor| read(factor, labels)),
            AtomView::Add(sum) => {
                let outside = labels.len();
                let mut alternatives: Vec<AtomView<'a>> = Vec::new();
                for term in sum.iter() {
                    if read(term, labels) {
                        return true;
                    }
                    for label in labels.drain(outside..) {
                        if !alternatives.contains(&label) {
                            alternatives.push(label);
                        }
                    }
                }
                labels.append(&mut alternatives);
                false
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let outside = labels.len();
                read(base, labels)
                    || read(exponent, labels)
                    || (labels.len() > outside && !matches!(i64::try_from(exponent), Ok(-1..=1)))
            }
            _ => false,
        }
    }
    read(value, &mut Vec::new())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Space {
    Bar,
    Hat,
    Full,
}

/// A disjoint-set forest.
struct Sets(Vec<usize>);

impl Sets {
    fn new(n: usize) -> Self {
        Self((0..n).collect())
    }

    fn root(&mut self, mut i: usize) -> usize {
        while self.0[i] != i {
            self.0[i] = self.0[self.0[i]];
            i = self.0[i];
        }
        i
    }

    /// Joins two sets; `false` when they were one already.
    fn join(&mut self, a: usize, b: usize) -> bool {
        let (a, b) = (self.root(a), self.root(b));
        self.0[a] = b;
        a != b
    }
}

/// One use of an index.
enum End {
    /// A gamma matrix: the number of its spinor object.
    Gamma(usize),
    /// One slot of a two-slot object.
    Step,
    /// A vector or a slot of the Levi-Civita tensor, which is barred.
    Stop { barred: bool },
}

struct Index {
    space: Space,
    ends: Vec<End>,
}

/// One tensor monomial as indices, two-slot objects and spinor objects.
struct Monomial {
    hat: Symbol,
    names: HashMap<(Space, Atom), usize>,
    indices: Vec<Index>,
    /// The two-slot objects: their indices and whether the object itself is barred.
    steps: Vec<(usize, usize, bool)>,
    /// The spinor labels and the spinor objects that carry them.
    spinors: Vec<(Atom, usize)>,
    objects: usize,
}

/// Why a monomial cannot be read.
type Unread = String;

impl Monomial {
    fn read(monomial: AtomView<'_>, hat: Symbol) -> Result<Self, Unread> {
        let mut read = Self {
            hat,
            names: HashMap::new(),
            indices: Vec::new(),
            steps: Vec::new(),
            spinors: Vec::new(),
            objects: 0,
        };
        match monomial {
            AtomView::Mul(product) => product.iter().try_for_each(|factor| read.factor(factor))?,
            factor => read.factor(factor)?,
        }
        Ok(read)
    }

    /// The dimension and the label of a Minkowski slot; `None` for any other view and for a component.
    fn slot<'a>(&self, view: AtomView<'a>) -> Result<Option<(Space, AtomView<'a>)>, Unread> {
        let AtomView::Fun(slot) = view else {
            return Ok(None);
        };
        if ![HEADS.minkowski, HEADS.lorentz].contains(&slot.get_symbol())
            || slot.get_nargs() != 2
            || is_concrete_slot_label(slot.get(1))
        {
            return Ok(None);
        }
        if slot.get_symbol() == HEADS.lorentz {
            return Err(format!("a slot of another representation: {view}"));
        }
        let space = match slot.get(0) {
            AtomView::Var(v) if v.get_symbol() == GS.dim => Space::Full,
            AtomView::Var(v) if v.get_symbol() == self.hat => Space::Hat,
            four if four == Atom::num(4).as_view() => Space::Bar,
            other => return Err(format!("a slot of dimension {other}")),
        };
        Ok(Some((space, slot.get(1))))
    }

    /// Whether `view` holds a slot with a label or a component, Lorentz or spinor.
    fn holds_slot(view: AtomView<'_>) -> bool {
        let mut found = false;
        view.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_nargs() == 2
                && [HEADS.minkowski, HEADS.bispinor, HEADS.lorentz].contains(&f.get_symbol())
            {
                found = true;
            }
            !found
        });
        found
    }

    fn index(&mut self, space: Space, label: AtomView<'_>, end: End) -> usize {
        let next = self.indices.len();
        let at = *self.names.entry((space, label.to_owned())).or_insert(next);
        if at == next {
            self.indices.push(Index {
                space,
                ends: Vec::new(),
            });
        }
        self.indices[at].ends.push(end);
        at
    }

    fn factor(&mut self, factor: AtomView<'_>) -> Result<(), Unread> {
        if let Some(word) = lorentz_word(factor) {
            return Err(format!("a word over the Lorentz space: {word}"));
        }
        if !Self::holds_slot(factor) {
            return Ok(());
        }
        match factor {
            AtomView::Fun(function) => self.function(function),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                match (base, i64::try_from(exponent)) {
                    (AtomView::Fun(function), Ok(n @ 1..=8)) => {
                        (0..n).try_for_each(|_| self.function(function))
                    }
                    _ => Err(format!("a power with an index: {factor}")),
                }
            }
            _ => Err(format!("a factor with an index: {factor}")),
        }
    }

    fn function(&mut self, function: FunView<'_>) -> Result<(), Unread> {
        let head = function.get_symbol();
        if head == SPENSO_TAG.chain {
            let object = self.object();
            return function
                .iter()
                .try_for_each(|argument| self.matrix(argument, object));
        }
        if head == SPENSO_TAG.trace {
            let Some((space, factors)) = trace_parts(function) else {
                return Err(format!("a trace without a space: {}", function.as_view()));
            };
            if !matches!(space, AtomView::Fun(f) if f.get_symbol() == HEADS.bispinor
                && f.get_nargs() == 1 && f.get(0) == Atom::num(4).as_view())
            {
                return Err(format!("a trace over {space}"));
            }
            let object = self.object();
            // `cyclic(..)` is open here; a symmetrised trace is the average over orders of one and the same word
            return match factors[..] {
                [AtomView::Fun(sum)] if sum.get_symbol() == *SYM => sum
                    .iter()
                    .try_for_each(|argument| self.matrix(argument, object)),
                _ => factors
                    .iter()
                    .try_for_each(|argument| self.matrix(*argument, object)),
            };
        }
        if head == AGS.gamma {
            let object = self.object();
            return self.matrix(function.as_view(), object);
        }
        // the Lorentz and spinor slots, all of them direct arguments
        let mut lorentz = Vec::new();
        let mut spinors = Vec::new();
        for argument in function.iter() {
            if let Some(slot) = self.slot(argument)? {
                lorentz.push(slot);
            } else if Self::is_spinor(argument)? {
                spinors.push(argument);
            } else if Self::holds_slot(argument) && !Self::is_component(argument) {
                return Err(format!(
                    "an index inside an argument: {}",
                    function.as_view()
                ));
            }
        }
        if !spinors.is_empty() {
            if !lorentz.is_empty() {
                return Err(format!("spinor and Lorentz slots in {}", head.get_name()));
            }
            let object = self.object();
            self.spinors
                .extend(spinors.into_iter().map(|slot| (slot.to_owned(), object)));
            return Ok(());
        }
        let barred = head == BMHV.bar || head == HEADS.gbar;
        let step = function.get_nargs() == 2
            && (barred || [ETS.metric, BMHV.hat, HEADS.ghat].contains(&head));
        let vector = head.has_tag(&SPENSO_TAG.rank1) || HEADS.vectors.contains(&head);
        let written = head == HEADS.levi_civita;
        match lorentz[..] {
            [] => {}
            _ if written || head == *EPSILON_SYMBOL => {
                for &(space, label) in &lorentz {
                    if space != Space::Bar && !(written && space == Space::Full) {
                        return Err(format!(
                            "a Levi-Civita slot outside four dimensions: {}",
                            function.as_view()
                        ));
                    }
                    self.index(space, label, End::Stop { barred: true });
                }
            }
            [(space, label)] if vector => {
                self.index(space, label, End::Stop { barred: false });
            }
            // the other argument is a vector without an index or a component
            [(space, label)] if step => {
                self.index(space, label, End::Stop { barred });
            }
            [(s, a), (t, b)] if step => {
                let (a, b) = (self.index(s, a, End::Step), self.index(t, b, End::Step));
                self.steps.push((a, b, barred));
            }
            _ => {
                return Err(format!(
                    "{} with {} Lorentz slots",
                    head.get_name(),
                    lorentz.len()
                ));
            }
        }
        Ok(())
    }

    fn object(&mut self) -> usize {
        self.objects += 1;
        self.objects - 1
    }

    /// Whether `view` is a spinor slot; one that is not of dimension 4 is refused.
    fn is_spinor(view: AtomView<'_>) -> Result<bool, Unread> {
        match view {
            AtomView::Fun(f) if f.get_symbol() == HEADS.bispinor && f.get_nargs() == 2 => {
                if f.get(0) == Atom::num(4).as_view() {
                    Ok(true)
                } else {
                    Err(format!("a spinor slot outside four dimensions: {view}"))
                }
            }
            _ => Ok(false),
        }
    }

    fn is_component(view: AtomView<'_>) -> bool {
        matches!(view, AtomView::Fun(f) if f.get_symbol() == HEADS.minkowski && f.get_nargs() == 2
            && is_concrete_slot_label(f.get(1)))
    }

    /// The part `view` of the spinor object `object`: a spinor slot, a gamma matrix, or a matrix without an index.
    fn matrix(&mut self, view: AtomView<'_>, object: usize) -> Result<(), Unread> {
        if Self::is_spinor(view)? {
            self.spinors.push((view.to_owned(), object));
            return Ok(());
        }
        if !Self::holds_slot(view) {
            return Ok(());
        }
        let AtomView::Fun(function) = view else {
            return Err(format!(
                "a sum or product with an index inside a Dirac word: {view}"
            ));
        };
        for argument in function.iter() {
            if let Some((space, label)) = self.slot(argument)? {
                if function.get_symbol() != AGS.gamma {
                    return Err(format!("an index inside a Dirac word: {view}"));
                }
                self.index(space, label, End::Gamma(object));
            } else if Self::is_spinor(argument)? {
                self.spinors.push((argument.to_owned(), object));
            } else if Self::holds_slot(argument) && !Self::is_component(argument) {
                return Err(format!("an index inside an argument: {view}"));
            }
        }
        Ok(())
    }

    /// An index that is no contraction: used more than twice, or a label once in each of two spaces, which the algebra
    /// does not contract.
    fn no_contraction(&self) -> Option<String> {
        for ((space, label), at) in &self.names {
            let uses = self.indices[*at].ends.len();
            if uses > 2 {
                return Some(format!("the index {label} is used {uses} times"));
            }
            if uses == 1
                && [Space::Bar, Space::Hat, Space::Full].iter().any(|other| {
                    other != space
                        && self
                            .names
                            .get(&(*other, label.clone()))
                            .is_some_and(|at| self.indices[*at].ends.len() == 1)
                })
            {
                return Some(format!(
                    "the index {label} stands once in each of two spaces"
                ));
            }
        }
        None
    }

    /// Whether two-slot objects alone close a sum, in whatever space: `PiBar(a, b)^2`, `gbar(a, b) gbar(a, b)`.
    fn closes_a_sum(&self) -> bool {
        let mut paths = Sets::new(self.indices.len());
        for (a, b, _) in &self.steps {
            paths.join(*a, *b);
        }
        let mut closed = vec![true; self.indices.len()];
        for (i, index) in self.indices.iter().enumerate() {
            closed[paths.root(i)] &=
                index.ends.len() == 2 && index.ends.iter().all(|end| matches!(end, End::Step));
        }
        (0..self.indices.len()).any(|i| paths.root(i) == i && closed[i])
    }

    fn verdict(self) -> Verdict {
        if let Some(why) = self.no_contraction() {
            return Verdict::Open(why);
        }
        let mut words = Sets::new(self.objects);
        let mut first: HashMap<&Atom, usize> = HashMap::new();
        for (label, object) in &self.spinors {
            let known = *first.entry(label).or_insert(*object);
            words.join(known, *object);
        }
        let mut paths = Sets::new(self.indices.len());
        for (a, b, _) in &self.steps {
            paths.join(*a, *b);
        }
        // per path: barred, closed, the gammas at its ends
        let mut found: Vec<(bool, bool, Vec<usize>)> =
            vec![(false, true, Vec::new()); self.indices.len()];
        for (i, index) in self.indices.iter().enumerate() {
            let path = &mut found[paths.root(i)];
            path.0 |= index.space == Space::Bar;
            path.1 &= index.ends.len() == 2;
            for end in &index.ends {
                match end {
                    End::Gamma(object) => path.2.push(*object),
                    End::Stop { barred } => {
                        path.0 |= *barred;
                        path.1 = false;
                    }
                    End::Step => {}
                }
            }
        }
        for (a, _, barred) in &self.steps {
            found[paths.root(*a)].0 |= barred;
        }
        let mut cycles = Sets::new(self.objects);
        for i in 0..self.indices.len() {
            if paths.root(i) != i || found[i].0 {
                continue;
            }
            match found[i].2[..] {
                [] if found[i].1 => return Verdict::Open("a closed sum over d or dh".to_owned()),
                [a, b] => {
                    let (a, b) = (words.root(a), words.root(b));
                    if a == b {
                        return Verdict::Open(
                            "two gamma matrices of one Dirac word are contracted".to_owned(),
                        );
                    }
                    if !cycles.join(a, b) {
                        return Verdict::Open(
                            "contractions between Dirac words close a cycle".to_owned(),
                        );
                    }
                }
                _ => {}
            }
        }
        Verdict::Harmless
    }
}

/// The verdict on one tensor monomial.
pub(crate) fn verdict(monomial: AtomView<'_>, hat: Symbol) -> Verdict {
    match Monomial::read(monomial, hat) {
        Ok(read) => read.verdict(),
        Err(why) => Verdict::Open(why),
    }
}

fn monomials(value: &Atom) -> Vec<(Atom, Atom)> {
    let mut out = Vec::new();
    tensor_monomials(value.as_view(), &mut out);
    out
}

fn refusal(site: &'static str, reason: String, monomial: &Atom) -> eyre::Report {
    eyre::Report::new(LorentzError::OpenContraction {
        site,
        reason,
        term: monomial.to_canonical_string().chars().take(400).collect(),
    })
}

/// `value`, one reduced structure of an integrated node, with no contraction left that hides a dimension: returned as it
/// is when none does (the usual case, no byte changes); otherwise those monomials are contracted alone and exactly
/// (closed metric squares by hand, then the same algebra on the expanded monomial) and read again. What still hides a
/// dimension is refused ([`LorentzError::OpenContraction`]).
#[track_caller]
pub(crate) fn settle(value: Atom, hat: Symbol, algebra: &AlgebraSettings) -> Result<Atom> {
    let _frame = idenso::index_watch::word_powers::frame("settle");
    if !repeats_a_label(value.as_view()) {
        return Ok(value);
    }
    let mut counts = COUNTS.get();
    let mut parts = monomials(&value);
    let mut changed = false;
    for (_, monomial) in &mut parts {
        if !repeats_a_label(monomial.as_view()) {
            continue;
        }
        match verdict(monomial.as_view(), hat) {
            Verdict::Harmless => counts.harmless += 1,
            Verdict::Open(reason) => {
                *monomial = finish(monomial, &reason, hat, algebra)?;
                counts.finished += 1;
                changed = true;
            }
        }
    }
    COUNTS.set(counts);
    if !changed {
        return Ok(value);
    }
    Ok(Atom::add_many(
        parts
            .into_iter()
            .map(|(coefficient, monomial)| coefficient * monomial)
            .collect::<Vec<_>>(),
    ))
}

/// Where [`settle`] refuses.
const BEFORE_CUT: &str = "integrated node before its poles are cut";

/// The factors `g(a, b)^2` of `monomial` whose two indices, counted by space and label, stand in no other factor,
/// contracted: `(n, rest)` with `monomial = n * rest` and `n` the product of the dimensions of their spaces.
fn closed_squares(monomial: &Atom) -> (Atom, Atom) {
    let factors: Vec<AtomView<'_>> = match monomial.as_view() {
        AtomView::Mul(product) => product.iter().collect(),
        factor => vec![factor],
    };
    let holds = |factor: AtomView<'_>, slot: AtomView<'_>| {
        let mut found = false;
        factor.visitor(&mut |part| {
            found |= part == slot;
            !found
        });
        found
    };
    // a Minkowski slot with a label: its dimension
    let dimension = |slot: AtomView<'_>| match slot {
        AtomView::Fun(f)
            if f.get_symbol() == HEADS.minkowski
                && f.get_nargs() == 2
                && !is_concrete_slot_label(f.get(1)) =>
        {
            Some(f.get(0).to_owned())
        }
        _ => None,
    };
    let (mut scalar, mut rest) = (Vec::new(), Vec::new());
    for (i, factor) in factors.iter().enumerate() {
        if let AtomView::Pow(power) = factor
            && let (AtomView::Fun(metric), exponent) = power.get_base_exp()
            && exponent == Atom::num(2).as_view()
            && metric.get_symbol() == ETS.metric
            && metric.get_nargs() == 2
            && let (a, b) = (metric.get(0), metric.get(1))
            && a != b
            && let (Some(n), Some(m)) = (dimension(a), dimension(b))
            && n == m
            && !factors
                .iter()
                .enumerate()
                .any(|(j, other)| j != i && (holds(*other, a) || holds(*other, b)))
        {
            scalar.push(n);
        } else {
            rest.push(factor.to_owned());
        }
    }
    (Atom::mul_many(scalar), Atom::mul_many(rest))
}

/// `term` as the algebra may get it, or why it may not: a term that the rule cannot read or with an index that is no
/// contraction stays out of it. Spenso takes two slots of one label as equal when a dimension is a symbol, and stops the
/// program when their spaces differ; so a summed index whose label also stands in another space gets a fresh label.
pub(super) fn readable(term: Atom, hat: Symbol) -> Result<Atom, Unread> {
    let read = Monomial::read(term.as_view(), hat)?;
    if let Some(why) = read.no_contraction() {
        return Err(why);
    }
    let spaces = [
        (Space::Bar, Atom::num(4)),
        (Space::Hat, Atom::var(hat)),
        (Space::Full, Atom::var(GS.dim)),
    ];
    let mut renamed = Vec::new();
    for (space, dimension) in &spaces {
        for ((of, label), at) in &read.names {
            if of == space
                && read.indices[*at].ends.len() == 2
                && spaces.iter().any(|(other, _)| {
                    other != space && read.names.contains_key(&(*other, label.clone()))
                })
            {
                renamed.push((dimension, label));
            }
        }
    }
    if renamed.is_empty() {
        return Ok(term);
    }
    renamed.sort_by_cached_key(|(dimension, label)| {
        (label.to_canonical_string(), dimension.to_canonical_string())
    });
    let slot = |dimension: &Atom, label: Atom| function!(HEADS.minkowski, dimension, label);
    let fresh = fresh_names(Site::TwoSpaces, renamed.len(), [term.as_view()])
        .map_err(|error| error.to_string())?;
    let replacements: Vec<Replacement> = renamed
        .into_iter()
        .zip(fresh)
        .map(|((dimension, label), fresh)| {
            Replacement::new(
                slot(dimension, label.clone()).to_pattern(),
                slot(dimension, fresh).to_pattern(),
            )
        })
        .collect();
    Ok(term.replace_multiple(&replacements))
}

/// One monomial that hides a dimension (`reason`), contracted; its terms read again. What the algebra may not get
/// ([`readable`]) and an error of the algebra are refusals too.
fn finish(monomial: &Atom, reason: &str, hat: Symbol, algebra: &AlgebraSettings) -> Result<Atom> {
    let mut terms = Vec::new();
    for (coefficient, part) in monomials(&monomial.expand()) {
        let (scalar, rest) = closed_squares(&part);
        let closed = if holds_tensor(rest.as_view()) {
            let rest = readable(rest, hat);
            // a name given twice is refused as such
            pending()?;
            let rest = rest.map_err(|why| refusal(BEFORE_CUT, why, monomial))?;
            simplify(&rest, algebra)
                .map_err(|error| {
                    let reason = format!("{reason}; the algebra failed on it: {error:#}");
                    refusal(BEFORE_CUT, reason, monomial)
                })?
                .expand()
        } else {
            rest
        };
        terms.push(coefficient * scalar * closed);
    }
    let closed = Atom::add_many(terms);
    refuse_open(&closed, hat, BEFORE_CUT)?;
    Ok(closed)
}

/// The first monomial of `value` in which a contraction hides a dimension, with the reason.
fn first_open(value: &Atom, hat: Symbol) -> Option<(String, Atom)> {
    if !repeats_a_label(value.as_view()) {
        return None;
    }
    monomials(value).into_iter().find_map(|(_, monomial)| {
        if !repeats_a_label(monomial.as_view()) {
            return None;
        }
        match verdict(monomial.as_view(), hat) {
            Verdict::Harmless => None,
            Verdict::Open(reason) => Some((reason, monomial)),
        }
    })
}

/// Whether a contraction in `value` hides a dimension: where nothing is cut yet, the only case worth a warning.
pub(crate) fn hides_dimension(value: &Atom, hat: Symbol) -> bool {
    first_open(value, hat).is_some()
}

/// Refuses, in either BMHV scheme, a written value with a word over the Lorentz space or with a closed sum of metrics and
/// embeddings: `PiHat(a, b)^2` is `dh`, which the tagged scheme writes with its tag, and `PiBar(a, b)^2` is 4. The text
/// would be right as a tensor, but a reader of the key takes it for something else. A monomial that this file cannot read
/// passes here; the direct method refuses it in [`refuse_open`].
pub(crate) fn refuse_closed_sums(value: &Atom, hat: Symbol, site: &'static str) -> Result<()> {
    if !repeats_a_label(value.as_view()) {
        return Ok(());
    }
    for (_, monomial) in monomials(value) {
        if !repeats_a_label(monomial.as_view()) {
            continue;
        }
        let reason = if let Some(word) = lorentz_word(monomial.as_view()) {
            format!("a word over the Lorentz space: {word}")
        } else if Monomial::read(monomial.as_view(), hat).is_ok_and(|read| read.closes_a_sum()) {
            "a closed sum of metrics and embeddings that is not written as a number".to_owned()
        } else {
            continue;
        };
        return Err(refusal(site, reason, &monomial));
    }
    Ok(())
}

/// Refuses a value in which a contraction hides a dimension.
pub(crate) fn refuse_open(value: &Atom, hat: Symbol, site: &'static str) -> Result<()> {
    match first_open(value, hat) {
        Some((reason, monomial)) => Err(refusal(site, reason, &monomial)),
        None => Ok(()),
    }
}
