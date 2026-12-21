//! Canonical words of the BMHV scheme.
//!
//! A word that needs the scheme is split, ordered and (for a trace)
//! factorised in the order documented in `crate::dirac::bmhv`; the
//! existing kernels then reduce the barred and hatted blocks, which no rule of
//! one space ever crosses.

use std::cell::RefCell;
use std::collections::{HashMap, HashSet};
use std::env::{self, VarError};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, LazyLock, Mutex, OnceLock};

use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::RepName;
use spenso::structure::slot::{ParseableAind, SlotMatch, SlotMatcher};
use spenso::symbolica_init_lazy_static;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

use super::chirality::Chirality;
use super::{
    DiracFactor, DiracWord, endpoint_factor, gamma_factor, has_four_dimensional_spin_endpoints,
    has_four_dimensional_trace_rep, is_minkowski_slot,
};
use crate::dirac::{
    AGS, BmhvSpaces, GammaOutput, GammaScheme, Larin, LorentzSpace, SharedLabelKey, SplitLabels,
};
use crate::representations::Bispinor;
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::{AlgebraSettings, ReductionStatus, SymbolicTensor};

/// One matrix of a word.
#[derive(Debug, Clone, PartialEq)]
enum Letter {
    /// A gamma matrix: a Minkowski slot or a slashed rank-one vector of `space`.
    Gamma {
        space: LorentzSpace,
        argument: Atom,
    },
    /// The fixed-frame matrix `gamma0`, a barred matrix.
    Temporal,
    Chiral(Chirality),
}

impl Letter {
    fn space(&self) -> Option<LorentzSpace> {
        match self {
            Self::Gamma { space, .. } => Some(*space),
            Self::Temporal => Some(LorentzSpace::Bar),
            Self::Chiral(_) => None,
        }
    }

    fn is_chiral(&self) -> bool {
        matches!(self, Self::Chiral(_))
    }

    /// The Minkowski slot of a gamma matrix with an explicit index.
    fn slot(&self) -> Option<&Atom> {
        match self {
            Self::Gamma { argument, .. } if is_minkowski_slot(argument.as_view()) => Some(argument),
            _ => None,
        }
    }

    fn atom(&self) -> Atom {
        match self {
            Self::Gamma { argument, .. } => gamma_factor(argument.clone()),
            Self::Temporal => endpoint_factor(AGS.gamma0),
            Self::Chiral(chirality) => chirality.atom(),
        }
    }
}

/// Letter counts of a (partially split) BMHV trace word used to decide whether
/// any leaf of the barred-hatted split can survive [`BmhvSpaces::build`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct TraceCounts {
    bars: usize,
    hats: usize,
    free: usize,
    pairs: usize,
}

impl TraceCounts {
    fn of(letters: &[Letter]) -> Self {
        let mut counts = Self {
            bars: 0,
            hats: 0,
            free: 0,
            pairs: 0,
        };
        let mut paired = vec![false; letters.len()];
        for (position, letter) in letters.iter().enumerate() {
            match letter.space() {
                Some(LorentzSpace::Bar) => counts.bars += 1,
                Some(LorentzSpace::Hat) => counts.hats += 1,
                Some(LorentzSpace::Full) if !paired[position] => {
                    // The partner rule of `split_full`: another letter with
                    // the same full slot moves into the same subspace together.
                    let partner = letter.slot().and_then(|slot| {
                        letters
                            .iter()
                            .enumerate()
                            .position(|(other, l)| other != position && l.slot() == Some(slot))
                    });
                    if let Some(partner) = partner {
                        paired[partner] = true;
                        counts.pairs += 1;
                    } else {
                        counts.free += 1;
                    }
                }
                Some(LorentzSpace::Full) | None => {}
            }
        }
        counts
    }

    /// Updates the counts when one free full letter (`paired == false`) or one
    /// contracted full pair (`paired == true`) is placed into `space`.
    fn choose(mut self, space: LorentzSpace, paired: bool) -> Self {
        let delta = if paired {
            self.pairs -= 1;
            2
        } else {
            self.free -= 1;
            1
        };
        match space {
            LorentzSpace::Bar => self.bars += delta,
            LorentzSpace::Hat => self.hats += delta,
            LorentzSpace::Full => unreachable!("full letters split into Bar or Hat"),
        }
        self
    }

    /// Whether some leaf of the remaining split can survive
    /// [`BmhvSpaces::build`] as a trace: an even number of hatted letters, an
    /// even number of barred gammas and, for an axial trace, at least four
    /// barred gammas. `false` guarantees every leaf vanishes.
    fn feasible(self, axial: bool) -> bool {
        // Some `h <= free` free letters become hatted, with `hats + h` and
        // `bars + free - h` both even.
        if (self.bars + self.hats + self.free) % 2 == 1 || (self.free == 0 && self.hats % 2 == 1) {
            return false;
        }
        // The smallest such `h` leaves the most barred gammas.
        let fewest_hatted = self.hats % 2;
        !axial || self.bars + (self.free - fewest_hatted) + 2 * self.pairs >= 4
    }
}

/// `coefficient * tensors * word(letters)`.
#[derive(Debug, Clone)]
struct Term {
    coefficient: Atom,
    tensors: Atom,
    letters: Vec<Letter>,
}

/// First canonical numeric label for indices summed inside a memoised word.
/// Numeric abstract indices avoid allocating runtime symbols, whose ids affect
/// Symbolica's canonical term order.
const CANONICAL_LABEL: i64 = 1 << 40;

/// First canonical numeric label for free slot indices and spinor endpoints
/// inside the process-wide `GLOBAL_WORD_MEMO` (disjoint from `CANONICAL_LABEL`).
const CANONICAL_FREE_LABEL: i64 = (1 << 40) + (1 << 30);

/// Approximate memory cap for `GLOBAL_WORD_MEMO` (64 MiB).
const GLOBAL_WORD_MEMO_CAP: usize = 64 << 20;

symbolica_init_lazy_static! {
    static CANON_VEC_SYM, CANON_VEC_SYM_INNER: Symbol = || {
        SPENSO_TAG
            .force_in_initializer()
            .rank_one_tensor_symbol("idenso::bmhv_word_memo_vec")
    };
}

/// Register the canonical rank-one vector symbol used by the BMHV word memo.
pub(crate) fn initialize_word_memo() {
    let _ = CANON_VEC_SYM.force_in_initializer();
}

/// Whether a memoised BMHV Dirac word is a closed trace or an open chain.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum WordKind {
    Trace,
    Chain,
}

/// Output form of a memoised BMHV Dirac word.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum WordOutput {
    Raw,
    Dots,
}

/// Key for the process-wide canonicalized BMHV Dirac word memo.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct GlobalWordKey {
    full: Symbol,
    hat: Symbol,
    kind: WordKind,
    output: WordOutput,
    settings: AlgebraSettings,
    word: Atom,
}

static GLOBAL_WORD_MEMO: LazyLock<Mutex<HashMap<GlobalWordKey, Arc<Option<Atom>>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));
static GLOBAL_WORD_MEMO_BYTES: AtomicUsize = AtomicUsize::new(0);

/// Whether the process-wide canonicalized BMHV Dirac word memo is enabled.
///
/// Controlled by the `IDENSO_BMHV_WORD_MEMO` environment variable: unset or
/// one of `1`, `on`, `true`, `yes` enables the memo (the default); `0`, `off`,
/// `false`, `no` disables it for reference runs.
///
/// # Panics
///
/// Panics if `IDENSO_BMHV_WORD_MEMO` is set to a non-UTF-8 string or an
/// unrecognized value.
///
/// # Examples
///
/// ```
/// // Enabled by default when `IDENSO_BMHV_WORD_MEMO` is unset.
/// let _enabled: bool = idenso::dirac::global_word_memo_enabled();
/// ```
pub fn global_word_memo_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| match env::var("IDENSO_BMHV_WORD_MEMO") {
        Err(VarError::NotPresent) => true,
        Err(VarError::NotUnicode(_)) => {
            panic!("invalid non-UTF-8 value for IDENSO_BMHV_WORD_MEMO")
        }
        Ok(raw) => match raw.trim().to_ascii_lowercase().as_str() {
            "1" | "on" | "true" | "yes" => true,
            "0" | "off" | "false" | "no" => false,
            other => panic!(
                "invalid IDENSO_BMHV_WORD_MEMO={other:?}: expected on/off/1/0/true/false/yes/no"
            ),
        },
    })
}

#[cfg(test)]
pub(crate) mod word_memo_test_switch {
    use std::cell::Cell;
    use std::sync::TryLockError;
    use std::thread;
    use std::time::{Duration, Instant};

    use super::GLOBAL_WORD_MEMO;

    thread_local! {
        static WORD_MEMO_DISABLED: Cell<bool> = const { Cell::new(false) };
        static GLOBAL_MEMO_DISABLED: Cell<bool> = const { Cell::new(false) };
    }

    pub(crate) struct Guard {
        previous_word: bool,
        previous_global: bool,
    }

    impl Drop for Guard {
        fn drop(&mut self) {
            WORD_MEMO_DISABLED.with(|flag| flag.set(self.previous_word));
            GLOBAL_MEMO_DISABLED.with(|flag| flag.set(self.previous_global));
        }
    }

    pub(crate) fn disable_word_memo() -> Guard {
        let previous_word = WORD_MEMO_DISABLED.with(|flag| flag.replace(true));
        let previous_global = GLOBAL_MEMO_DISABLED.with(Cell::get);
        Guard {
            previous_word,
            previous_global,
        }
    }

    pub(crate) fn disable_global_memo() -> Guard {
        let previous_word = WORD_MEMO_DISABLED.with(Cell::get);
        let previous_global = GLOBAL_MEMO_DISABLED.with(|flag| flag.replace(true));
        Guard {
            previous_word,
            previous_global,
        }
    }

    pub(crate) fn is_disabled() -> bool {
        WORD_MEMO_DISABLED.with(Cell::get)
    }

    pub(crate) fn is_global_disabled() -> bool {
        GLOBAL_MEMO_DISABLED.with(Cell::get)
    }

    /// Whether the global memo lock can be taken within `patience`. It never
    /// can while the calling thread holds it.
    pub(crate) fn global_memo_is_free(patience: Duration) -> bool {
        let deadline = Instant::now() + patience;
        loop {
            match GLOBAL_WORD_MEMO.try_lock() {
                Ok(_) => return true,
                Err(TryLockError::Poisoned(error)) => panic!("{error}"),
                Err(TryLockError::WouldBlock) if Instant::now() >= deadline => return false,
                Err(TryLockError::WouldBlock) => thread::yield_now(),
            }
        }
    }
}

/// What a slot of a matrix becomes through its partner outside its word.
enum Resolved {
    /// Another explicit slot (through a metric or projections).
    Slot(Atom),
    /// The slash of a compact rank-one vector.
    Slash(Atom),
}

/// Canonicalized form of a BMHV word for lookup in `GLOBAL_WORD_MEMO`.
pub(crate) struct CanonicalWord {
    word: Atom,
    free: Vec<Atom>,
    label_restore: Vec<Atom>,
    vec_restore: Vec<(Symbol, Vec<Atom>)>,
}

/// Internal index inside a memoised word value that must be renamed to a fresh
/// dummy before each reuse.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
enum InternalIndex {
    Var(Atom),
    Canon(i64),
}

/// Projection links observed for one internal dummy inside a memoised value.
#[derive(Default)]
struct DummyLinkInfo {
    /// The unique subspace of explicit slots carrying this dummy, or `None` if
    /// it appeared in a non-subspace slot or in more than one subspace.
    slot_space: Option<Option<LorentzSpace>>,
    /// Restored free full slots joined to this dummy by `Π`.
    proj_full_slots: Vec<Atom>,
    /// Set to `false` if any `Π` involving this dummy cannot be mapped to a
    /// shared split label.
    shareable: bool,
}

/// The Dirac words met by one call of the BMHV algebra, each evaluated once:
/// the key is the word with its summed labels renamed in the order of their
/// first occurrence, the value its reduced form (`None` if the word alone
/// could not be reduced to a usable value).
pub(crate) struct WordMemo<'s> {
    settings: &'s AlgebraSettings,
    words: RefCell<HashMap<Atom, Option<Atom>>>,
    /// Evaluate closed traces only; leave open chains untouched.
    closed_only: bool,
}

impl<'s> WordMemo<'s> {
    pub(crate) fn new(settings: &'s AlgebraSettings) -> Self {
        Self {
            settings,
            words: RefCell::new(HashMap::new()),
            closed_only: false,
        }
    }

    pub(crate) fn closed_only(mut self) -> Self {
        self.closed_only = true;
        self
    }

    /// Whether open chains are left untouched; see [`Self::closed_only`].
    pub(crate) fn is_closed_only(&self) -> bool {
        self.closed_only
    }

    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.words.borrow().len()
    }

    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.words.borrow().is_empty()
    }
}

/// Whether a rewrite of tensor syntax copies `node` verbatim: an opaque scalar
/// call with structured arguments. A call of plain symbols and numbers, such as
/// the dimension `slice(d, 0, 4)` of a slot, has nothing to rewrite.
fn is_opaque_tree(node: AtomView<'_>, matcher: &mut SlotMatcher) -> bool {
    matches!(node, AtomView::Fun(function)
        if function
            .iter()
            .any(|argument| !matches!(argument, AtomView::Num(_) | AtomView::Var(_))))
        && InterfaceInference::is_opaque_call(node, matcher)
}

/// The explicit slots which the factors of one product write, with their
/// number of uses in it.
///
/// As for `OuterBindings`, a sum, a power base or an exponent is its own scope:
/// a pair closed inside it is private and may share its label with the
/// enclosing product, so it is not counted. A slot written once by a summand is
/// a port of the sum and counts once. Exported slots scale through positive
/// integral powers, so a slot inside `V(mink(D, a))^2` is never undercounted as
/// occurring once. Opaque scalar data uses no slot.
struct SlotOccurrences<'a>(Vec<(AtomView<'a>, usize)>);

impl<'a> SlotOccurrences<'a> {
    fn of(factors: &[AtomView<'a>]) -> Self {
        let mut occurrences = Self(Vec::with_capacity(factors.len() * 2));
        let mut matcher = SlotMatcher::default();
        for factor in factors {
            occurrences.visit(*factor, 1, &mut matcher);
        }
        occurrences
    }

    fn count(&self, needle: AtomView<'_>) -> usize {
        self.0
            .iter()
            .find(|(slot, _)| *slot == needle)
            .map_or(0, |(_, count)| *count)
    }

    fn add(&mut self, slot: AtomView<'a>, uses: usize) {
        if let Some((_, count)) = self.0.iter_mut().find(|(known, _)| *known == slot) {
            *count = count.saturating_add(uses);
        } else {
            self.0.push((slot, uses));
        }
    }

    /// The slots which a private scope exports, with their uses inside it.
    fn exported(scope: AtomView<'a>, matcher: &mut SlotMatcher) -> Vec<(AtomView<'a>, usize)> {
        let mut local = Self(Vec::new());
        local.visit(scope, 1, matcher);
        local.0.retain(|(_, count)| *count != 2);
        local.0
    }

    fn visit(&mut self, node: AtomView<'a>, multiplicity: usize, matcher: &mut SlotMatcher) {
        match node {
            AtomView::Fun(function) => {
                if function.get_symbol().has_tag(&SPENSO_TAG.representation) {
                    self.add(node, multiplicity);
                } else if !InterfaceInference::is_opaque_call(node, matcher) {
                    for child in function.iter() {
                        self.visit(child, multiplicity, matcher);
                    }
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let repetitions = i64::try_from(exponent)
                    .ok()
                    .and_then(|value| usize::try_from(value).ok())
                    .filter(|&value| value > 0)
                    .unwrap_or(2);
                let scale = multiplicity.saturating_mul(repetitions);
                for (slot, count) in Self::exported(base, matcher) {
                    self.add(slot, count.saturating_mul(scale));
                }
                for (slot, count) in Self::exported(exponent, matcher) {
                    self.add(slot, count);
                }
            }
            AtomView::Mul(product) => {
                for child in product.iter() {
                    self.visit(child, multiplicity, matcher);
                }
            }
            AtomView::Add(sum) => {
                let mut ports: Vec<(AtomView<'a>, usize)> = Vec::new();
                for term in sum.iter() {
                    for (slot, count) in Self::exported(term, matcher) {
                        if let Some((_, uses)) = ports.iter_mut().find(|(port, _)| *port == slot) {
                            *uses = count.max(*uses);
                        } else {
                            ports.push((slot, count));
                        }
                    }
                }
                for (slot, count) in ports {
                    self.add(slot, count.saturating_mul(multiplicity));
                }
            }
            AtomView::Num(_) | AtomView::Var(_) => {}
        }
    }
}

/// The spinor lines which the separate matrices of one product form, each as
/// the positions of its matrices in reading order.
struct SpinorLines {
    open: Vec<Vec<usize>>,
    closed: Vec<Vec<usize>>,
}

impl SpinorLines {
    /// Join the matrices with the given `(start, end)` spinor slots.
    ///
    /// A matrix is followed by the one which starts at its end, when that slot
    /// is a named spinor index with no other use in the product. Every other
    /// port (compact `bis(4)`, concrete, wrapped or open) is an independent
    /// axis, even if two of them are written alike, and ends the line.
    fn of(matrices: &[(AtomView<'_>, AtomView<'_>)], occurrences: &SlotOccurrences<'_>) -> Self {
        // Two uses leave one end and one start, so no two matrices share a
        // successor: every matrix which no open line reaches is on a cycle.
        let next: Vec<Option<usize>> = matrices
            .iter()
            .map(|&(_, end)| {
                (occurrences.count(end) == 2 && BmhvSpaces::spinor_index(end).is_some())
                    .then(|| matrices.iter().position(|&(start, _)| start == end))
                    .flatten()
            })
            .collect();
        let mut used = vec![false; matrices.len()];
        let mut line_from = |first: usize| {
            let mut line = Vec::new();
            let mut current = Some(first).filter(|&at| !used[at]);
            while let Some(at) = current {
                used[at] = true;
                line.push(at);
                current = next[at].filter(|&after| !used[after]);
            }
            line
        };
        let open = (0..matrices.len())
            .filter(|&first| !next.contains(&Some(first)))
            .map(&mut line_from)
            .collect();
        let closed = (0..matrices.len())
            .map(line_from)
            .filter(|cycle| !cycle.is_empty())
            .collect();
        Self { open, closed }
    }
}

#[cfg(test)]
pub(crate) fn global_word_memo_count_for(spaces: BmhvSpaces) -> usize {
    GLOBAL_WORD_MEMO
        .lock()
        .expect("global BMHV word memo lock poisoned")
        .keys()
        .filter(|key| key.full == spaces.full() && key.hat == spaces.hat())
        .count()
}

impl BmhvSpaces {
    /// Every Dirac matrix in `4 + dh`, ahead of the algebra: a chain or trace node with a full
    /// matrix, in its canonical BMHV form (split, ordered, factorised), or
    /// `None` for any other node. The tensor-level pass of the scheme applies it
    /// before every scheduler round, because the scheduler's direct trace
    /// kernels evaluate a word of one space in that space's own dimension
    /// without reaching `normalize_word`, which for full matrices would
    /// be `d`. Splitting the open chains too means that no trace the scheduler
    /// closes from chains can carry a full matrix.
    pub(crate) fn split_full_word(
        &self,
        node: AtomView<'_>,
        labels: &SplitLabels<'_>,
        evaluate_traces: bool,
    ) -> Option<Atom> {
        let AtomView::Fun(function) = node else {
            return None;
        };
        let symbol = function.get_symbol();
        let (word, factors) = if symbol == SPENSO_TAG.chain {
            let mut arguments = function.iter();
            let (start, end) = (arguments.next()?, arguments.next()?);
            (DiracWord::Chain(start, end), arguments.collect::<Vec<_>>())
        } else if symbol == SPENSO_TAG.trace {
            if !evaluate_traces {
                return None;
            }
            let (rep, factors) = shadowing::trace_parts(function)?;
            let word = if shadowing::is_ordered_trace(function) {
                DiracWord::OrderedTrace(rep)
            } else {
                DiracWord::Trace(rep)
            };
            (word, factors)
        } else {
            return None;
        };
        let parsed: Vec<_> = factors
            .iter()
            .map(|factor| self.parse_factor(*factor))
            .collect();
        let full = parsed.iter().flatten().any(|letters| {
            letters
                .iter()
                .any(|(_, letter)| letter.space() == Some(LorentzSpace::Full))
        });
        if !full {
            return None;
        }
        if let DiracWord::Trace(rep) | DiracWord::OrderedTrace(rep) = word
            && has_four_dimensional_trace_rep(rep)
        {
            // A trace of full matrices alone (no weighted slash, no other
            // letter): the kernel in `4 + dh`, without the `2^n` split.
            let arguments: Option<Vec<_>> = parsed
                .iter()
                .map(|letters| match letters.as_deref()? {
                    [(coefficient, Letter::Gamma { space, argument })]
                        if *space == LorentzSpace::Full && coefficient.is_one() =>
                    {
                        Some(argument.as_view())
                    }
                    _ => None,
                })
                .collect();
            if let Some(arguments) = arguments
                && let Some(trace) = self.full_trace(&arguments, labels)
            {
                return Some(trace);
            }
        }
        self.canonical_word(word, &factors, labels)
    }

    /// Every Dirac matrix in `4 + dh`, for a gamma matrix outside a word: a full matrix with
    /// four-dimensional spinor slots, `gamma^mu = Π(mu, x) gammabar^x +
    /// Π(mu, y) gammahat^y` or `kslash = kbar-slash + khat-slash`, or `None`
    /// for any other factor. Separate matrices that the scheduler would join
    /// into a word (a trace written with explicit spinor indices) are split
    /// before it does, so the joined word carries no full matrix either. A
    /// closed cycle of separate full matrices alone never reaches this split:
    /// [`Self::full_cycles`] evaluates it first.
    pub(crate) fn split_full_gamma(
        &self,
        factor: AtomView<'_>,
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let (start, end, argument) = self.full_gamma_parts(factor)?;
        let slot = self.slot_parts(argument).is_some();
        let gamma = |argument: Atom| {
            FunctionBuilder::new(AGS.gamma)
                .add_arg(start)
                .add_arg(end)
                .add_arg(argument)
                .finish()
        };
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            if slot {
                let sub = self.slot(space, labels.part(space, argument));
                Self::embedding(argument.to_owned(), sub.clone()) * gamma(sub)
            } else {
                self.vector_part(argument, space, || self.slot(space, labels.fresh()))
                    .map_or(Atom::Zero, |(projection, part)| projection * gamma(part))
            }
        });
        let [bar, hat] = parts;
        Some(bar + hat)
    }

    /// The spinor slots and the argument of a separate full gamma matrix with
    /// four-dimensional spinor slots and an abstract full index or a full
    /// slashed vector, or `None` for any other factor. A concrete component
    /// (`cind`/`find`) has no barred-hatted split here.
    fn full_gamma_parts<'a>(
        &self,
        factor: AtomView<'a>,
    ) -> Option<(AtomView<'a>, AtomView<'a>, AtomView<'a>)> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if function.get_symbol() != AGS.gamma || function.get_nargs() != 3 {
            return None;
        }
        let mut arguments = function.iter();
        let (start, end, argument) = (arguments.next()?, arguments.next()?, arguments.next()?);
        if !has_four_dimensional_spin_endpoints(start, end) {
            return None;
        }
        let full = match self.slot_parts(argument) {
            Some((Some(LorentzSpace::Full), index)) => !matches!(index, AtomView::Fun(function)
                if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&function.get_symbol())),
            Some(_) => false,
            None => self.vector_space(argument) == Some(LorentzSpace::Full),
        };
        full.then_some((start, end, argument))
    }

    /// Every Dirac matrix in `4 + dh`, for the closed cycles of separate full matrices in one
    /// product (a fermion loop of full vertices and propagators written with
    /// explicit spinor indices): each cycle is replaced by its trace from
    /// [`Self::full_trace`], or `None` if the product has no such cycle. A
    /// cycle is a sequence of full matrices whose spinor slots join end to
    /// start and close as in [`SpinorLines::of`]; any other matrix in the cycle
    /// (barred, hatted, `gamma5`, a projector) leaves it to the split.
    pub(crate) fn full_cycles(
        &self,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let gammas: Vec<_> = factors
            .iter()
            .enumerate()
            .filter_map(|(position, factor)| {
                self.full_gamma_parts(*factor)
                    .map(|(start, end, argument)| (position, start, end, argument))
            })
            .collect();
        if gammas.is_empty() {
            return None;
        }
        let endpoints: Vec<_> = gammas
            .iter()
            .map(|&(_, start, end, _)| (start, end))
            .collect();
        let lines = SpinorLines::of(&endpoints, &SlotOccurrences::of(factors));
        let mut replaced = Vec::new();
        let mut traces = Atom::one();
        for cycle in lines.closed {
            let arguments: Vec<_> = cycle.iter().map(|&at| gammas[at].3).collect();
            let Some(trace) = self.full_trace(&arguments, labels) else {
                continue;
            };
            replaced.extend(cycle.iter().map(|&at| gammas[at].0));
            traces *= trace;
        }
        (!replaced.is_empty()).then(|| {
            factors
                .iter()
                .enumerate()
                .filter(|(position, _)| !replaced.contains(position))
                .fold(traces, |product, (_, factor)| product * *factor)
        })
    }

    /// Every Dirac matrix in `4 + dh`, for a trace of full matrices alone, given by their
    /// arguments (abstract full slots and full slashed vectors), without the
    /// `2^n` split: the dimension-generic trace kernel in the Dirac dimension
    /// `4 + dh`. A summed pair gives `4 + dh`; the pairing of two arguments is
    /// the metric of the Dirac space, `gbar + ghat`, written through the
    /// embeddings for a free full index (`Π(mu, x) Π(nu, x) +
    /// Π(mu, y) Π(nu, y)`) and as `kbar.pbar + khat.phat` for slashed
    /// vectors, which is what the split word gives term by term. `None` if a
    /// slot occurs more than twice.
    fn full_trace(&self, arguments: &[AtomView<'_>], labels: &SplitLabels<'_>) -> Option<Atom> {
        if arguments.iter().any(|argument| {
            arguments.iter().filter(|other| *other == argument).count() > 2
                && self.slot_parts(*argument).is_some()
        }) {
            return None;
        }
        let dirac_dimension = Atom::num(4) + Atom::var(self.hat());
        let unit = Atom::num(4);
        let part = |space: LorentzSpace, argument: AtomView<'_>, sub: &Atom| {
            if self.slot_parts(argument).is_some() {
                Some((
                    Self::embedding(argument.to_owned(), sub.clone()),
                    sub.clone(),
                ))
            } else {
                self.vector_part(argument, space, || sub.clone())
            }
        };
        let metric = |left: AtomView<'_>, right: AtomView<'_>| {
            if left == right && self.slot_parts(left).is_some() {
                return Some(dirac_dimension.clone());
            }
            Some(Atom::sum([LorentzSpace::Bar, LorentzSpace::Hat].map(
                |space| {
                    let slots = [left, right]
                        .into_iter()
                        .filter(|argument| self.slot_parts(*argument).is_some())
                        .collect::<Vec<_>>();
                    let sub = self.slot(space, labels.joining(space, &slots));
                    let (Some((left_embedding, left)), Some((right_embedding, right))) =
                        (part(space, left, &sub), part(space, right, &sub))
                    else {
                        return Atom::Zero;
                    };
                    if self.slot_parts(left.as_view()).is_some()
                        && self.slot_parts(right.as_view()).is_some()
                    {
                        // Two free full indices, or unresolved coordinates,
                        // meet through the subspace slot.
                        left_embedding * right_embedding
                    } else {
                        left_embedding * right_embedding * ETS.metric_literal(&left, &right)
                    }
                },
            )))
        };
        super::trace_kernel::evaluate_generic_with_metrics(
            arguments,
            unit.as_view(),
            true,
            super::trace_kernel::TraceOutput::Factored,
            None,
            metric,
        )
    }

    /// Rewrite a word into its canonical BMHV form, or `None` if the word does
    /// not need the scheme, contains a factor the scheme does not know (charge
    /// conjugation, transposed matrices, matrices of an unrelated dimension),
    /// or is already canonical. Every split takes a private label: the
    /// scheduler's word carries no free interface of its own.
    pub(super) fn normalize_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        self.canonical_word(word, factors, &SplitLabels::private(dummies))
    }

    /// [`Self::normalize_word`] with the split labels of the enclosing scope.
    fn canonical_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let four_dimensional_spin = match word {
            DiracWord::Chain(start, end) => has_four_dimensional_spin_endpoints(start, end),
            DiracWord::Trace(rep) | DiracWord::OrderedTrace(rep) => {
                has_four_dimensional_trace_rep(rep)
            }
        };
        if !four_dimensional_spin {
            return None;
        }
        let alternatives = factors
            .iter()
            .map(|factor| self.parse_factor(*factor))
            .collect::<Option<Vec<_>>>()?;
        let letters = alternatives.iter().flatten().map(|(_, letter)| letter);
        let mut spaces = Vec::new();
        let mut chiral = false;
        for letter in letters {
            match letter.space() {
                Some(space) if !spaces.contains(&space) => spaces.push(space),
                Some(_) => {}
                None => chiral = true,
            }
        }
        // Every Dirac matrix lives in the space of dimension
        // `4 + dh`, so a word with a full matrix is split even without a
        // chiral letter; words of barred or of hatted matrices alone keep the
        // algebra of their space (with a chiral letter, hatted ones need it).
        let needs_scheme = spaces.contains(&LorentzSpace::Full)
            || spaces.len() > 1
            || (chiral && spaces.contains(&LorentzSpace::Hat));
        if !needs_scheme {
            return None;
        }
        let distributed = alternatives.iter().any(|alternative| alternative.len() > 1);
        let mut terms = vec![Term {
            coefficient: Atom::one(),
            tensors: Atom::one(),
            letters: Vec::with_capacity(factors.len()),
        }];
        for alternative in &alternatives {
            terms = terms
                .into_iter()
                .flat_map(|term| {
                    alternative.iter().map(move |(coefficient, letter)| {
                        let mut letters = term.letters.clone();
                        letters.push(letter.clone());
                        Term {
                            coefficient: &term.coefficient * coefficient,
                            tensors: term.tensors.clone(),
                            letters,
                        }
                    })
                })
                .collect();
        }
        if terms
            .iter()
            .any(|term| !Self::has_valid_indices(&term.letters))
        {
            return None;
        }
        let trace = matches!(word, DiracWord::Trace(_) | DiracWord::OrderedTrace(_));
        let mut changed = distributed;
        let mut result = Atom::Zero;
        for term in terms {
            // A trace term whose split has no leaf that survives `build` is
            // dropped before the `2^n` barred-hatted split is materialised.
            let prune = trace.then(|| {
                (
                    TraceCounts::of(&term.letters),
                    Self::is_axial(&term.letters),
                )
            });
            if let Some((counts, axial)) = prune
                && !counts.feasible(axial)
            {
                changed = true;
                continue;
            }
            for split in self.split_full(term, labels, &mut changed, prune) {
                let Some(ordered) = Self::order(split, &mut changed) else {
                    changed = true;
                    continue;
                };
                result += Self::build(word, ordered);
            }
        }
        (changed || trace).then_some(result)
    }

    /// The letters of one factor, with coefficients when the factor is a sum of
    /// matrices (a weighted slash), or `None` for an unknown factor.
    fn parse_factor(&self, factor: AtomView<'_>) -> Option<Vec<(Atom, Letter)>> {
        let letter = match DiracFactor::parse(factor) {
            DiracFactor::Gamma {
                mink_index,
                dimension,
                ..
            } => {
                let space = self.space(dimension?)?;
                if is_minkowski_slot(mink_index) {
                    let (_, index) = self.slot_parts(mink_index)?;
                    let concrete = matches!(index, AtomView::Fun(function)
                        if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&function.get_symbol()));
                    if concrete && space != LorentzSpace::Bar {
                        return None;
                    }
                } else if self.vector_space(mink_index) != Some(space) {
                    return None;
                }
                Letter::Gamma {
                    space,
                    argument: mink_index.to_owned(),
                }
            }
            DiracFactor::Gamma5(_) => Letter::Chiral(Chirality::Gamma5),
            DiracFactor::ProjectorPlus(_) => Letter::Chiral(Chirality::Plus),
            DiracFactor::ProjectorMinus(_) => Letter::Chiral(Chirality::Minus),
            DiracFactor::Gamma0(_) => Letter::Temporal,
            DiracFactor::ChargeConjugation(_) => return None,
            DiracFactor::Other(view) => {
                return match view {
                    AtomView::Add(sum) => sum
                        .iter()
                        .map(|term| {
                            let mut letters = self.parse_factor(term)?;
                            (letters.len() == 1).then(|| letters.pop().unwrap())
                        })
                        .collect(),
                    AtomView::Mul(product) => {
                        let mut coefficient = Atom::one();
                        let mut letter = None;
                        for part in product {
                            if Self::is_scalar(part) {
                                coefficient *= part;
                            } else if letter.is_none() {
                                let mut letters = self.parse_factor(part)?;
                                if letters.len() != 1 {
                                    return None;
                                }
                                let (inner, parsed) = letters.pop().unwrap();
                                coefficient *= inner;
                                letter = Some(parsed);
                            } else {
                                return None;
                            }
                        }
                        Some(vec![(coefficient, letter?)])
                    }
                    _ => None,
                };
            }
        };
        Some(vec![(Atom::one(), letter)])
    }

    fn is_scalar(part: AtomView<'_>) -> bool {
        let mut scalar = true;
        part.visitor(&mut |node| {
            if let AtomView::Fun(function) = node
                && function.get_symbol().has_tag(&SPENSO_TAG.tensor)
            {
                scalar = false;
            }
            scalar
        });
        scalar
    }

    /// Each explicit slot occurs at most twice in a word.
    fn has_valid_indices(letters: &[Letter]) -> bool {
        letters.iter().filter_map(Letter::slot).all(|slot| {
            letters
                .iter()
                .filter(|letter| letter.slot() == Some(slot))
                .count()
                <= 2
        })
    }

    /// Whether the chiral letters of a word multiply to `gamma5` after
    /// [`Self::order`]: an odd number of `gamma5` and no projector (a
    /// projector never multiplies to `gamma5`). This is the axial trace of
    /// [`Self::build`].
    fn is_axial(letters: &[Letter]) -> bool {
        let mut count = 0usize;
        for letter in letters {
            match letter {
                Letter::Chiral(Chirality::Gamma5) => count += 1,
                Letter::Chiral(_) => return false,
                _ => {}
            }
        }
        count % 2 == 1
    }

    /// Step 1: split every full letter into its barred and hatted parts.
    /// With `prune` (a trace, `Some((counts, axial))`), any branch without a
    /// surviving leaf in [`Self::build`] is dropped before it is allocated or
    /// split further.
    fn split_full(
        &self,
        term: Term,
        labels: &SplitLabels<'_>,
        changed: &mut bool,
        prune: Option<(TraceCounts, bool)>,
    ) -> Vec<Term> {
        let Some(position) = term
            .letters
            .iter()
            .position(|letter| letter.space() == Some(LorentzSpace::Full))
        else {
            return vec![term];
        };
        *changed = true;
        let Letter::Gamma { argument, .. } = &term.letters[position] else {
            unreachable!("only gamma matrices are full");
        };
        let argument = argument.clone();
        let is_slot = self.slot_parts(argument.as_view()).is_some();
        let partner = is_slot
            .then(|| {
                term.letters.iter().enumerate().position(|(other, letter)| {
                    other != position && letter.slot() == Some(&argument)
                })
            })
            .flatten();
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            let next_prune =
                prune.map(|(counts, axial)| (counts.choose(space, partner.is_some()), axial));
            if let Some((counts, axial)) = next_prune
                && !counts.feasible(axial)
            {
                return None;
            }
            let fresh_slot = || self.slot(space, labels.fresh());
            let mut letters = term.letters.clone();
            let mut tensors = term.tensors.clone();
            if is_slot {
                if let Some(partner) = partner {
                    // Both ends move into the same subspace. Their former
                    // label may already bind an independent subspace pair.
                    let sub = fresh_slot();
                    for at in [position, partner] {
                        letters[at] = Letter::Gamma {
                            space,
                            argument: sub.clone(),
                        };
                    }
                } else {
                    // An index open in the word: through the embedding
                    // tensor, with the shared label of a free index.
                    let sub = self.slot(space, labels.part(space, argument.as_view()));
                    tensors *= Self::embedding(argument.clone(), sub.clone());
                    letters[position] = Letter::Gamma {
                        space,
                        argument: sub,
                    };
                }
            } else {
                let (projection, argument) =
                    self.vector_part(argument.as_view(), space, fresh_slot)?;
                tensors *= projection;
                letters[position] = Letter::Gamma { space, argument };
            }
            Some((
                Term {
                    coefficient: term.coefficient.clone(),
                    tensors,
                    letters,
                },
                next_prune,
            ))
        });
        parts
            .into_iter()
            .flatten()
            .flat_map(|(part, next_prune)| self.split_full(part, labels, changed, next_prune))
            .collect()
    }

    /// Step 2: barred letters, then hatted letters, then at most one chiral
    /// letter; `None` if the chiral letters multiply to zero.
    fn order(term: Term, changed: &mut bool) -> Option<Term> {
        let mut sign = 1;
        let mut barred_after = term
            .letters
            .iter()
            .filter(|letter| letter.space() == Some(LorentzSpace::Bar))
            .count();
        let mut product: Option<Chirality> = None;
        let mut bars = Vec::new();
        let mut hats = Vec::new();
        for letter in &term.letters {
            match letter {
                Letter::Chiral(chirality) => {
                    let mut moved = *chirality;
                    for _ in 0..barred_after {
                        let (factor, next) = moved.past_anticommuting_gamma();
                        sign *= factor;
                        moved = next;
                    }
                    product = match product {
                        None => Some(moved),
                        Some(left) => {
                            let (factor, next) = left.times(moved)?;
                            sign *= factor;
                            next
                        }
                    };
                }
                _ if letter.space() == Some(LorentzSpace::Bar) => {
                    barred_after -= 1;
                    // Each hatted letter already placed is crossed.
                    if hats.len() % 2 == 1 {
                        sign = -sign;
                    }
                    bars.push(letter.clone());
                }
                _ => hats.push(letter.clone()),
            }
        }
        let mut letters = bars;
        letters.extend(hats);
        letters.extend(product.map(Letter::Chiral));
        if sign != 1 || letters != term.letters {
            *changed = true;
        }
        Some(Term {
            coefficient: Atom::num(sign) * term.coefficient,
            tensors: term.tensors,
            letters,
        })
    }

    /// Step 3: rebuild the word; a trace factorises into a barred trace (with
    /// the chiral letter) and a hatted trace, `tr(B H) = tr(B) tr(H) / 4`.
    fn build(word: DiracWord<'_>, term: Term) -> Atom {
        let prefactor = term.coefficient * term.tensors;
        let (DiracWord::Trace(_) | DiracWord::OrderedTrace(_)) = word else {
            return prefactor * word.build(term.letters.iter().map(Letter::atom).collect());
        };
        let (hats, barred): (Vec<_>, Vec<_>) = term
            .letters
            .iter()
            .partition(|letter| letter.space() == Some(LorentzSpace::Hat));
        let gammas = barred.iter().filter(|letter| !letter.is_chiral()).count();
        let axial = barred.contains(&&Letter::Chiral(Chirality::Gamma5));
        // Odd blocks vanish, and so does tr(B gamma5) with fewer than four
        // barred gammas: the hatted trace need not be evaluated then.
        if hats.len() % 2 == 1 || gammas % 2 == 1 || (axial && gammas < 4) {
            return Atom::Zero;
        }
        if hats.is_empty() || barred.is_empty() {
            return prefactor * word.build(term.letters.iter().map(Letter::atom).collect());
        }
        prefactor
            * word.build(barred.into_iter().map(Letter::atom).collect())
            * word.build(hats.into_iter().map(Letter::atom).collect())
            / Atom::num(4)
    }

    /// Evaluate every Dirac word of separate matrices in one product (a closed
    /// fermion loop or an open fermion line of two or more matrices with
    /// explicit four-dimensional spinor slots: gamma matrices of any of the
    /// three spaces, `gamma5`, projectors), computing each distinct word once
    /// per call (`memo`) and sharing canonicalized templates across calls via
    /// `GLOBAL_WORD_MEMO`.
    ///
    /// Before forming a word, each matrix slot is carried through its partner
    /// outside the word: a metric of its space, a projection `Π` whose full
    /// port it is (`gamma^mu Π(mu, x) = gammabar^x`), a pair of projections of
    /// one space joined at their full port (`Π(mu, x) Π(mu, y) = gbar^xy`), or
    /// a non-basis rank-one vector (which forms a slash). With
    /// [`WordMemo::closed_only`] every projection stays outside the word.
    /// Summed labels inside the word are renamed canonically (`CANONICAL_LABEL`) for the per-call
    /// memo key, and every internal index of a cached value gets a fresh dummy
    /// at each use while preserving `SplitLabels` sharing for free full slots.
    /// Returns `None` if no word of the product yields a usable value.
    pub(crate) fn evaluate_dirac_words(
        &self,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
        evaluate_traces: bool,
        memo: &WordMemo<'_>,
    ) -> Option<Atom> {
        let matrices: Vec<_> = factors
            .iter()
            .enumerate()
            .filter_map(|(position, factor)| {
                Self::separate_matrix(*factor)
                    .map(|(start, end, head, argument)| (position, start, end, head, argument))
            })
            .collect();
        if matrices.is_empty() {
            return None;
        }
        let occurrences = SlotOccurrences::of(factors);
        let endpoints: Vec<_> = matrices
            .iter()
            .map(|&(_, start, end, ..)| (start, end))
            .collect();
        let lines = SpinorLines::of(&endpoints, &occurrences);
        let words = lines
            .open
            .into_iter()
            .map(|line| (line, WordKind::Chain))
            .chain(
                lines
                    .closed
                    .into_iter()
                    .map(|cycle| (cycle, WordKind::Trace)),
            );
        let mut consumed = vec![false; factors.len()];
        let mut values = Atom::one();
        let mut evaluated = false;
        for (word, kind) in words {
            match kind {
                WordKind::Trace if !evaluate_traces => continue,
                WordKind::Chain if word.len() < 2 || memo.closed_only => continue,
                WordKind::Trace | WordKind::Chain => {}
            }
            let in_word = |position: usize| word.iter().any(|&at| matrices[at].0 == position);
            // Resolve Lorentz partners outside the word before building it.
            let mut partners: Vec<usize> = Vec::new();
            let mut arguments: Vec<Option<Atom>> = Vec::with_capacity(word.len());
            let mut admissible = true;
            for &at in &word {
                let (_, _, _, head, argument) = matrices[at];
                if head != AGS.gamma {
                    arguments.push(None);
                    continue;
                }
                let mut argument = argument
                    .expect("gamma matrices have a Lorentz argument")
                    .to_owned();
                while let Some(space) = self
                    .slot_parts(argument.as_view())
                    .and_then(|(space, _)| space)
                {
                    if occurrences.count(argument.as_view()) != 2
                        || word.iter().any(|&other| {
                            other != at && matrices[other].4 == Some(argument.as_view())
                        })
                    {
                        break;
                    }
                    let free_factor = |position: usize| {
                        !consumed[position]
                            && !partners.contains(&position)
                            && !in_word(position)
                            && !(memo.closed_only
                                && self.embedding_parts(factors[position]).is_some())
                    };
                    let Some((through, resolved)) = (0..factors.len())
                        .filter(|&position| free_factor(position))
                        .find_map(|position| {
                            self.slot_partner(
                                factors,
                                position,
                                argument.as_view(),
                                space,
                                &occurrences,
                            )
                            .filter(|(through, _)| through.iter().all(|&other| free_factor(other)))
                        })
                    else {
                        break;
                    };
                    partners.extend(through);
                    match resolved {
                        Resolved::Slot(slot) => argument = slot,
                        Resolved::Slash(slash) => {
                            argument = slash;
                            break;
                        }
                    }
                }
                if let Some((space, index)) = self.slot_parts(argument.as_view()) {
                    let concrete = matches!(index, AtomView::Fun(function)
                        if [AIND_SYMBOLS.cind, AIND_SYMBOLS.find].contains(&function.get_symbol()));
                    admissible &= space.is_some() && !concrete && !Self::is_open_index(index);
                } else {
                    admissible &= !Self::is_basis_vector(argument.as_view())
                        && self.vector_space(argument.as_view()).is_some();
                }
                arguments.push(Some(argument));
            }
            if !admissible {
                continue;
            }
            // Rename summed labels (the same slot twice in the word, nowhere
            // else) in order of first occurrence; keep free labels verbatim.
            let slot_of = |argument: &Option<Atom>| {
                argument
                    .as_ref()
                    .and_then(|argument| self.slot_parts(argument.as_view()))
                    .map(|(_, index)| index.to_owned())
            };
            let mut summed: Vec<Atom> = Vec::new();
            let mut free: Vec<Atom> = Vec::new();
            for argument in &arguments {
                let Some(index) = slot_of(argument) else {
                    continue;
                };
                if i64::try_from(index.as_view()).is_ok_and(|label| label >= CANONICAL_LABEL) {
                    admissible = false;
                }
                let same: Vec<_> = arguments
                    .iter()
                    .filter(|other| slot_of(other).as_ref() == Some(&index))
                    .collect();
                match same.as_slice() {
                    [_] => free.push(index),
                    [Some(first), Some(second)]
                        if first == second && occurrences.count(first.as_view()) == 2 =>
                    {
                        if !summed.contains(&index) {
                            summed.push(index);
                        }
                    }
                    _ => admissible = false,
                }
            }
            if !admissible {
                continue;
            }
            let letters: Vec<Atom> = word
                .iter()
                .zip(&arguments)
                .map(|(&at, argument)| match argument {
                    None => endpoint_factor(matrices[at].3),
                    Some(argument) => gamma_factor(match self.slot_parts(argument.as_view()) {
                        Some((Some(space), index)) => {
                            match summed.iter().position(|label| label.as_view() == index) {
                                Some(label) => {
                                    self.slot(space, Atom::num(CANONICAL_LABEL + label as i64))
                                }
                                None => argument.clone(),
                            }
                        }
                        _ => argument.clone(),
                    }),
                })
                .collect();
            let rep = Bispinor {}.new_rep(4).to_symbolic([]);
            let key = match kind {
                WordKind::Trace => DiracWord::Trace(rep.as_view()).build(letters),
                WordKind::Chain => {
                    let [first, .., last] = word.as_slice() else {
                        continue;
                    };
                    let (start, end) = (matrices[*first].1, matrices[*last].2);
                    for endpoint in [start, end] {
                        let Some(index) = Self::spinor_index(endpoint) else {
                            admissible = false;
                            break;
                        };
                        free.push(index);
                    }
                    if !admissible {
                        continue;
                    }
                    DiracWord::Chain(start, end).build(letters)
                }
            };
            let known = memo.words.borrow().get(&key).cloned();
            let value = match known {
                Some(Some(cached)) => self.fresh_internal_indices(&cached, &free, &[], labels),
                Some(None) => None,
                None => {
                    let computed = self.evaluate_word_global(
                        &key,
                        &free,
                        labels,
                        memo.settings,
                        kind,
                        WordOutput::Raw,
                    );
                    memo.words.borrow_mut().insert(key, computed.clone());
                    computed
                }
            };
            let Some(value) = value else {
                continue;
            };
            for &at in &word {
                consumed[matrices[at].0] = true;
            }
            for &position in &partners {
                consumed[position] = true;
            }
            values *= value;
            evaluated = true;
        }
        if !evaluated {
            return None;
        }
        let product = factors
            .iter()
            .zip(&consumed)
            .filter(|(_, consumed)| !**consumed)
            .fold(values, |product, (factor, _)| product * *factor);
        // Equal values with the same free labels (two copies of a word joined
        // by a free index) would merge into a power of an indexed factor,
        // which the scheduler does not contract: leave such a product to the
        // rules below.
        (Self::indexed_powers(product.as_view())
            <= factors
                .iter()
                .map(|factor| Self::indexed_powers(*factor))
                .sum::<usize>())
        .then_some(product)
    }

    /// What a slot of a matrix becomes through the factor at `position` (and
    /// any partner factor it consumes): the other slot of a metric of its
    /// space; the subspace port of a projection `Π` whose full port the slot
    /// is; the other subspace slot of a pair of projections of one space whose
    /// full ports meet (the full port occurring nowhere else); or the slash of
    /// a non-basis rank-one vector. `None` if the factor is no such partner.
    fn slot_partner(
        &self,
        factors: &[AtomView<'_>],
        position: usize,
        slot: AtomView<'_>,
        space: LorentzSpace,
        occurrences: &SlotOccurrences<'_>,
    ) -> Option<(Vec<usize>, Resolved)> {
        let factor = factors[position];
        if let Some(other) = self.metric_partner(factor, slot, space) {
            return Some((vec![position], Resolved::Slot(other)));
        }
        if Self::vector_partner(factor, slot) && !Self::is_basis_vector(factor) {
            let slash = self.compact_vector_in(factor, space)?;
            if !slash.is_zero() {
                return Some((vec![position], Resolved::Slash(slash)));
            }
            return None;
        }
        let (embedded, full, sub) = self.embedding_parts(factor)?;
        if full == slot && space == LorentzSpace::Full {
            if self.slot_parts(sub).is_some() {
                return Some((vec![position], Resolved::Slot(sub.to_owned())));
            }
            if !Self::is_basis_vector(sub) && self.vector_space(sub) == Some(embedded) {
                return Some((vec![position], Resolved::Slash(sub.to_owned())));
            }
            return None;
        }
        if sub != slot || !matches!(self.slot_parts(full), Some((Some(LorentzSpace::Full), _))) {
            return None;
        }
        let pair = factors.iter().enumerate().find_map(|(other, candidate)| {
            let (other_space, other_full, other_sub) = self.embedding_parts(*candidate)?;
            (other != position && other_full == full).then_some((other, other_space, other_sub))
        });
        let (other, other_space, other_sub) = pair?;
        (occurrences.count(full) == 2
            && other_space == embedded
            && other_sub != slot
            && self.slot_parts(other_sub).is_some())
        .then(|| (vec![position, other], Resolved::Slot(other_sub.to_owned())))
    }

    /// Whether `index` is a bare or scoped `AbstractIndex::Open` port.
    fn is_open_index(index: AtomView<'_>) -> bool {
        let Ok(mut label) = AbstractIndex::try_from(index) else {
            return false;
        };
        while let AbstractIndex::Scoped(scope) = label {
            label = scope.index();
        }
        matches!(label, AbstractIndex::Open { .. })
    }

    /// The index of an unwrapped explicit spinor slot.
    fn spinor_index(slot: AtomView<'_>) -> Option<Atom> {
        let SlotMatch::Explicit(slot) = SlotMatcher::default().classify(slot) else {
            return None;
        };
        if slot.is_concrete_index()
            || slot.representation().wrapper().is_some()
            || Self::is_open_index(slot.index())
        {
            return None;
        }
        Some(slot.index().to_owned())
    }

    /// The number of powers with an explicit slot in their base among the
    /// factors of `atom` (`atom` itself if it is not a product).
    fn indexed_powers(atom: AtomView<'_>) -> usize {
        let indexed_power = |factor: AtomView<'_>| {
            let AtomView::Pow(power) = factor else {
                return false;
            };
            let mut matcher = SlotMatcher::default();
            let mut slot = false;
            power.get_base_exp().0.visitor(&mut |node| {
                slot |= matches!(matcher.classify(node), SlotMatch::Explicit(_));
                !slot && !InterfaceInference::is_opaque_call(node, &mut matcher)
            });
            slot
        };
        match atom {
            AtomView::Mul(product) => product
                .iter()
                .filter(|factor| indexed_power(*factor))
                .count(),
            factor => usize::from(indexed_power(factor)),
        }
    }

    /// Typed per-summand free-slot inference for a single Dirac word or trace
    /// node.
    ///
    /// Opaque scalar data has no slots. Declines opaque slots, concrete
    /// component markers (`cind`/`find`), wrapped representations, explicit slots inside powers, slot
    /// multiplicity greater than two in any summand, mismatched free typed
    /// slots across `Add` summands, bare index payloads reused across distinct
    /// `(representation, dimension)` spaces, and summand-local bound indices
    /// inside a nested `Add` that are reused outside that `Add`.
    pub(crate) fn infer_word_free_indices(view: AtomView<'_>) -> Option<Vec<Atom>> {
        type TypedSlot = (Symbol, Atom, Atom);

        fn collect_monomial_slots(
            view: AtomView<'_>,
            matcher: &mut SlotMatcher,
            counts: &mut HashMap<TypedSlot, usize>,
            nested_bound: &mut HashSet<TypedSlot>,
        ) -> Option<()> {
            match view {
                AtomView::Add(_) => {
                    let (sub_free, sub_bound) = infer_typed_free_and_bound(view, matcher)?;
                    for bound in &sub_bound {
                        if counts.contains_key(bound) || !nested_bound.insert(bound.clone()) {
                            return None;
                        }
                    }
                    for typed_slot in sub_free {
                        if nested_bound.contains(&typed_slot) {
                            return None;
                        }
                        let count = counts.entry(typed_slot).or_insert(0);
                        *count += 1;
                        if *count > 2 {
                            return None;
                        }
                    }
                    Some(())
                }
                AtomView::Pow(_) => {
                    let mut has_explicit = false;
                    view.visitor(&mut |node| {
                        if matches!(matcher.classify(node), SlotMatch::Explicit(_)) {
                            has_explicit = true;
                            return false;
                        }
                        !InterfaceInference::is_opaque_call(node, matcher)
                    });
                    (!has_explicit).then_some(())
                }
                AtomView::Mul(product) => {
                    for factor in product.iter() {
                        collect_monomial_slots(factor, matcher, counts, nested_bound)?;
                    }
                    for bound in nested_bound.iter() {
                        if counts.contains_key(bound) {
                            return None;
                        }
                    }
                    Some(())
                }
                AtomView::Fun(function) => {
                    match matcher.classify(view) {
                        SlotMatch::Explicit(slot) => {
                            if function.get_nargs() != 2
                                || slot.is_concrete_index()
                                || slot.representation().wrapper().is_some()
                                || BmhvSpaces::is_open_index(slot.index())
                            {
                                return None;
                            }
                            let key = (
                                slot.representation().head(),
                                slot.dimension().to_owned(),
                                slot.index().to_owned(),
                            );
                            if nested_bound.contains(&key) {
                                return None;
                            }
                            let count = counts.entry(key).or_insert(0);
                            *count += 1;
                            if *count > 2 {
                                return None;
                            }
                            return Some(());
                        }
                        SlotMatch::Opaque => return Some(()),
                        SlotMatch::Other if InterfaceInference::is_opaque_call(view, matcher) => {
                            return Some(());
                        }
                        SlotMatch::Other => {}
                    }
                    for arg in function.iter() {
                        collect_monomial_slots(arg, matcher, counts, nested_bound)?;
                    }
                    Some(())
                }
                _ => Some(()),
            }
        }

        fn infer_typed_free_and_bound(
            view: AtomView<'_>,
            matcher: &mut SlotMatcher,
        ) -> Option<(Vec<TypedSlot>, HashSet<TypedSlot>)> {
            match view {
                AtomView::Add(sum) => {
                    let mut expected: Option<HashSet<TypedSlot>> = None;
                    let mut all_bound: HashSet<TypedSlot> = HashSet::new();
                    for term in sum.iter() {
                        let mut counts = HashMap::new();
                        let mut sub_bound = HashSet::new();
                        collect_monomial_slots(term, matcher, &mut counts, &mut sub_bound)?;
                        let mut free = HashSet::new();
                        for (slot, count) in counts {
                            if count == 1 {
                                free.insert(slot);
                            } else {
                                all_bound.insert(slot);
                            }
                        }
                        all_bound.extend(sub_bound);
                        if let Some(ref exp) = expected {
                            if *exp != free {
                                return None;
                            }
                        } else {
                            expected = Some(free);
                        }
                    }
                    let exp = expected.unwrap_or_default();
                    if exp.iter().any(|slot| all_bound.contains(slot)) {
                        return None;
                    }
                    Some((exp.into_iter().collect(), all_bound))
                }
                other => {
                    let mut counts = HashMap::new();
                    let mut all_bound = HashSet::new();
                    collect_monomial_slots(other, matcher, &mut counts, &mut all_bound)?;
                    let mut free = Vec::new();
                    for (slot, count) in counts {
                        if count == 1 {
                            if all_bound.contains(&slot) {
                                return None;
                            }
                            free.push(slot);
                        } else {
                            all_bound.insert(slot);
                        }
                    }
                    Some((free, all_bound))
                }
            }
        }

        let mut matcher = SlotMatcher::default();
        let mut payload_space: HashMap<Atom, (Symbol, Atom)> = HashMap::new();
        let mut invalid = false;
        view.visitor(&mut |part| {
            match matcher.classify(part) {
                SlotMatch::Explicit(slot) => {
                    let is_plain_slot = matches!(part, AtomView::Fun(f) if f.get_nargs() == 2);
                    if !is_plain_slot
                        || slot.is_concrete_index()
                        || slot.representation().wrapper().is_some()
                        || Self::is_open_index(slot.index())
                    {
                        invalid = true;
                        return false;
                    }
                    let index = slot.index().to_owned();
                    let space = (slot.representation().head(), slot.dimension().to_owned());
                    match payload_space.get(&index) {
                        Some(previous) if previous != &space => {
                            invalid = true;
                            return false;
                        }
                        None => {
                            payload_space.insert(index, space);
                        }
                        _ => {}
                    }
                    return false;
                }
                SlotMatch::Opaque => return false,
                SlotMatch::Other => {}
            }
            !InterfaceInference::is_opaque_call(part, &mut matcher)
        });
        if invalid {
            return None;
        }
        let (free_typed, _) = infer_typed_free_and_bound(view, &mut matcher)?;
        Some(free_typed.into_iter().map(|(_, _, index)| index).collect())
    }

    /// Evaluate a single `trace(...)` node in dot notation under this BMHV
    /// scheme using the bounded process-wide canonicalized word memo.
    ///
    /// Returns `None` if `trace` is not a `trace(...)` node, `settings` does
    /// not enable reduced BMHV trace evaluation for `self`, free-slot inference
    /// declines the node, reduction is incomplete, or any Dirac object remains.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings};
    /// use idenso::tensor::AlgebraSettings;
    /// use idenso::{bis, gamma, gamma5};
    /// use spenso::network::library::symbolic::ETS;
    /// use spenso::trace;
    /// use symbolica::atom::{Atom, AtomCore};
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("single_tr::d"), symbol!("single_tr::dh"))?;
    /// let hat = spaces.hat_rep();
    /// let (mu, nu) = (symbol!("single_tr::mu"), symbol!("single_tr::nu"));
    /// let word = trace!(bis!(4); [
    ///     gamma5!(),
    ///     gamma!(hat.to_symbolic([Atom::var(mu)])),
    ///     gamma5!(),
    ///     gamma!(hat.to_symbolic([Atom::var(nu)])),
    /// ]);
    /// let settings = AlgebraSettings {
    ///     gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
    ///     ..Default::default()
    /// };
    /// let value = spaces
    ///     .evaluate_single_trace(&word, &settings)
    ///     .expect("trace evaluates cleanly");
    /// let expected = Atom::num(4)
    ///     * ETS.metric_literal(
    ///         hat.to_symbolic([Atom::var(mu)]),
    ///         hat.to_symbolic([Atom::var(nu)]),
    ///     );
    /// assert_eq!(value.expand(), expected);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn evaluate_single_trace(&self, trace: &Atom, settings: &AlgebraSettings) -> Option<Atom> {
        let AtomView::Fun(function) = trace.as_view() else {
            return None;
        };
        if function.get_symbol() != SPENSO_TAG.trace {
            return None;
        }
        if !settings.gamma.is_some_and(|gamma| {
            gamma.output == GammaOutput::Reduced
                && gamma.evaluate_traces
                && gamma.scheme == GammaScheme::Bmhv(*self)
        }) {
            return None;
        }
        let free = Self::infer_word_free_indices(trace.as_view())?;
        let dummies = ParseState::<AbstractIndex>::default();
        dummies.reserve_indices(trace.as_view());
        let labels = SplitLabels::private(&dummies);
        self.evaluate_word_global(
            trace,
            &free,
            &labels,
            settings,
            WordKind::Trace,
            WordOutput::Dots,
        )
    }

    /// Evaluate a `trace(...)` function node directly inside
    /// [`SymbolicTensor::evaluate_closed_traces`], memoised in `memo` with fresh internal
    /// dummies allocated from `labels`.
    pub(crate) fn evaluate_trace_node(
        &self,
        node: AtomView<'_>,
        labels: &SplitLabels<'_>,
        memo: &WordMemo<'_>,
    ) -> Option<Atom> {
        let AtomView::Fun(function) = node else {
            return None;
        };
        if function.get_symbol() != SPENSO_TAG.trace {
            return None;
        }
        let free = Self::infer_word_free_indices(node)?;
        let key = node.to_owned();
        let known = memo.words.borrow().get(&key).cloned();
        match known {
            Some(Some(cached)) => self.fresh_internal_indices(&cached, &free, &[], labels),
            Some(None) => None,
            None => {
                let evaluated = self.evaluate_word_global(
                    &key,
                    &free,
                    labels,
                    memo.settings,
                    WordKind::Trace,
                    WordOutput::Raw,
                );
                memo.words.borrow_mut().insert(key, evaluated.clone());
                evaluated
            }
        }
    }

    /// Canonicalize all non-concrete unwrapped slot indices `< CANONICAL_LABEL`
    /// (free Lorentz indices, spinor endpoints, and un-canonicalized summed
    /// indices) to `CANONICAL_FREE_LABEL + k` and all distinct compact
    /// non-basis rank-one vectors to `CANON_VEC_SYM(k, mink(space))`. Opaque
    /// scalar data stays verbatim, here and in [`Self::restore_global_memo_value`].
    ///
    /// Returns `None` if any concrete component (`cind`/`find`), wrapped
    /// representation, fixed coordinate basis vector (`δ(cind(i), ..)`),
    /// reserved canonical-free label, `CANON_VEC_SYM` collision, or
    /// linear/symmetric/antisymmetric/slot-bearing rank-one vector is present.
    pub(crate) fn canonicalize_word_for_global_memo(
        &self,
        word: &Atom,
        free: &[Atom],
    ) -> Option<CanonicalWord> {
        let mut admissible = true;
        let mut matcher = SlotMatcher::default();
        let mut label_map: HashMap<Atom, i64> = HashMap::new();
        let mut label_restore: Vec<Atom> = Vec::new();
        let mut vec_map: HashMap<(Symbol, Vec<Atom>), i64> = HashMap::new();
        let mut vec_restore: Vec<(Symbol, Vec<Atom>)> = Vec::new();
        let canon_vec = *CANON_VEC_SYM;

        word.as_view().visitor(&mut |node| {
            if !admissible || InterfaceInference::is_opaque_call(node, &mut matcher) {
                return false;
            }
            if let AtomView::Fun(function) = node {
                let symbol = function.get_symbol();
                if symbol == canon_vec || Self::is_basis_vector(node) {
                    admissible = false;
                    return false;
                }
            }
            if let SlotMatch::Explicit(slot) = matcher.classify(node) {
                let is_plain_slot = matches!(node, AtomView::Fun(f) if f.get_nargs() == 2);
                if !is_plain_slot
                    || slot.is_concrete_index()
                    || slot.representation().wrapper().is_some()
                    || Self::is_open_index(slot.index())
                {
                    admissible = false;
                    return false;
                }
                let index = slot.index();
                if let Ok(value) = i64::try_from(index) {
                    if value >= CANONICAL_FREE_LABEL {
                        admissible = false;
                        return false;
                    }
                    if value >= CANONICAL_LABEL {
                        return false;
                    }
                }
                let owned = index.to_owned();
                if !label_map.contains_key(&owned) {
                    let canonical_id = CANONICAL_FREE_LABEL + label_restore.len() as i64;
                    label_map.insert(owned.clone(), canonical_id);
                    label_restore.push(owned);
                }
                return false;
            }
            if let AtomView::Fun(function) = node {
                let symbol = function.get_symbol();
                if symbol.has_tag(&SPENSO_TAG.rank1)
                    && function.get_nargs() >= 1
                    && self.vector_space(node).is_some()
                {
                    if symbol.is_linear() || symbol.is_symmetric() || symbol.is_antisymmetric() {
                        admissible = false;
                        return false;
                    }
                    let count = function.get_nargs();
                    let mut prefix_ok = true;
                    let mut prefix = Vec::with_capacity(count - 1);
                    for arg in function.iter().take(count - 1) {
                        let mut nested_matcher = SlotMatcher::default();
                        arg.visitor(&mut |sub| {
                            if InterfaceInference::is_opaque_call(sub, &mut nested_matcher) {
                                return false;
                            }
                            if matches!(nested_matcher.classify(sub), SlotMatch::Explicit(_)) {
                                prefix_ok = false;
                            }
                            if let AtomView::Fun(sub_fn) = sub
                                && sub_fn.get_symbol().has_tag(&SPENSO_TAG.rank1)
                            {
                                prefix_ok = false;
                            }
                            prefix_ok
                        });
                        if !prefix_ok {
                            admissible = false;
                            return false;
                        }
                        prefix.push(arg.to_owned());
                    }
                    let key = (symbol, prefix);
                    if !vec_map.contains_key(&key) {
                        let vec_id = vec_restore.len() as i64;
                        vec_map.insert(key.clone(), vec_id);
                        vec_restore.push(key);
                    }
                    return false;
                }
            }
            true
        });
        if !admissible {
            return None;
        }
        let canon_word = if label_map.is_empty() && vec_map.is_empty() {
            word.clone()
        } else {
            word.replace_map(|node, _, out| {
                let AtomView::Fun(function) = node else {
                    return;
                };
                if is_opaque_tree(node, &mut matcher) {
                    **out = node.to_owned();
                    return;
                }
                let symbol = function.get_symbol();
                if function.get_nargs() == 2 && symbol.has_tag(&SPENSO_TAG.representation) {
                    if let Some(&canonical_id) = label_map.get(&function.get(1).to_owned()) {
                        **out = FunctionBuilder::new(symbol)
                            .add_arg(function.get(0))
                            .add_arg(Atom::num(canonical_id))
                            .finish();
                    }
                    return;
                }
                if symbol.has_tag(&SPENSO_TAG.rank1)
                    && function.get_nargs() >= 1
                    && self.vector_space(node).is_some()
                {
                    let count = function.get_nargs();
                    let prefix: Vec<Atom> = function
                        .iter()
                        .take(count - 1)
                        .map(|arg| arg.to_owned())
                        .collect();
                    if let Some(&vec_id) = vec_map.get(&(symbol, prefix)) {
                        **out = FunctionBuilder::new(canon_vec)
                            .add_arg(Atom::num(vec_id))
                            .add_arg(function.get(count - 1))
                            .finish();
                    }
                }
            })
        };
        let canon_free: Vec<Atom> = free
            .iter()
            .map(|label| {
                label_map
                    .get(label)
                    .map_or_else(|| label.clone(), |&canonical_id| Atom::num(canonical_id))
            })
            .collect();
        Some(CanonicalWord {
            word: canon_word,
            free: canon_free,
            label_restore,
            vec_restore,
        })
    }

    fn restore_global_memo_value(
        value: &Atom,
        label_restore: &[Atom],
        vec_restore: &[(Symbol, Vec<Atom>)],
    ) -> Atom {
        if label_restore.is_empty() && vec_restore.is_empty() {
            return value.clone();
        }
        let canon_vec = *CANON_VEC_SYM;
        let mut matcher = SlotMatcher::default();
        value.replace_map(|node, _, out| {
            let AtomView::Fun(function) = node else {
                return;
            };
            if is_opaque_tree(node, &mut matcher) {
                **out = node.to_owned();
                return;
            }
            let symbol = function.get_symbol();
            if function.get_nargs() == 2 && symbol.has_tag(&SPENSO_TAG.representation) {
                if let Ok(value) = i64::try_from(function.get(1))
                    && value >= CANONICAL_FREE_LABEL
                    && let Some(original) =
                        label_restore.get((value - CANONICAL_FREE_LABEL) as usize)
                {
                    **out = FunctionBuilder::new(symbol)
                        .add_arg(function.get(0))
                        .add_arg(original.as_view())
                        .finish();
                }
                return;
            }
            if symbol == canon_vec
                && function.get_nargs() == 2
                && let Ok(value) = i64::try_from(function.get(0))
                && value >= 0
                && let Some((orig_sym, orig_prefix)) = vec_restore.get(value as usize)
            {
                let mut builder = FunctionBuilder::new(*orig_sym);
                for arg in orig_prefix {
                    builder = builder.add_arg(arg.as_view());
                }
                let port = Self::restore_global_memo_value(
                    &function.get(1).to_owned(),
                    label_restore,
                    vec_restore,
                );
                **out = builder.add_arg(port).finish();
            }
        })
    }

    /// Evaluate a word through the process-wide canonicalized `GLOBAL_WORD_MEMO`,
    /// allocating fresh internal dummies before restoring free labels so no
    /// internal dummy can collide with a caller's free label.
    pub(crate) fn evaluate_word_global(
        &self,
        word: &Atom,
        free: &[Atom],
        labels: &SplitLabels<'_>,
        settings: &AlgebraSettings,
        kind: WordKind,
        output: WordOutput,
    ) -> Option<Atom> {
        #[cfg(test)]
        let use_global = global_word_memo_enabled() && !word_memo_test_switch::is_global_disabled();
        #[cfg(not(test))]
        let use_global = global_word_memo_enabled();
        if !use_global {
            let raw = self.evaluate_word_raw(word, settings, kind, output)?;
            return self.fresh_internal_indices(&raw, free, &[], labels);
        }
        let Some(canonical) = self.canonicalize_word_for_global_memo(word, free) else {
            let raw = self.evaluate_word_raw(word, settings, kind, output)?;
            return self.fresh_internal_indices(&raw, free, &[], labels);
        };
        let key = GlobalWordKey {
            full: self.full(),
            hat: self.hat(),
            kind,
            output,
            settings: settings.clone(),
            word: canonical.word.clone(),
        };
        let cached = GLOBAL_WORD_MEMO
            .lock()
            .expect("global BMHV word memo lock poisoned")
            .get(&key)
            .cloned();
        let entry = match cached {
            Some(hit) => hit,
            None => {
                let evaluated = self.evaluate_word_raw(&canonical.word, settings, kind, output);
                Self::remember_global_word(key, evaluated)
            }
        };
        self.finish_global_memo_hit(entry.as_ref().as_ref()?, &canonical, labels)
    }

    /// Store the value of a missed word and return the stored one: the value of
    /// another thread if that finished first, or `evaluated` itself if it is
    /// too large to store. The lock is released on return, before any value is
    /// restored: rebuilding one runs normalization callbacks, which may
    /// evaluate words themselves.
    fn remember_global_word(key: GlobalWordKey, evaluated: Option<Atom>) -> Arc<Option<Atom>> {
        let bytes = key.word.as_view().get_byte_size()
            + evaluated
                .as_ref()
                .map_or(16, |atom| atom.as_view().get_byte_size())
            + 128;
        let value = Arc::new(evaluated);
        if bytes > GLOBAL_WORD_MEMO_CAP {
            return value;
        }
        let mut memo = GLOBAL_WORD_MEMO
            .lock()
            .expect("global BMHV word memo lock poisoned");
        // Recheck occupancy under the lock so concurrent misses never
        // double-charge bytes.
        if let Some(existing) = memo.get(&key) {
            return existing.clone();
        }
        if GLOBAL_WORD_MEMO_BYTES.load(Ordering::Relaxed) + bytes > GLOBAL_WORD_MEMO_CAP {
            memo.clear();
            GLOBAL_WORD_MEMO_BYTES.store(0, Ordering::Relaxed);
        }
        GLOBAL_WORD_MEMO_BYTES.fetch_add(bytes, Ordering::Relaxed);
        memo.insert(key, value.clone());
        value
    }

    fn finish_global_memo_hit(
        &self,
        canon_val: &Atom,
        canonical: &CanonicalWord,
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let fresh = self.fresh_internal_indices(
            canon_val,
            &canonical.free,
            &canonical.label_restore,
            labels,
        )?;
        Some(Self::restore_global_memo_value(
            &fresh,
            &canonical.label_restore,
            &canonical.vec_restore,
        ))
    }

    /// Evaluate a single isolated Dirac word, returning `None` if reduction is
    /// incomplete (`Capped` or `Deferred`) or leaves a residual Dirac object
    /// (outside a `chain` when `kind == WordKind::Chain`).
    fn evaluate_word_raw(
        &self,
        word: &Atom,
        settings: &AlgebraSettings,
        kind: WordKind,
        output: WordOutput,
    ) -> Option<Atom> {
        evaluate_word_raw_isolated(word, settings, kind, output)
    }

    /// Rename every internal explicit-slot index of `value` (any slot index not
    /// in `free`) to a fresh dummy from `labels`, or return `None` if an
    /// internal slot is wrapped or carries an index that is neither a variable
    /// nor a canonical label (`>= CANONICAL_LABEL`). Opaque scalar data stays
    /// verbatim.
    ///
    /// When `labels` carries free full slots from an enclosing contraction
    /// scope, an internal subspace dummy linked exclusively through `Π` to one
    /// or two restored free full slots reuses the scope's shared split label so
    /// identical reduced structures still merge across summands.
    pub(crate) fn fresh_internal_indices(
        &self,
        value: &Atom,
        free: &[Atom],
        label_restore: &[Atom],
        labels: &SplitLabels<'_>,
    ) -> Option<Atom> {
        let mut matcher = SlotMatcher::default();
        let mut order: Vec<InternalIndex> = Vec::new();
        let mut links: HashMap<InternalIndex, DummyLinkInfo> = HashMap::new();
        let mut valid = true;

        let classify_internal = |index: AtomView<'_>| -> Option<InternalIndex> {
            if matches!(index, AtomView::Var(_)) {
                Some(InternalIndex::Var(index.to_owned()))
            } else if let Ok(numeric) = i64::try_from(index)
                && numeric >= CANONICAL_LABEL
            {
                Some(InternalIndex::Canon(numeric))
            } else {
                None
            }
        };

        value.visitor(&mut |node| {
            if !valid {
                return false;
            }
            if let SlotMatch::Explicit(slot) = matcher.classify(node) {
                let index = slot.index();
                if !free.iter().any(|label| label.as_view() == index) {
                    let is_plain_slot = matches!(node, AtomView::Fun(f) if f.get_nargs() == 2);
                    if !is_plain_slot || slot.representation().wrapper().is_some() {
                        valid = false;
                        return false;
                    }
                    let Some(internal) = classify_internal(index) else {
                        valid = false;
                        return false;
                    };
                    let space = self.slot_parts(node).and_then(|(space, _)| space);
                    let entry = links.entry(internal.clone()).or_insert_with(|| {
                        order.push(internal);
                        DummyLinkInfo {
                            slot_space: Some(space),
                            proj_full_slots: Vec::new(),
                            shareable: labels.has_free(),
                        }
                    });
                    if entry.slot_space != Some(space) {
                        entry.slot_space = None;
                        entry.shareable = false;
                    }
                }
                return false;
            }
            !InterfaceInference::is_opaque_call(node, &mut matcher)
        });
        if !valid {
            return None;
        }
        if order.is_empty() {
            return Some(value.clone());
        }

        if labels.has_free() {
            value.visitor(&mut |node| {
                let Some((space, full, sub)) = self.embedding_parts(node) else {
                    return !InterfaceInference::is_opaque_call(node, &mut matcher);
                };
                let Some((Some(sub_space), sub_index)) = self.slot_parts(sub) else {
                    return true;
                };
                if free.iter().any(|label| label.as_view() == sub_index) {
                    return true;
                }
                let Some(internal) = classify_internal(sub_index) else {
                    return true;
                };
                let Some(info) = links.get_mut(&internal) else {
                    return true;
                };
                if sub_space != space {
                    info.shareable = false;
                    return true;
                }
                let Some((Some(LorentzSpace::Full), full_index)) = self.slot_parts(full) else {
                    info.shareable = false;
                    return true;
                };
                let restored_index = if label_restore.is_empty() {
                    full_index.to_owned()
                } else if let Ok(numeric) = i64::try_from(full_index)
                    && numeric >= CANONICAL_FREE_LABEL
                    && let Some(orig) = label_restore.get((numeric - CANONICAL_FREE_LABEL) as usize)
                {
                    orig.clone()
                } else {
                    info.shareable = false;
                    return true;
                };
                let restored_full = self.slot(LorentzSpace::Full, restored_index);
                if !info.proj_full_slots.contains(&restored_full) {
                    info.proj_full_slots.push(restored_full);
                }
                true
            });
        }

        let mut renamed_vars: HashMap<Atom, Atom> = HashMap::new();
        let mut renamed_canon: HashMap<i64, Atom> = HashMap::new();
        let mut used_shared: HashSet<SharedLabelKey> = HashSet::new();
        for internal in order {
            let info = &links[&internal];
            let replacement = if info.shareable
                && let Some(Some(space @ (LorentzSpace::Bar | LorentzSpace::Hat))) = info.slot_space
                && (1..=2).contains(&info.proj_full_slots.len())
            {
                let full_views: Vec<_> = info.proj_full_slots.iter().map(Atom::as_view).collect();
                if let Some(shared_key) = labels.shared_key(space, &full_views)
                    && used_shared.insert(shared_key)
                {
                    labels.joining(space, &full_views)
                } else {
                    labels.fresh()
                }
            } else {
                labels.fresh()
            };
            match internal {
                InternalIndex::Var(var) => {
                    renamed_vars.insert(var, replacement);
                }
                InternalIndex::Canon(numeric) => {
                    renamed_canon.insert(numeric, replacement);
                }
            }
        }

        Some(value.replace_map(|node, _, out| {
            let AtomView::Fun(function) = node else {
                return;
            };
            if is_opaque_tree(node, &mut matcher) {
                **out = node.to_owned();
                return;
            }
            if function.get_nargs() != 2
                || !function.get_symbol().has_tag(&SPENSO_TAG.representation)
            {
                return;
            }
            let index = function.get(1);
            let replacement = if matches!(index, AtomView::Var(_)) {
                renamed_vars.get(&index.to_owned())
            } else if !renamed_canon.is_empty()
                && let Ok(numeric) = i64::try_from(index)
            {
                renamed_canon.get(&numeric)
            } else {
                None
            };
            if let Some(new_index) = replacement {
                **out = FunctionBuilder::new(function.get_symbol())
                    .add_arg(function.get(0))
                    .add_arg(new_index.as_view())
                    .finish();
            }
        }))
    }

    /// The spinor slots, head, and Lorentz argument of a separate Dirac matrix
    /// with four-dimensional spinor slots: a gamma matrix, `gamma5`, or a
    /// chiral projector.
    fn separate_matrix(
        factor: AtomView<'_>,
    ) -> Option<(AtomView<'_>, AtomView<'_>, Symbol, Option<AtomView<'_>>)> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        let head = function.get_symbol();
        let mut arguments = function.iter();
        let (start, end) = (arguments.next()?, arguments.next()?);
        let argument = arguments.next();
        if arguments.next().is_some() {
            return None;
        }
        let known = if head == AGS.gamma {
            argument.is_some()
        } else {
            [AGS.gamma5, AGS.projp, AGS.projm].contains(&head) && argument.is_none()
        };
        (known && has_four_dimensional_spin_endpoints(start, end))
            .then_some((start, end, head, argument))
    }

    /// The other explicit slot of a metric `g(slot, other)` of the same space.
    fn metric_partner(
        &self,
        factor: AtomView<'_>,
        slot: AtomView<'_>,
        space: LorentzSpace,
    ) -> Option<Atom> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if function.get_symbol() != ETS.metric || function.get_nargs() != 2 {
            return None;
        }
        let mut arguments = function.iter();
        let (first, second) = (arguments.next()?, arguments.next()?);
        let other = if first == slot {
            second
        } else if second == slot {
            first
        } else {
            return None;
        };
        (other != slot
            && matches!(self.slot_parts(other), Some((Some(other_space), _)) if other_space == space))
            .then(|| other.to_owned())
    }

    /// Whether `factor` is a rank-one vector whose last argument is `slot`.
    fn vector_partner(factor: AtomView<'_>, slot: AtomView<'_>) -> bool {
        matches!(factor, AtomView::Fun(function)
            if function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                && function.iter().last() == Some(slot))
    }
}

/// Evaluate a single isolated Dirac word under `settings`, returning `None` if
/// reduction is incomplete (`Capped` or `Deferred`) or leaves a residual Dirac
/// object (outside a `chain` when `kind == WordKind::Chain`).
fn evaluate_word_raw_isolated(
    word: &Atom,
    settings: &AlgebraSettings,
    kind: WordKind,
    output: WordOutput,
) -> Option<Atom> {
    let (word, opaque_calls) = shield_opaque_calls(word);
    let tensor = SymbolicTensor::infer(word).ok()?;
    let reduced = tensor.simplify_algebra_isolated(settings).ok()?;
    if reduced.reduction_status() != ReductionStatus::Complete {
        return None;
    }
    let reduced = match output {
        WordOutput::Raw => reduced,
        WordOutput::Dots => reduced.to_dots().ok().unwrap_or(reduced),
    };
    let value = reduced.into_expression();
    let mut dirac = false;
    value.visitor(&mut |node| {
        if let AtomView::Fun(function) = node {
            let symbol = function.get_symbol();
            if kind == WordKind::Chain && symbol == SPENSO_TAG.chain {
                return false;
            }
            dirac |= [
                AGS.gamma,
                AGS.gammaconj,
                AGS.gammaadj,
                AGS.gamma5,
                AGS.projp,
                AGS.projm,
                AGS.gamma0,
                AGS.charge_conjugation,
                AGS.sigma,
            ]
            .contains(&symbol)
                || Larin::matrix_heads().contains(&symbol)
                || symbol == SPENSO_TAG.chain
                || symbol == SPENSO_TAG.trace;
        }
        !dirac
    });
    if dirac {
        return None;
    }
    if opaque_calls.is_empty() {
        return Some(value);
    }
    Some(value.replace_map(|node, _, out| {
        if let AtomView::Fun(function) = node
            && function.get_symbol() == SPENSO_TAG.pure_scalar
            && let Some(call) = usize::try_from(function.get(0))
                .ok()
                .and_then(|position| opaque_calls.get(position))
        {
            **out = call.clone();
        }
    }))
}

/// Replace every opaque scalar call of `word` by `pure_scalar(position)`, its
/// position in the returned list. The algebra, which also reduces arguments of
/// scalar functions, then leaves the data of the word verbatim. No other
/// `pure_scalar` call remains, since that head is opaque itself.
fn shield_opaque_calls(word: &Atom) -> (Atom, Vec<Atom>) {
    let mut calls: Vec<Atom> = Vec::new();
    let mut matcher = SlotMatcher::default();
    let shielded = word.replace_map(|node, _, out| {
        if InterfaceInference::is_opaque_call(node, &mut matcher) {
            let position = calls
                .iter()
                .position(|call| call.as_view() == node)
                .unwrap_or_else(|| {
                    calls.push(node.to_owned());
                    calls.len() - 1
                });
            **out = FunctionBuilder::new(SPENSO_TAG.pure_scalar)
                .add_arg(Atom::num(position))
                .finish();
        } else if !matches!(matcher.classify(node), SlotMatch::Other) {
            // A slot or representation owns its dimension and index.
            **out = node.to_owned();
        }
    });
    (shielded, calls)
}

/// Rename every internal explicit-slot index of `value` (any unwrapped,
/// non-concrete, non-open explicit slot index not in `free`) to a fresh dummy
/// allocated from `dummies`. Opaque scalar data stays verbatim.
fn freshen_internal_dummies(
    value: &Atom,
    free: &[Atom],
    dummies: &ParseState<AbstractIndex>,
) -> Option<Atom> {
    let mut matcher = SlotMatcher::default();
    let mut renamed: HashMap<Atom, Atom> = HashMap::new();
    let mut valid = true;
    value.visitor(&mut |node| {
        if !valid {
            return false;
        }
        if let SlotMatch::Explicit(slot) = matcher.classify(node) {
            let index = slot.index();
            if !free.iter().any(|label| label.as_view() == index) {
                let is_plain_slot = matches!(node, AtomView::Fun(f) if f.get_nargs() == 2);
                if !is_plain_slot
                    || slot.is_concrete_index()
                    || slot.representation().wrapper().is_some()
                    || BmhvSpaces::is_open_index(index)
                {
                    valid = false;
                    return false;
                }
                let owned = index.to_owned();
                renamed
                    .entry(owned)
                    .or_insert_with(|| dummies.fresh_index().to_atom());
            }
            return false;
        }
        !InterfaceInference::is_opaque_call(node, &mut matcher)
    });
    if !valid {
        return None;
    }
    if renamed.is_empty() {
        return Some(value.clone());
    }
    Some(value.replace_map(|node, _, out| {
        let AtomView::Fun(function) = node else {
            return;
        };
        if is_opaque_tree(node, &mut matcher) {
            **out = node.to_owned();
            return;
        }
        if function.get_nargs() != 2 || !function.get_symbol().has_tag(&SPENSO_TAG.representation) {
            return;
        }
        if let Some(new_index) = renamed.get(&function.get(1).to_owned()) {
            **out = FunctionBuilder::new(function.get_symbol())
                .add_arg(function.get(0))
                .add_arg(new_index.as_view())
                .finish();
        }
    }))
}

/// Extract `(start_spinor, end_spinor)` for a separate explicit-spinor
/// four-dimensional Dirac matrix (gamma, `gamma5`, chiral projectors, `gamma0`, or
/// Larin markers).
fn separate_dirac_trace_matrix(factor: AtomView<'_>) -> Option<(AtomView<'_>, AtomView<'_>)> {
    let AtomView::Fun(function) = factor else {
        return None;
    };
    let head = function.get_symbol();
    let nargs = function.get_nargs();
    if (head == AGS.gamma || head == Larin::axial_symbol()) && nargs == 3 {
        let (start, end) = (function.get(0), function.get(1));
        return has_four_dimensional_spin_endpoints(start, end).then_some((start, end));
    }
    if [AGS.gamma5, AGS.projp, AGS.projm, AGS.gamma0].contains(&head) && nargs == 2 {
        let (start, end) = (function.get(0), function.get(1));
        return has_four_dimensional_spin_endpoints(start, end).then_some((start, end));
    }
    if head == Larin::pseudoscalar_symbol() && nargs == 3 {
        let (start, end) = (function.get(1), function.get(2));
        return has_four_dimensional_spin_endpoints(start, end).then_some((start, end));
    }
    None
}

/// Evaluate every closed Dirac trace in `tensor` (both pre-collected
/// `trace(...)` nodes and explicit-spinor closed loops) to a fixed point under
/// the Dirac scheme in `settings`, leaving open chains, outer projections,
/// outer Levi-Civita tensors, `Pow(...)` subtrees, and opaque scalar data
/// untouched.
pub(crate) fn evaluate_closed_traces(
    tensor: &SymbolicTensor<PartialStructure>,
    settings: &AlgebraSettings,
    reserve_extra: Option<AtomView<'_>>,
) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
    let Some(gamma) = settings.gamma else {
        return Ok(tensor.clone());
    };
    if gamma.output != GammaOutput::Reduced || !gamma.evaluate_traces {
        return Ok(tensor.clone());
    }
    let bmhv = match gamma.scheme {
        GammaScheme::Bmhv(spaces) => Some(spaces),
        GammaScheme::FourDimensional
        | GammaScheme::AnticommutingGamma5Pairs
        | GammaScheme::Ndr
        | GammaScheme::Larin
        | GammaScheme::Kks => None,
    };
    let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
    if let Some(extra) = reserve_extra {
        dummies.reserve_indices(extra);
    }
    let bmhv_free = bmhv
        .map(|spaces| spaces.free_full_slots(tensor))
        .unwrap_or_default();
    let bmhv_labels = SplitLabels::new(&dummies, &bmhv_free);
    let bmhv_memo = bmhv.map(|_| WordMemo::new(settings).closed_only());
    let cache: RefCell<HashMap<Atom, Option<Atom>>> = RefCell::new(HashMap::new());
    let eval_trace = |trace_atom: &Atom| -> Option<Atom> {
        let free = BmhvSpaces::infer_word_free_indices(trace_atom.as_view())?;
        let known = cache.borrow().get(trace_atom).cloned();
        match known {
            Some(Some(cached)) => freshen_internal_dummies(&cached, &free, &dummies),
            Some(None) => None,
            None => {
                let raw = evaluate_word_raw_isolated(
                    trace_atom,
                    settings,
                    WordKind::Trace,
                    WordOutput::Raw,
                );
                let fresh = raw
                    .as_ref()
                    .and_then(|value| freshen_internal_dummies(value, &free, &dummies));
                cache.borrow_mut().insert(trace_atom.clone(), raw);
                fresh
            }
        }
    };
    let eval_closed_cycles = |factors: &[AtomView<'_>]| -> Option<Atom> {
        let matrices: Vec<_> = factors
            .iter()
            .enumerate()
            .filter_map(|(position, factor)| {
                separate_dirac_trace_matrix(*factor).map(|(start, end)| (position, start, end))
            })
            .collect();
        if matrices.is_empty() {
            return None;
        }
        let endpoints: Vec<_> = matrices
            .iter()
            .map(|&(_, start, end)| (start, end))
            .collect();
        let lines = SpinorLines::of(&endpoints, &SlotOccurrences::of(factors));
        let mut consumed = vec![false; factors.len()];
        let mut values = Atom::one();
        let mut evaluated = false;
        for cycle in lines.closed {
            let cycle_product = cycle
                .iter()
                .fold(Atom::one(), |acc, &at| acc * factors[matrices[at].0]);
            let Some(value) = eval_trace(&cycle_product) else {
                continue;
            };
            for &at in &cycle {
                consumed[matrices[at].0] = true;
            }
            values *= value;
            evaluated = true;
        }
        if !evaluated {
            return None;
        }
        let product = factors
            .iter()
            .zip(&consumed)
            .filter(|(_, consumed)| !**consumed)
            .fold(values, |product, (factor, _)| product * *factor);
        (BmhvSpaces::indexed_powers(product.as_view())
            <= factors
                .iter()
                .map(|factor| BmhvSpaces::indexed_powers(*factor))
                .sum::<usize>())
        .then_some(product)
    };
    let mut expression = tensor.expression.clone();
    let mut fixed: HashSet<Atom> = HashSet::new();
    let pass_term = |term: AtomView<'_>| -> Atom {
        let mut matcher = SlotMatcher::default();
        term.replace_map(|node, context, out| {
            // Never rewrite a trace or Dirac loop inside a `Pow`: fresh
            // internal dummies in the base would repeat across factors.
            // Opaque scalar data holds no Dirac matrices.
            if matches!(node, AtomView::Pow(_)) || is_opaque_tree(node, &mut matcher) {
                **out = node.to_owned();
                return;
            }
            let nested;
            let labels = if context.function_level == 0 {
                &bmhv_labels
            } else {
                nested = bmhv_labels.scoped();
                &nested
            };
            if let AtomView::Fun(function) = node
                && function.get_symbol() == SPENSO_TAG.trace
            {
                let rewritten = match (bmhv, bmhv_memo.as_ref()) {
                    (Some(spaces), Some(memo)) => spaces.evaluate_trace_node(node, labels, memo),
                    _ => eval_trace(&node.to_owned()),
                };
                if let Some(rewritten) = rewritten {
                    **out = rewritten;
                }
                return;
            }
            let factors = match node {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                AtomView::Fun(_) => vec![node],
                _ => return,
            };
            let rewritten = match (bmhv, bmhv_memo.as_ref()) {
                (Some(spaces), Some(memo)) => spaces
                    .full_cycles(&factors, labels)
                    .or_else(|| spaces.evaluate_dirac_words(&factors, labels, true, memo)),
                _ => eval_closed_cycles(&factors),
            };
            if let Some(rewritten) = rewritten {
                **out = rewritten;
            }
        })
    };
    loop {
        let next = match expression.as_view() {
            AtomView::Add(sum) => {
                let mut terms = Vec::with_capacity(sum.get_nargs());
                for term in sum.iter() {
                    let owned = term.to_owned();
                    if fixed.contains(&owned) {
                        terms.push(owned);
                        continue;
                    }
                    let rewritten = pass_term(term);
                    if rewritten == owned {
                        fixed.insert(owned);
                    }
                    terms.push(rewritten);
                }
                Atom::sum(terms)
            }
            view => pass_term(view),
        };
        if next == expression {
            break;
        }
        dummies.reserve_indices(next.as_view());
        expression = next;
    }
    tensor.with_identity_result(expression, None)
}

#[cfg(test)]
mod tests {
    use spenso::{
        network::tags::SPENSO_TAG,
        structure::representation::{LibraryRep, Minkowski, RepName},
    };
    use symbolica::{atom::Atom, symbol};

    use super::*;
    use crate::{representations::Bispinor, test_support::test_initialize};

    #[derive(Debug, Clone, Copy)]
    enum Kind {
        /// A full gamma matrix with a free index; with `pair`, the first two
        /// of these share their index (a contracted pair).
        FullSlot,
        FullSlash,
        Bar,
        Hat,
        Temporal,
        Chiral(Chirality),
    }

    const KINDS: [Kind; 8] = [
        Kind::FullSlot,
        Kind::FullSlash,
        Kind::Bar,
        Kind::Hat,
        Kind::Temporal,
        Kind::Chiral(Chirality::Gamma5),
        Kind::Chiral(Chirality::Plus),
        Kind::Chiral(Chirality::Minus),
    ];

    fn spaces() -> BmhvSpaces {
        BmhvSpaces::new(
            symbol!("bmhv_words_test::d"),
            symbol!("bmhv_words_test::dh"),
        )
        .unwrap()
    }

    fn letters(spaces: &BmhvSpaces, kinds: &[Kind], pair: bool) -> Vec<Letter> {
        let mut full_slots = 0;
        kinds
            .iter()
            .enumerate()
            .map(|(position, kind)| {
                let index = |name: &str| Atom::var(symbol!(&format!("bmhv_words_test::{name}")));
                let gamma = |space: LorentzSpace, name: String| Letter::Gamma {
                    space,
                    argument: spaces.slot(space, index(&name)),
                };
                match kind {
                    Kind::FullSlot => {
                        full_slots += 1;
                        if pair && full_slots <= 2 {
                            gamma(LorentzSpace::Full, "c".into())
                        } else {
                            gamma(LorentzSpace::Full, format!("m{position}"))
                        }
                    }
                    Kind::FullSlash => {
                        let vector = FunctionBuilder::new(
                            SPENSO_TAG
                                .rank_one_tensor_symbol(&format!("bmhv_words_test::p{position}")),
                        )
                        .add_arg(
                            LibraryRep::from(Minkowski {})
                                .to_symbolic([spaces.dimension(LorentzSpace::Full)]),
                        )
                        .finish();
                        Letter::Gamma {
                            space: LorentzSpace::Full,
                            argument: vector,
                        }
                    }
                    Kind::Bar => gamma(LorentzSpace::Bar, format!("b{position}")),
                    Kind::Hat => gamma(LorentzSpace::Hat, format!("h{position}")),
                    Kind::Temporal => Letter::Temporal,
                    Kind::Chiral(chirality) => Letter::Chiral(*chirality),
                }
            })
            .collect()
    }

    /// The traces of the leaves that `build` keeps, and whether a leaf was
    /// dropped by `order` (a vanishing product of projectors).
    fn surviving(
        spaces: &BmhvSpaces,
        letters: &[Letter],
        prune: Option<(TraceCounts, bool)>,
    ) -> (Vec<Atom>, bool) {
        let rep = Bispinor {}.new_rep(4).to_symbolic([]);
        let word = DiracWord::Trace(rep.as_view());
        let term = Term {
            coefficient: Atom::one(),
            tensors: Atom::one(),
            letters: letters.to_vec(),
        };
        let dummies = ParseState::<AbstractIndex>::default();
        let labels = SplitLabels::private(&dummies);
        let mut changed = false;
        let mut dropped = false;
        let mut kept = Vec::new();
        for leaf in spaces.split_full(term, &labels, &mut changed, prune) {
            match BmhvSpaces::order(leaf, &mut changed) {
                Some(ordered) => {
                    let value = BmhvSpaces::build(word, ordered);
                    if !value.is_zero() {
                        kept.push(value);
                    }
                }
                None => dropped = true,
            }
        }
        (kept, dropped)
    }

    fn check(spaces: &BmhvSpaces, kinds: &[Kind]) {
        for pair in [false, true] {
            if pair && kinds.iter().filter(|k| matches!(k, Kind::FullSlot)).count() < 2 {
                continue;
            }
            let letters = letters(spaces, kinds, pair);
            let counts = TraceCounts::of(&letters);
            let axial = BmhvSpaces::is_axial(&letters);
            let feasible = counts.feasible(axial);
            let (all, dropped) = surviving(spaces, &letters, None);
            // Sound: an infeasible word has no surviving leaf.
            assert!(
                feasible || all.is_empty(),
                "{kinds:?} (pair {pair}) pruned with {} surviving leaves",
                all.len()
            );
            // Exact unless a projector product vanishes inside `order`.
            if !dropped {
                assert_eq!(
                    feasible,
                    !all.is_empty(),
                    "{kinds:?} (pair {pair}): feasibility"
                );
            }
            // Pruning inside the split keeps every surviving leaf.
            let (pruned, _) = surviving(spaces, &letters, Some((counts, axial)));
            assert_eq!(pruned.len(), all.len(), "{kinds:?} (pair {pair})");
        }
    }

    /// The parity rule of `TraceCounts::feasible` against the leaves of the
    /// full barred-hatted split: every word of at most four letters, and a
    /// deterministic sample of longer words without projectors.
    #[test]
    fn trace_pruning_matches_the_surviving_leaves_of_the_split() {
        test_initialize();
        let spaces = spaces();
        let mut words: Vec<Vec<Kind>> = vec![vec![]];
        for _ in 0..4 {
            words = words
                .iter()
                .flat_map(|word| {
                    KINDS.iter().map(move |kind| {
                        let mut word = word.clone();
                        word.push(*kind);
                        word
                    })
                })
                .collect();
            for word in &words {
                check(&spaces, word);
            }
        }
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        for length in 5..=7 {
            for _ in 0..150 {
                let word: Vec<_> = (0..length)
                    .map(|_| {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        KINDS[(seed % 6) as usize]
                    })
                    .collect();
                check(&spaces, &word);
            }
        }
    }

    /// An axial trace with too few barred gammas in every leaf, and an odd
    /// trace, are dropped before the split; a feasible one is kept.
    #[test]
    fn infeasible_axial_traces_are_dropped_before_the_split() {
        test_initialize();
        let spaces = spaces();
        let g5 = Kind::Chiral(Chirality::Gamma5);
        for (kinds, expected) in [
            (
                vec![g5, Kind::FullSlot, Kind::FullSlot, Kind::Hat, Kind::Hat],
                false,
            ),
            (
                vec![g5, Kind::FullSlot, Kind::FullSlot, Kind::FullSlot],
                false,
            ),
            (
                vec![g5, Kind::Bar, Kind::Bar, Kind::FullSlot, Kind::FullSlash],
                true,
            ),
            (vec![Kind::FullSlot, Kind::Hat], true),
            (vec![Kind::FullSlot, Kind::Hat, Kind::Hat], false),
        ] {
            let letters = letters(&spaces, &kinds, false);
            let axial = BmhvSpaces::is_axial(&letters);
            assert_eq!(
                TraceCounts::of(&letters).feasible(axial),
                expected,
                "{kinds:?}"
            );
        }
        // A contracted full pair moves into one subspace together.
        let paired = letters(
            &spaces,
            &[g5, Kind::Bar, Kind::Bar, Kind::FullSlot, Kind::FullSlot],
            true,
        );
        assert!(TraceCounts::of(&paired).feasible(true));
        let paired = letters(
            &spaces,
            &[
                g5,
                Kind::Bar,
                Kind::FullSlot,
                Kind::FullSlot,
                Kind::FullSlash,
            ],
            true,
        );
        assert!(TraceCounts::of(&paired).feasible(true));
        let paired = letters(
            &spaces,
            &[
                g5,
                Kind::Hat,
                Kind::FullSlot,
                Kind::FullSlot,
                Kind::FullSlash,
            ],
            true,
        );
        assert!(!TraceCounts::of(&paired).feasible(true));
    }

    #[test]
    fn split_full_word_preserves_ordered_trace_wrapper() {
        test_initialize();
        let spaces = spaces();
        let rep = Bispinor {}.new_rep(4).to_symbolic([]);
        let full_mu = spaces.slot(LorentzSpace::Full, Atom::var(symbol!("bmhv_ord::mu")));
        let bar_nu = spaces.slot(LorentzSpace::Bar, Atom::var(symbol!("bmhv_ord::nu")));
        let ordered = shadowing::trace_ordered(rep, [gamma_factor(full_mu), gamma_factor(bar_nu)]);
        let dummies = ParseState::<AbstractIndex>::default();
        let labels = SplitLabels::private(&dummies);
        let split = spaces
            .split_full_word(ordered.as_view(), &labels, true)
            .expect("mixed full/bar ordered trace must split");
        let mut saw_ordered = false;
        let mut saw_cyclic = false;
        split.as_view().visitor(&mut |node| {
            if let AtomView::Fun(fun) = node
                && fun.get_symbol() == SPENSO_TAG.trace
            {
                if shadowing::is_ordered_trace(fun) {
                    saw_ordered = true;
                } else {
                    saw_cyclic = true;
                }
            }
            true
        });
        assert!(saw_ordered && !saw_cyclic, "split={split}");
    }
}
