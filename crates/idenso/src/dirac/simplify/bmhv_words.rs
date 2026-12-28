//! Canonical words of the BMHV scheme.
//!
//! A word that needs the scheme is split, ordered and (for a trace)
//! factorised in the order documented in `crate::dirac::bmhv`; the
//! existing kernels then reduce the barred and hatted blocks, which no rule of
//! one space ever crosses.

use spenso::{
    network::{library::symbolic::ETS, parsing::ParseState, tags::SPENSO_TAG},
    shadowing,
    structure::{
        abstract_index::{AIND_SYMBOLS, AbstractIndex},
        slot::ParseableAind,
    },
};
use std::{
    cell::RefCell,
    collections::HashMap,
    sync::{
        Arc, LazyLock, Mutex, OnceLock,
        atomic::{AtomicUsize, Ordering},
    },
};

use spenso::structure::{
    representation::RepName,
    slot::{SlotMatch, SlotMatcher},
};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, NamespacedSymbol, Symbol, SymbolBuilder};

use super::{
    DiracFactor, DiracWord, endpoint_factor, gamma_factor, has_four_dimensional_spin_endpoints,
    has_four_dimensional_trace_rep, is_minkowski_slot,
};
use crate::{
    dirac::{AGS, BmhvSpaces, LorentzSpace},
    representations::Bispinor,
    tensor::{AlgebraSettings, ReductionStatus, SymbolicTensor},
};

/// `gamma5` and the chiral projectors, the letters moved to the right end.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Chirality {
    Gamma5,
    Plus,
    Minus,
}

impl Chirality {
    /// The letter after moving it to the right of a barred matrix.
    fn past_barred(self) -> (i64, Self) {
        match self {
            Self::Gamma5 => (-1, Self::Gamma5),
            Self::Plus => (1, Self::Minus),
            Self::Minus => (1, Self::Plus),
        }
    }

    /// `self * other`, or `None` for `P± P∓ = 0`.
    fn times(self, other: Self) -> Option<(i64, Option<Self>)> {
        Some(match (self, other) {
            (Self::Gamma5, Self::Gamma5) => (1, None),
            (Self::Gamma5, Self::Plus) | (Self::Plus, Self::Gamma5) => (1, Some(Self::Plus)),
            (Self::Gamma5, Self::Minus) | (Self::Minus, Self::Gamma5) => (-1, Some(Self::Minus)),
            (Self::Plus, Self::Plus) => (1, Some(Self::Plus)),
            (Self::Minus, Self::Minus) => (1, Some(Self::Minus)),
            (Self::Plus, Self::Minus) | (Self::Minus, Self::Plus) => return None,
        })
    }

    fn atom(self) -> Atom {
        endpoint_factor(match self {
            Self::Gamma5 => AGS.gamma5,
            Self::Plus => AGS.projp,
            Self::Minus => AGS.projm,
        })
    }
}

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

/// `coefficient * tensors * word(letters)`.
#[derive(Debug, Clone)]
struct Term {
    coefficient: Atom,
    tensors: Atom,
    letters: Vec<Letter>,
}

/// The first canonical label of the summed indices of a memoised word: a
/// numeric abstract index, so that no symbol is created at run time (symbol
/// ids order Symbolica's terms).
const CANONICAL_LABEL: i64 = 1 << 40;

/// First canonical label for free slot indices and spinor endpoints inside the
/// process-wide `GLOBAL_WORD_MEMO` (disjoint from `CANONICAL_LABEL`).
const CANONICAL_FREE_LABEL: i64 = (1 << 40) + (1 << 30);

/// Private rank-1 tensor symbol used to canonicalize distinct compact vectors
/// (`p(i, mink(space)) -> v(k, mink(space))`) inside `GLOBAL_WORD_MEMO`.
static CANON_VEC_SYM: LazyLock<Symbol> = LazyLock::new(|| {
    SymbolBuilder::new(NamespacedSymbol::parse("idenso_bmhv_word_memo::v"))
        .with_tags([SPENSO_TAG.rank1.clone(), SPENSO_TAG.tensor.clone()])
        .build()
        .expect("canonical vector symbol")
});

/// Key for the process-wide BMHV Dirac word memo:
/// `(full_dim, hat_dim, closed, to_dots, settings_fingerprint, canonical_word)`.
type GlobalWordKey = (Symbol, Symbol, bool, bool, String, Atom);

static GLOBAL_WORD_MEMO: LazyLock<Mutex<HashMap<GlobalWordKey, Arc<Option<Atom>>>>> =
    LazyLock::new(|| Mutex::new(HashMap::new()));
static GLOBAL_WORD_MEMO_BYTES: AtomicUsize = AtomicUsize::new(0);
const GLOBAL_WORD_MEMO_CAP: usize = 64 << 20;

/// Strict fail-closed switch for `GAMMALOOP_BMHV_WORD_MEMO` (default `on`,
/// `0`/`off`/`false`/`no` disables the process-wide Dirac word memo for
/// reference runs; unknown values panic loudly).
pub fn global_word_memo_enabled() -> bool {
    static ENABLED: OnceLock<bool> = OnceLock::new();
    *ENABLED.get_or_init(|| {
        resolve_global_word_memo(std::env::var_os("GAMMALOOP_BMHV_WORD_MEMO").as_deref())
            .unwrap_or_else(|msg| panic!("{msg}"))
    })
}

/// THE resolver of `GAMMALOOP_BMHV_WORD_MEMO`: the value as an environment
/// holds it (`None`: unset, the default `on`) to whether the word memo is
/// enabled, or the message [`global_word_memo_enabled`] panics with. The
/// engine's own read and the run identity's record both resolve through it.
pub fn resolve_global_word_memo(raw: Option<&std::ffi::OsStr>) -> Result<bool, String> {
    let Some(raw) = raw else {
        return Ok(true);
    };
    let Some(raw) = raw.to_str() else {
        return Err("invalid non-UTF8 value for GAMMALOOP_BMHV_WORD_MEMO".to_owned());
    };
    match raw.trim().to_ascii_lowercase().as_str() {
        "1" | "on" | "true" | "yes" => Ok(true),
        "0" | "off" | "false" | "no" => Ok(false),
        other => Err(format!(
            "invalid GAMMALOOP_BMHV_WORD_MEMO={other:?}: expected on/off/1/0/true/false/yes/no"
        )),
    }
}

/// What a slot of a matrix becomes through its partner outside its word.
enum Resolved {
    /// Another slot (through a metric or embeddings).
    Slot(Atom),
    /// The slash of a rank-one vector.
    Slash(Atom),
}

/// The Dirac words met by one call of the BMHV algebra, each
/// evaluated once: the key is the word with its summed labels renamed in the
/// order of their first occurrence, the value its reduced form (`None` if the
/// word alone could not be reduced to a usable value).
pub(crate) struct WordMemo<'s> {
    settings: &'s AlgebraSettings,
    settings_fp: String,
    words: RefCell<HashMap<Atom, Option<Atom>>>,
    /// Evaluate closed words (traces) only; open chains are left as written.
    closed_only: bool,
}

impl<'s> WordMemo<'s> {
    pub(crate) fn new(settings: &'s AlgebraSettings) -> Self {
        Self {
            settings,
            settings_fp: format!("{settings:?}"),
            words: RefCell::new(HashMap::new()),
            closed_only: false,
        }
    }

    pub(crate) fn closed_only(mut self) -> Self {
        self.closed_only = true;
        self
    }

    /// The number of distinct words evaluated so far.
    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.words.borrow().len()
    }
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
        dummies: &ParseState<AbstractIndex>,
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
            let (rep, factors) = shadowing::trace_parts(function)?;
            (DiracWord::Trace(rep), factors)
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
        if let DiracWord::Trace(rep) = word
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
                && let Some(trace) = self.full_trace(&arguments, dummies)
            {
                return Some(trace);
            }
        }
        self.normalize_word(word, &factors, dummies)
    }

    /// Every Dirac matrix in `4 + dh`, for a gamma matrix outside a word: a full matrix with
    /// four-dimensional spinor slots, `gamma^mu = PiBar(mu, x) gammabar^x +
    /// PiHat(mu, y) gammahat^y` or `kslash = kbar-slash + khat-slash`, or `None`
    /// for any other factor. Separate matrices that the scheduler would join
    /// into a word (a trace written with explicit spinor indices) are split
    /// before it does, so the joined word carries no full matrix either. A
    /// closed cycle of separate full matrices alone never reaches this split:
    /// [`Self::full_cycles`] evaluates it first.
    pub(crate) fn split_full_gamma(
        &self,
        factor: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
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
                let sub = self.slot(space, dummies.fresh_index().to_atom());
                Self::embedding(space, argument.to_owned(), sub.clone()) * gamma(sub)
            } else {
                gamma(self.compact_vector_in(argument, space))
            }
        });
        let [bar, hat] = parts;
        Some(bar + hat)
    }

    /// Every Dirac matrix in `4 + dh`, for separate full matrices whose index
    /// meets its partner in the same product: a contracted pair of separate
    /// full matrices becomes a barred pair plus a hatted pair with the same
    /// label (`g = gbar + ghat`, the mixed terms vanish), and a full matrix
    /// contracted with a full rank-one vector becomes the barred plus the
    /// hatted slash, `gamma^mu k_mu = kbar-slash + khat-slash`. A full metric
    /// between the matrix and its partner is contracted first,
    /// `gamma^mu g_mu^nu = gamma^nu`. The value is that of
    /// [`Self::split_full_gamma`] followed by the contraction of the
    /// embeddings, without the embeddings, their fresh dummies and the passes
    /// that absorb them. `None` if no full matrix of the product has such a
    /// partner (an index that occurs other than exactly twice is left alone).
    ///
    /// The pair gets a new name in each subspace: its old label can stand in the barred or in the hatted space already,
    /// for another sum.
    pub(crate) fn split_full_partners(
        &self,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        if !factors
            .iter()
            .any(|factor| self.full_gamma_slot(*factor).is_some())
        {
            return None;
        }
        let mut factors: Vec<Atom> = factors.iter().map(|factor| factor.to_owned()).collect();
        let occurrences = |factors: &[Atom], needle: AtomView<'_>| {
            let mut count = 0;
            for factor in factors {
                factor.visitor(&mut |node| {
                    if node == needle {
                        count += 1;
                        false
                    } else {
                        true
                    }
                });
            }
            count
        };
        // Full metrics next to a separate full matrix: gamma^mu g_mu^nu = gamma^nu.
        let mut changed = false;
        'metrics: loop {
            for at in 0..factors.len() {
                let Some(slot) = self.full_gamma_slot(factors[at].as_view()) else {
                    continue;
                };
                if occurrences(&factors[..], slot.as_view()) != 2 {
                    continue;
                }
                let Some((metric, other)) =
                    factors.iter().enumerate().find_map(|(position, factor)| {
                        self.full_metric_partner(factor.as_view(), slot.as_view())
                            .map(|other| (position, other))
                    })
                else {
                    continue;
                };
                factors[at] = Self::with_last_argument(factors[at].as_view(), other);
                let _ = factors.remove(metric);
                changed = true;
                continue 'metrics;
            }
            break;
        }
        let gamma = |start: AtomView<'_>, end: AtomView<'_>, argument: Atom| {
            FunctionBuilder::new(AGS.gamma)
                .add_arg(start)
                .add_arg(end)
                .add_arg(argument)
                .finish()
        };
        let mut used = vec![false; factors.len()];
        let mut splits = Atom::one();
        for position in 0..factors.len() {
            let Some((start, end, argument)) = self.full_gamma_parts(factors[position].as_view())
            else {
                continue;
            };
            let Some((_, index)) = self.slot_parts(argument) else {
                continue;
            };
            if used[position] || occurrences(&factors[..], argument) != 2 {
                continue;
            }
            let partner = (0..factors.len()).find(|&other| {
                other != position
                    && !used[other]
                    && self
                        .full_gamma_parts(factors[other].as_view())
                        .is_some_and(|(_, _, other_argument)| other_argument == argument)
            });
            if partner.is_some() && crate::index_watch::word_powers::is_on() {
                crate::index_watch::word_powers::pair_split(&factors, argument, index);
            }
            let split = if let Some(other) = partner {
                let (other_start, other_end, _) =
                    self.full_gamma_parts(factors[other].as_view()).unwrap();
                used[other] = true;
                Atom::add_many([LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
                    let slot = self.slot(space, dummies.fresh_index().to_atom());
                    gamma(start, end, slot.clone()) * gamma(other_start, other_end, slot)
                }))
            } else if let Some(vector) = (0..factors.len()).find(|&other| {
                !used[other]
                    && matches!(factors[other].as_view(), AtomView::Fun(function)
                        if function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                            && function.iter().last() == Some(argument))
            }) {
                used[vector] = true;
                Atom::add_many([LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
                    gamma(
                        start,
                        end,
                        self.compact_vector_in(factors[vector].as_view(), space),
                    )
                }))
            } else {
                continue;
            };
            used[position] = true;
            splits *= split;
        }
        (changed || used.iter().any(|used| *used)).then(|| {
            factors
                .iter()
                .zip(&used)
                .filter(|(_, used)| !**used)
                .fold(splits, |product, (factor, _)| product * factor)
        })
    }

    /// The explicit abstract full slot of a separate full gamma matrix.
    fn full_gamma_slot(&self, factor: AtomView<'_>) -> Option<Atom> {
        let (_, _, argument) = self.full_gamma_parts(factor)?;
        self.slot_parts(argument)?;
        Some(argument.to_owned())
    }

    /// The other slot of a full metric `g(slot, other)` (or `g(other, slot)`)
    /// whose other slot is an explicit full slot different from `slot`.
    fn full_metric_partner(&self, factor: AtomView<'_>, slot: AtomView<'_>) -> Option<Atom> {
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
        (other != slot && matches!(self.slot_parts(other), Some((Some(LorentzSpace::Full), _))))
            .then(|| other.to_owned())
    }

    /// Every Dirac word of separate matrices in one product (a fermion trace
    /// or an open fermion line written with explicit spinor indices: gamma
    /// matrices of any of the three spaces, `gamma5`, projectors) replaced by
    /// its value, computed by this algebra on the word alone once per distinct
    /// word of the call (`memo`): a trace by its Dirac-free value, an open
    /// line of two or more matrices by its canonical chains. Before the word is
    /// formed, the slot of a matrix is carried through its partner outside
    /// the word: a metric of its space, an embedding whose full port it is
    /// (`gamma^mu PiBar(mu, x) = gammabar^x`), a pair of embeddings of one
    /// space joined at their full port (`PiBar(mu, x) PiBar(mu, y) = gbar^xy`),
    /// and a rank-one vector, which makes the slash of that vector. The labels
    /// summed inside the word are renamed canonically (numeric labels from
    /// `CANONICAL_LABEL`) for the memo key; every index of the memoised value
    /// that is not a free label or a spinor end of the word gets a fresh dummy
    /// at each use. `None` if no word of the product has a usable value.
    pub(crate) fn evaluate_dirac_words(
        &self,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
        memo: &WordMemo<'_>,
    ) -> Option<Atom> {
        let matrices: Vec<_> = factors
            .iter()
            .enumerate()
            .filter_map(|(position, factor)| {
                self.separate_matrix(*factor)
                    .map(|(start, end, head, argument)| (position, start, end, head, argument))
            })
            .collect();
        if matrices.is_empty() {
            return None;
        }
        let mut slot_counts: Vec<(AtomView<'_>, usize)> = Vec::with_capacity(factors.len() * 2);
        for factor in factors {
            factor.visitor(&mut |node| {
                if let AtomView::Fun(f) = node
                    && f.get_symbol().has_tag(&SPENSO_TAG.representation)
                {
                    if let Some((_, c)) = slot_counts.iter_mut().find(|(k, _)| *k == node) {
                        *c += 1;
                    } else {
                        slot_counts.push((node, 1));
                    }
                    return false;
                }
                true
            });
        }
        let occurrences = |needle: AtomView<'_>| {
            slot_counts
                .iter()
                .find(|(k, _)| *k == needle)
                .map_or(0, |(_, c)| *c)
        };
        // The matrix after each matrix: the one whose start is its end, when
        // that spinor index occurs nowhere else.
        let next: Vec<Option<usize>> = matrices
            .iter()
            .map(|matrix| {
                if occurrences(matrix.2) != 2 {
                    return None;
                }
                let mut after = matrices
                    .iter()
                    .enumerate()
                    .filter(|(_, other)| other.1 == matrix.2)
                    .map(|(at, _)| at);
                let first = after.next()?;
                after.next().is_none().then_some(first)
            })
            .collect();
        let mut has_previous = vec![false; matrices.len()];
        for &after in next.iter().flatten() {
            has_previous[after] = true;
        }
        // Open lines from their first matrix, then the closed loops left.
        let mut used = vec![false; matrices.len()];
        let mut words: Vec<(Vec<usize>, bool)> = Vec::new();
        for first in 0..matrices.len() {
            if has_previous[first] {
                continue;
            }
            let mut line = vec![first];
            used[first] = true;
            let mut current = first;
            while let Some(after) = next[current].filter(|after| !used[*after]) {
                line.push(after);
                used[after] = true;
                current = after;
            }
            words.push((line, false));
        }
        for first in 0..matrices.len() {
            if used[first] {
                continue;
            }
            let mut cycle = vec![first];
            used[first] = true;
            let mut current = first;
            let closed = loop {
                match next[current] {
                    Some(after) if after == first => break true,
                    Some(after) if !used[after] => {
                        cycle.push(after);
                        used[after] = true;
                        current = after;
                    }
                    _ => break false,
                }
            };
            if closed {
                words.push((cycle, true));
            }
        }
        let mut consumed = vec![false; factors.len()];
        let mut values = Atom::one();
        let mut evaluated = false;
        for (word, closed) in words {
            if !closed && (word.len() < 2 || memo.closed_only) {
                continue;
            }
            let in_word = |position: usize| word.iter().any(|&m| matrices[m].0 == position);
            // The letters, with partners outside the word resolved.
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
                    .expect("gamma matrices have an argument")
                    .to_owned();
                while let Some(space) = self
                    .slot_parts(argument.as_view())
                    .and_then(|(space, _)| space)
                {
                    if occurrences(argument.as_view()) != 2
                        || word.iter().any(|&other| {
                            other != at && matrices[other].4 == Some(argument.as_view())
                        })
                    {
                        break;
                    }
                    let free_factor = |position: usize| {
                        !consumed[position] && !partners.contains(&position) && !in_word(position)
                    };
                    let Some((through, resolved)) = (0..factors.len())
                        .filter(|&position| free_factor(position))
                        .find_map(|position| {
                            self.slot_partner(factors, position, argument.as_view(), space)
                                .filter(|(through, _)| {
                                    through.iter().all(|&other| free_factor(other))
                                })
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
                    admissible &= space.is_some() && !concrete;
                } else {
                    admissible &= self.vector_space(argument.as_view()).is_some();
                }
                arguments.push(Some(argument));
            }
            if !admissible {
                continue;
            }
            // Summed labels (the same slot twice in the word, nowhere else)
            // renamed in order of first occurrence; free labels kept.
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
                // A label in the range of the canonical labels is never renamed.
                if i64::try_from(index.as_view()).is_ok_and(|label| label >= CANONICAL_LABEL) {
                    admissible = false;
                }
                let same: Vec<_> = arguments
                    .iter()
                    .filter(|other| slot_of(other).as_ref() == Some(&index))
                    .collect();
                match same.as_slice() {
                    [_] => free.push(index),
                    [first, second]
                        if first == second
                            && occurrences(first.as_ref().unwrap().as_view()) == 2 =>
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
            let key = if closed {
                DiracWord::Trace(rep.as_view()).build(letters)
            } else {
                let (start, end) = (matrices[word[0]].1, matrices[*word.last().unwrap()].2);
                for end in [start, end] {
                    if let Some(index) = Self::spinor_index(end) {
                        free.push(index);
                    }
                }
                DiracWord::Chain(start, end).build(letters)
            };
            let known = memo.words.borrow().get(&key).cloned();
            let value = match known {
                Some(Some(val)) => Self::fresh_internal_indices(&val, &free, dummies),
                Some(None) => None,
                None => {
                    let computed =
                        self.evaluate_word_fresh(&key, &free, dummies, memo, closed, false);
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
    /// the factors it consumes): the other slot of a metric of its space; the
    /// subspace port of an embedding whose full port the slot is; the other
    /// subspace port of a pair of embeddings of one space whose full ports
    /// meet (the full port occurring nowhere else); or the slash of a
    /// rank-one vector. `None` if the factor is no such partner.
    fn slot_partner(
        &self,
        factors: &[AtomView<'_>],
        position: usize,
        slot: AtomView<'_>,
        space: LorentzSpace,
    ) -> Option<(Vec<usize>, Resolved)> {
        let factor = factors[position];
        if let Some(other) = self.metric_partner(factor, slot, space) {
            return Some((vec![position], Resolved::Slot(other)));
        }
        if Self::vector_partner(factor, slot) {
            return Some((
                vec![position],
                Resolved::Slash(self.compact_vector_in(factor, space)),
            ));
        }
        let (embedded, full, sub) = self.embedding_parts(factor)?;
        // The other end must stand in the subspace of the embedding. With a full slot there the projection would be lost:
        // such a factor is no partner, the tensor rules take it. One in the other subspace is refused by them.
        let inside = |port: AtomView<'_>| match (self.vector_space(port), self.port_space(port)) {
            (Some(LorentzSpace::Full), _) => Some(self.compact_vector_in(port, embedded)),
            (_, Some(space)) => (space == embedded).then(|| port.to_owned()),
            // a port in no space of the scheme, or none
            (_, None) => Some(port.to_owned()),
        };
        if full == slot && space == LorentzSpace::Full {
            return Some((vec![position], Resolved::Slot(inside(sub)?)));
        }
        if sub != slot
            || self.is_opposite_port(embedded, sub)
            || !matches!(self.slot_parts(full), Some((Some(LorentzSpace::Full), _)))
        {
            return None;
        }
        let mut count = 0;
        let mut pair = None;
        for (other, candidate) in factors.iter().enumerate() {
            candidate.visitor(&mut |node| {
                if node == full {
                    count += 1;
                    false
                } else {
                    true
                }
            });
            if other != position
                && let Some((other_space, other_full, other_sub)) = self.embedding_parts(*candidate)
                && other_full == full
            {
                pair = Some((other, other_space, other_sub));
            }
        }
        let (other, other_space, other_sub) = pair?;
        if count != 2 || other_space != embedded || other_sub == slot {
            return None;
        }
        Some((vec![position, other], Resolved::Slot(inside(other_sub)?)))
    }

    /// The index of an explicit spinor slot.
    fn spinor_index(slot: AtomView<'_>) -> Option<Atom> {
        let SlotMatch::Explicit(slot) = SlotMatcher::default().classify(slot) else {
            return None;
        };
        Some(slot.index().to_owned())
    }

    /// The number of powers with a slot in their base among the factors of
    /// `atom` (`atom` itself if it is not a product).
    fn indexed_powers(atom: AtomView<'_>) -> usize {
        let indexed_power = |factor: AtomView<'_>| {
            let AtomView::Pow(power) = factor else {
                return false;
            };
            let mut matcher = SlotMatcher::default();
            let mut slot = false;
            power.get_base_exp().0.visitor(&mut |node| {
                slot |= matches!(matcher.classify(node), SlotMatch::Explicit(_));
                !slot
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

    /// Typed per-summand free-slot inference for a single trace / word node:
    /// declines concrete component markers (`cind`/`find`), rejects
    /// multiplicity > 2 in any summand, declines mismatched free typed slots
    /// across `Add` summands, declines bare index payloads reused across
    /// distinct `(representation, dimension)` spaces, and declines any
    /// summand-local bound index inside a nested `Add` that is reused outside
    /// that `Add` (e.g. by a spectator factor) so free/bound ports can never
    /// silently alias across scopes.
    fn infer_word_free_indices(view: AtomView<'_>) -> Option<Vec<Atom>> {
        type TypedSlot = (Symbol, Atom, Atom);

        fn collect_monomial_slots(
            v: AtomView<'_>,
            matcher: &mut SlotMatcher,
            counts: &mut HashMap<TypedSlot, usize>,
            nested_bound: &mut std::collections::HashSet<TypedSlot>,
        ) -> Option<()> {
            match v {
                AtomView::Add(_) => {
                    let (sub_free, sub_bound) = infer_typed_free_and_bound(v, matcher)?;
                    // A label bound inside a nested `Add` must never collide with
                    // any label already seen in sibling factors or another nested `Add`.
                    for b in &sub_bound {
                        if counts.contains_key(b) || !nested_bound.insert(b.clone()) {
                            return None;
                        }
                    }
                    for typed_slot in sub_free {
                        if nested_bound.contains(&typed_slot) {
                            return None;
                        }
                        let c = counts.entry(typed_slot).or_insert(0);
                        *c += 1;
                        if *c > 2 {
                            return None;
                        }
                    }
                    Some(())
                }
                AtomView::Pow(_) => {
                    let mut has_explicit = false;
                    v.visitor(&mut |n| {
                        if matches!(matcher.classify(n), SlotMatch::Explicit(_)) {
                            has_explicit = true;
                            return false;
                        }
                        true
                    });
                    (!has_explicit).then_some(())
                }
                AtomView::Mul(m) => {
                    for f in m.iter() {
                        collect_monomial_slots(f, matcher, counts, nested_bound)?;
                    }
                    // Also reject if any later sibling factor reused a label
                    // locally bound inside an earlier nested `Add`.
                    for b in nested_bound.iter() {
                        if counts.contains_key(b) {
                            return None;
                        }
                    }
                    Some(())
                }
                AtomView::Fun(f) => {
                    if let SlotMatch::Explicit(slot) = matcher.classify(v) {
                        if slot.is_concrete_index() || slot.representation().wrapper().is_some() {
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
                        let c = counts.entry(key).or_insert(0);
                        *c += 1;
                        if *c > 2 {
                            return None;
                        }
                        return Some(());
                    }
                    for arg in f.iter() {
                        collect_monomial_slots(arg, matcher, counts, nested_bound)?;
                    }
                    Some(())
                }
                _ => Some(()),
            }
        }

        fn infer_typed_free_and_bound(
            v: AtomView<'_>,
            matcher: &mut SlotMatcher,
        ) -> Option<(Vec<TypedSlot>, std::collections::HashSet<TypedSlot>)> {
            match v {
                AtomView::Add(a) => {
                    let mut expected: Option<std::collections::HashSet<TypedSlot>> = None;
                    let mut all_bound: std::collections::HashSet<TypedSlot> =
                        std::collections::HashSet::new();
                    for t in a.iter() {
                        let mut counts = HashMap::new();
                        let mut sub_bound = std::collections::HashSet::new();
                        collect_monomial_slots(t, matcher, &mut counts, &mut sub_bound)?;
                        let mut free = std::collections::HashSet::new();
                        for (k, c) in counts {
                            if c == 1 {
                                free.insert(k);
                            } else {
                                all_bound.insert(k);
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
                    if exp.iter().any(|k| all_bound.contains(k)) {
                        return None;
                    }
                    Some((exp.into_iter().collect(), all_bound))
                }
                other => {
                    let mut counts = HashMap::new();
                    let mut all_bound = std::collections::HashSet::new();
                    collect_monomial_slots(other, matcher, &mut counts, &mut all_bound)?;
                    let mut free = Vec::new();
                    for (k, c) in counts {
                        if c == 1 {
                            if all_bound.contains(&k) {
                                return None;
                            }
                            free.push(k);
                        } else {
                            all_bound.insert(k);
                        }
                    }
                    Some((free, all_bound))
                }
            }
        }

        let mut matcher = SlotMatcher::default();
        // Also ensure no bare index payload is shared across two distinct (representation,
        // dimension) spaces anywhere in `view`.
        let mut payload_space: HashMap<Atom, (Symbol, Atom)> = HashMap::new();
        let mut space_collision = false;
        let mut has_concrete = false;
        view.visitor(&mut |part| {
            if let SlotMatch::Explicit(slot) = matcher.classify(part) {
                if slot.is_concrete_index() || slot.representation().wrapper().is_some() {
                    has_concrete = true;
                    return false;
                }
                let idx = slot.index().to_owned();
                let sp = (slot.representation().head(), slot.dimension().to_owned());
                match payload_space.get(&idx) {
                    Some(prev) if prev != &sp => {
                        space_collision = true;
                        return false;
                    }
                    None => {
                        payload_space.insert(idx, sp);
                    }
                    _ => {}
                }
                return false;
            }
            true
        });
        if has_concrete || space_collision {
            return None;
        }
        let (free_typed, _) = infer_typed_free_and_bound(view, &mut matcher)?;
        Some(free_typed.into_iter().map(|(_, _, idx)| idx).collect())
    }

    /// Evaluate a single `SPENSO_TAG.trace(...)` node (already cooked) with
    /// this BMHV algebra and `.to_dots()`, returning `None` if capped or if any
    /// Dirac symbol remains. Uses the process-wide canonicalized
    /// `GLOBAL_WORD_MEMO` so identical trace templates across pairings, nodes,
    /// and graphs evaluate only once.
    pub fn evaluate_single_trace(
        &self,
        trace: &Atom,
        settings: &AlgebraSettings,
    ) -> Option<Atom> {
        let free = Self::infer_word_free_indices(trace.as_view())?;
        let dummies = ParseState::<AbstractIndex>::default();
        dummies.reserve_indices(trace.as_view());
        let settings_fp = format!("{settings:?}");
        self.evaluate_word_global(trace, &free, &dummies, settings, &settings_fp, true, true)
    }

    /// Evaluate a `SPENSO_TAG.trace(...)` function node directly inside
    /// `evaluate_closed_traces`, memoised in `memo` and with fresh internal
    /// dummies allocated from `dummies`.
    pub(crate) fn evaluate_trace_node(
        &self,
        node: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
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
            Some(Some(v)) => Self::fresh_internal_indices(&v, &free, dummies),
            Some(None) => None,
            None => {
                let v = self.evaluate_word_fresh(&key, &free, dummies, memo, true, false);
                memo.words.borrow_mut().insert(key, v.clone());
                v
            }
        }
    }

    /// Canonicalize all non-concrete slot indices `< CANONICAL_LABEL` (free
    /// Lorentz indices, spinor endpoints, and un-canonicalized summed indices)
    /// to `CANONICAL_FREE_LABEL + k` and all distinct compact rank-1 vectors to
    /// `CANON_VEC_SYM(k, mink(space))`, returning `(canon_word, canon_free,
    /// label_restore, vec_restore)`. Returns `None` if any concrete index
    /// (`cind`/`find`), reserved canonical-free label, or unusual vector form
    /// is present.
    fn canonicalize_word_for_global_memo(
        &self,
        word: &Atom,
        free: &[Atom],
    ) -> Option<(Atom, Vec<Atom>, Vec<Atom>, Vec<(Symbol, Vec<Atom>)>)> {
        let mut admissible = true;
        let mut matcher = SlotMatcher::default();
        let mut label_map: HashMap<Atom, i64> = HashMap::new();
        let mut label_restore: Vec<Atom> = Vec::new();
        let mut vec_map: HashMap<(Symbol, Vec<Atom>), i64> = HashMap::new();
        let mut vec_restore: Vec<(Symbol, Vec<Atom>)> = Vec::new();
        let canon_vec = *CANON_VEC_SYM;

        word.as_view().visitor(&mut |node| {
            if !admissible {
                return false;
            }
            if let AtomView::Fun(f) = node
                && f.get_symbol() == canon_vec
            {
                admissible = false;
                return false;
            }
            if let SlotMatch::Explicit(slot) = matcher.classify(node) {
                if slot.is_concrete_index() || slot.representation().wrapper().is_some() {
                    admissible = false;
                    return false;
                }
                let idx = slot.index();
                if let Ok(v) = i64::try_from(idx) {
                    if v >= CANONICAL_FREE_LABEL {
                        admissible = false;
                        return false;
                    }
                    if v >= CANONICAL_LABEL {
                        return false;
                    }
                }
                let owned = idx.to_owned();
                if !label_map.contains_key(&owned) {
                    let cid = CANONICAL_FREE_LABEL + label_restore.len() as i64;
                    label_map.insert(owned.clone(), cid);
                    label_restore.push(owned);
                }
                return false;
            }
            if let AtomView::Fun(f) = node {
                let sym = f.get_symbol();
                if sym.has_tag(&SPENSO_TAG.rank1)
                    && f.get_nargs() >= 1
                    && self.vector_space(node).is_some()
                {
                    if sym.is_linear() || sym.is_symmetric() || sym.is_antisymmetric() {
                        admissible = false;
                        return false;
                    }
                    let n = f.get_nargs();
                    let mut prefix_ok = true;
                    let mut prefix = Vec::with_capacity(n - 1);
                    for a in f.iter().take(n - 1) {
                        let mut m2 = SlotMatcher::default();
                        a.visitor(&mut |sub| {
                            if matches!(m2.classify(sub), SlotMatch::Explicit(_)) {
                                prefix_ok = false;
                            }
                            if let AtomView::Fun(sf) = sub
                                && sf.get_symbol().has_tag(&SPENSO_TAG.rank1)
                            {
                                prefix_ok = false;
                            }
                            prefix_ok
                        });
                        if !prefix_ok {
                            admissible = false;
                            return false;
                        }
                        prefix.push(a.to_owned());
                    }
                    let key = (sym, prefix);
                    if !vec_map.contains_key(&key) {
                        let vid = vec_restore.len() as i64;
                        vec_map.insert(key.clone(), vid);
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
                let AtomView::Fun(f) = node else {
                    return;
                };
                let sym = f.get_symbol();
                if f.get_nargs() == 2 && sym.has_tag(&SPENSO_TAG.representation) {
                    if let Some(&cid) = label_map.get(&f.get(1).to_owned()) {
                        **out = FunctionBuilder::new(sym)
                            .add_arg(f.get(0))
                            .add_arg(Atom::num(cid))
                            .finish();
                    }
                    return;
                }
                if sym.has_tag(&SPENSO_TAG.rank1)
                    && f.get_nargs() >= 1
                    && self.vector_space(node).is_some()
                {
                    let n = f.get_nargs();
                    let prefix: Vec<Atom> = f.iter().take(n - 1).map(|a| a.to_owned()).collect();
                    if let Some(&vid) = vec_map.get(&(sym, prefix)) {
                        **out = FunctionBuilder::new(canon_vec)
                            .add_arg(Atom::num(vid))
                            .add_arg(f.get(n - 1))
                            .finish();
                    }
                }
            })
        };
        let canon_free: Vec<Atom> = free
            .iter()
            .map(|f| {
                label_map
                    .get(f)
                    .map(|&cid| Atom::num(cid))
                    .unwrap_or_else(|| f.clone())
            })
            .collect();
        Some((canon_word, canon_free, label_restore, vec_restore))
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
        value.replace_map_bottom_up(|node, _, out| {
            let AtomView::Fun(f) = node else {
                return;
            };
            let sym = f.get_symbol();
            if f.get_nargs() == 2 && sym.has_tag(&SPENSO_TAG.representation) {
                if let Ok(v) = i64::try_from(f.get(1))
                    && v >= CANONICAL_FREE_LABEL
                {
                    let idx = (v - CANONICAL_FREE_LABEL) as usize;
                    if let Some(orig) = label_restore.get(idx) {
                        **out = FunctionBuilder::new(sym)
                            .add_arg(f.get(0))
                            .add_arg(orig.as_view())
                            .finish();
                    }
                }
                return;
            }
            if sym == canon_vec && f.get_nargs() == 2 {
                if let Ok(v) = i64::try_from(f.get(0))
                    && v >= 0
                {
                    if let Some((orig_sym, orig_prefix)) = vec_restore.get(v as usize) {
                        let mut b = FunctionBuilder::new(*orig_sym);
                        for a in orig_prefix {
                            b = b.add_arg(a.as_view());
                        }
                        b = b.add_arg(f.get(1));
                        **out = b.finish();
                    }
                }
            }
        })
    }

    /// Evaluate a word through the process-wide canonicalized `GLOBAL_WORD_MEMO`,
    /// allocating fresh internal dummies BEFORE restoring free labels so no
    /// internal dummy can ever collide with a caller's free label.
    #[allow(clippy::too_many_arguments)]
    fn evaluate_word_global(
        &self,
        word: &Atom,
        free: &[Atom],
        dummies: &ParseState<AbstractIndex>,
        settings: &AlgebraSettings,
        settings_fp: &str,
        closed: bool,
        to_dots: bool,
    ) -> Option<Atom> {
        if !global_word_memo_enabled() {
            let raw = self.evaluate_word_raw(word, settings, closed, to_dots)?;
            return Self::fresh_internal_indices(&raw, free, dummies);
        }
        let Some((canon_word, canon_free, label_restore, vec_restore)) =
            self.canonicalize_word_for_global_memo(word, free)
        else {
            let raw = self.evaluate_word_raw(word, settings, closed, to_dots)?;
            return Self::fresh_internal_indices(&raw, free, dummies);
        };
        let gkey: GlobalWordKey = (
            self.full(),
            self.hat(),
            closed,
            to_dots,
            settings_fp.to_owned(),
            canon_word.clone(),
        );
        let cached = GLOBAL_WORD_MEMO.lock().unwrap().get(&gkey).cloned();
        let entry = match cached {
            Some(hit) => hit,
            None => {
                let val = self.evaluate_word_raw(&canon_word, settings, closed, to_dots);
                let bytes = canon_word.as_view().get_byte_size()
                    + val.as_ref().map_or(16, |a| a.as_view().get_byte_size())
                    + gkey.4.len()
                    + 96;
                let arc = Arc::new(val);
                // Skip oversized insertions and recheck occupancy under lock so concurrent misses
                // never double-charge bytes.
                if bytes <= GLOBAL_WORD_MEMO_CAP {
                    let mut guard = GLOBAL_WORD_MEMO.lock().unwrap();
                    if let Some(existing) = guard.get(&gkey) {
                        return Self::finish_global_memo_hit(
                            existing.as_ref().as_ref()?,
                            &canon_free,
                            &label_restore,
                            &vec_restore,
                            dummies,
                        );
                    }
                    if GLOBAL_WORD_MEMO_BYTES.load(Ordering::Relaxed) + bytes > GLOBAL_WORD_MEMO_CAP
                    {
                        guard.clear();
                        GLOBAL_WORD_MEMO_BYTES.store(0, Ordering::Relaxed);
                    }
                    GLOBAL_WORD_MEMO_BYTES.fetch_add(bytes, Ordering::Relaxed);
                    guard.insert(gkey, arc.clone());
                }
                arc
            }
        };
        Self::finish_global_memo_hit(
            entry.as_ref().as_ref()?,
            &canon_free,
            &label_restore,
            &vec_restore,
            dummies,
        )
    }

    fn finish_global_memo_hit(
        canon_val: &Atom,
        canon_free: &[Atom],
        label_restore: &[Atom],
        vec_restore: &[(Symbol, Vec<Atom>)],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let fresh = Self::fresh_internal_indices(canon_val, canon_free, dummies)?;
        Some(Self::restore_global_memo_value(
            &fresh,
            label_restore,
            vec_restore,
        ))
    }

    fn evaluate_word_fresh(
        &self,
        word: &Atom,
        free: &[Atom],
        dummies: &ParseState<AbstractIndex>,
        memo: &WordMemo<'_>,
        closed: bool,
        to_dots: bool,
    ) -> Option<Atom> {
        self.evaluate_word_global(
            word,
            free,
            dummies,
            memo.settings,
            &memo.settings_fp,
            closed,
            to_dots,
        )
    }

    /// The value of a word alone, or `None` if the algebra leaves a Dirac
    /// object in the value of a trace, or a matrix outside a chain in the
    /// value of an open line.
    fn evaluate_word_raw(
        &self,
        word: &Atom,
        settings: &AlgebraSettings,
        closed: bool,
        to_dots: bool,
    ) -> Option<Atom> {
        let tensor = SymbolicTensor::infer(word.clone()).ok()?;
        let reduced = self.simplify_algebra(&tensor, settings).ok()?;
        if reduced.reduction_status() == ReductionStatus::Capped {
            return None;
        }
        let reduced = if to_dots {
            reduced.to_dots().ok().unwrap_or(reduced)
        } else {
            reduced
        };
        let value = reduced.expression;
        let mut dirac = false;
        value.visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                let symbol = function.get_symbol();
                if !closed && symbol == SPENSO_TAG.chain {
                    return false;
                }
                dirac |= [AGS.gamma, AGS.gamma5, AGS.projp, AGS.projm, AGS.gamma0]
                    .contains(&symbol)
                    || symbol == SPENSO_TAG.chain
                    || symbol == SPENSO_TAG.trace;
            }
            !dirac
        });
        (!dirac).then_some(value)
    }

    /// `value` with every slot index that is not in `free` renamed to a fresh
    /// dummy (all at once), or `None` if such an index is neither a symbol nor
    /// a canonical internal label (`>= CANONICAL_LABEL`).
    pub(crate) fn fresh_internal_indices(
        value: &Atom,
        free: &[Atom],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let mut matcher = SlotMatcher::default();
        let mut renamed_vars: HashMap<Atom, Atom> = HashMap::new();
        let mut renamed_canon: HashMap<i64, Atom> = HashMap::new();
        let mut symbols = true;
        value.visitor(&mut |node| {
            if let SlotMatch::Explicit(slot) = matcher.classify(node) {
                let index = slot.index();
                if !free.iter().any(|label| label.as_view() == index) {
                    if matches!(index, AtomView::Var(_)) {
                        let owned = index.to_owned();
                        renamed_vars
                            .entry(owned)
                            .or_insert_with(|| dummies.fresh_index().to_atom());
                    } else if let Ok(v) = i64::try_from(index)
                        && v >= CANONICAL_LABEL
                    {
                        renamed_canon
                            .entry(v)
                            .or_insert_with(|| dummies.fresh_index().to_atom());
                    } else {
                        symbols = false;
                    }
                }
                return false;
            }
            true
        });
        if !symbols {
            return None;
        }
        if renamed_vars.is_empty() && renamed_canon.is_empty() {
            return Some(value.clone());
        }
        Some(value.replace_map(|node, _, out| {
            if let AtomView::Var(_) = node {
                if let Some(new) = renamed_vars.get(&node.to_owned()) {
                    **out = new.clone();
                }
            } else if !renamed_canon.is_empty()
                && let AtomView::Fun(f) = node
                && f.get_nargs() == 2
                && f.get_symbol().has_tag(&SPENSO_TAG.representation)
                && let Ok(v) = i64::try_from(f.get(1))
                && let Some(new) = renamed_canon.get(&v)
            {
                **out = FunctionBuilder::new(f.get_symbol())
                    .add_arg(f.get(0))
                    .add_arg(new.as_view())
                    .finish();
            }
        }))
    }

    /// The spinor slots, head and argument of a separate Dirac matrix with
    /// four-dimensional spinor slots: a gamma matrix, `gamma5` or a projector.
    fn separate_matrix<'a>(
        &self,
        factor: AtomView<'a>,
    ) -> Option<(AtomView<'a>, AtomView<'a>, Symbol, Option<AtomView<'a>>)> {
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

    /// The other slot of a metric `g(slot, other)` of the same space, or `None`.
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
        (other != slot && matches!(self.slot_parts(other), Some((Some(other_space), _)) if other_space == space))
            .then(|| other.to_owned())
    }

    /// Whether `factor` is a rank-one vector whose last slot is `slot`.
    fn vector_partner(factor: AtomView<'_>, slot: AtomView<'_>) -> bool {
        matches!(factor, AtomView::Fun(function)
            if function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                && function.iter().last() == Some(slot))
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
    /// start and close, each spinor index occurring exactly twice in the
    /// product; any other matrix in the cycle (barred, hatted, `gamma5`, a
    /// projector) leaves it to the split.
    pub(crate) fn full_cycles(
        &self,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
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
        let occurrences = |needle: AtomView<'_>| {
            let mut count = 0;
            for factor in factors {
                factor.visitor(&mut |node| {
                    if node == needle {
                        count += 1;
                        false
                    } else {
                        true
                    }
                });
            }
            count
        };
        let mut used = vec![false; gammas.len()];
        let mut replaced = Vec::new();
        let mut traces = Atom::one();
        for first in 0..gammas.len() {
            if used[first] {
                continue;
            }
            let mut cycle = vec![first];
            let mut current = first;
            let closed = loop {
                let end = gammas[current].2;
                if occurrences(end) != 2 {
                    break false;
                }
                if end == gammas[first].1 {
                    break true;
                }
                let Some(next) = gammas
                    .iter()
                    .position(|gamma| gamma.1 == end)
                    .filter(|next| !cycle.contains(next) && !used[*next])
                else {
                    break false;
                };
                cycle.push(next);
                current = next;
            };
            if !closed {
                continue;
            }
            let arguments: Vec<_> = cycle.iter().map(|&at| gammas[at].3).collect();
            let Some(trace) = self.full_trace(&arguments, dummies) else {
                continue;
            };
            for &at in &cycle {
                used[at] = true;
                replaced.push(gammas[at].0);
            }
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
    /// embeddings for a free full index (`PiBar(mu, x) PiBar(nu, x) +
    /// PiHat(mu, y) PiHat(nu, y)`) and as `kbar.pbar + khat.phat` for slashed
    /// vectors, which is what the split word gives term by term. `None` if a
    /// slot occurs more than twice.
    fn full_trace(
        &self,
        arguments: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        if arguments.iter().any(|argument| {
            arguments.iter().filter(|other| *other == argument).count() > 2
                && self.slot_parts(*argument).is_some()
        }) {
            return None;
        }
        let dirac_dimension = Atom::num(4) + self.dimension(LorentzSpace::Hat);
        let unit = Atom::num(4);
        let part = |space: LorentzSpace, argument: AtomView<'_>, sub: &Atom| {
            if self.slot_parts(argument).is_some() {
                (
                    Self::embedding(space, argument.to_owned(), sub.clone()),
                    sub.clone(),
                )
            } else {
                (Atom::one(), self.compact_vector_in(argument, space))
            }
        };
        let metric = |left: AtomView<'_>, right: AtomView<'_>| {
            if left == right && self.slot_parts(left).is_some() {
                return Some(dirac_dimension.clone());
            }
            Some(Atom::add_many([LorentzSpace::Bar, LorentzSpace::Hat].map(
                |space| {
                    let sub = self.slot(space, dummies.fresh_index().to_atom());
                    let (left_embedding, left) = part(space, left, &sub);
                    let (right_embedding, right) = part(space, right, &sub);
                    if self.slot_parts(left.as_view()).is_some()
                        && self.slot_parts(right.as_view()).is_some()
                    {
                        // Two free full indices meet through the subspace slot.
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
    /// or is already canonical.
    pub(super) fn normalize_word(
        &self,
        word: DiracWord<'_>,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let four_dimensional_spin = match word {
            DiracWord::Chain(start, end) => has_four_dimensional_spin_endpoints(start, end),
            DiracWord::Trace(rep) => has_four_dimensional_trace_rep(rep),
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
        let trace = matches!(word, DiracWord::Trace(_));
        let mut changed = distributed;
        let mut result = Atom::Zero;
        for term in terms {
            let units = trace.then(|| self.full_units(&term.letters));
            // Bound counter-faithful skip_fresh to < 16 full units so 2^(i+1) never overflows or
            // hits an exponential loop cliff.
            let prune = trace
                .then(|| Self::is_axial(&term.letters))
                .filter(|_| units.as_ref().is_none_or(|u| u.len() < 16));
            if let Some(axial) = prune
                && let Some(ref units) = units
                && !units.is_empty()
                && !self.trace_feasible(&term.letters, axial)
            {
                // every leaf vanishes; take the fresh labels the full split would have taken so
                // downstream dummy numbering stays identical.
                Self::skip_fresh(dummies, units);
                changed = true;
                continue;
            }
            for split in self.split_full(term, dummies, &mut changed, prune) {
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
    /// `order` (an odd number of `gamma5` and no projector: `P±` passes a
    /// barred matrix as `P∓` and `gamma5 P± = ±P±`): `build`'s axial trace.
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

    /// The units of the full letters still to split, in `split_full`'s order
    /// (the first full letter each time; a contracted pair is one unit):
    /// `(takes two fresh labels per node, weight)`.
    fn full_units(&self, letters: &[Letter]) -> Vec<(bool, usize)> {
        let mut paired = vec![false; letters.len()];
        let mut units = Vec::new();
        for (position, letter) in letters.iter().enumerate() {
            if paired[position] || letter.space() != Some(LorentzSpace::Full) {
                continue;
            }
            let Letter::Gamma { argument, .. } = letter else {
                unreachable!("only gamma matrices are full");
            };
            if self.slot_parts(argument.as_view()).is_none() {
                units.push((false, 1));
                continue;
            }
            match letters
                .iter()
                .enumerate()
                .position(|(other, l)| other != position && l.slot() == Some(argument))
            {
                Some(partner) => {
                    paired[partner] = true;
                    units.push((true, 2));
                }
                None => units.push((true, 1)),
            }
        }
        units
    }

    /// Whether some leaf of the split of `letters` survives `build` as a trace: parities of barred
    /// gammas and hatted letters, and at least four barred gammas for an axial trace.
    fn trace_feasible(&self, letters: &[Letter], axial: bool) -> bool {
        let bars = letters
            .iter()
            .filter(|l| l.space() == Some(LorentzSpace::Bar))
            .count();
        let hats = letters
            .iter()
            .filter(|l| l.space() == Some(LorentzSpace::Hat))
            .count();
        let units = self.full_units(letters);
        let free = units.iter().filter(|(_, w)| *w == 1).count();
        let pairs = units.len() - free;
        if (bars + hats + free) % 2 == 1 || (free == 0 && hats % 2 == 1) {
            return false;
        }
        if axial {
            let x = hats % 2;
            if x > free || bars + (free - x) + 2 * pairs < 4 {
                return false;
            }
        }
        true
    }

    /// Takes the fresh labels that the split of a skipped subtree with these
    /// units would have taken (and discards them), keeping dummy numbering
    /// counter-faithful.
    fn skip_fresh(dummies: &ParseState<AbstractIndex>, units: &[(bool, usize)]) {
        for (i, &(fresh, _)) in units.iter().enumerate() {
            if fresh
                && let Some(count) = 2usize.checked_shl(i as u32)
            {
                for _ in 0..count {
                    let _ = dummies.fresh_index();
                }
            }
        }
    }

    /// Step 1: split every full letter into its barred and hatted parts.
    fn split_full(
        &self,
        term: Term,
        dummies: &ParseState<AbstractIndex>,
        changed: &mut bool,
        prune: Option<bool>,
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
        let parts = [LorentzSpace::Bar, LorentzSpace::Hat].map(|space| {
            let mut letters = term.letters.clone();
            let mut tensors = term.tensors.clone();
            if self.slot_parts(argument.as_view()).is_some() {
                let partner = letters.iter().enumerate().position(|(other, letter)| {
                    other != position && letter.slot() == Some(&argument)
                });
                if let Some(partner) = partner {
                    // A contracted pair: both occurrences move into the
                    // subspace (the mixed terms vanish), g = gbar + ghat. With
                    // a new name: the old label can stand in this subspace
                    // for another sum.
                    let slot = self.slot(space, dummies.fresh_index().to_atom());
                    for at in [position, partner] {
                        letters[at] = Letter::Gamma {
                            space,
                            argument: slot.clone(),
                        };
                    }
                } else {
                    // A free index: through the embedding tensor.
                    let sub = self.slot(space, dummies.fresh_index().to_atom());
                    tensors *= Self::embedding(space, argument.clone(), sub.clone());
                    letters[position] = Letter::Gamma {
                        space,
                        argument: sub,
                    };
                }
            } else {
                letters[position] = Letter::Gamma {
                    space,
                    argument: self.compact_vector_in(argument.as_view(), space),
                };
            }
            Term {
                coefficient: term.coefficient.clone(),
                tensors,
                letters,
            }
        });
        let mut out = Vec::new();
        for part in parts {
            // skip subtrees without a surviving trace leaf, taking and discarding the fresh labels
            // they would have consumed.
            if let Some(axial) = prune
                && !self.trace_feasible(&part.letters, axial)
            {
                Self::skip_fresh(dummies, &self.full_units(&part.letters));
                continue;
            }
            out.extend(self.split_full(part, dummies, changed, prune));
        }
        out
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
                        let (factor, next) = moved.past_barred();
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
        let DiracWord::Trace(_) = word else {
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
}

#[cfg(test)]
mod bmhv_word_memo_scope_tests {
    use super::*;
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{function, symbol};

    /// A label paired locally inside a nested `Add` summand that is also reused
    /// outside the `Add` by a spectator factor must be declined (`None`) by
    /// `infer_word_free_indices` so memoization never misclassifies a
    /// locally-bound label as open or merges it with the spectator.
    #[test]
    fn infer_word_free_indices_declines_nested_add_dummy_reused_by_spectator() {
        let bar4 = Minkowski {}.new_rep(4);
        let a = Atom::var(symbol!("bmhv_scope_test::a"));
        let ext = Atom::var(symbol!("bmhv_scope_test::ext"));
        let p = symbol!("bmhv_scope_test::p");
        let q = symbol!("bmhv_scope_test::q");
        let nested = function!(p, bar4.to_symbolic([a.clone()]))
            * function!(q, bar4.to_symbolic([a.clone()]))
            + function!(p, bar4.to_symbolic([ext.clone()]))
                * function!(q, bar4.to_symbolic([ext.clone()]));
        let spectator = function!(p, bar4.to_symbolic([a.clone()]));
        let expr = nested * spectator;
        assert!(
            BmhvSpaces::infer_word_free_indices(expr.as_view()).is_none(),
            "nested Add local dummy reused by spectator must be declined"
        );
    }
}
