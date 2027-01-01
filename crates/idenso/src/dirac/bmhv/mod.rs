//! The BMHV scheme of the Dirac algebra: the scheme's spaces, the tensor-level
//! rules and the physical projection. The rules and their order are documented
//! on [`BmhvSpaces`]; the word-level canonicalisation lives in
//! `dirac::simplify::bmhv_words`.

mod embedding;

use self::embedding::{LinearPort, MomentumEmbedding};
use ahash::AHashSet;
use std::borrow::Borrow;
use std::cell::{Cell, OnceCell, RefCell};
use std::collections::{HashMap, HashSet};
use std::hash::{Hash, Hasher};

use spenso::{
    network::{library::symbolic::ETS, parsing::ParseState, tags::SPENSO_TAG},
    structure::{
        abstract_index::AbstractIndex,
        dimension::{Dimension, SliceRelation},
        partial::{PartialIndex, PartialStructure, PartialStructureExt},
        representation::{LibraryRep, Minkowski, RepName, Representation},
        slot::{IsAbstractSlot, ParseableAind, Slot, SlotMatch, SlotMatcher},
    },
};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, Symbol};
use thiserror::Error;

use crate::epsilon::{EPSILON_SYMBOL, EpsilonConvention, EpsilonSimplifierPass};
use crate::tensor::composition::{self, ExplicitIndexCounts, SeparatedDummies};
use crate::tensor::inference::{InterfaceInference, TensorInferenceError};
use crate::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};

use super::{AGS, GammaOutput, GammaScheme, WordMemo};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct TensorRules {
    reduce_gammas: bool,
    evaluate_traces: bool,
    epsilon_project: bool,
    epsilon_norm: Option<EpsilonConvention>,
}

/// How a tensor pass evaluates separate Dirac words.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum WordMemoMode {
    /// Without a [`WordMemo`]: separate words are left alone.
    None,
    /// Closed traces and open chains.
    Full,
    /// Closed traces only; see [`WordMemo::closed_only`].
    ClosedOnly,
}

impl WordMemoMode {
    fn of(memo: Option<&WordMemo<'_>>) -> Self {
        match memo {
            None => Self::None,
            Some(memo) if memo.is_closed_only() => Self::ClosedOnly,
            Some(_) => Self::Full,
        }
    }
}

/// Everything besides a summand itself that decides whether
/// [`BmhvSpaces::tensor_rule_pass`] leaves it unchanged without consulting
/// [`SplitLabels`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct SettledContext {
    spaces: BmhvSpaces,
    rules: TensorRules,
    word_memo: WordMemoMode,
}

/// A settled summand, looked up by its serialized bytes so that a summand
/// view is found without an owned copy.
#[derive(Clone, Debug)]
struct SettledTerm(Atom);

impl SettledTerm {
    fn bytes(&self) -> &[u8] {
        self.0.as_view().get_data()
    }
}

impl Borrow<[u8]> for SettledTerm {
    fn borrow(&self) -> &[u8] {
        self.bytes()
    }
}

impl Hash for SettledTerm {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.bytes().hash(state);
    }
}

impl PartialEq for SettledTerm {
    fn eq(&self, other: &Self) -> bool {
        self.bytes() == other.bytes()
    }
}

impl Eq for SettledTerm {}

/// Top-level summands already confirmed to be fixed points of
/// [`BmhvSpaces::tensor_rule_pass`] without consulting or advancing
/// [`SplitLabels`]. Every pass first declares its [`SettledContext`]; a
/// different context discards the entries proven under the previous one.
///
/// A pass over a tensor whose normalization is not intrinsic must neither add
/// nor reuse entries: a symbol's normalization callback can keep a summand
/// unchanged in one pass and rewrite it in the next. Nor may it go summand by
/// summand, which would change the order of the callbacks; see
/// [`Self::covers`].
#[derive(Debug)]
pub(crate) struct SettledSummands {
    context: Option<SettledContext>,
    terms: AHashSet<SettledTerm>,
    bytes: usize,
    max_bytes: usize,
}

impl Default for SettledSummands {
    fn default() -> Self {
        Self::with_byte_limit(Self::MAX_CACHED_BYTES)
    }
}

impl SettledSummands {
    /// This bounds only memoization. A summand beyond it is evaluated again in
    /// every pass; omitting an entry never changes a result.
    const MAX_CACHED_BYTES: usize = 64 * 1024 * 1024;

    fn with_byte_limit(max_bytes: usize) -> Self {
        Self {
            context: None,
            terms: AHashSet::default(),
            bytes: 0,
            max_bytes,
        }
    }

    /// Discard the entries proven under a context other than `context`.
    fn prepare(&mut self, context: SettledContext) {
        if self.context.is_some_and(|previous| previous != context) {
            self.terms.clear();
            self.bytes = 0;
        }
        self.context = Some(context);
    }

    fn contains(&self, term: AtomView<'_>) -> bool {
        self.terms.contains(term.get_data())
    }

    /// Whether every function head of `term` has
    /// [intrinsic normalization](InterfaceInference::intrinsic_normalization_head).
    /// The check of a whole tensor trusts index payloads, but a pass also
    /// rebuilds a power within the index of a slot that is hidden in scalar
    /// metadata.
    ///
    /// Only function heads count, as in
    /// [`InterfaceInference::normalization_is_intrinsic`]. This is deliberately
    /// narrower than [`InterfaceInference::invokes_user_normalizer`]: Symbolica
    /// never runs a normalization hook on an [`AtomView::Var`], while refusing
    /// variables with evaluation info would disable the cache for every sum
    /// that contains a built-in constant such as `pi` or `e`.
    fn admits(term: AtomView<'_>) -> bool {
        let mut intrinsic = true;
        term.visitor(&mut |node| {
            if let AtomView::Fun(function) = node {
                intrinsic &=
                    InterfaceInference::intrinsic_normalization_head(function.get_symbol());
            }
            intrinsic
        });
        intrinsic
    }

    /// Whether every summand of `expression` is settled or [admitted](Self::admits),
    /// so that a pass may evaluate the summands one at a time. A settled
    /// summand was admitted when it was inserted and is not walked again.
    fn covers(&self, expression: AtomView<'_>) -> bool {
        let covered = |term: AtomView<'_>| self.contains(term) || Self::admits(term);
        match expression {
            AtomView::Add(sum) => sum.iter().all(covered),
            term => covered(term),
        }
    }

    fn insert(&mut self, term: Atom) {
        let bytes = term.as_view().get_byte_size();
        if self.bytes.saturating_add(bytes) <= self.max_bytes
            && self.terms.insert(SettledTerm(term))
        {
            self.bytes += bytes;
        }
    }
}

enum TermOutcome {
    Unchanged,
    Rewritten(Atom),
}

/// The reserved dummies and free full slots of one tensor, computed only once
/// a summand needs split labels.
struct LabelSetup<'t> {
    tensor: &'t SymbolicTensor<PartialStructure>,
    dummies: OnceCell<ParseState<AbstractIndex>>,
    free: OnceCell<Vec<Atom>>,
    touches: Cell<usize>,
}

impl<'t> LabelSetup<'t> {
    fn new(tensor: &'t SymbolicTensor<PartialStructure>) -> Self {
        Self {
            tensor,
            dummies: OnceCell::new(),
            free: OnceCell::new(),
            touches: Cell::new(0),
        }
    }

    /// Touch-counted labels of the tensor's scope. `rewritten` is the current
    /// expression when earlier passes changed the tensor's own; its indices are
    /// reserved as well.
    fn labels(&self, spaces: &BmhvSpaces, rewritten: Option<AtomView<'_>>) -> SplitLabels<'_> {
        let dummies = self.dummies.get_or_init(|| {
            let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([self.tensor]);
            if let Some(rewritten) = rewritten {
                dummies.reserve_indices(rewritten);
            }
            dummies
        });
        let free = self
            .free
            .get_or_init(|| spaces.free_full_slots(self.tensor));
        SplitLabels::with_touch_counter(dummies, free, &self.touches)
    }

    /// Reserve the indices of `next`, once the dummies are in use.
    fn reserve(&self, next: AtomView<'_>) {
        if let Some(dummies) = self.dummies.get() {
            dummies.reserve_indices(next);
        }
    }
}

#[cfg(test)]
thread_local! {
    pub(crate) static BMHV_SUMMAND_EVALUATIONS: Cell<usize> = const { Cell::new(0) };
    pub(crate) static BMHV_SUMMAND_CACHE_HITS: Cell<usize> = const { Cell::new(0) };
}

/// A subspace and the positions of the one or two free slots its label joins.
pub(crate) type SharedLabelKey = (LorentzSpace, usize, Option<usize>);

/// Subspace labels for the splits of full Minkowski indices in one
/// contraction scope.
///
/// Every label is a fresh dummy of the scope, so no label meets a free or
/// summed index of the input. A free full index occurs at most once in every
/// summand, so all its splits into one subspace share one label across words
/// and summands: additive splits that reduce to one structure then merge or
/// cancel. The pairing of two free indices in a trace shares its label in the
/// same way. Any other split, and every split in a nested scope (a power or a
/// function argument), takes a private label.
pub(crate) struct SplitLabels<'a> {
    dummies: &'a ParseState<AbstractIndex>,
    /// The free full slots of the scope; empty in a nested scope.
    free: &'a [Atom],
    shared: RefCell<HashMap<SharedLabelKey, AbstractIndex>>,
    /// Counts every read of the free slots, shared labels or dummies, across
    /// this scope and nested scopes created via [`Self::scoped`]. Every
    /// `pub(crate)` method that reads them records a touch first.
    touches: Option<&'a Cell<usize>>,
}

impl<'a> SplitLabels<'a> {
    pub(crate) fn new(dummies: &'a ParseState<AbstractIndex>, free: &'a [Atom]) -> Self {
        Self {
            dummies,
            free,
            shared: RefCell::default(),
            touches: None,
        }
    }

    fn with_touch_counter(
        dummies: &'a ParseState<AbstractIndex>,
        free: &'a [Atom],
        touches: &'a Cell<usize>,
    ) -> Self {
        Self {
            dummies,
            free,
            shared: RefCell::default(),
            touches: Some(touches),
        }
    }

    /// Private labels only, for a scope without known free indices.
    pub(crate) fn private(dummies: &'a ParseState<AbstractIndex>) -> Self {
        Self::new(dummies, &[])
    }

    /// The labels of a nested contraction scope, from the same dummies.
    pub(crate) fn scoped(&self) -> SplitLabels<'a> {
        Self {
            dummies: self.dummies,
            free: &[],
            shared: RefCell::default(),
            touches: self.touches,
        }
    }

    fn record_touch(&self) {
        if let Some(touches) = self.touches {
            touches.set(touches.get().saturating_add(1));
        }
    }

    fn touch_count(&self) -> Option<usize> {
        self.touches.map(Cell::get)
    }

    pub(crate) fn fresh_index(&self) -> AbstractIndex {
        self.record_touch();
        self.dummies.fresh_index()
    }

    /// A private label.
    pub(crate) fn fresh(&self) -> Atom {
        self.fresh_index().to_atom()
    }

    /// The label of the `space` part of the full slot `full`.
    pub(crate) fn part(&self, space: LorentzSpace, full: AtomView<'_>) -> Atom {
        self.joining(space, &[full])
    }

    /// The label of the `space` subspace that joins the explicit `slots`: shared
    /// when they are one free slot or two different free slots, private otherwise.
    pub(crate) fn joining(&self, space: LorentzSpace, slots: &[AtomView<'_>]) -> Atom {
        let Some(key) = self.shared_key(space, slots) else {
            return self.fresh();
        };
        self.shared
            .borrow_mut()
            .entry(key)
            .or_insert_with(|| self.dummies.fresh_index())
            .to_atom()
    }

    /// Whether this scope carries any free full slots for shared split labels.
    pub(crate) fn has_free(&self) -> bool {
        self.record_touch();
        !self.free.is_empty()
    }

    pub(crate) fn shared_key(
        &self,
        space: LorentzSpace,
        slots: &[AtomView<'_>],
    ) -> Option<SharedLabelKey> {
        self.record_touch();
        let position =
            |slot: AtomView<'_>| self.free.iter().position(|free| free.as_view() == slot);
        match *slots {
            [slot] => Some((space, position(slot)?, None)),
            [left, right] => {
                let (left, right) = (position(left)?, position(right)?);
                (left != right).then(|| (space, left.min(right), Some(left.max(right))))
            }
            _ => None,
        }
    }
}

/// The Lorentz subspace of a Minkowski slot in the BMHV scheme.
///
/// The subspaces are coordinate slices of the full space, so a slot keeps the
/// space it comes from: a native `mink(4)` or `mink(dh)` is not a subspace of
/// `mink(d)`.
///
/// # Examples
///
/// ```
/// use idenso::dirac::{BmhvSpaces, LorentzSpace};
/// use symbolica::{atom::Atom, symbol};
///
/// let spaces = BmhvSpaces::new(symbol!("space_doc::d"), symbol!("space_doc::dh"))?;
/// for (dimension, space) in [
///     (spaces.bar_dim(), LorentzSpace::Bar),
///     (spaces.hat_dim(), LorentzSpace::Hat),
///     (spaces.full_dim(), LorentzSpace::Full),
/// ] {
///     assert_eq!(spaces.space(dimension.to_symbolic().as_view()), Some(space));
/// }
/// // A dimension without its provenance belongs to another space.
/// assert_eq!(spaces.space(Atom::num(4).as_view()), None);
/// assert_eq!(spaces.space(Atom::var(spaces.hat()).as_view()), None);
/// # Ok::<(), idenso::dirac::BmhvError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LorentzSpace {
    /// The four-dimensional subspace, `mink(slice(d, 0, 4))`.
    Bar,
    /// The `(d - 4)`-dimensional subspace, `mink(slice(d, 4, dh))`.
    Hat,
    /// The full space, `mink(d)`.
    Full,
}

/// The dimension symbols of the Breitenlohner–Maison–'t Hooft–Veltman (BMHV)
/// scheme of the Dirac algebra.
///
/// In dimensional regularisation with a non-anticommuting `gamma5`, every
/// `d`-dimensional Lorentz index splits into a four-dimensional ("barred") and a
/// `(d - 4)`-dimensional ("hatted", evanescent) part:
/// `g = gbar + ghat`, `gamma = gammabar + gammahat`, `k = kbar + khat`.
/// [`BmhvSpaces`] names the two symbols of the scheme, the full dimension `d` and
/// the hatted dimension `dh`. A Minkowski slot `mink(slice(d, 0, 4), i)` is
/// barred, `mink(slice(d, 4, dh), i)` hatted and `mink(d, i)` full; see
/// [`bar_rep`](Self::bar_rep), [`hat_rep`](Self::hat_rep) and
/// [`full_rep`](Self::full_rep). Any other dimension, a native `mink(4)`
/// included, is unrelated to the scheme. The scheme is selected with
/// [`GammaScheme::Bmhv`](crate::dirac::GammaScheme::Bmhv) in
/// [`GammaSimplifySettings`](crate::dirac::GammaSimplifySettings).
///
/// # Rules
///
/// - Metric: `gbar gbar = gbar`, `ghat ghat = ghat`, `gbar ghat = 0`, with traces
///   `4`, `dh` and `d`.
/// - Clifford algebra: barred and hatted matrices anticommute without a metric
///   term; within one space the usual relation holds.
/// - `gamma5` anticommutes with barred matrices and commutes with hatted ones,
///   `gamma5^2 = 1`; `P± = (1 ± gamma5)/2` pass a barred matrix as `P∓` and a
///   hatted one unchanged.
/// - A trace factorises, `tr(B H) = tr(B) tr(H) / 4`, into a four-dimensional
///   trace (with or without `gamma5`, evaluated by the four-dimensional kernels)
///   and a hatted trace without `gamma5` (evaluated by the generic kernels in
///   dimension `dh`).
/// - The Levi-Civita tensor lives on the barred subspace: it vanishes with a
///   hatted argument, and a full argument is replaced by its barred part, so the
///   pair rule gives `det gbar` (Idenso's normalisation, `epsilon^0123 = -i`).
///
/// # Canonical form and the order of operations
///
/// Every Dirac matrix lives in the space of dimension `4 + dh` (the rule of
/// the evanescent tag): a full matrix is `gbar + ghat`, also in a word
/// without `gamma5`, so no Dirac word gives `d`. The words (chains and traces)
/// that need the scheme are rewritten: a word with a full matrix, with
/// matrices of two different spaces, or with `gamma5` or a projector and a
/// hatted matrix. Words of barred matrices alone, or of hatted matrices alone
/// without `gamma5`, keep the exact algebra of their space (dimension `4` or
/// `dh`). A rewritten word is processed in this order:
///
/// 1. every full matrix is split: a contracted pair into a barred and a hatted
///    pair (`g = gbar + ghat`, the mixed terms vanish), a slashed vector `k` into
///    `kbar + khat`, and an index that is free in the word through the embedding
///    tensors, `gamma^mu = Π(mu, x) gammabar^x + Π(mu, y) gammahat^y`;
///    no full pair is contracted in `d`;
/// 2. the word is ordered: barred matrices, then hatted matrices, then at most
///    one `gamma5` or projector;
/// 3. a trace is factorised.
///
/// Step 1 is also a tensor-level rule applied before every round of the
/// algebra, to words and to separate gamma matrices with spinor indices
/// (through the embeddings, or `kslash = kbar-slash + khat-slash`), so a word
/// of full matrices is split before any kernel of one space sees it, and a
/// trace that the algebra joins from chains or separate matrices carries no
/// full matrix. The one exception avoids the `2^n` split without changing the
/// value: a trace of full matrices alone (written at once, or as separate
/// matrices whose spinor indices close) is evaluated by the trace kernel in
/// the Dirac dimension `4 + dh`, with the pairing `gbar + ghat` (through the
/// embeddings for free full indices).
///
/// The order fixes where `dh` appears, and `dh` is the evanescent tag (`d` is
/// never tagged): a closed hatted cycle (from a split pair, a hatted pair or
/// a hatted trace) always gives `dh`, and outside the names of the subspaces `d`
/// survives only in the full port of an embedding (a free full index of the
/// word) and in the caller's scalars.
/// Because every word with a full matrix is evaluated in the split algebra,
/// where barred matrices are four-dimensional, hatted ones `dh`-dimensional and
/// `g = gbar + ghat` holds identically, the result, `dh` included, is the same
/// for every writing of the word that this algebra identifies: a rotated trace,
/// renamed dummies, a full matrix written as `gbar + ghat` (or a hatted one as
/// `g - gbar`, as split vertex rules do), `gamma5` or a projector moved with the
/// exchange rules above, a projector written as `(1 ± gamma5)/2`. It is also the
/// same for a sub-word simplified alone and inside a larger word: a chain of
/// full matrices gives the tag it has inside a chiral trace. With a tensor
/// reduction in `d` dimensions done *before* this algebra, a slashed loop-momentum pair and its reduced
/// form give the same tag; a bosonic `k^2` or `g^mu_mu` outside a Dirac word
/// stays in `d`. Substitutions such as `d -> 4 - 2 eps` and `dh -> -2 eps`
/// belong to the caller, who applies them to coefficients: in a slot the two
/// symbols name a space.
///
/// # Embedding tensors
///
/// A free full index is carried into a subspace by Spenso's projection
/// [`ETS.proj`](spenso::network::library::symbolic::ExplicitTensorSymbols::proj),
/// the identity map of a subspace seen from the full space:
/// `Π(mink(d, mu), mink(slice(d, 0, 4), x))` for the barred part and
/// `Π(mink(d, mu), mink(slice(d, 4, dh), y))` for the hatted one. `Π` is
/// symmetric, so its ports may be written in either order. The scheme contracts
/// it with every object whose full slot it meets: on a contracted full index two
/// barred projections give `gbar`, two hatted ones `ghat` and a mixed pair `0`;
/// a gamma matrix, a rank-one vector, a metric or the Levi-Civita tensor absorbs
/// it (`Π(mu, x) k_mu = kbar_x`). Two projections joined in a subspace,
/// `Π(mu, x) Π(nu, x)`, are the barred or hatted part of the full metric and
/// stay. Vertex rules written in split form can use the same tensor for barred
/// and hatted leg indices.
///
/// The two symbols:
///
/// ```
/// use idenso::dirac::BmhvSpaces;
/// use symbolica::symbol;
///
/// let (d, dh) = (symbol!("spaces_doc::d"), symbol!("spaces_doc::dh"));
/// let spaces = BmhvSpaces::new(d, dh)?;
/// assert_eq!((spaces.full(), spaces.hat()), (d, dh));
/// assert!(BmhvSpaces::new(d, d).is_err());
/// # Ok::<(), idenso::dirac::BmhvError>(())
/// ```
///
/// # Examples
///
/// ```
/// use idenso::{
///     dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
///     gamma, gamma5,
///     tensor::{AlgebraSettings, SymbolicTensor},
/// };
/// use spenso::trace;
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
///
/// let (d, dh) = (symbol!("bmhv_doc::d"), symbol!("bmhv_doc::dh"));
/// let spaces = BmhvSpaces::new(d, dh)?;
/// let hat = spaces.hat_rep();
/// let (mu, nu) = (symbol!("bmhv_doc::mu"), symbol!("bmhv_doc::nu"));
/// // tr(gamma5 ghat^mu gamma5 ghat^nu) = +tr(ghat^mu ghat^nu) = 4 ghat^{mu nu}:
/// // gamma5 commutes with hatted matrices.
/// let spin = idenso::bis!(4);
/// let word = trace!(spin; [
///     gamma5!(),
///     gamma!(hat.to_symbolic([Atom::var(mu)])),
///     gamma5!(),
///     gamma!(hat.to_symbolic([Atom::var(nu)])),
/// ]);
/// let settings = AlgebraSettings {
///     gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
///     ..Default::default()
/// };
/// let result = SymbolicTensor::infer(word)?.simplify_algebra(&settings)?;
/// let expected = Atom::num(4)
///     * spenso::network::library::symbolic::ETS.metric_literal(
///         hat.to_symbolic([Atom::var(mu)]),
///         hat.to_symbolic([Atom::var(nu)]),
///     );
/// assert_eq!(result.expression().expand(), expected);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BmhvSpaces {
    full: Symbol,
    hat: Symbol,
}

/// Failures of the BMHV operations: see the examples of [`BmhvSpaces::new`]
/// (equal dimension symbols) and of the refusal in
/// [`BmhvSpaces::physical_projection`].
#[derive(Debug, Error)]
pub enum BmhvError {
    /// The full and hatted dimensions must be two different symbols.
    #[error("the full and hatted BMHV dimensions must be different symbols, got {0} twice")]
    SameDimension(String),
    /// The physical projection does not commute with contractions; it refuses a
    /// surviving term with an unresolved full or hatted contraction, with an index
    /// name or without, as in a trace over the full space.
    #[error(
        "the physical projection needs every full and hatted index contracted first; \
         {0} is still summed"
    )]
    OpenDummy(String),
    /// The product of two fixed hatted coordinate vectors is a number, which the
    /// physical projection does not calculate.
    #[error(
        "the physical projection cannot take a term with two hatted coordinate vectors; \
         contract them first"
    )]
    CoordinateProduct,
    /// Two different free slots, such as `mink(d, i)` and `mink(slice(d, 0, 4), i)`,
    /// would become the same native slot and contract with each other.
    #[error(
        "the physical projection would identify two different free slots with {0}; \
         rename one of their indices first"
    )]
    ProjectedIndexCollision(String),
    /// Another slice of the full space, a hatted object in a sum that is not expanded, or
    /// a place that is not linear and has no known limit. Such a place is a power whose
    /// exponent is no positive integer, base and exponent together, or all the arguments
    /// of one call that are not linear, together. It passes only without a Lorentz object,
    /// with only scalar products of two full vectors, or with only barred and native
    /// objects that have indices in at most one of these two spaces.
    #[error(
        "the physical projection does not know the four-dimensional limit of {0}; reduce chains \
         and traces first, or take this limit first"
    )]
    HattedScalarArgument(String),
    /// A compact subspace vector appears outside a recognized linear Lorentz port.
    #[error("cannot embed the compact vector {0} without a linear Lorentz port")]
    UnsupportedVectorPosition(String),
    /// The tensor interface of an intermediate result could not be established.
    #[error(transparent)]
    Tensor(#[from] TensorInferenceError),
}

/// The Lorentz objects in a part of an expanded term.
#[derive(Default)]
struct LorentzObjects {
    /// The space of each object, and whether it has an index, named or not. A full
    /// vector outside a scalar product counts as an index.
    spaces: HashSet<(Option<LorentzSpace>, bool)>,
    /// How often each full or hatted index is written.
    uses: HashMap<Atom, usize>,
    /// The indices with which the term vanishes if they are free.
    hatted_indices: Vec<Atom>,
    /// The hatted vectors and the hatted ports without a name.
    hatted_vectors: usize,
    /// The hatted coordinate vectors. Two of them have a fixed product.
    hatted_coordinates: usize,
}

impl LorentzObjects {
    /// The `repeated` of a tensor at a Lorentz port: all its indices count as summed.
    const SUMMED: usize = usize::MAX;

    fn count_index(&mut self, index: Atom, uses: usize) {
        let count = self.uses.entry(index).or_default();
        *count = count.saturating_add(uses);
    }

    fn hatted(&self) -> [usize; 3] {
        let indices = self.hatted_indices.len();
        [indices, self.hatted_vectors, self.hatted_coordinates]
    }

    /// Whether the projection writes the limit of a place which is not linear. It does so
    /// without a Lorentz object, with scalar products of two full vectors only, and with
    /// barred and native objects only. Indices of both of these spaces could meet under
    /// one name. Nothing else is known to be safe: `q^2 - qbar^2` is `qhat^2`, and so is
    /// half of the trace of `P_+ q P_+ q`, which holds full vectors only.
    fn has_known_limit(&self) -> bool {
        let native = [None, Some(LorentzSpace::Bar)];
        let indexed = |space| self.spaces.contains(&(space, true));
        let vectors = (Some(LorentzSpace::Full), false);
        self.spaces.iter().all(|object| *object == vectors)
            || self.spaces.iter().all(|(space, _)| native.contains(space))
                && !native.into_iter().all(indexed)
    }

    /// Whether the term vanishes with a hatted external object.
    fn vanish(&self) -> bool {
        let free = |index: &Atom| self.uses.get(index) == Some(&1);
        self.hatted_vectors > 0
            || self.hatted_indices.iter().any(free)
            || self.hatted_coordinates == 1 && self.uses.values().all(|uses| *uses == 1)
    }

    /// The error for a contraction of a surviving term that is not carried out.
    fn unresolved(&self) -> Option<BmhvError> {
        let mut indices = self.uses.iter();
        if let Some((index, _)) = indices.find(|(_, uses)| **uses > 1) {
            return Some(BmhvError::OpenDummy(index.to_canonical_string()));
        }
        (self.hatted_coordinates > 1).then_some(BmhvError::CoordinateProduct)
    }
}

/// The value of an exponent which is a positive integer.
fn natural(exponent: AtomView<'_>) -> Option<usize> {
    let value = usize::try_from(i64::try_from(exponent).ok()?).ok()?;
    (value > 0).then_some(value)
}

impl BmhvSpaces {
    /// The scheme with full dimension `full` (`d`) and hatted dimension `hat` (`dh`).
    ///
    /// # Errors
    ///
    /// [`BmhvError::SameDimension`] if the two symbols coincide.
    ///
    /// # Examples
    ///
    /// See [`BmhvSpaces`].
    pub fn new(full: Symbol, hat: Symbol) -> Result<Self, BmhvError> {
        if full == hat {
            return Err(BmhvError::SameDimension(full.get_name().to_owned()));
        }
        Ok(Self { full, hat })
    }

    /// The symbol of the full dimension `d`. See [`BmhvSpaces`].
    pub fn full(&self) -> Symbol {
        self.full
    }

    /// The symbol of the hatted dimension `dh`. See [`BmhvSpaces`].
    pub fn hat(&self) -> Symbol {
        self.hat
    }

    /// The dimension `d` of the full space.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::structure::dimension::Dimension;
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("full_dim_doc::d"), symbol!("full_dim_doc::dh"))?;
    /// assert_eq!(spaces.full_dim(), Dimension::from(spaces.full()));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn full_dim(&self) -> Dimension {
        Dimension::from(self.full)
    }

    /// The dimension `slice(d, 0, 4)` of the barred subspace, the first four
    /// coordinates of the full space.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::structure::dimension::Dimension;
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("bar_dim_doc::d"), symbol!("bar_dim_doc::dh"))?;
    /// let bar = spaces.bar_dim();
    /// assert_eq!(bar.root(), spaces.full_dim());
    /// assert_eq!(bar.size(), Dimension::Concrete(4));
    /// // Four coordinates of the full space are not a native four-space.
    /// assert_ne!(bar, Dimension::Concrete(4));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn bar_dim(&self) -> Dimension {
        self.full_dim()
            .slice(0, 4)
            .expect("the first four coordinates of a symbolic dimension are a slice")
    }

    /// The dimension `slice(d, 4, dh)` of the hatted subspace, the coordinates
    /// of the full space after the barred ones.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::structure::dimension::{Dimension, SliceRelation};
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("hat_dim_doc::d"), symbol!("hat_dim_doc::dh"))?;
    /// let hat = spaces.hat_dim();
    /// assert_eq!(hat.size(), Dimension::from(spaces.hat()));
    /// assert_eq!(hat.relation(spaces.full_dim()), SliceRelation::Within);
    /// assert_eq!(hat.relation(spaces.bar_dim()), SliceRelation::Disjoint);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn hat_dim(&self) -> Dimension {
        self.full_dim()
            .slice(4, self.hat)
            .expect("a symbolic number of coordinates after the fourth is a slice")
    }

    /// The full Minkowski space `mink(d)`; see [`Self::bar_rep`].
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("full_rep_doc::d"), symbol!("full_rep_doc::dh"))?;
    /// assert_eq!(spaces.full_rep(), Minkowski {}.new_rep(spaces.full()));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn full_rep(&self) -> Representation<Minkowski> {
        Minkowski {}.new_rep(self.full_dim())
    }

    /// The barred Minkowski space `mink(slice(d, 0, 4))`, which contains the
    /// time direction.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::network::library::symbolic::ETS;
    /// use symbolica::atom::Atom;
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("bar_rep_doc::d"), symbol!("bar_rep_doc::dh"))?;
    /// let mu = Atom::var(symbol!("bar_rep_doc::mu"));
    /// let x = Atom::var(symbol!("bar_rep_doc::x"));
    /// let full = spaces.full_rep().to_symbolic([mu]);
    /// let bar = spaces.bar_rep().to_symbolic([x]);
    /// // The barred part of a full index, in either order of the ports.
    /// assert_eq!(ETS.proj(&full, &bar), ETS.proj(&bar, &full));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn bar_rep(&self) -> Representation<Minkowski> {
        Minkowski {}.new_rep(self.bar_dim())
    }

    /// The hatted Minkowski space `mink(slice(d, 4, dh))`, orthogonal to the
    /// barred one.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use spenso::network::library::symbolic::ETS;
    /// use symbolica::atom::Atom;
    /// use symbolica::symbol;
    ///
    /// let spaces = BmhvSpaces::new(symbol!("hat_rep_doc::d"), symbol!("hat_rep_doc::dh"))?;
    /// let x = Atom::var(symbol!("hat_rep_doc::x"));
    /// let y = Atom::var(symbol!("hat_rep_doc::y"));
    /// let bar = spaces.bar_rep().to_symbolic([x]);
    /// let hat = spaces.hat_rep().to_symbolic([y]);
    /// assert_eq!(ETS.proj(bar, hat), Atom::Zero);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn hat_rep(&self) -> Representation<Minkowski> {
        Minkowski {}.new_rep(self.hat_dim())
    }

    /// The subspace of a Minkowski dimension, or `None` for a dimension that is
    /// not `slice(d, 0, 4)`, `slice(d, 4, dh)` or `d`. A bare `4` or `dh` is
    /// not a subspace of `d`. See [`LorentzSpace`].
    pub fn space(&self, dimension: AtomView<'_>) -> Option<LorentzSpace> {
        match dimension {
            AtomView::Var(variable) if variable.get_symbol() == self.full => {
                Some(LorentzSpace::Full)
            }
            AtomView::Fun(_) => {
                let Dimension::Slice(slice) = Dimension::try_from(dimension).ok()? else {
                    return None;
                };
                if slice.root() != self.full_dim() {
                    return None;
                }
                match (slice.offset(), slice.len()) {
                    (Dimension::Concrete(0), Dimension::Concrete(4)) => Some(LorentzSpace::Bar),
                    (Dimension::Concrete(4), len) if len == Dimension::from(self.hat) => {
                        Some(LorentzSpace::Hat)
                    }
                    _ => None,
                }
            }
            _ => None,
        }
    }

    /// The dimension atom of a subspace.
    pub(crate) fn dimension(&self, space: LorentzSpace) -> Atom {
        match space {
            LorentzSpace::Bar => self.bar_dim(),
            LorentzSpace::Hat => self.hat_dim(),
            LorentzSpace::Full => self.full_dim(),
        }
        .to_symbolic()
    }

    /// A Minkowski slot of `index` in `space`.
    pub(crate) fn slot(&self, space: LorentzSpace, index: impl Into<Atom>) -> Atom {
        LibraryRep::from(Minkowski {}).to_symbolic([self.dimension(space), index.into()])
    }

    /// The embedding tensor `Π` from the full slot `full` into the subspace port `sub`.
    pub(crate) fn embedding(full: Atom, sub: Atom) -> Atom {
        ETS.proj_literal(full, sub)
    }

    /// The space and index of an explicit Minkowski slot `mink(D, i)`.
    pub(crate) fn slot_parts<'a>(
        &self,
        atom: AtomView<'a>,
    ) -> Option<(Option<LorentzSpace>, AtomView<'a>)> {
        let SlotMatch::Explicit(slot) = SlotMatcher::default().classify(atom) else {
            return None;
        };
        (slot.representation().head() == LibraryRep::from(Minkowski {}).symbol()
            && slot.representation().wrapper().is_none())
        .then(|| (self.space(slot.dimension()), slot.index()))
    }

    /// The space of a compact Minkowski representation `mink(D)`.
    fn compact_space(&self, atom: AtomView<'_>) -> Option<Option<LorentzSpace>> {
        let representation = SlotMatcher::default().compact_representation(atom)?;
        (representation.head() == LibraryRep::from(Minkowski {}).symbol()
            && representation.wrapper().is_none())
        .then(|| self.space(representation.dimension()))
    }

    /// The space of a slot `mink(D, i)` or a compact representation `mink(D)`.
    fn representation_space(&self, port: AtomView<'_>) -> Option<Option<LorentzSpace>> {
        let slot = self.slot_parts(port).map(|(space, _)| space);
        slot.or_else(|| self.compact_space(port))
    }

    /// The space of a compact rank-one vector `V(..., mink(D))` (a slashed or
    /// contracted momentum), or `None` if `vector` is not one or `D` is not a
    /// dimension of the scheme.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, LorentzSpace};
    /// use spenso::network::tags::SPENSO_TAG;
    /// use symbolica::{atom::FunctionBuilder, symbol};
    ///
    /// let spaces = BmhvSpaces::new(symbol!("vector_doc::d"), symbol!("vector_doc::dh"))?;
    /// let k = FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol("vector_doc::k"))
    ///     .add_arg(spaces.hat_rep().to_symbolic([]))
    ///     .finish();
    /// assert_eq!(spaces.vector_space(k.as_view()), Some(LorentzSpace::Hat));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn vector_space(&self, vector: AtomView<'_>) -> Option<LorentzSpace> {
        self.compact_vector_space(vector).flatten()
    }

    /// A compact Minkowski vector can carry a dimension outside this scheme.
    fn compact_vector_space(&self, vector: AtomView<'_>) -> Option<Option<LorentzSpace>> {
        let AtomView::Fun(function) = vector else {
            return None;
        };
        if !function.get_symbol().has_tag(&SPENSO_TAG.rank1) || function.get_nargs() == 0 {
            return None;
        }
        self.compact_space(function.iter().last()?)
    }

    /// Replace the final argument of a rank-one vector by `last`.
    pub(crate) fn with_last_argument(vector: AtomView<'_>, last: Atom) -> Atom {
        let AtomView::Fun(function) = vector else {
            unreachable!("rank-one vectors are functions");
        };
        let count = function.get_nargs();
        FunctionBuilder::new(function.get_symbol())
            .add_args(function.iter().take(count - 1))
            .add_arg(last)
            .finish()
    }

    /// The rank-one vector `vector` on `port`, a slot or a compact
    /// representation of a subspace of its space.
    ///
    /// A fixed coordinate vector `δ(cind(i), ..)` keeps its coordinate of the
    /// full space, so it is zero on a subspace without it, and `None` if the
    /// subspace is not proven to contain it, as for the coordinates of `d`
    /// after the fourth.
    pub(crate) fn vector_on(vector: AtomView<'_>, port: Atom) -> Option<Atom> {
        if Self::is_basis_vector(vector) {
            ETS.basis_vector_on(vector, port.as_view())
        } else {
            Some(Self::with_last_argument(vector, port))
        }
    }

    pub(crate) fn is_basis_vector(vector: AtomView<'_>) -> bool {
        matches!(vector, AtomView::Fun(function) if function.get_symbol() == ETS.delta)
    }

    /// The compact vector `V(..., mink(D))` moved to `space`; see
    /// [`Self::vector_on`].
    pub(crate) fn compact_vector_in(
        &self,
        vector: AtomView<'_>,
        space: LorentzSpace,
    ) -> Option<Atom> {
        Self::vector_on(
            vector,
            LibraryRep::from(Minkowski {}).to_symbolic([self.dimension(space)]),
        )
    }

    /// The part of a compact vector in `space` at a linear port: a tensor
    /// factor and the argument of the port, or `None` for a vanishing part.
    ///
    /// A fixed coordinate vector that is not proven to lie inside or outside
    /// `space` stays behind a projection onto the slot `sub`.
    pub(crate) fn vector_part(
        &self,
        vector: AtomView<'_>,
        space: LorentzSpace,
        sub: impl FnOnce() -> Atom,
    ) -> Option<(Atom, Atom)> {
        match self.compact_vector_in(vector, space) {
            Some(part) => (!part.is_zero()).then(|| (Atom::one(), part)),
            None => {
                let sub = sub();
                Some((ETS.proj_literal(&sub, vector), sub))
            }
        }
    }

    /// Apply one BMHV tensor pass. The shared planner schedules the next pass
    /// and accounts for each change in its reduction budget.
    pub(crate) fn tensor_step(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        settings: &AlgebraSettings,
        memo: Option<&WordMemo<'_>>,
        settled: &mut SettledSummands,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let gamma = settings
            .gamma
            .expect("only the BMHV scheme enables this domain");
        let reduce_gammas = gamma.output == GammaOutput::Reduced;
        let rules = TensorRules {
            reduce_gammas,
            evaluate_traces: reduce_gammas && gamma.evaluate_traces,
            epsilon_project: settings.epsilon,
            epsilon_norm: settings.epsilon.then_some(settings.epsilon_convention),
        };
        let setup = LabelSetup::new(tensor);
        let labels = OnceCell::new();
        let separated = RefCell::new(SeparatedDummies::of(tensor));
        let next = self.tensor_rule_pass_cached(
            tensor.expression.as_view(),
            || labels.get_or_init(|| setup.labels(self, None)),
            &separated,
            rules,
            memo,
            tensor.normalization_is_intrinsic().then_some(settled),
        );
        separated.into_inner().identity_result(tensor, next, None)
    }

    /// The free full Minkowski slots of the interface of `tensor`. Each one
    /// occurs at most once in every summand.
    pub(crate) fn free_full_slots(&self, tensor: &SymbolicTensor<PartialStructure>) -> Vec<Atom> {
        tensor
            .structure
            .logical_slots()
            .into_iter()
            .filter_map(|slot| {
                let PartialIndex::Explicit(index) = slot.aind else {
                    return None;
                };
                let atom = slot.rep().slot::<AbstractIndex, _>(index).to_atom();
                matches!(
                    self.slot_parts(atom.as_view()),
                    Some((Some(LorentzSpace::Full), _))
                )
                .then_some(atom)
            })
            .collect()
    }

    /// Apply the tensor-level rules to a fixed point of their own.
    fn apply_tensor_rules(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        rules: TensorRules,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let setup = LabelSetup::new(tensor);
        // One set of labels for every round, so that the splits of a free full
        // index in different rounds still share their label.
        let labels = OnceCell::new();
        // The rules emit only heads with intrinsic normalization, so the input
        // decides for every round.
        let mut settled = tensor
            .normalization_is_intrinsic()
            .then(SettledSummands::default);
        // One record for every round, so that a later round renames an already
        // rebuilt leaf from its carried ports.
        let separated = RefCell::new(SeparatedDummies::of(tensor));
        let mut expression = tensor.expression.clone();
        let mut rewritten = false;
        loop {
            let current = expression.as_view();
            let next = self.tensor_rule_pass_cached(
                current,
                || labels.get_or_init(|| setup.labels(self, rewritten.then_some(current))),
                &separated,
                rules,
                None,
                settled.as_mut(),
            );
            if next == expression {
                break;
            }
            setup.reserve(next.as_view());
            expression = next;
            rewritten = true;
        }
        separated
            .into_inner()
            .identity_result(tensor, expression, None)
    }

    /// Apply [`Self::tensor_rule_pass`] term-by-term on a top-level sum,
    /// skipping summands already proven to be fixed points without consulting
    /// or advancing [`SplitLabels`].
    ///
    /// Without `settled`, or with a summand that it does not
    /// [cover](SettledSummands::covers), this is one pass over the whole
    /// expression and settles nothing. That pass normalizes the summands only
    /// after visiting all of them, so evaluating them one at a time would run
    /// stateful normalization callbacks in another order.
    ///
    /// The fresh dummies which distributing an embedding over a sum allocates
    /// are recorded in `separated`, which the caller transports onto its result.
    fn tensor_rule_pass_cached<'a>(
        &self,
        expression: AtomView<'_>,
        mut labels: impl FnMut() -> &'a SplitLabels<'a>,
        separated: &RefCell<SeparatedDummies<'_>>,
        rules: TensorRules,
        memo: Option<&WordMemo<'_>>,
        settled: Option<&mut SettledSummands>,
    ) -> Atom {
        let Some(settled) = settled else {
            return self.tensor_rule_pass(expression, labels(), separated, rules, memo);
        };
        settled.prepare(SettledContext {
            spaces: *self,
            rules,
            word_memo: WordMemoMode::of(memo),
        });
        if !settled.covers(expression) {
            return self.tensor_rule_pass(expression, labels(), separated, rules, memo);
        }
        let AtomView::Add(sum) = expression else {
            return match self.rewrite_top_level_term(
                expression,
                &mut labels,
                separated,
                rules,
                memo,
                settled,
            ) {
                TermOutcome::Unchanged => expression.to_owned(),
                TermOutcome::Rewritten(rewritten) => rewritten,
            };
        };
        // Summands that this pass leaves alone stay borrowed from `expression`.
        let mut terms: Option<Vec<AtomOrView<'_>>> = None;
        for (index, term) in sum.iter().enumerate() {
            match self.rewrite_top_level_term(term, &mut labels, separated, rules, memo, settled) {
                TermOutcome::Rewritten(rewritten) => {
                    let out = terms.get_or_insert_with(|| {
                        let mut prefix = Vec::with_capacity(sum.get_nargs());
                        prefix.extend(sum.iter().take(index).map(AtomOrView::View));
                        prefix
                    });
                    out.push(AtomOrView::Atom(rewritten));
                }
                TermOutcome::Unchanged => {
                    if let Some(out) = terms.as_mut() {
                        out.push(AtomOrView::View(term));
                    }
                }
            }
        }
        match terms {
            Some(terms) => Atom::sum(terms),
            None => expression.to_owned(),
        }
    }

    /// Rewrite one top-level term, skipping terms already proven to be fixed
    /// points of [`Self::tensor_rule_pass`] without touching `labels`. The
    /// caller has checked that `settled` [covers](SettledSummands::covers) `term`.
    fn rewrite_top_level_term<'a>(
        &self,
        term: AtomView<'_>,
        labels: &mut impl FnMut() -> &'a SplitLabels<'a>,
        separated: &RefCell<SeparatedDummies<'_>>,
        rules: TensorRules,
        memo: Option<&WordMemo<'_>>,
        settled: &mut SettledSummands,
    ) -> TermOutcome {
        if settled.contains(term) {
            #[cfg(test)]
            BMHV_SUMMAND_CACHE_HITS.with(|count| count.set(count.get() + 1));
            return TermOutcome::Unchanged;
        }
        #[cfg(test)]
        BMHV_SUMMAND_EVALUATIONS.with(|count| count.set(count.get() + 1));
        let labels = labels();
        let before = labels.touch_count();
        let rewritten = self.tensor_rule_pass(term, labels, separated, rules, memo);
        if rewritten.as_view() != term {
            return TermOutcome::Rewritten(rewritten);
        }
        if before.is_some() && labels.touch_count() == before {
            settled.insert(rewritten);
        }
        TermOutcome::Unchanged
    }

    /// One pass of the tensor-level rules over every product of `expression`.
    /// A function argument or a power is a contraction scope of its own, whose
    /// splits take private labels.
    fn tensor_rule_pass(
        &self,
        expression: AtomView<'_>,
        labels: &SplitLabels<'_>,
        separated: &RefCell<SeparatedDummies<'_>>,
        rules: TensorRules,
        memo: Option<&WordMemo<'_>>,
    ) -> Atom {
        expression.replace_map(|node, context, out| {
            let nested;
            let labels = if context.function_level == 0 {
                labels
            } else {
                nested = labels.scoped();
                &nested
            };
            match node {
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    if let Some((_, full, sub)) = self.embedding_parts(base)
                        && let Ok(multiplicity @ (-2 | 2)) = i64::try_from(exponent)
                        && self.slot_parts(full).is_some()
                    {
                        // An embedding contracted with itself over both ports.
                        **out = ETS.metric_literal(sub, sub).pow(multiplicity / 2);
                    } else if let Some(convention) = rules.epsilon_norm
                        && let Some(inverse) =
                            EpsilonSimplifierPass::inverse_squared_norm(base, exponent, convention)
                    {
                        **out = inverse;
                    } else {
                        // Visiting a power's base just once would otherwise reuse
                        // the same generated projector indices in every copy.
                        let scoped = labels.scoped();
                        let rewritten =
                            self.tensor_rule_pass(base, &scoped, separated, rules, memo);
                        let exponent =
                            self.tensor_rule_pass(exponent, &scoped, separated, rules, memo);
                        **out = if rewritten.as_view() == base {
                            rewritten.pow(exponent)
                        } else {
                            composition::rewritten_power(
                                base,
                                rewritten,
                                exponent.as_view(),
                                &mut separated.borrow_mut(),
                                &mut || labels.fresh_index(),
                            )
                            // Powers inside scalar metadata can be outside Idenso's
                            // tensor language. Retain the original data in that case.
                            .unwrap_or_else(|_| node.to_owned())
                        };
                    }
                }
                AtomView::Mul(product) => {
                    let factors = product.iter().collect::<Vec<_>>();
                    if let Some(rewritten) =
                        self.rewrite_factors(&factors, labels, separated, rules, memo)
                    {
                        **out = rewritten;
                    }
                }
                AtomView::Fun(_) => {
                    if let Some(rewritten) = rules
                        .reduce_gammas
                        .then(|| self.split_full_word(node, labels, rules.evaluate_traces))
                        .flatten()
                        .or_else(|| self.rewrite_factors(&[node], labels, separated, rules, memo))
                    {
                        **out = rewritten;
                    }
                }
                _ => {}
            }
        })
    }

    /// Rewrite one product given by its factors, or `None` if no rule applies.
    fn rewrite_factors(
        &self,
        factors: &[AtomView<'_>],
        labels: &SplitLabels<'_>,
        separated: &RefCell<SeparatedDummies<'_>>,
        rules: TensorRules,
        memo: Option<&WordMemo<'_>>,
    ) -> Option<Atom> {
        let evaluate_traces = rules.evaluate_traces;
        // Closed cycles of separate full matrices (kernel in `4 + dh`), before the
        // single-factor split below would cut them into `2^n` terms.
        if evaluate_traces && let Some(rewritten) = self.full_cycles(factors, labels) {
            return Some(rewritten);
        }
        // Dirac words of separate matrices (traces and open lines): each
        // distinct word is evaluated once per call and reused across calls via
        // the bounded process-wide canonicalized memo.
        if rules.reduce_gammas
            && let Some(memo) = memo
            && let Some(rewritten) =
                self.evaluate_dirac_words(factors, labels, evaluate_traces, memo)
        {
            return Some(rewritten);
        }
        // Single-factor rules: the Levi-Civita tensor on the barred subspace and
        // embeddings of compact vectors.
        for (position, factor) in factors.iter().enumerate() {
            if let Some(rewritten) = self.rewrite_single_factor(*factor, labels, rules) {
                return Some(Self::replace_factors(factors, &[position], rewritten));
            }
        }
        // Embedding contractions with another factor of the product.
        for (position, factor) in factors.iter().enumerate() {
            let Some((space, full, sub)) = self.embedding_parts(*factor) else {
                continue;
            };
            let Some((Some(LorentzSpace::Full), _)) = self.slot_parts(full) else {
                continue;
            };
            for (partner, other) in factors.iter().enumerate() {
                if partner == position {
                    continue;
                }
                if let Some(rewritten) =
                    self.absorb(space, full, sub, *other, rules.epsilon_project)
                {
                    return Some(Self::replace_factors(
                        factors,
                        &[position, partner],
                        rewritten,
                    ));
                }
            }
        }
        // An embedding and its partner in different factors of this product, at
        // least one of them inside a nested sum: distribute their factors so
        // that they meet in one term. Each distributed sum keeps its private
        // pairs: a dummy colliding with a name written anywhere in the product,
        // undistributed spectators included, takes a fresh label which keeps
        // the producer owner and leaf facts of the binding it replaces.
        let meeting = self.embedding_factors_meeting_across_sum(factors);
        if !meeting.is_empty() {
            return Some(composition::distributed_factors(
                factors,
                &meeting,
                &mut separated.borrow_mut(),
                || labels.fresh_index(),
            ));
        }
        None
    }

    /// The factors to distribute when the full slot of an embedding inside one
    /// factor is also exported by another, one of the two being a sum: every
    /// factor of such a meeting pair. A slot counts only where its factor
    /// exports it as a tensor port, so a pair which a summand closes
    /// internally, even under the name of the embedding's slot, never selects
    /// its sum, and neither does a bare scalar slot such as `mink(d, mu)`,
    /// which reserves the name but supplies no structural partner. The other
    /// factors, such as a scalar colour sum, take no part in an embedding rule
    /// and stay undistributed spectators. Empty if no embedding meets across a
    /// sum.
    fn embedding_factors_meeting_across_sum(&self, factors: &[AtomView<'_>]) -> Vec<usize> {
        if factors.len() < 2
            || !factors
                .iter()
                .any(|factor| matches!(factor, AtomView::Add(_)))
        {
            return Vec::new();
        }
        let mut embedded = Vec::new();
        for (holder, factor) in factors.iter().enumerate() {
            factor.visitor(&mut |node| {
                if let Some((_, full, _)) = self.embedding_parts(node)
                    && let Some((Some(LorentzSpace::Full), _)) = self.slot_parts(full)
                {
                    embedded.push((holder, full.to_owned()));
                }
                true
            });
        }
        // Most products of a settled sum hold no embedding: count their
        // exported slots only when a full slot can meet a partner.
        if embedded.is_empty() {
            return Vec::new();
        }
        let mut matcher = SlotMatcher::default();
        let exported = factors
            .iter()
            .map(|factor| ExplicitIndexCounts::from_atom_ports(*factor, &mut matcher))
            .collect::<Vec<_>>();
        let mut selected = vec![false; factors.len()];
        for (holder, full) in &embedded {
            let Ok(slot) = matcher.parse::<LibraryRep, AbstractIndex>(full.as_view()) else {
                continue;
            };
            if exported[*holder].count(slot) != 1 {
                continue;
            }
            for (partner, other) in factors.iter().enumerate() {
                if partner != *holder
                    && (matches!(other, AtomView::Add(_))
                        || matches!(factors[*holder], AtomView::Add(_)))
                    && exported[partner].count(slot) == 1
                {
                    selected[*holder] = true;
                    selected[partner] = true;
                }
            }
        }
        (0..factors.len())
            .filter(|&position| selected[position])
            .collect()
    }

    /// The product of `factors` with the factors at `positions` replaced by `rewritten`.
    fn replace_factors(factors: &[AtomView<'_>], positions: &[usize], rewritten: Atom) -> Atom {
        factors
            .iter()
            .enumerate()
            .filter(|(position, _)| !positions.contains(position))
            .fold(rewritten, |acc, (_, factor)| acc * *factor)
    }

    /// `(space, full port, subspace port)` of an embedding tensor: a projection
    /// `Π` between the full space and one of its two subspaces.
    pub(crate) fn embedding_parts<'a>(
        &self,
        factor: AtomView<'a>,
    ) -> Option<(LorentzSpace, AtomView<'a>, AtomView<'a>)> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if function.get_symbol() != ETS.proj || function.get_nargs() != 2 {
            return None;
        }
        self.embedding_ports(function.get(0), function.get(1))
    }

    /// The parts of [`Self::embedding_parts`] from the two ports of `Π`. It is
    /// symmetric and its ports are stored in Symbolica's order, so only their
    /// spaces tell them apart.
    fn embedding_ports<'a>(
        &self,
        first: AtomView<'a>,
        second: AtomView<'a>,
    ) -> Option<(LorentzSpace, AtomView<'a>, AtomView<'a>)> {
        match (self.port_space(first)?, self.port_space(second)?) {
            (LorentzSpace::Full, LorentzSpace::Full) => None,
            (LorentzSpace::Full, space) => Some((space, first, second)),
            (space, LorentzSpace::Full) => Some((space, second, first)),
            _ => None,
        }
    }

    /// The space of a tensor port: an explicit slot or a compact vector.
    fn port_space(&self, port: AtomView<'_>) -> Option<LorentzSpace> {
        match self.slot_parts(port) {
            Some((space, _)) => space,
            None => self.vector_space(port),
        }
    }

    fn rewrite_single_factor(
        &self,
        factor: AtomView<'_>,
        labels: &SplitLabels<'_>,
        rules: TensorRules,
    ) -> Option<Atom> {
        if rules.evaluate_traces
            && let Some(split) = self.split_full_gamma(factor, labels)
        {
            return Some(split);
        }
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if (function.get_symbol() == ETS.metric || function.get_symbol() == SPENSO_TAG.dot)
            && function.get_nargs() == 2
        {
            return self.compact_scalar_product(function.get_symbol(), factor);
        }
        if !rules.epsilon_project || function.get_symbol() != *EPSILON_SYMBOL {
            return None;
        }
        let mut changed = false;
        let mut embeddings = Atom::one();
        let mut arguments = Vec::with_capacity(function.get_nargs());
        for argument in function.iter() {
            if let Some((space, index)) = self.slot_parts(argument) {
                match space {
                    Some(LorentzSpace::Hat) => return Some(Atom::Zero),
                    Some(LorentzSpace::Full) => {
                        let x = labels.part(LorentzSpace::Bar, argument);
                        embeddings *= Self::embedding(
                            self.slot(LorentzSpace::Full, index.to_owned()),
                            self.slot(LorentzSpace::Bar, x.clone()),
                        );
                        arguments.push(self.slot(LorentzSpace::Bar, x));
                        changed = true;
                        continue;
                    }
                    _ => {}
                }
            } else if let Some(space) = self.vector_space(argument) {
                match space {
                    LorentzSpace::Hat => return Some(Atom::Zero),
                    LorentzSpace::Full => {
                        let Some((projection, part)) =
                            self.vector_part(argument, LorentzSpace::Bar, || {
                                self.slot(LorentzSpace::Bar, labels.fresh())
                            })
                        else {
                            return Some(Atom::Zero);
                        };
                        embeddings *= projection;
                        arguments.push(part);
                        changed = true;
                        continue;
                    }
                    LorentzSpace::Bar => {}
                }
            }
            arguments.push(argument.to_owned());
        }
        changed.then(|| {
            embeddings
                * FunctionBuilder::new(*EPSILON_SYMBOL)
                    .add_args(&arguments)
                    .finish()
        })
    }

    /// The scalar product of two compact vectors of different spaces, taken in
    /// their common subspace (`kbar . p = kbar . pbar`, `kbar . phat = 0`), or
    /// `None` if the spaces agree or an argument is not a compact vector.
    fn compact_scalar_product(&self, head: Symbol, product: AtomView<'_>) -> Option<Atom> {
        let AtomView::Fun(function) = product else {
            return None;
        };
        let mut arguments = function.iter();
        let (left, right) = (arguments.next()?, arguments.next()?);
        let left_space = self.vector_space(left)?;
        let right_space = self.vector_space(right)?;
        let common = match (left_space, right_space) {
            _ if left_space == right_space => return None,
            (LorentzSpace::Full, space) | (space, LorentzSpace::Full) => space,
            _ => return Some(Atom::Zero),
        };
        let left = self.compact_vector_in(left, common)?;
        let right = self.compact_vector_in(right, common)?;
        if left.is_zero() || right.is_zero() {
            return Some(Atom::Zero);
        }
        Some(
            FunctionBuilder::new(head)
                .add_arg(left)
                .add_arg(right)
                .finish(),
        )
    }

    /// Contract the embedding `Pi_space(full, sub)` with `other` over the full
    /// slot `full`, or `None` if `other` does not carry that slot in a position
    /// the scheme absorbs.
    fn absorb(
        &self,
        space: LorentzSpace,
        full: AtomView<'_>,
        sub: AtomView<'_>,
        other: AtomView<'_>,
        epsilon: bool,
    ) -> Option<Atom> {
        if let Some((_, other_full, other_sub)) = self.embedding_parts(other) {
            // The metric of a common subspace, or zero between the two.
            return (other_full == full).then(|| ETS.proj_literal(sub, other_sub));
        }
        let AtomView::Fun(function) = other else {
            return None;
        };
        let symbol = function.get_symbol();
        if symbol == SPENSO_TAG.chain || symbol == SPENSO_TAG.trace {
            // A gamma matrix inside a word.
            let mut found = false;
            let arguments = function
                .iter()
                .map(|argument| match argument {
                    AtomView::Fun(gamma)
                        if !found
                            && gamma.get_symbol() == AGS.gamma
                            && gamma.get_nargs() == 3
                            && gamma.iter().nth(2) == Some(full) =>
                    {
                        found = true;
                        FunctionBuilder::new(AGS.gamma)
                            .add_args(gamma.iter().take(2))
                            .add_arg(sub)
                            .finish()
                    }
                    _ => argument.to_owned(),
                })
                .collect::<Vec<_>>();
            return found.then(|| FunctionBuilder::new(symbol).add_args(&arguments).finish());
        }
        if symbol == AGS.gamma && function.get_nargs() == 3 && function.iter().nth(2) == Some(full)
        {
            return Some(
                FunctionBuilder::new(AGS.gamma)
                    .add_args(function.iter().take(2))
                    .add_arg(sub)
                    .finish(),
            );
        }
        if epsilon && symbol == *EPSILON_SYMBOL && function.iter().any(|argument| argument == full)
        {
            if space == LorentzSpace::Hat {
                return Some(Atom::Zero);
            }
            return Some(
                FunctionBuilder::new(symbol)
                    .add_args(function.iter().map(|argument| {
                        if argument == full {
                            sub.to_owned()
                        } else {
                            argument.to_owned()
                        }
                    }))
                    .finish(),
            );
        }
        if symbol == ETS.metric && function.get_nargs() == 2 {
            let mut arguments = function.iter();
            let (first, second) = (arguments.next()?, arguments.next()?);
            let other_slot = if first == full {
                second
            } else if second == full {
                first
            } else {
                return None;
            };
            return match self.slot_parts(other_slot) {
                Some((Some(LorentzSpace::Full), _)) => {
                    Some(Self::embedding(other_slot.to_owned(), sub.to_owned()))
                }
                _ => None,
            };
        }
        if symbol.has_tag(&SPENSO_TAG.rank1) && function.iter().last() == Some(full) {
            // `V(..., sub)` for an explicit slot, or the scalar product with the
            // compact vector that the subspace port holds. A fixed coordinate
            // vector is translated, vanishes, or stays behind the projection.
            return Some(if Self::is_basis_vector(other) {
                ETS.proj_literal(self.compact_vector_in(other, LorentzSpace::Full)?, sub)
            } else if self.vector_space(sub).is_some() {
                ETS.metric_literal(self.compact_vector_in(other, space)?, sub)
            } else {
                Self::with_last_argument(other, sub.to_owned())
            });
        }
        None
    }

    /// Declare the rank-one vectors with heads in `vectors` four-dimensional
    /// (for example the external momenta of physical legs): their hatted parts
    /// vanish. A full component `V(mink(d, mu))` becomes
    /// `Π(mink(d, mu), mink(slice(d, 0, 4), x)) V(mink(slice(d, 0, 4), x))`, a
    /// compact full vector `V(mink(d))` becomes `V(mink(slice(d, 0, 4)))`, and every
    /// hatted occurrence becomes zero.
    /// Apply it once before [`SymbolicTensor::simplify_algebra`]; the scheme
    /// never creates new full occurrences of these vectors.
    ///
    /// # Errors
    ///
    /// Propagates a failure to establish the unchanged tensor interface.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use idenso::tensor::SymbolicTensor;
    /// use spenso::network::tags::SPENSO_TAG;
    /// use symbolica::{atom::{Atom, FunctionBuilder}, symbol};
    ///
    /// let (d, dh) = (symbol!("decl_doc::d"), symbol!("decl_doc::dh"));
    /// let spaces = BmhvSpaces::new(d, dh)?;
    /// let p = SPENSO_TAG.rank_one_tensor_symbol("decl_doc::p");
    /// let phat = FunctionBuilder::new(p).add_arg(spaces.hat_rep().to_symbolic([])).finish();
    /// let dot = spenso::network::library::symbolic::ETS.metric_literal(&phat, &phat);
    /// let declared = spaces.declare_four_dimensional(&SymbolicTensor::infer(dot)?, [p])?;
    /// assert_eq!(declared.expression(), &Atom::Zero);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn declare_four_dimensional(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        vectors: impl IntoIterator<Item = Symbol>,
    ) -> Result<SymbolicTensor<PartialStructure>, BmhvError> {
        let vectors = vectors.into_iter().collect::<Vec<_>>();
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
        let declare = |node: AtomView<'_>| -> Option<Atom> {
            let AtomView::Fun(function) = node else {
                return None;
            };
            if !vectors.contains(&function.get_symbol())
                || !function.get_symbol().has_tag(&SPENSO_TAG.rank1)
            {
                return None;
            }
            let last = function.iter().last()?;
            if let Some((space, index)) = self.slot_parts(last) {
                match space? {
                    LorentzSpace::Hat => Some(Atom::Zero),
                    LorentzSpace::Full => {
                        let x = self.slot(LorentzSpace::Bar, dummies.fresh_index().to_atom());
                        let barred = Self::vector_on(node, x.clone())?;
                        Some(
                            Self::embedding(self.slot(LorentzSpace::Full, index.to_owned()), x)
                                * barred,
                        )
                    }
                    LorentzSpace::Bar => None,
                }
            } else {
                match self.compact_space(last)?? {
                    LorentzSpace::Hat => Some(Atom::Zero),
                    LorentzSpace::Full => self.compact_vector_in(node, LorentzSpace::Bar),
                    LorentzSpace::Bar => None,
                }
            }
        };
        let expression = tensor.expression.replace_map(|node, _, out| {
            if let AtomView::Fun(product) = node
                && [ETS.metric, SPENSO_TAG.dot].contains(&product.get_symbol())
                && product.get_nargs() == 2
                && product
                    .iter()
                    .all(|vector| self.vector_space(vector).is_some())
            {
                // Both operands of a scalar product move to their common
                // subspace at once: an interface never mixes their spaces.
                let operands = product
                    .iter()
                    .map(|vector| declare(vector).unwrap_or_else(|| vector.to_owned()))
                    .collect::<Vec<_>>();
                **out = if operands.iter().any(Atom::is_zero) {
                    Atom::Zero
                } else {
                    let declared = FunctionBuilder::new(product.get_symbol())
                        .add_args(&operands)
                        .finish();
                    self.compact_scalar_product(product.get_symbol(), declared.as_view())
                        .unwrap_or(declared)
                };
            } else if let AtomView::Pow(power) = node
                && let (base, exponent) = power.get_base_exp()
                && let Ok(exponent @ 2..) = i64::try_from(exponent)
                && declare(base).is_some()
            {
                // Every copy of a repeated component gets its own dummy.
                **out = (0..exponent).fold(Atom::one(), |product, _| {
                    product * declare(base).expect("the declaration applies to every copy")
                });
            } else if let Some(declared) = declare(node) {
                **out = declared;
            }
        });
        Ok(tensor.with_identity_result(expression, None)?)
    }

    /// Write every occurrence of the rank-one vectors `vectors` through their
    /// full components, the inverse of the absorption rules: a loop momentum
    /// prepared for a `d`-dimensional tensor reduction.
    ///
    /// Each entry of `vectors` is the compact full form of a vector, for
    /// example `k(mink(d))`; an occurrence is the same function with any
    /// Minkowski representation in its last argument. In every expanded term
    ///
    /// - a barred or hatted component becomes a full component through an
    ///   embedding, `k(mink(b, x)) -> Π(mink(d, a), mink(b, x)) k(mink(d, a))` for
    ///   the barred dimension `b = slice(d, 0, 4)` and the hatted one
    ///   `b = slice(d, 4, dh)`;
    /// - a scalar product of compact vectors in the barred or hatted space,
    ///   `g(k(mink(b)), q(mink(b)))` or its `dot` form, becomes the product of
    ///   the components `k(mink(b, x)) q(mink(b, x))`, then as above;
    /// - a compact vector in a linear Lorentz port (a slash, epsilon, metric or
    ///   embedding) becomes a fresh slot contracted with the vector component.
    ///   These components can move through a matrix word. In a scalar function
    ///   such as `F(khat.khat)`, the contraction stays inside the argument of `F`.
    ///   Scalar products of different subspaces use their common projection.
    ///
    /// Full components and scalar products of compact *full* vectors are
    /// kept: they are what the `d`-dimensional tensor reducer of `feynkit-tensor`
    /// consumes. Repeated
    /// factors are rewritten copy by copy, each with its own dummies. Apply
    /// [`SymbolicTensor::simplify_algebra`] with the scheme after the
    /// reduction: the embeddings then close into `gbar`, `ghat`, `0` and the
    /// tag `dh` of every closed hatted cycle.
    ///
    /// # Errors
    ///
    /// Returns [`BmhvError::UnsupportedVectorPosition`] when a compact subspace
    /// vector has no recognized linear Lorentz port. Propagates tensor interface errors.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings};
    /// use idenso::tensor::{AlgebraSettings, SymbolicTensor};
    /// use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
    /// use spenso::structure::representation::{Minkowski, Representation};
    /// use symbolica::{atom::{AtomCore, FunctionBuilder}, symbol};
    ///
    /// let (d, dh) = (symbol!("embed_doc::d"), symbol!("embed_doc::dh"));
    /// let spaces = BmhvSpaces::new(d, dh)?;
    /// let k = SPENSO_TAG.rank_one_tensor_symbol("embed_doc::k");
    /// let compact = |space: Representation<Minkowski>| {
    ///     FunctionBuilder::new(k).add_arg(space.to_symbolic([])).finish()
    /// };
    /// // khat^2 = k^a k^b Π(a, y) Π(b, y): only full components of k remain.
    /// let khat = compact(spaces.hat_rep());
    /// let square = SymbolicTensor::infer(ETS.metric_literal(&khat, &khat))?;
    /// let embedded = spaces.embed_in_full_space(&square, [compact(spaces.full_rep())])?;
    /// assert!(!embedded.expression().contains(&khat));
    /// // The scheme's absorption rules undo the rewrite.
    /// let settings = AlgebraSettings {
    ///     gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
    ///     ..Default::default()
    /// };
    /// assert_eq!(embedded.simplify_algebra(&settings)?.expression(), square.expression());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn embed_in_full_space(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        vectors: impl IntoIterator<Item = Atom>,
    ) -> Result<SymbolicTensor<PartialStructure>, BmhvError> {
        let embedding = MomentumEmbedding::new(self, vectors, tensor);
        let expression = embedding.rewrite(tensor.expression.as_view())?;
        Ok(embedding
            .into_separated()
            .identity_result(tensor, expression, None)?)
    }

    /// The physical projection `P`, the four-dimensional limit of an
    /// expression whose contractions are all carried out: every hatted object
    /// with an external index and every hatted external vector is set to zero,
    /// the barred `Π` identifies a full index with its barred part, and every
    /// remaining full or barred representation, `mink(d)` or
    /// `mink(slice(d, 0, 4))`, becomes the native `mink(4)`: the result no longer
    /// refers to the full space. The scalars `d` and `dh` are kept: `dh` from
    /// closed hatted cycles survives the projection.
    ///
    /// # Errors
    ///
    /// [`BmhvError::OpenDummy`] for a surviving term with an unresolved full or
    /// hatted contraction, since the projection does not commute with contractions. A
    /// tensor with such an index in the place of an index or a vector is one too, as in
    /// `g(T(mink(d)), U(mink(d)))`. Only a metric or a scalar product can have one, beside
    /// an index or a vector that is not hatted;
    /// [`BmhvError::CoordinateProduct`] for two hatted coordinate vectors in such a term;
    /// [`BmhvError::HattedScalarArgument`] for a place that is not linear and has no
    /// known limit, even if another factor vanishes, for a hatted object in a sum that is
    /// not expanded, and for another slice of the full space than the barred and the
    /// hatted one and those within the barred one. A place that is not linear is a power
    /// whose exponent is no positive integer, base and exponent together, or all the
    /// arguments of one call that are not linear, together. It passes only without a
    /// Lorentz object, with only scalar products of two full vectors, as `1 / (1 + k^2)`,
    /// or with only barred and native objects that have indices in at most one of these
    /// two spaces. So `1 / (1 + khat^2)` and `1 / (q^2 - qbar^2)` are refused. Functions
    /// are taken as regular and denominators as nonzero at the projected momenta. Reduce
    /// chains and traces first;
    /// [`BmhvError::ProjectedIndexCollision`] if two different free slots, such
    /// as `mink(d, i)` and `mink(slice(d, 0, 4), i)`, would become the same native
    /// slot; [`BmhvError::Tensor`] if the projected interface cannot be established.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use idenso::tensor::SymbolicTensor;
    /// use spenso::{network::library::symbolic::ETS, structure::representation::{Minkowski, RepName}};
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let (d, dh) = (symbol!("proj_doc::d"), symbol!("proj_doc::dh"));
    /// let spaces = BmhvSpaces::new(d, dh)?;
    /// let (mu, nu) = (Atom::var(symbol!("proj_doc::mu")), Atom::var(symbol!("proj_doc::nu")));
    /// // The full and the barred metric both become the native g^{mu nu}.
    /// let four = Minkowski {}.new_rep(4);
    /// let expected = ETS.metric_literal(four.to_symbolic([mu.clone()]), four.to_symbolic([nu.clone()]));
    /// for space in [spaces.full_rep(), spaces.bar_rep()] {
    ///     let metric = ETS.metric_literal(space.to_symbolic([mu.clone()]), space.to_symbolic([nu.clone()]));
    ///     let projected = spaces.physical_projection(&SymbolicTensor::infer(metric)?)?;
    ///     assert_eq!(projected.expression(), &expected);
    /// }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn physical_projection(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, BmhvError> {
        // Another slice of the full space has no limit, wherever it stands.
        let mut checked = Ok(());
        tensor.expression.as_view().visitor(&mut |part| {
            if matches!(part, AtomView::Fun(_))
                && let Ok(slice) = Dimension::try_from(part)
                && self.native_dimension(slice).is_none()
            {
                checked = Err(BmhvError::HattedScalarArgument(part.to_canonical_string()));
            }
            checked.is_ok()
        });
        checked?;
        // Embeddings in their canonical forms first (without evaluating traces or splitting gammas).
        let tensor = &self.apply_tensor_rules(
            tensor,
            TensorRules {
                reduce_gammas: false,
                evaluate_traces: false,
                epsilon_project: true,
                epsilon_norm: None,
            },
        )?;
        let mut native = self.projected_interface(tensor)?;
        // Per expanded term (a product of sums repeats a free index once per
        // term): a place without a known limit is refused first. Then a term
        // vanishes with a hatted external factor, and a remaining contraction in
        // the full or the hatted space is refused.
        let expanded = tensor.expanded(None, false)?;
        let terms = match expanded.expression.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let mut kept = Vec::with_capacity(terms.len());
        for term in terms {
            let mut objects = LorentzObjects::default();
            self.collect_objects(term, 1, false, &mut objects)?;
            if objects.vanish() {
                continue;
            }
            if let Some(error) = objects.unresolved() {
                return Err(error);
            }
            kept.push(term);
        }
        let projected = Atom::sum(&kept);
        let projected = expanded.with_identity_result(projected, None)?;
        // A summed index takes a fresh name if its native slot is another one's.
        let fresh = SymbolicTensor::<PartialStructure>::reserved_dummies([&projected]);
        let projected = projected
            .freshened_private_bindings(|slot| !native.insert(self.native_slot(slot)), &fresh)?;
        // The full and the barred space become the native four-space, in the
        // payload and the ports, and a slice within the barred space the same
        // coordinates of the native one.
        let mapped = projected.map_representation_dimensions(|representation, dimension| {
            if representation.base() == LibraryRep::from(Minkowski {})
                && let Ok(space) = Dimension::try_from(dimension)
                && let Some(native) = self.native_dimension(space)
            {
                return native.to_symbolic();
            }
            dimension.to_owned()
        })?;
        // The barred `Π` is now the identity of the native space. Apply its
        // identities to indices spelled like wildcards as well.
        let identified = mapped.expression.replace_map(|node, _, out| {
            if let AtomView::Fun(function) = node
                && function.get_symbol() == ETS.proj
                && function.get_nargs() == 2
            {
                **out = ETS.proj_literal(function.get(0), function.get(1));
            }
        });
        let identified = mapped.with_identity_result(identified, None)?;
        Ok(identified.contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })?)
    }

    /// The dimension that replaces `dimension` in the physical projection: `4`
    /// for the full and the barred space, the same coordinates of the native
    /// four-space for a slice within the barred space, and `dimension` itself for the
    /// hatted space and outside the full one. `None` for another slice of the full space.
    fn native_dimension(&self, dimension: Dimension) -> Option<Dimension> {
        let native = Dimension::Concrete(4);
        match dimension.relation(self.bar_dim()) {
            SliceRelation::Same | SliceRelation::Within => {
                native.slice(dimension.offset(), dimension.size()).ok()
            }
            SliceRelation::Unrelated => Some(dimension),
            _ if dimension == self.full_dim() => Some(native),
            _ => (dimension == self.hat_dim()).then_some(dimension),
        }
    }

    /// The slot of the physical projection that replaces the Minkowski `slot`.
    fn native_slot(
        &self,
        slot: Slot<LibraryRep, AbstractIndex>,
    ) -> Slot<LibraryRep, AbstractIndex> {
        let space = slot.rep();
        let dimension = self.native_dimension(space.dim).unwrap_or(space.dim);
        space.rep.new_rep(dimension).slot(slot.aind())
    }

    /// The free slots of the physical projection. Refuse an interface in which
    /// two of them become the same native slot:
    /// `Π(mink(d, i), mink(slice(d, 0, 4), i))` has two free indices, while
    /// `g(mink(4, i), mink(4, i))` is a trace.
    fn projected_interface(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<HashSet<Slot<LibraryRep, AbstractIndex>>, BmhvError> {
        let mut projected = HashSet::new();
        for slot in tensor.structure.logical_slots() {
            let PartialIndex::Explicit(index) = slot.aind else {
                continue;
            };
            let space = slot.rep();
            if space.rep.base() != LibraryRep::from(Minkowski {}) {
                continue;
            }
            let native = self.native_slot(space.slot(index));
            if !projected.insert(native) {
                return Err(BmhvError::ProjectedIndexCollision(
                    native.to_atom().to_canonical_string(),
                ));
            }
        }
        Ok(projected)
    }

    /// Whether `node` is a fixed coordinate vector along a hatted direction, as
    /// `δ(cind(5), mink(d))`.
    fn is_hatted_basis_vector(&self, node: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = node else {
            return false;
        };
        let port = function.iter().last();
        Self::is_basis_vector(node)
            && match port.and_then(|port| self.representation_space(port)?) {
                Some(LorentzSpace::Full) => self
                    .compact_vector_in(node, LorentzSpace::Bar)
                    .is_some_and(|part| part.is_zero()),
                space => space == Some(LorentzSpace::Hat),
            }
    }

    /// The space of an index, a compact representation or a compact vector, also of a
    /// vector with factors; hatted for a hatted coordinate vector in the full space. `None`
    /// for a tensor and for a sum with one.
    fn argument_space(&self, argument: AtomView<'_>) -> Option<Option<LorentzSpace>> {
        let space = |part| self.argument_space(part);
        let vector = self.compact_vector_space(argument);
        match argument {
            AtomView::Add(sum) => sum.iter().map(space).reduce(Option::and)?,
            AtomView::Mul(product) => product.iter().find_map(space),
            _ if self.is_hatted_basis_vector(argument) => vector.map(|_| Some(LorentzSpace::Hat)),
            _ => self.representation_space(argument).or(vector),
        }
    }

    /// One spelling of a slot: `h(7)` and `h(7, 0)` are the same index.
    fn slot_key(slot: AtomView<'_>) -> Atom {
        SlotMatcher::default()
            .parse::<LibraryRep, AbstractIndex>(slot)
            .map_or_else(|_| slot.to_owned(), |slot| slot.to_atom())
    }

    /// The space of an index without a name over which `word` sums: a trace does, and a
    /// chain of several letters. One letter can hold several, as `sym(a, b)`.
    fn summed_space(&self, word: FunView<'_>) -> Option<Option<LorentzSpace>> {
        let (end, head) = (word.iter().next()?, word.get_symbol());
        let mut letters = if head == SPENSO_TAG.trace { 2 } else { 0 };
        for letter in word.iter().skip(2).filter(|_| head == SPENSO_TAG.chain) {
            letter.visitor(&mut |part| {
                letters += usize::from(part.get_symbol() == Some(SPENSO_TAG.chain_in));
                true
            });
        }
        self.argument_space(end).filter(|_| letters > 1)
    }

    /// Collect the `objects` of a part of an expanded term, which writes it `repeated`
    /// times and `paired` in a scalar product. An object counts at a linear place: as a
    /// factor, in a positive integral power, at a tensor port or in a letter of a chain or
    /// a trace.
    ///
    /// # Errors
    ///
    /// [`BmhvError::HattedScalarArgument`] for any other place without a
    /// [known limit](LorentzObjects::has_known_limit), where all such arguments of one
    /// call are one place, and for a hatted object in a sum that is not expanded.
    fn collect_objects(
        &self,
        node: AtomView<'_>,
        repeated: usize,
        paired: bool,
        objects: &mut LorentzObjects,
    ) -> Result<(), BmhvError> {
        if let Some(space) = self.representation_space(node) {
            // A slice within the barred space counts as barred.
            let sliced = matches!(node, AtomView::Fun(port) if Dimension::try_from(port.get(0))
                .is_ok_and(|size| size.relation(self.bar_dim()) == SliceRelation::Within));
            let space = space.or(sliced.then_some(LorentzSpace::Bar));
            objects.spaces.insert((space, true));
            let hatted = space == Some(LorentzSpace::Hat);
            // A hatted port without a name that is written twice is summed.
            let once = repeated == 1 || !hatted && repeated < LorentzObjects::SUMMED;
            if self.slot_parts(node).is_none() && once {
                objects.hatted_vectors += usize::from(hatted);
            } else if hatted || space == Some(LorentzSpace::Full) {
                let index = Self::slot_key(node);
                objects.count_index(index.clone(), repeated);
                objects.hatted_indices.extend(hatted.then_some(index));
            }
            return Ok(());
        }
        let hatted = objects.hatted();
        let products = [ETS.metric, SPENSO_TAG.dot].map(Some);
        let product = products.contains(&node.get_symbol());
        let parts: Vec<_> = match node {
            AtomView::Mul(product) => product.iter().map(|part| (part, repeated, true)).collect(),
            AtomView::Add(sum) => sum.iter().map(|part| (part, repeated, true)).collect(),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let times = natural(exponent);
                let repeated = repeated.saturating_mul(times.unwrap_or(1));
                vec![(base, repeated, times.is_some()), (exponent, 1, false)]
            }
            AtomView::Fun(function) => {
                let head = function.get_symbol();
                let vector = self.compact_vector_space(node);
                if self.is_hatted_basis_vector(node) {
                    objects.spaces.insert((Some(LorentzSpace::Hat), false));
                    objects.hatted_coordinates =
                        objects.hatted_coordinates.saturating_add(repeated);
                } else if let Some(space) = vector {
                    let full = space == Some(LorentzSpace::Full);
                    objects.spaces.insert((space, full && !paired));
                    objects.hatted_vectors += usize::from(space == Some(LorentzSpace::Hat));
                }
                if let Some((LorentzSpace::Hat, full, _)) = self.embedding_parts(node)
                    && self.slot_parts(full).is_some()
                {
                    objects.hatted_indices.push(Self::slot_key(full));
                }
                if let Some(space) = self.summed_space(function) {
                    objects.spaces.insert((space, true));
                    if matches!(space, Some(LorentzSpace::Full | LorentzSpace::Hat)) {
                        objects.count_index(node.to_owned(), 2);
                    }
                }
                // The space of a compact vector or a trace is no object of its own.
                let typed = vector.is_some() || head == SPENSO_TAG.trace;
                // Contraction leaves one tensor in a metric. What stands beside it fills its
                // port, but a hatted coordinate vector there could meet another one. A
                // projector can join two spaces, so it does not say which port is filled.
                let mut spaces = function.iter().filter_map(|port| self.argument_space(port));
                let filled = product && spaces.any(|space| space != Some(LorentzSpace::Hat));
                let arguments = function.iter().enumerate();
                arguments
                    .filter(|(_, argument)| !typed || self.compact_space(*argument).is_none())
                    .map(|(position, argument)| {
                        let linear = LinearPort::holds(self, head, position, argument);
                        let port = LinearPort::at(head, position);
                        let tensor = !filled
                            && matches!(port, Some(LinearPort::Lorentz))
                            && self.argument_space(argument).is_none();
                        let summed = tensor.then_some(LorentzObjects::SUMMED);
                        (argument, summed.unwrap_or(repeated), linear)
                    })
                    .collect()
            }
            AtomView::Num(_) | AtomView::Var(_) => Vec::new(),
        };
        let refused = || BmhvError::HattedScalarArgument(node.to_canonical_string());
        let mut place = LorentzObjects::default();
        let paired = product || paired && !matches!(node, AtomView::Fun(_));
        for (part, repeated, linear) in parts {
            let objects = if linear { &mut *objects } else { &mut place };
            let collected = self.collect_objects(part, repeated, paired, objects);
            collected.map_err(|error| if linear { error } else { refused() })?;
        }
        if !place.has_known_limit()
            || matches!(node, AtomView::Add(_)) && objects.hatted() != hatted
        {
            return Err(refused());
        }
        objects.spaces.extend(place.spaces);
        Ok(())
    }

    /// Whether the scheme of `settings` is BMHV, and its spaces.
    pub(crate) fn of(settings: &AlgebraSettings) -> Option<Self> {
        let GammaScheme::Bmhv(spaces) = settings.gamma?.scheme else {
            return None;
        };
        Some(spaces)
    }
}

#[cfg(test)]
mod tests;
