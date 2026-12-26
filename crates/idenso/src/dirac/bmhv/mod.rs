//! The BMHV scheme of the Dirac algebra: the scheme's spaces, the tensor-level
//! rules and the physical projection. The rules and their order are documented
//! on [`BmhvSpaces`]; the word-level canonicalisation lives in
//! `dirac::simplify::bmhv_words`.

use std::{
    cell::RefCell,
    collections::{HashMap, HashSet},
};

use spenso::{
    network::{library::symbolic::ETS, parsing::ParseState, tags::SPENSO_TAG},
    structure::{
        abstract_index::AbstractIndex,
        partial::PartialStructure,
        representation::{LibraryRep, Minkowski, RepName},
        slot::{ParseableAind, SlotMatch, SlotMatcher},
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use thiserror::Error;

use crate::{
    epsilon::EPSILON_SYMBOL,
    tensor::{
        AlgebraSettings, ContractSettings, ReductionStatus, SymbolicTensor,
        inference::TensorInferenceError, simplification::ReductionRequest,
    },
};

use super::{AGS, GammaScheme, simplify::WordMemo};

/// The two embedding tensors of the BMHV scheme; see [`BmhvSpaces`].
///
/// # Examples
///
/// ```
/// use idenso::dirac::{BMHV, BmhvEmbeddings};
///
/// let embeddings: &BmhvEmbeddings = &BMHV;
/// assert_ne!(embeddings.bar, embeddings.hat);
/// ```
pub struct BmhvEmbeddings {
    /// `spenso::PiBar(mink(d, mu), mink(4, x))`: the barred part of a full index.
    pub bar: Symbol,
    /// `spenso::PiHat(mink(d, mu), mink(dh, y))`: the hatted part of a full index.
    pub hat: Symbol,
}

spenso::symbolica_init_lazy_static! {
    /// The embedding tensors `spenso::PiBar` and `spenso::PiHat`, defined once for
    /// every user of the scheme. Their first port is full, their second barred or
    /// hatted.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BMHV;
    ///
    /// assert_eq!(BMHV.bar.get_name(), "spenso::PiBar");
    /// assert_eq!(BMHV.hat.get_name(), "spenso::PiHat");
    /// ```
    pub static BMHV, BMHV_INNER: BmhvEmbeddings = || BmhvEmbeddings {
        bar: spenso::tensor_symbol!("spenso::PiBar"),
        hat: spenso::tensor_symbol!("spenso::PiHat"),
    };
}

/// The Lorentz subspace of a Minkowski slot in the BMHV scheme.
///
/// # Examples
///
/// ```
/// use idenso::dirac::{BmhvSpaces, LorentzSpace};
/// use symbolica::{atom::Atom, symbol};
///
/// let spaces = BmhvSpaces::new(symbol!("space_doc::d"), symbol!("space_doc::dh"))?;
/// assert_eq!(spaces.space(Atom::num(4).as_view()), Some(LorentzSpace::Bar));
/// assert_eq!(spaces.space(Atom::var(spaces.hat()).as_view()), Some(LorentzSpace::Hat));
/// # Ok::<(), idenso::dirac::BmhvError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum LorentzSpace {
    /// The four-dimensional subspace, `mink(4)`.
    Bar,
    /// The `(d - 4)`-dimensional subspace, `mink(dh)`.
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
/// the hatted dimension `dh`. A Minkowski slot `mink(4, i)` is barred,
/// `mink(dh, i)` hatted and `mink(d, i)` full. The scheme is selected with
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
///    tensors, `gamma^mu = PiBar(mu, x) gammabar^x + PiHat(mu, y) gammahat^y`;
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
/// a hatted trace) always gives `dh`, and `d` survives only in the full port of an
/// embedding (a free full index of the word) and in the caller's scalars.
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
/// belong to the caller.
///
/// # Separate matrices
///
/// Matrices written separately with explicit spinor indices (as a Feynman
/// integrand writes a fermion loop or line) are treated as their words, and
/// because a word's value does not depend on its context, each distinct word
/// is reduced once per call of the algebra: a closed loop (a trace) and an
/// open line of two or more matrices are written as one word, reduced alone
/// and replaced by that value, with fresh dummies at each use. Before the word
/// is formed, a slot of a matrix is carried through its partner outside the
/// word (a metric of its space, an embedding, two embeddings joined at their
/// full port, a vector, which makes a slash), so that equal words written
/// with different labels meet. A separate full matrix outside such a word is
/// split together with its partner in the same product: a contracted pair
/// into a barred and a hatted pair, a contraction with a vector into the
/// barred and the hatted slash, without the embeddings of step 1.
///
/// # Embedding tensors
///
/// A free full index is carried into a subspace by the opaque tensors
/// [`BMHV`]`.bar = spenso::PiBar(mink(d, mu), mink(4, x))` and
/// [`BMHV`]`.hat = spenso::PiHat(mink(d, mu), mink(dh, y))`, the identity maps of
/// the subspaces seen from the full space. The scheme contracts them with every
/// object whose full slot they meet: `PiBar PiBar = gbar`, `PiHat PiHat = ghat`,
/// `PiBar PiHat = 0` on a contracted full index; a gamma matrix, a rank-one
/// vector, a metric or the Levi-Civita tensor absorbs them (`PiBar(mu, x) k_mu =
/// kbar_x`). Vertex rules written in split form can use the same tensors for
/// barred and hatted leg indices.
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
/// use spenso::{structure::representation::{Minkowski, RepName}, trace};
/// use symbolica::{atom::{Atom, AtomCore}, symbol};
///
/// let (d, dh) = (symbol!("bmhv_doc::d"), symbol!("bmhv_doc::dh"));
/// let spaces = BmhvSpaces::new(d, dh)?;
/// let hat = Minkowski {}.new_rep(dh);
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

/// Failures of the BMHV operations; the refusal of an open dummy is shown in
/// the example of [`BmhvSpaces::physical_projection`].
///
/// # Examples
///
/// ```
/// use idenso::dirac::{BmhvError, BmhvSpaces};
/// use symbolica::symbol;
///
/// let d = symbol!("error_doc::d");
/// let error = BmhvSpaces::new(d, d).unwrap_err();
/// assert!(matches!(error, BmhvError::SameDimension(_)));
/// ```
#[derive(Debug, Error)]
pub enum BmhvError {
    /// The full and hatted dimensions must be two different symbols.
    #[error("the full and hatted BMHV dimensions must be different symbols, got {0} twice")]
    SameDimension(String),
    /// The physical projection does not commute with contractions; it refuses
    /// an expression with a summed full or hatted index.
    #[error(
        "the physical projection needs every full and hatted index contracted first; \
         {0} is still summed"
    )]
    OpenDummy(String),
    /// The tensor interface of an intermediate result could not be established.
    #[error(transparent)]
    Tensor(#[from] TensorInferenceError),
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
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use symbolica::symbol;
    ///
    /// let (d, dh) = (symbol!("new_doc::d"), symbol!("new_doc::dh"));
    /// assert!(BmhvSpaces::new(d, dh).is_ok());
    /// assert!(BmhvSpaces::new(dh, dh).is_err());
    /// ```
    pub fn new(full: Symbol, hat: Symbol) -> Result<Self, BmhvError> {
        if full == hat {
            return Err(BmhvError::SameDimension(full.get_name().to_owned()));
        }
        Ok(Self { full, hat })
    }

    /// The symbol of the full dimension `d`.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use symbolica::symbol;
    ///
    /// let d = symbol!("full_doc::d");
    /// let spaces = BmhvSpaces::new(d, symbol!("full_doc::dh"))?;
    /// assert_eq!(spaces.full(), d);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn full(&self) -> Symbol {
        self.full
    }

    /// The symbol of the hatted dimension `dh`.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::BmhvSpaces;
    /// use symbolica::symbol;
    ///
    /// let dh = symbol!("hat_doc::dh");
    /// let spaces = BmhvSpaces::new(symbol!("hat_doc::d"), dh)?;
    /// assert_eq!(spaces.hat(), dh);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn hat(&self) -> Symbol {
        self.hat
    }

    /// The subspace of a Minkowski dimension, or `None` for a dimension that is
    /// not `4`, `dh` or `d`.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, LorentzSpace};
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// let spaces = BmhvSpaces::new(symbol!("subspace_doc::d"), symbol!("subspace_doc::dh"))?;
    /// assert_eq!(spaces.space(Atom::var(spaces.full()).as_view()), Some(LorentzSpace::Full));
    /// assert_eq!(spaces.space(Atom::num(3).as_view()), None);
    /// assert_eq!(spaces.space(Atom::var(symbol!("subspace_doc::D")).as_view()), None);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn space(&self, dimension: AtomView<'_>) -> Option<LorentzSpace> {
        match dimension {
            AtomView::Num(_) => {
                matches!(i64::try_from(dimension), Ok(4)).then_some(LorentzSpace::Bar)
            }
            AtomView::Var(variable) if variable.get_symbol() == self.hat => Some(LorentzSpace::Hat),
            AtomView::Var(variable) if variable.get_symbol() == self.full => {
                Some(LorentzSpace::Full)
            }
            _ => None,
        }
    }

    /// The dimension atom of a subspace.
    pub(crate) fn dimension(&self, space: LorentzSpace) -> Atom {
        match space {
            LorentzSpace::Bar => Atom::num(4),
            LorentzSpace::Hat => Atom::var(self.hat),
            LorentzSpace::Full => Atom::var(self.full),
        }
    }

    /// A Minkowski slot of `index` in `space`.
    pub(crate) fn slot(&self, space: LorentzSpace, index: impl Into<Atom>) -> Atom {
        LibraryRep::from(Minkowski {}).to_symbolic([self.dimension(space), index.into()])
    }

    /// The embedding tensor from the full slot `full` into the subspace slot `sub`.
    pub(crate) fn embedding(space: LorentzSpace, full: Atom, sub: Atom) -> Atom {
        let head = match space {
            LorentzSpace::Bar => BMHV.bar,
            LorentzSpace::Hat => BMHV.hat,
            LorentzSpace::Full => unreachable!("the full space has no embedding"),
        };
        FunctionBuilder::new(head)
            .add_arg(full)
            .add_arg(sub)
            .finish()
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

    /// The space of a compact rank-one vector `V(..., mink(D))` (a slashed or
    /// contracted momentum), or `None` if `vector` is not one or `D` is not a
    /// dimension of the scheme.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, LorentzSpace};
    /// use spenso::{network::tags::SPENSO_TAG, structure::representation::{Minkowski, RepName}};
    /// use symbolica::{atom::FunctionBuilder, symbol};
    ///
    /// let spaces = BmhvSpaces::new(symbol!("vector_doc::d"), symbol!("vector_doc::dh"))?;
    /// let k = FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol("vector_doc::k"))
    ///     .add_arg(Minkowski {}.new_rep(spaces.hat()).to_symbolic([]))
    ///     .finish();
    /// assert_eq!(spaces.vector_space(k.as_view()), Some(LorentzSpace::Hat));
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn vector_space(&self, vector: AtomView<'_>) -> Option<LorentzSpace> {
        let AtomView::Fun(function) = vector else {
            return None;
        };
        if !function.get_symbol().has_tag(&SPENSO_TAG.rank1) || function.get_nargs() == 0 {
            return None;
        }
        self.compact_space(function.iter().last()?)?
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

    /// The compact vector `V(..., mink(D))` moved to `space`.
    pub(crate) fn compact_vector_in(&self, vector: AtomView<'_>, space: LorentzSpace) -> Atom {
        Self::with_last_argument(
            vector,
            LibraryRep::from(Minkowski {}).to_symbolic([self.dimension(space)]),
        )
    }

    /// Run the shared algebra scheduler to a joint fixed point with the
    /// tensor-level rules of the scheme (embedding contractions and the
    /// barred Levi-Civita tensor).
    pub(crate) fn simplify_algebra(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        settings: &AlgebraSettings,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let memo = WordMemo::new(settings);
        #[cfg(test)]
        let memo = (!test_switch::no_memo()).then_some(memo);
        #[cfg(not(test))]
        let memo = Some(memo);
        // top-level sum terms already verified to be fixed points of `tensor_rule_pass` without
        // consuming fresh dummies.
        let fixed = RefCell::new(HashSet::<Atom>::new());
        let mut current = self.apply_tensor_rules(tensor, memo.as_ref(), &fixed)?;
        loop {
            let reduced = current.plan_reduction(ReductionRequest::Algebra(settings))?;
            if reduced.reduction_status() == ReductionStatus::Capped {
                return Ok(reduced);
            }
            // Every round removes embedding tensors or full Levi-Civita slots and
            // creates none that the next scheduler round cannot remove, so the
            // joint fixed point is reached after finitely many rounds.
            let next = self.apply_tensor_rules(&reduced, memo.as_ref(), &fixed)?;
            if next == reduced {
                return Ok(reduced);
            }
            current = next;
        }
    }

    /// Traces first: evaluate every closed Dirac trace of `tensor` using
    /// `full_cycles` and `evaluate_dirac_words` (`closed_only`), to a fixed
    /// point. Open chains, embeddings outside the traces, and Levi-Civita
    /// tensors are left as written; refused traces stay as written too. Any
    /// indices in `reserve_extra` (e.g. unexpanded spectator factors outside a
    /// factorized spinor subproduct) are also reserved so fresh dummies never
    /// collide with them.
    pub fn evaluate_closed_traces(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        settings: &AlgebraSettings,
        reserve_extra: Option<AtomView<'_>>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let memo = WordMemo::new(settings).closed_only();
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
        if let Some(extra) = reserve_extra {
            dummies.reserve_indices(extra);
        }
        let mut expression = tensor.expression.clone();
        let mut fixed: HashSet<Atom> = HashSet::new();
        let pass_term = |term: AtomView<'_>| -> Atom {
            term.replace_map(|node, _, out| {
                // Never rewrite a trace or Dirac word inside a `Pow`: fresh internal dummies in the
                // base would repeat across factors.
                if matches!(node, AtomView::Pow(_)) {
                    **out = node.to_owned();
                    return;
                }
                if let AtomView::Fun(f) = node
                    && f.get_symbol() == SPENSO_TAG.trace
                {
                    if let Some(rewritten) = self.evaluate_trace_node(node, &dummies, &memo) {
                        **out = rewritten;
                    }
                    return;
                }
                let factors = match node {
                    AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                    AtomView::Fun(_) => vec![node],
                    _ => return,
                };
                if let Some(rewritten) = self
                    .full_cycles(&factors, &dummies)
                    .or_else(|| self.evaluate_dirac_words(&factors, &dummies, &memo))
                {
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
                    Atom::add_many(terms)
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

    /// Apply the tensor-level rules to a fixed point of their own.
    fn apply_tensor_rules(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        memo: Option<&WordMemo<'_>>,
        fixed: &RefCell<HashSet<Atom>>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
        let mut expression = tensor.expression.clone();
        loop {
            let next = self.tensor_rule_pass_cached(expression.as_view(), &dummies, memo, fixed);
            if next == expression {
                break;
            }
            dummies.reserve_indices(next.as_view());
            expression = next;
        }
        tensor.with_identity_result(expression, None)
    }

    /// `tensor_rule_pass` term-by-term on a top-level sum, skipping terms already confirmed to be
    /// fixed points with zero fresh-dummy advance.
    fn tensor_rule_pass_cached(
        &self,
        expression: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
        memo: Option<&WordMemo<'_>>,
        fixed: &RefCell<HashSet<Atom>>,
    ) -> Atom {
        let AtomView::Add(sum) = expression else {
            return self.tensor_rule_pass(expression, dummies, memo);
        };
        let mut terms = Vec::with_capacity(sum.get_nargs());
        for term in sum.iter() {
            let owned = term.to_owned();
            if fixed.borrow().contains(&owned) {
                terms.push(owned);
                continue;
            }
            let before = spenso::structure::abstract_index::dummy_counter();
            let rewritten = self.tensor_rule_pass(term, dummies, memo);
            if rewritten == owned
                && spenso::structure::abstract_index::dummy_counter() == before
            {
                fixed.borrow_mut().insert(owned);
            }
            terms.push(rewritten);
        }
        Atom::add_many(terms)
    }

    /// One pass of the tensor-level rules over every product of `expression`.
    fn tensor_rule_pass(
        &self,
        expression: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
        memo: Option<&WordMemo<'_>>,
    ) -> Atom {
        expression.replace_map(|node, _, out| match node {
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let Ok(exponent) = i64::try_from(exponent) else {
                    return;
                };
                if exponent < 2 {
                    return;
                }
                if let Some((_, full, sub)) = self.embedding_parts(base)
                    && exponent == 2
                    && self.slot_parts(full).is_some()
                {
                    // An embedding contracted with itself over both ports.
                    **out = ETS.metric_literal(sub, sub);
                } else if self.rewrite_single_factor(base, dummies).is_some() {
                    // A power of a tensor repeats its indices: rewrite every
                    // copy separately, each with its own fresh dummies.
                    **out = (0..exponent).fold(Atom::one(), |product, _| {
                        product
                            * self
                                .rewrite_single_factor(base, dummies)
                                .expect("the rewrite applies to every copy")
                    });
                }
            }
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                if let Some(rewritten) = self.rewrite_factors(&factors, dummies, memo) {
                    **out = rewritten;
                }
            }
            AtomView::Fun(_) => {
                if let Some(rewritten) = self
                    .split_full_word(node, dummies)
                    .or_else(|| self.rewrite_factors(&[node], dummies, memo))
                {
                    **out = rewritten;
                }
            }
            _ => {}
        })
    }

    /// Rewrite one product given by its factors, or `None` if no rule applies.
    fn rewrite_factors(
        &self,
        factors: &[AtomView<'_>],
        dummies: &ParseState<AbstractIndex>,
        memo: Option<&WordMemo<'_>>,
    ) -> Option<Atom> {
        // Closed cycles of separate full matrices (kernel in `4 + dh`), before the
        // single-factor split below would cut them into `2^n` terms.
        if let Some(rewritten) = self.full_cycles(factors, dummies) {
            return Some(rewritten);
        }
        // Dirac words of separate matrices (traces and open lines): each
        // distinct word is evaluated once per call of the algebra.
        if let Some(memo) = memo
            && let Some(rewritten) = self.evaluate_dirac_words(factors, dummies, memo)
        {
            return Some(rewritten);
        }
        // Separate full matrices with their partner in this product (a
        // contracted pair, a vector): split jointly, without embeddings.
        #[cfg(test)]
        let partners = !test_switch::no_partners();
        #[cfg(not(test))]
        let partners = true;
        if partners && let Some(rewritten) = self.split_full_partners(factors) {
            return Some(rewritten);
        }
        // Single-factor rules: the Levi-Civita tensor on the barred subspace and
        // embeddings of compact vectors.
        for (position, factor) in factors.iter().enumerate() {
            if let Some(rewritten) = self.rewrite_single_factor(*factor, dummies) {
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
                if let Some(rewritten) = self.absorb(space, full, sub, *other) {
                    return Some(Self::replace_factors(
                        factors,
                        &[position, partner],
                        rewritten,
                    ));
                }
            }
        }
        // An embedding and its partner in different factors of this product, at
        // least one of them inside a nested sum: distribute the product so that
        // they meet in one term.
        if factors.len() > 1 && self.embedding_meets_across_sum(factors) {
            let product = factors
                .iter()
                .fold(Atom::one(), |acc, factor| acc * *factor);
            return Some(product.expand());
        }
        None
    }

    /// Whether the full slot of an embedding inside one factor occurs in another
    /// factor, one of the two being a sum.
    fn embedding_meets_across_sum(&self, factors: &[AtomView<'_>]) -> bool {
        let mut slots = Vec::new();
        for (position, factor) in factors.iter().enumerate() {
            factor.visitor(&mut |node| {
                if let Some((_, full, _)) = self.embedding_parts(node)
                    && let Some((Some(LorentzSpace::Full), _)) = self.slot_parts(full)
                {
                    slots.push((position, full.to_owned()));
                }
                true
            });
        }
        slots.iter().any(|(position, full)| {
            factors.iter().enumerate().any(|(other, factor)| {
                other != *position
                    && (matches!(factor, AtomView::Add(_))
                        || matches!(factors[*position], AtomView::Add(_)))
                    && Self::contains(*factor, full.as_view())
            })
        })
    }

    /// The product of `factors` with the factors at `positions` replaced by `rewritten`.
    fn replace_factors(factors: &[AtomView<'_>], positions: &[usize], rewritten: Atom) -> Atom {
        factors
            .iter()
            .enumerate()
            .filter(|(position, _)| !positions.contains(position))
            .fold(rewritten, |acc, (_, factor)| acc * *factor)
    }

    fn contains(atom: AtomView<'_>, needle: AtomView<'_>) -> bool {
        let mut found = false;
        atom.visitor(&mut |node| {
            found |= node == needle;
            !found
        });
        found
    }

    /// `(space, full port, subspace port)` of an embedding tensor.
    pub(crate) fn embedding_parts<'a>(
        &self,
        factor: AtomView<'a>,
    ) -> Option<(LorentzSpace, AtomView<'a>, AtomView<'a>)> {
        let AtomView::Fun(function) = factor else {
            return None;
        };
        let space = if function.get_symbol() == BMHV.bar {
            LorentzSpace::Bar
        } else if function.get_symbol() == BMHV.hat {
            LorentzSpace::Hat
        } else {
            return None;
        };
        let mut arguments = function.iter();
        let (Some(full), Some(sub), None) = (arguments.next(), arguments.next(), arguments.next())
        else {
            return None;
        };
        Some((space, full, sub))
    }

    fn rewrite_single_factor(
        &self,
        factor: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        if let Some(split) = self.split_full_gamma(factor, dummies) {
            return Some(split);
        }
        if let Some((space, full, sub)) = self.embedding_parts(factor) {
            // PiBar(k(mink(d)), mink(4, x)) = kbar_x, the form a rank-one
            // contraction leaves behind.
            if let Some(LorentzSpace::Full) = self.vector_space(full) {
                return Some(self.substitute_vector_slot(full, space, sub));
            }
            return None;
        }
        let AtomView::Fun(function) = factor else {
            return None;
        };
        if (function.get_symbol() == ETS.metric || function.get_symbol() == SPENSO_TAG.dot)
            && function.get_nargs() == 2
        {
            return self.compact_scalar_product(function.get_symbol(), factor);
        }
        if function.get_symbol() != *EPSILON_SYMBOL {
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
                        let x = dummies.fresh_index().to_atom();
                        embeddings *= Self::embedding(
                            LorentzSpace::Bar,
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
                        arguments.push(self.compact_vector_in(argument, LorentzSpace::Bar));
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
        Some(
            FunctionBuilder::new(head)
                .add_arg(self.compact_vector_in(left, common))
                .add_arg(self.compact_vector_in(right, common))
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
    ) -> Option<Atom> {
        if let Some((other_space, other_full, other_sub)) = self.embedding_parts(other) {
            if other_full != full {
                return None;
            }
            return Some(if other_space == space {
                ETS.metric_literal(sub, other_sub)
            } else {
                Atom::Zero
            });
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
        if symbol == *EPSILON_SYMBOL && function.iter().any(|argument| argument == full) {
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
                Some((Some(LorentzSpace::Full), _)) => Some(Self::embedding(
                    space,
                    other_slot.to_owned(),
                    sub.to_owned(),
                )),
                _ => None,
            };
        }
        if symbol.has_tag(&SPENSO_TAG.rank1) && function.iter().last() == Some(full) {
            return Some(self.substitute_vector_slot(other, space, sub));
        }
        None
    }

    /// The vector `V(..., full slot)` with its full slot replaced by the subspace
    /// port `sub` of an embedding into `space`: `V(..., sub)` for an explicit
    /// slot, the scalar product `V_space . W` when the port holds a compact
    /// vector `W` (left there by a rank-one contraction).
    fn substitute_vector_slot(
        &self,
        vector: AtomView<'_>,
        space: LorentzSpace,
        sub: AtomView<'_>,
    ) -> Atom {
        if self.vector_space(sub).is_some() {
            ETS.metric_literal(self.compact_vector_in(vector, space), sub)
        } else {
            Self::with_last_argument(vector, sub.to_owned())
        }
    }

    /// Declare the rank-one vectors with heads in `vectors` four-dimensional
    /// (for example the external momenta of physical legs): their hatted parts
    /// vanish. A full component `V(mink(d, mu))` becomes
    /// `PiBar(mink(d, mu), mink(4, x)) V(mink(4, x))`, a compact full vector
    /// `V(mink(d))` becomes `V(mink(4))`, and every hatted occurrence becomes zero.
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
    /// use spenso::{network::tags::SPENSO_TAG, structure::representation::{Minkowski, RepName}};
    /// use symbolica::{atom::{Atom, FunctionBuilder}, symbol};
    ///
    /// let (d, dh) = (symbol!("decl_doc::d"), symbol!("decl_doc::dh"));
    /// let spaces = BmhvSpaces::new(d, dh)?;
    /// let p = SPENSO_TAG.rank_one_tensor_symbol("decl_doc::p");
    /// let phat = FunctionBuilder::new(p).add_arg(Minkowski {}.new_rep(dh).to_symbolic([])).finish();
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
                        let x = dummies.fresh_index().to_atom();
                        Some(
                            Self::embedding(
                                LorentzSpace::Bar,
                                self.slot(LorentzSpace::Full, index.to_owned()),
                                self.slot(LorentzSpace::Bar, x.clone()),
                            ) * Self::with_last_argument(node, self.slot(LorentzSpace::Bar, x)),
                        )
                    }
                    LorentzSpace::Bar => None,
                }
            } else {
                match self.compact_space(last)?? {
                    LorentzSpace::Hat => Some(Atom::Zero),
                    LorentzSpace::Full => Some(self.compact_vector_in(node, LorentzSpace::Bar)),
                    LorentzSpace::Bar => None,
                }
            }
        };
        let expression = tensor.expression.replace_map(|node, _, out| {
            if let AtomView::Pow(power) = node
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
    ///   embedding, `k(mink(4, x)) -> PiBar(mink(d, a), mink(4, x)) k(mink(d, a))`
    ///   and `k(mink(dh, y)) -> PiHat(mink(d, a), mink(dh, y)) k(mink(d, a))`;
    /// - a scalar product of compact vectors in the barred or hatted space,
    ///   `g(k(mink(4)), q(mink(4)))` or its `dot` form, becomes the product of
    ///   the components `k(mink(4, x)) q(mink(4, x))`, then as above;
    /// - a compact occurrence inside any other factor (a slashed matrix, an
    ///   argument of the Levi-Civita tensor or of an embedding, also inside a
    ///   chain or a trace) is replaced by a fresh slot of its space and the
    ///   factor is multiplied by the component, then as above.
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
    /// Propagates a failure to establish the unchanged tensor interface.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings};
    /// use idenso::tensor::{AlgebraSettings, SymbolicTensor};
    /// use spenso::{network::{library::symbolic::ETS, tags::SPENSO_TAG}, structure::representation::{Minkowski, RepName}};
    /// use symbolica::{atom::{FunctionBuilder, Symbol}, symbol};
    ///
    /// let (d, dh) = (symbol!("embed_doc::d"), symbol!("embed_doc::dh"));
    /// let spaces = BmhvSpaces::new(d, dh)?;
    /// let k = SPENSO_TAG.rank_one_tensor_symbol("embed_doc::k");
    /// let compact = |dimension: Symbol| {
    ///     FunctionBuilder::new(k).add_arg(Minkowski {}.new_rep(dimension).to_symbolic([])).finish()
    /// };
    /// // khat^2 = k^a k^b PiHat(a, y) PiHat(b, y): only full components of k remain.
    /// let khat = compact(dh);
    /// let square = SymbolicTensor::infer(ETS.metric_literal(&khat, &khat))?;
    /// let embedded = spaces.embed_in_full_space(&square, [compact(d)])?;
    /// assert!(!embedded.expression().to_string().contains("mink(embed_doc::dh))"));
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
        let vectors = vectors.into_iter().collect::<Vec<_>>();
        let full_compact = LibraryRep::from(Minkowski {}).to_symbolic([Atom::var(self.full)]);
        let is_vector = |node: AtomView<'_>| -> bool {
            matches!(node, AtomView::Fun(function)
                if function.get_symbol().has_tag(&SPENSO_TAG.rank1) && function.get_nargs() > 0)
                && vectors.contains(&Self::with_last_argument(node, full_compact.clone()))
        };
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
        // The component of `vector` (an occurrence of a selected vector or any
        // other rank-one vector) in `space` with index `index`, embedded from
        // the full space when it is a selected vector of a subspace.
        let component = |vector: AtomView<'_>, space: LorentzSpace, index: Atom| -> Atom {
            if !is_vector(vector) || space == LorentzSpace::Full {
                return Self::with_last_argument(vector, self.slot(space, index));
            }
            let full = dummies.fresh_index().to_atom();
            Self::embedding(
                space,
                self.slot(LorentzSpace::Full, full.clone()),
                self.slot(space, index),
            ) * Self::with_last_argument(vector, self.slot(LorentzSpace::Full, full))
        };
        let contains_vector = |node: AtomView<'_>| -> bool {
            let mut found = false;
            node.visitor(&mut |inner| {
                if found {
                    return false;
                }
                if is_vector(inner) {
                    found = true;
                    return false;
                }
                true
            });
            found
        };
        // The rewritten form of one factor of a product, or `None` if it has no
        // occurrence to rewrite.
        let rewrite = |factor: AtomView<'_>| -> Option<Atom> {
            if !contains_vector(factor) {
                return None;
            }
            let AtomView::Fun(function) = factor else {
                return None;
            };
            if is_vector(factor) {
                let last = function.iter().last()?;
                return match self.slot_parts(last) {
                    Some((Some(space @ (LorentzSpace::Bar | LorentzSpace::Hat)), index)) => {
                        Some(component(factor, space, index.to_owned()))
                    }
                    _ => None,
                };
            }
            let symbol = function.get_symbol();
            if (symbol == ETS.metric || symbol == SPENSO_TAG.dot) && function.get_nargs() == 2 {
                let arguments = function.iter().collect::<Vec<_>>();
                let spaces = arguments
                    .iter()
                    .map(|argument| self.vector_space(*argument))
                    .collect::<Vec<_>>();
                if let [Some(left), Some(right)] = spaces[..]
                    && left == right
                {
                    if left == LorentzSpace::Full {
                        return None;
                    }
                    let index = dummies.fresh_index().to_atom();
                    return Some(
                        component(arguments[0], left, index.clone())
                            * component(arguments[1], left, index),
                    );
                }
            }
            // Any other factor: every compact occurrence becomes a fresh slot of
            // its space, contracted with the component outside the factor.
            let mut components = Vec::new();
            let replaced = factor.replace_map(|node, _, out| {
                if is_vector(node)
                    && let AtomView::Fun(occurrence) = node
                    && let Some(last) = occurrence.iter().last()
                    && let Some(Some(space)) = self.compact_space(last)
                {
                    let index = dummies.fresh_index().to_atom();
                    components.push(component(node, space, index.clone()));
                    **out = self.slot(space, index);
                }
            });
            (!components.is_empty()).then(|| {
                components
                    .into_iter()
                    .fold(replaced, |product, component| product * component)
            })
        };
        let expanded = tensor.expression.expand();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let mut rewritten = Vec::with_capacity(terms.len());
        for term in terms {
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                view => vec![view],
            };
            let mut product = Atom::one();
            for factor in factors {
                if let AtomView::Pow(power) = factor
                    && let (base, exponent) = power.get_base_exp()
                    && let Ok(exponent @ 2..) = i64::try_from(exponent)
                    && rewrite(base).is_some()
                {
                    // Every copy of a repeated factor gets its own dummies.
                    for _ in 0..exponent {
                        product *= rewrite(base).expect("the rewrite applies to every copy");
                    }
                } else if let Some(replacement) = rewrite(factor) {
                    product *= replacement;
                } else {
                    product *= factor;
                }
            }
            rewritten.push(product);
        }
        Ok(tensor.with_identity_result(Atom::add_many(&rewritten), None)?)
    }

    /// The physical projection `P`, the four-dimensional limit of an
    /// expression whose contractions are all carried out: every hatted object
    /// with an external index and every hatted external vector is set to zero,
    /// `PiBar` identifies a full index with its barred part, and every remaining
    /// full representation becomes four-dimensional. The scalars `d` and `dh`
    /// are kept: `dh` from closed hatted cycles survives the projection.
    ///
    /// # Errors
    ///
    /// [`BmhvError::OpenDummy`] if a full or hatted index is still summed,
    /// since the projection does not commute with contractions;
    /// [`BmhvError::Tensor`] if the projected interface cannot be established.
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
    /// let full = Minkowski {}.new_rep(d);
    /// let hat = Minkowski {}.new_rep(dh);
    /// // g^{mu nu} + dh ghat^{mu nu}  ->  gbar^{mu nu}
    /// let metric = ETS.metric_literal(full.to_symbolic([mu.clone()]), full.to_symbolic([nu.clone()]));
    /// let projected = spaces.physical_projection(&SymbolicTensor::infer(metric)?)?;
    /// let bar = Minkowski {}.new_rep(4);
    /// assert_eq!(projected.expression(), &ETS.metric_literal(bar.to_symbolic([mu]), bar.to_symbolic([nu])));
    /// # let _ = hat;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn physical_projection(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, BmhvError> {
        // Embeddings in their canonical forms first.
        let fixed = RefCell::new(HashSet::new());
        let tensor = &self.apply_tensor_rules(tensor, None, &fixed)?;
        // Per expanded term (a product of sums repeats a free index once per
        // term): a term with a hatted external object vanishes, whatever else
        // it contains; a remaining summed full or hatted index is refused.
        let expanded = tensor.expression.expand();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let mut kept = Vec::with_capacity(terms.len());
        for term in terms {
            let mut counts = HashMap::<AtomView<'_>, usize>::new();
            let mut hatted_external = false;
            let mut slots = SlotMatcher::default();
            term.visitor(&mut |node| {
                if let SlotMatch::Explicit(_) = slots.classify(node) {
                    if let Some((Some(LorentzSpace::Full | LorentzSpace::Hat), _)) =
                        self.slot_parts(node)
                    {
                        *counts.entry(node).or_default() += 1;
                    }
                    return false;
                }
                if self.vector_space(node) == Some(LorentzSpace::Hat) {
                    hatted_external = true;
                }
                true
            });
            let free = |slot: AtomView<'_>| counts.get(&slot).copied() == Some(1);
            term.visitor(&mut |node| {
                if let Some((LorentzSpace::Hat, full, _)) = self.embedding_parts(node)
                    && free(full)
                {
                    hatted_external = true;
                }
                true
            });
            hatted_external |= counts.iter().any(|(slot, count)| {
                *count == 1 && matches!(self.slot_parts(*slot), Some((Some(LorentzSpace::Hat), _)))
            });
            if hatted_external {
                continue;
            }
            if let Some((slot, _)) = counts.iter().find(|(_, count)| **count > 1) {
                return Err(BmhvError::OpenDummy(slot.to_canonical_string()));
            }
            kept.push(term);
        }
        let projected = Atom::add_many(&kept);
        let projected = tensor.with_identity_result(projected, None)?;
        // The full space becomes the barred one, in the payload and the ports.
        let full = self.full;
        let mapped = projected.map_representation_dimensions(|representation, dimension| {
            if representation.base() == LibraryRep::from(Minkowski {})
                && matches!(dimension, AtomView::Var(variable) if variable.get_symbol() == full)
            {
                Atom::num(4)
            } else {
                dimension.to_owned()
            }
        })?;
        // PiBar is now the identity of the barred space: a metric, or the
        // component of the barred vector its second port holds.
        let identified = mapped.expression.replace_map(|node, _, out| {
            if let Some((LorentzSpace::Bar, first, second)) = self.embedding_parts(node) {
                **out = if self.vector_space(second).is_some() {
                    Self::with_last_argument(second, first.to_owned())
                } else {
                    ETS.metric_literal(first, second)
                };
            }
        });
        let identified = mapped.with_identity_result(identified, None)?;
        Ok(identified.contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })?)
    }

    /// Whether the scheme of `settings` is BMHV, and its spaces.
    pub(crate) fn of(settings: &AlgebraSettings) -> Option<Self> {
        match settings.gamma?.scheme {
            GammaScheme::Bmhv(spaces) => Some(spaces),
            GammaScheme::FourDimensional => None,
        }
    }
}

#[cfg(test)]
mod tests;

/// Test-only switches of this thread: the word memo and the joint split of
/// separate full partners off, so that tests compare the algebra with and
/// without them in one process.
#[cfg(test)]
pub(crate) mod test_switch {
    use std::cell::Cell;

    thread_local! {
        static NO_MEMO: Cell<bool> = const { Cell::new(false) };
        static NO_PARTNERS: Cell<bool> = const { Cell::new(false) };
    }

    /// Switch the word memo and the joint split of full partners off (true)
    /// or on (false) on this thread.
    pub(crate) fn set(no_memo: bool, no_partners: bool) {
        NO_MEMO.with(|c| c.set(no_memo));
        NO_PARTNERS.with(|c| c.set(no_partners));
    }

    pub(crate) fn no_memo() -> bool {
        NO_MEMO.with(|c| c.get())
    }

    pub(crate) fn no_partners() -> bool {
        NO_PARTNERS.with(|c| c.get())
    }
}
