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
    shadowing::trace_parts,
    structure::{
        abstract_index::AbstractIndex,
        partial::{PartialStructure, PartialStructureExt},
        representation::{LibraryRep, Minkowski, RepName},
        slot::{IsAbstractSlot, ParseableAind, SlotMatch, SlotMatcher},
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use thiserror::Error;

use crate::{
    copies::rewrite_copies,
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
    tensor::{
        AlgebraSettings, ContractSettings, ReductionStatus, SymbolicTensor,
        composition::is_composite_head, inference::TensorInferenceError,
        simplification::ReductionRequest,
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
    /// One name stands for an open full or hatted index and in the barred space too. The projection makes the full one
    /// an index of the four-dimensional space, and the two would be summed with each other; for the hatted one it would
    /// drop the term.
    #[error(
        "the physical projection would take the open index {full} for {barred}, which has only its name"
    )]
    OneNameInTwoSpaces { full: String, barred: String },
    /// A selected vector stands in a sum, a product or a power inside an argument, `epsilon(a, b, c, k + q)`, whose head
    /// does not multiply it out. With a slot in the place of `k` alone the other summand would be lost. Only the head next
    /// to the vector is asked. Or it stands in the data of a scalar, which are not rewritten: neither the embedding nor
    /// the declaration of a vector as four-dimensional leaves it there without a word.
    #[error(
        "the vector {vector} is not an argument of its own in {factor}: it cannot be given an index"
    )]
    VectorInsideArgument { vector: String, factor: String },
    /// The physical projection sets a hatted object with an external index or a hatted external vector to zero, and the
    /// `factor` that holds it does not vanish for that, `(qhat.qhat + 1)^-1`, or has no value then, `(qhat.qhat)^-1`. The
    /// projected factor is not offered.
    #[error(
        "the physical projection would set {hatted} to zero inside {factor}, which does not vanish for that"
    )]
    HattedInsideFactor { hatted: String, factor: String },
    /// A denominator, or a function that is not linear, may have no value behind the projection: `(p.p - pbar.pbar)^-1`. A
    /// term with it is not kept, and not dropped for a hatted factor beside it: `phat.phat / (p.p - pbar.pbar)` is one. No
    /// fraction is cancelled here, and it is not looked whether the denominator does vanish.
    #[error(
        "{factor} may have no value behind the physical projection, \
         which sets hatted objects to zero and makes full ones barred"
    )]
    MayHaveNoValue { factor: String },
    /// A term that the physical projection would keep has an open hatted end that its text does not show: an end without a
    /// name, `g(mink(dh), mink(dh))`, or `PiHat` between two such ends of a word. Its value is zero, but which object
    /// carries the end is not read here.
    #[error("the physical projection would keep {term}, which has a hatted end without a name")]
    HattedEndWithoutName { term: String },
    /// The data of a scalar hold a slot or a vector of the full or of the hatted space, `F(p(mink(d, a)))`. They are a
    /// label: the physical projection neither rewrites them nor knows what they mean.
    #[error(
        "the physical projection does not read the data of the scalar {scalar}, which are not in four dimensions"
    )]
    ScalarWithDataOfTheScheme { scalar: String },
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
        crate::index_watch::look("algebra_entry", tensor.expression.as_view());
        crate::index_watch::word_powers::sums_inside(
            "sums at the start of the algebra",
            tensor.expression.as_view(),
        );
        crate::index_watch::word_powers::facts(
            "the algebra, start",
            tensor.expression.as_view(),
            self.full,
        );
        let full = self.dimension(LorentzSpace::Full);
        let (text, step) = (tensor.expression.as_view(), "at the start of the algebra");
        if let Some((full, part)) = crate::copies::open_in_two_dimensions(text, full.as_view()) {
            return Err(TensorInferenceError::OpenInTwoSpaces {
                full: full.to_canonical_string(),
                part: part.to_canonical_string(),
                step,
            });
        }
        Self::refuse_in_label(text, step)?;
        let own = tensor.with_names_apart(step)?;
        let tensor = own.as_ref().unwrap_or(tensor);
        let mut current = self.apply_tensor_rules(tensor, memo.as_ref(), &fixed)?;
        loop {
            let before = spenso::structure::abstract_index::dummy_counter();
            crate::index_watch::word_powers::facts(
                "plan_reduction, start",
                current.expression.as_view(),
                self.full,
            );
            let reduced = crate::index_watch::passes("plan_reduction_pass", before, || {
                crate::index_watch::word_powers::call(
                    (self, settings),
                    current.expression.as_view(),
                    |end: &Result<SymbolicTensor<PartialStructure>, TensorInferenceError>| {
                        end.as_ref().ok().map(|end| end.expression.clone())
                    },
                    || current.plan_reduction(ReductionRequest::Algebra(settings)),
                )
            })?;
            crate::index_watch::check_since("plan_reduction", reduced.expression.as_view(), before);
            crate::index_watch::word_powers::facts(
                "plan_reduction, end",
                reduced.expression.as_view(),
                self.full,
            );
            crate::index_watch::word_powers::sums_inside(
                "sums at the end of plan_reduction",
                reduced.expression.as_view(),
            );
            crate::index_watch::round(reduced.reduction_status(), reduced.expression.as_view());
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
        let step = "at the start of the closed traces";
        self.refuse_opposite(tensor.expression.as_view(), step)?;
        Self::refuse_in_label(tensor.expression.as_view(), step)?;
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
                if matches!(node, AtomView::Pow(_)) || Self::is_label(node) {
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

    /// `g(a, b)^2` with both slots in the full or both in the hatted space is the dimension of that space.
    fn with_metric_squares_closed(&self, value: &Atom) -> Atom {
        value.replace_map(|node, _, out| {
            if Self::is_label(node) {
                **out = node.to_owned();
            } else if let AtomView::Pow(power) = node
                && let (AtomView::Fun(metric), exponent) = power.get_base_exp()
                && metric.get_symbol() == ETS.metric
                && metric.get_nargs() == 2
                && i64::try_from(exponent) == Ok(2)
                && let (Some((Some(space), one)), Some((Some(other), two))) = (
                    self.slot_parts(metric.get(0)),
                    self.slot_parts(metric.get(1)),
                )
                && space == other
                && space != LorentzSpace::Bar
                && one != two
                // a component `g(mink(d, cind(0)), a)` is no sum
                && metric.iter().all(Self::is_index)
            {
                **out = self.dimension(space);
            }
        })
    }

    /// A full or hatted index of a tensor below a power, `T(mink(dh, e), ..)^2`: it is summed over the copies, and
    /// [`Self::physical_projection`], which reads the base once, would take it for an open one. An index below a negative
    /// power or one without a number has no meaning. Of a vector, `q(e)^2` or `PiHat(a, q)^2`, the projection of the square
    /// is the square of the projection; `PiBar` is the metric of the barred space on both sides.
    fn summed_over_copies(&self, term: AtomView<'_>) -> Option<(Atom, u64)> {
        let mut found = None;
        term.visitor(&mut |node| {
            let AtomView::Pow(power) = node else {
                return found.is_none() && !Self::is_label(node);
            };
            let (base, exponent) = power.get_base_exp();
            let copies = i64::try_from(exponent).map_or(2, i64::unsigned_abs);
            let vector = matches!(base, AtomView::Fun(f)
                if f.get_symbol().has_tag(&SPENSO_TAG.rank1));
            let embedding = match self.embedding_parts(base) {
                Some((LorentzSpace::Bar, ..)) => true,
                Some((_, _, sub)) => self.vector_space(sub).is_some(),
                None => false,
            };
            if vector || embedding || found.is_some() {
                return false;
            }
            found = crate::copies::open_slots(base)
                .into_iter()
                .find(|slot| {
                    matches!(
                        self.slot_parts(slot.as_view()),
                        Some((Some(LorentzSpace::Full | LorentzSpace::Hat), _))
                    )
                })
                .map(|slot| (slot, copies));
            // a base without one can hold such a power itself: `(T(a, b)^2 + 1)^-1`
            found.is_none()
        });
        found
    }

    /// Whether `node` is a word over the full or the hatted Lorentz space that sums between its letters, or closes them to a
    /// trace. Such an index has no name.
    fn sums_between_letters(&self, node: AtomView<'_>) -> bool {
        let AtomView::Fun(word) = node else {
            return false;
        };
        let space = if word.get_symbol() == SPENSO_TAG.trace {
            trace_parts(word)
                .filter(|(_, letters)| !letters.is_empty())
                .and_then(|(space, _)| self.compact_space(space).flatten())
        } else if word.get_symbol() == SPENSO_TAG.chain && word.get_nargs() > 3 {
            word.iter().next().and_then(|end| self.port_space(end))
        } else {
            None
        };
        matches!(space, Some(LorentzSpace::Full | LorentzSpace::Hat))
    }

    /// Whether `node` is a denominator that may become zero in the physical projection.
    ///
    /// The projection sets hatted objects to zero and writes full ones in four dimensions: a denominator with barred objects
    /// only does not change, one with full objects only gets other names, and any other may become zero. So a term is refused
    /// if a denominator holds a hatted object, or full and barred ones, and a term that would be `dropped` for a hatted
    /// factor is refused if a denominator holds a full one: the quotient need not vanish with the factor,
    /// `phat.phat / (p.p - pbar.pbar)` is one.
    ///
    /// A denominator is a power other than a natural one; a function that is not linear counts as one of its arguments. A
    /// denominator of full objects that is zero by an identity of four dimensions (the Gram determinant of five vectors) is
    /// not seen in a term without a hatted factor.
    fn may_have_no_value(&self, node: AtomView<'_>, dropped: bool) -> bool {
        let singular = match node {
            AtomView::Pow(power) => !matches!(i64::try_from(power.get_base_exp().1), Ok(0..)),
            AtomView::Fun(function) => {
                !Self::is_linear(function.get_symbol()) && self.port_space(node).is_none()
            }
            _ => false,
        };
        let holds = |space| self.has_port_in(node, &[space]);
        singular
            && (holds(LorentzSpace::Hat)
                || holds(LorentzSpace::Full) && (dropped || holds(LorentzSpace::Bar)))
    }

    /// Whether a function with this head is linear in each argument: a tensor, a scalar product, a word.
    fn is_linear(head: Symbol) -> bool {
        let tags = &*SPENSO_TAG;
        head.has_tag(&tags.tensor)
            || head == tags.dot
            || is_composite_head(head, tags) && !head.has_tag(&tags.broadcast)
    }

    /// The first node of `value` that is `wanted`. What stands in the data of a scalar is left out, the scalar is not.
    fn first_node(value: AtomView<'_>, wanted: &dyn Fn(AtomView<'_>) -> bool) -> Option<Atom> {
        let mut found = None;
        value.visitor(&mut |node| {
            if found.is_none() && wanted(node) {
                found = Some(node.to_owned());
            }
            found.is_none() && !Self::is_label(node)
        });
        found
    }

    /// Whether a slot, a compact vector or an open port of one of these spaces stands in `node`, also in the data of a scalar.
    fn has_port_in(&self, node: AtomView<'_>, spaces: &[LorentzSpace]) -> bool {
        let mut found = false;
        node.visitor(&mut |part| {
            found |= self
                .port_space(part)
                .is_some_and(|space| spaces.contains(&space));
            !found
        });
        found
    }

    /// Whether `node` vanishes if every selected object in it is set to zero, or `None` if it then has no value that is
    /// read here: `0^-1`, or `f(0)` of a function that is no tensor.
    fn vanishes(node: AtomView<'_>, selected: &dyn Fn(AtomView<'_>) -> bool) -> Option<bool> {
        if selected(node) {
            return Some(true);
        }
        if Self::is_label(node) {
            return Some(false);
        }
        let each = |parts: Vec<AtomView<'_>>| -> Option<Vec<bool>> {
            parts
                .into_iter()
                .map(|part| Self::vanishes(part, selected))
                .collect()
        };
        match node {
            AtomView::Fun(function) => {
                let zero = each(function.iter().collect())?.contains(&true);
                (Self::is_linear(function.get_symbol()) || !zero).then_some(zero)
            }
            AtomView::Mul(product) => Some(each(product.iter().collect())?.contains(&true)),
            AtomView::Add(sum) => Some(!each(sum.iter().collect())?.contains(&false)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let zero = Self::vanishes(base, selected)?;
                Self::vanishes(exponent, selected)?;
                (matches!(i64::try_from(exponent), Ok(1..)) || !zero).then_some(zero)
            }
            _ => Some(false),
        }
    }

    /// Apply the tensor-level rules to a fixed point of their own.
    fn apply_tensor_rules(
        &self,
        tensor: &SymbolicTensor<PartialStructure>,
        memo: Option<&WordMemo<'_>>,
        fixed: &RefCell<HashSet<Atom>>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorInferenceError> {
        self.refuse_opposite(
            tensor.expression.as_view(),
            "at the start of the tensor rules",
        )?;
        let dummies = SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]);
        let mut expression = tensor.expression.clone();
        loop {
            let before = spenso::structure::abstract_index::dummy_counter();
            let next = self.tensor_rule_pass_cached(expression.as_view(), &dummies, memo, fixed);
            if next == expression {
                break;
            }
            crate::index_watch::check_since("tensor_rules", next.as_view(), before);
            crate::copies::refuse_crowded(next.as_view(), "behind a pass of the tensor rules")?;
            self.refuse_opposite(next.as_view(), "behind a pass of the tensor rules")?;
            dummies.reserve_indices(next.as_view());
            let fresh = || dummies.fresh_index().to_atom();
            expression = crate::copies::separated(next.as_view(), &fresh).unwrap_or(next);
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
            if rewritten == owned && spenso::structure::abstract_index::dummy_counter() == before {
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
        use crate::index_watch::word_powers::{Rules, rules, watches_power, watches_product};
        use spenso::structure::abstract_index::dummy_counter;
        const PLACE: &str = "tensor_rule_pass";
        // What `replace_map` does with the parts of `node` next, done here so that the counter sees the result: the same
        // calls in the same order, once.
        let once = |node: AtomView<'_>, parts: &dyn Fn() -> Atom| {
            let before = dummy_counter();
            let new = parts();
            rules(PLACE, node, Rules::Once(&new, dummy_counter() != before));
            if new.as_view() == node {
                node.to_owned()
            } else {
                new
            }
        };
        expression.replace_map(|node, _, out| match node {
            _ if Self::is_label(node) => **out = node.to_owned(),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let before = dummy_counter();
                if let Some((space, full, sub)) = self.embedding_parts(base)
                    && i64::try_from(exponent).is_ok_and(|n| n == 2)
                    // no index joins the copies of `PiHat(a, a)^2`: each of them is the dimension
                    && full != sub
                    && self.slot_parts(full).is_some()
                    && Self::is_index(full)
                    && (Self::is_index(sub) || self.vector_space(sub).is_some())
                {
                    // An embedding contracted with itself over both ports, the second read in its subspace.
                    let port = match self.slot_parts(sub) {
                        Some((Some(LorentzSpace::Full), index)) => {
                            self.slot(space, index.to_owned())
                        }
                        _ if self.vector_space(sub) == Some(LorentzSpace::Full) => {
                            self.compact_vector_in(sub, space)
                        }
                        _ => sub.to_owned(),
                    };
                    **out = ETS.metric_literal(&port, &port);
                    rules(PLACE, node, Rules::EachCopy);
                } else if let Some(copies) =
                    rewrite_copies(power, &|| dummies.fresh_index().to_atom(), &mut |base| {
                        self.tensor_rule_pass(base, dummies, memo)
                    })
                {
                    // Every copy of a tensor, a word or a sum with its own fresh dummies.
                    if copies.as_view() != node {
                        rules(
                            PLACE,
                            node,
                            Rules::Apart(&copies, dummy_counter() != before),
                        );
                        **out = copies;
                    } else {
                        if watches_power(base) {
                            rules(PLACE, node, Rules::Once(&copies, false));
                        }
                        **out = copies;
                    }
                } else if watches_power(base) {
                    **out = once(node, &|| {
                        self.tensor_rule_pass(base, dummies, memo).pow(exponent)
                    });
                }
            }
            AtomView::Mul(product) => {
                let factors = product.iter().collect::<Vec<_>>();
                let before = dummy_counter();
                if let Some(rewritten) = self.rewrite_factors(&factors, dummies, memo) {
                    if watches_product(node) {
                        let drawn = dummy_counter() != before;
                        rules(PLACE, node, Rules::Beside(&rewritten, drawn));
                    }
                    **out = rewritten;
                } else if watches_product(node) {
                    **out = once(node, &|| {
                        factors.iter().fold(Atom::one(), |product, factor| {
                            product * self.tensor_rule_pass(*factor, dummies, memo)
                        })
                    });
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
        if partners && let Some(rewritten) = self.split_full_partners(factors, dummies) {
            return Some(rewritten);
        }
        // Single-factor rules: the Levi-Civita tensor on the barred subspace and
        // embeddings of compact vectors.
        for (position, factor) in factors.iter().enumerate() {
            if let Some(rewritten) = self.rewrite_single_factor(*factor, dummies) {
                return Some(Self::replace_factors(factors, &[position], rewritten));
            }
        }
        // Embedding contractions with another factor of the product. With two full slots an embedding is a symmetric
        // projector: it is contracted over its second slot as over its first.
        for (position, factor) in factors.iter().enumerate() {
            let Some((space, first, second)) = self.embedding_parts(*factor) else {
                continue;
            };
            for (turned, full, sub) in [(false, first, second), (true, second, first)] {
                if !Self::is_index(full) || self.port_space(full) != Some(LorentzSpace::Full) {
                    continue;
                }
                for (partner, other) in factors.iter().enumerate() {
                    if partner == position {
                        continue;
                    }
                    if let Some(rewritten) = self.absorb(space, full, sub, *other, dummies) {
                        // a metric renames the slot, and the two slots stay in their order
                        let metric =
                            matches!(other, AtomView::Fun(f) if f.get_symbol() == ETS.metric);
                        let rewritten = match self.embedding_parts(rewritten.as_view()) {
                            Some((_, renamed, kept)) if turned && metric => {
                                Self::embedding(space, kept.to_owned(), renamed.to_owned())
                            }
                            _ => rewritten,
                        };
                        return Some(Self::replace_factors(
                            factors,
                            &[position, partner],
                            rewritten,
                        ));
                    }
                }
            }
        }
        // An embedding and its partner in different factors of this product, at
        // least one of them inside a nested sum: distribute the product so that
        // they meet in one term.
        if factors.len() > 1 && self.embedding_meets_across_sum(factors) {
            // the factors with names of their own first: multiplied out, two sums over one name are one term with this name
            // four times, and the square of an embedding uses it up
            let product = match crate::copies::apart(factors, &|| dummies.fresh_index().to_atom()) {
                Some(own) => own.iter().fold(Atom::one(), |acc, factor| acc * factor),
                None => factors
                    .iter()
                    .fold(Atom::one(), |acc, factor| acc * *factor),
            };
            return Some(product.expand());
        }
        None
    }

    /// Whether an embedding inside one factor and another factor meet in an open full index of both, one of the two being
    /// a sum. A name that a factor sums over inside itself is another index: it calls for no expansion.
    fn embedding_meets_across_sum(&self, factors: &[AtomView<'_>]) -> bool {
        let mut slots = Vec::new();
        for (position, factor) in factors.iter().enumerate() {
            factor.visitor(&mut |node| {
                if let Some((_, first, second)) = self.embedding_parts(node) {
                    for port in [first, second] {
                        if let Some((Some(LorentzSpace::Full), _)) = self.slot_parts(port) {
                            slots.push((position, port.to_owned()));
                        }
                    }
                }
                true
            });
        }
        slots.iter().any(|(position, full)| {
            factors.iter().enumerate().any(|(other, factor)| {
                other != *position
                    && (matches!(factor, AtomView::Add(_))
                        || matches!(factors[*position], AtomView::Add(_)))
                    && crate::copies::is_open(*factor, full.as_view())
                    && crate::copies::is_open(factors[*position], full.as_view())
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

    /// Whether `port` is a slot whose index can be summed: a component `mink(d, cind(0))` is not.
    fn is_index(port: AtomView<'_>) -> bool {
        matches!(SlotMatcher::default().classify(port),
            SlotMatch::Explicit(slot) if !slot.is_concrete_index())
    }

    /// Whether `node` is a scalar with data of its own, `F(PiHat(a, a))` with `F` declared scalar. The data are a label, no
    /// operands: nothing in them is rewritten, read as a slot or set to zero, and `F(PiHat(a, a))` is not `F(dh)`. `dot`
    /// is no such head.
    fn is_label(node: AtomView<'_>) -> bool {
        matches!(node, AtomView::Fun(f) if SPENSO_TAG.is_scalar_metadata(f.get_symbol()))
    }

    /// The first part of the data of a scalar (see [`Self::is_label`]) that is `wanted`, behind that scalar. A step that
    /// would have to rewrite something in the data asks here and refuses: no step rewrites it, and none leaves it there
    /// without a word.
    fn first_in_label(
        value: AtomView<'_>,
        wanted: &dyn Fn(AtomView<'_>) -> bool,
    ) -> Option<(String, String)> {
        let mut found = None;
        value.visitor(&mut |node| {
            if found.is_none() && Self::is_label(node) {
                node.visitor(&mut |part| {
                    if found.is_none() && wanted(part) {
                        found = Some((node.to_canonical_string(), part.to_canonical_string()));
                    }
                    found.is_none()
                });
                return false;
            }
            found.is_none()
        });
        found
    }

    /// Refuse a scalar with an index, or with a word that needs none, among its data. The passes of the scheme leave the
    /// data alone, but the contraction and the reduction of words that run between them do not.
    fn refuse_in_label(
        value: AtomView<'_>,
        step: &'static str,
    ) -> Result<(), TensorInferenceError> {
        let opened =
            |part: AtomView<'_>| Self::is_index(part) || Self::is_opened_without_index(part);
        let Some((scalar, part)) = Self::first_in_label(value, &opened) else {
            return Ok(());
        };
        // an index is named before a word, wherever the two stand
        Err(match Self::first_in_label(value, &Self::is_index) {
            Some((scalar, slot)) => TensorInferenceError::IndexInScalarData { scalar, slot, step },
            None => TensorInferenceError::WordInScalarData { scalar, part, step },
        })
    }

    /// Whether the algebra between the passes of the scheme may open `node` although no index stands in it: a trace or a
    /// chain of another space than the Lorentz one, and everything in the spinor space, since the reduction of words takes
    /// a scalar as a whole as soon as its data name that space. A bare colour space is none: it is what `cas(2, cof(3))`,
    /// an invariant, holds.
    fn is_opened_without_index(node: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = node else {
            return false;
        };
        let head = function.get_symbol();
        let lorentz = LibraryRep::from(Minkowski {}).symbol();
        head == LibraryRep::from(Bispinor {}).symbol()
            || (head == SPENSO_TAG.trace || head == SPENSO_TAG.chain)
                && (function.iter().next()).is_none_or(|space| !space.contains_symbol(lorentz))
    }

    /// The space of a port of an embedding: a slot, a compact vector, or `mink(D)`, an open port without an index.
    pub(crate) fn port_space(&self, port: AtomView<'_>) -> Option<LorentzSpace> {
        match self.slot_parts(port) {
            Some((space, _)) => space,
            None => self
                .vector_space(port)
                .or_else(|| self.compact_space(port).flatten()),
        }
    }

    /// Whether `port` stands in the other subspace than the embedding into `space` that holds it: `PiBar(mink(d, a),
    /// mink(dh, x))` and `PiHat(mink(d, a), mink(4, x))` are zero.
    pub(crate) fn is_opposite_port(&self, space: LorentzSpace, port: AtomView<'_>) -> bool {
        self.port_space(port)
            .is_some_and(|other| other != space && other != LorentzSpace::Full)
    }

    /// The first embedding of `value` with a port in the other subspace: its second port, a slot or a compact vector, as in
    /// `PiBar(mink(d, a), mink(dh, x))` or `PiHat(mink(d, a), mink(4, x))`, or a slot in the first place. Its value is
    /// zero, but no writer means it: read by the name of the head alone, `PiBar(m, x) p(m) PiHat(a, x)` with `x` in `dh`
    /// is `phat(a)`, and `PiHat(mink(4, a), mink(dh, y))^2` is `dh`. A port in `d` is not opposite, it keeps the
    /// projection. A compact vector of the other subspace may stand in the first place: the tensor rules read such an
    /// embedding as zero.
    ///
    /// # Examples
    ///
    /// ```
    /// use idenso::dirac::{BMHV, BmhvSpaces};
    /// use spenso::structure::representation::{Minkowski, RepName};
    /// use symbolica::{atom::Atom, function, symbol};
    ///
    /// let spaces = BmhvSpaces::new(symbol!("opposite_doc::d"), symbol!("opposite_doc::dh"))?;
    /// let (d, dh) = (Atom::var(spaces.full()), Atom::var(spaces.hat()));
    /// let slot = |dimension: &Atom, name| {
    ///     Minkowski {}.to_symbolic([dimension.clone(), Atom::var(name)])
    /// };
    /// let (a, x) = (symbol!("opposite_doc::a"), symbol!("opposite_doc::x"));
    /// let opposite = function!(BMHV.bar, slot(&d, a), slot(&dh, x));
    /// let right = function!(BMHV.hat, slot(&d, a), slot(&dh, x));
    /// assert_eq!(spaces.opposite_embedding(opposite.as_view()), Some(opposite.clone()));
    /// assert_eq!(spaces.opposite_embedding(right.as_view()), None);
    /// # Ok::<(), idenso::dirac::BmhvError>(())
    /// ```
    pub fn opposite_embedding(&self, value: AtomView<'_>) -> Option<Atom> {
        let mut found = None;
        value.visitor(&mut |node| {
            if found.is_none()
                && let Some((space, full, sub)) = self.embedding_parts(node)
                && (self.is_opposite_port(space, sub)
                    || self.vector_space(full).is_none() && self.is_opposite_port(space, full))
            {
                found = Some(node.to_owned());
            }
            found.is_none() && !Self::is_label(node)
        });
        found
    }

    /// Refuses a text with [such an embedding](Self::opposite_embedding) anywhere in it.
    fn refuse_opposite(
        &self,
        value: AtomView<'_>,
        step: &'static str,
    ) -> Result<(), TensorInferenceError> {
        self.opposite_embedding(value).map_or(Ok(()), |embedding| {
            Err(TensorInferenceError::OppositeEmbedding {
                embedding: embedding.to_canonical_string(),
                step,
            })
        })
    }

    /// The port `sub` of an embedding into `space`, written in that space, and what stands beside it then. A full slot
    /// `b` keeps the projection: `PiHat(a, b)` with two full slots is `PiHat(a, y) PiHat(b, y)` with `y` in `dh`. So does
    /// an open port `mink(d)`.
    fn port_in(
        &self,
        space: LorentzSpace,
        sub: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> (Atom, Atom) {
        if self.vector_space(sub) == Some(LorentzSpace::Full) {
            return (self.compact_vector_in(sub, space), Atom::one());
        }
        if self.port_space(sub) == Some(LorentzSpace::Full) {
            let inner = self.slot(space, dummies.fresh_index().to_atom());
            let beside = Self::embedding(space, sub.to_owned(), inner.clone());
            return (inner, beside);
        }
        (sub.to_owned(), Atom::one())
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
            // PiBar(k(mink(d)), mink(4, x)) = kbar_x, the form a rank-one contraction leaves behind. A vector of the
            // subspace is its own part, one of the other subspace has none. A full port goes to the first place.
            if let Some(vector) = self.vector_space(full) {
                return Some(if vector != LorentzSpace::Full && vector != space {
                    Atom::Zero
                } else if self.vector_space(sub).is_none()
                    && self.port_space(sub) == Some(LorentzSpace::Full)
                {
                    Self::embedding(space, sub.to_owned(), self.compact_vector_in(full, space))
                } else {
                    self.substitute_vector_slot(full, space, sub, dummies)
                });
            }
            // PiHat(a, a) over a full index is the dimension.
            if full == sub
                && Self::is_index(full)
                && self.port_space(full) == Some(LorentzSpace::Full)
            {
                return Some(self.dimension(space));
            }
            // one text for one tensor: a vector in the second place is written in the subspace too
            if self.vector_space(sub) == Some(LorentzSpace::Full) {
                let sub = self.compact_vector_in(sub, space);
                return Some(Self::embedding(space, full.to_owned(), sub));
            }
            return None;
        }
        if let Some(value) = self.word_of_embeddings(factor, dummies) {
            return Some(value);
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

    /// A Lorentz word of embeddings alone. The contraction without a scheme writes embeddings with two full slots that are
    /// joined over one as such a word, and its summed indices have no name any more: `chain(a, b, PiHat(in, out),
    /// PiHat(out, in))` is `PiHat(a, b)`, the closed `trace(mink(d), PiHat(in, out), ..)` is the dimension, and a word with
    /// both embeddings is zero. A trace without a letter is the dimension of its space, `trace(mink(d))` is `d`: the
    /// projection writes `mink(4)` for `mink(d)` and would make 4 of it. `None` for every other word.
    fn word_of_embeddings(
        &self,
        factor: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        let AtomView::Fun(word) = factor else {
            return None;
        };
        let (ends, letters) = if word.get_symbol() == SPENSO_TAG.trace {
            let (space, letters) = trace_parts(word)?;
            let space = self.compact_space(space)?;
            if letters.is_empty() {
                return space.map(|space| self.dimension(space));
            }
            if space != Some(LorentzSpace::Full) {
                return None;
            }
            (None, letters)
        } else if word.get_symbol() == SPENSO_TAG.chain {
            let mut parts = word.iter();
            let (start, end) = (parts.next()?, parts.next()?);
            // two open ends without an index would be one text, and their product a square
            if [start, end].iter().any(|end| {
                self.port_space(*end) != Some(LorentzSpace::Full)
                    || self.compact_space(*end).is_some()
            }) {
                return None;
            }
            (Some((start, end)), parts.collect::<Vec<_>>())
        } else {
            return None;
        };
        let is = |port: AtomView<'_>, marker: Symbol| matches!(port, AtomView::Var(name) if name.get_symbol() == marker);
        let (into, out_of) = (SPENSO_TAG.chain_in, SPENSO_TAG.chain_out);
        let mut spaces = Vec::with_capacity(letters.len());
        for letter in letters {
            let (space, one, two) = self.embedding_parts(letter)?;
            if !(is(one, into) && is(two, out_of) || is(one, out_of) && is(two, into)) {
                return None;
            }
            spaces.push(space);
        }
        let space = *spaces.first()?;
        if spaces.iter().any(|other| *other != space) {
            return Some(Atom::Zero);
        }
        let Some((start, end)) = ends else {
            return Some(self.dimension(space));
        };
        let (start, beside_start) = self.port_in(space, start, dummies);
        let (end, beside_end) = self.port_in(space, end, dummies);
        Some(ETS.metric_literal(start, end) * beside_start * beside_end)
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

    /// Contract an embedding into `space` with `other` over its full slot `full`,
    /// `sub` being its other port, or `None` if `other` does not carry that slot
    /// in a position the scheme absorbs.
    fn absorb(
        &self,
        space: LorentzSpace,
        full: AtomView<'_>,
        sub: AtomView<'_>,
        other: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> Option<Atom> {
        if let Some((other_space, first, second)) = self.embedding_parts(other) {
            let other_end = if first == full {
                second
            } else if second == full {
                first
            } else {
                return None;
            };
            // two open ports without an index: joined by a metric they would be one text, and their product a square
            let open =
                |port: AtomView<'_>| self.compact_space(port).flatten() == Some(LorentzSpace::Full);
            if other_space == space && open(sub) && open(other_end) {
                return Some(Self::embedding(space, sub.to_owned(), other_end.to_owned()));
            }
            return Some(
                if other_space == space && !self.is_opposite_port(space, other_end) {
                    let (one, beside_one) = self.port_in(space, sub, dummies);
                    let (two, beside_two) = self.port_in(space, other_end, dummies);
                    ETS.metric_literal(one, two) * beside_one * beside_two
                } else {
                    Atom::Zero
                },
            );
        }
        let AtomView::Fun(function) = other else {
            return None;
        };
        let symbol = function.get_symbol();
        if symbol == SPENSO_TAG.chain || symbol == SPENSO_TAG.trace {
            // A gamma matrix inside a word.
            let here = |argument: AtomView<'_>| {
                matches!(argument, AtomView::Fun(gamma)
                    if gamma.get_symbol() == AGS.gamma
                        && gamma.get_nargs() == 3
                        && gamma.iter().nth(2) == Some(full))
            };
            if !function.iter().any(here) {
                return None;
            }
            let (port, beside) = self.port_in(space, sub, dummies);
            let mut found = false;
            let arguments = function
                .iter()
                .map(|argument| match argument {
                    AtomView::Fun(gamma) if !found && here(argument) => {
                        found = true;
                        FunctionBuilder::new(AGS.gamma)
                            .add_args(gamma.iter().take(2))
                            .add_arg(&port)
                            .finish()
                    }
                    _ => argument.to_owned(),
                })
                .collect::<Vec<_>>();
            return Some(beside * FunctionBuilder::new(symbol).add_args(&arguments).finish());
        }
        if symbol == AGS.gamma && function.get_nargs() == 3 && function.iter().nth(2) == Some(full)
        {
            let (port, beside) = self.port_in(space, sub, dummies);
            return Some(
                beside
                    * FunctionBuilder::new(AGS.gamma)
                        .add_args(function.iter().take(2))
                        .add_arg(port)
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
            return Some(self.substitute_vector_slot(other, space, sub, dummies));
        }
        None
    }

    /// The vector `V(..., full slot)` with its full slot replaced by the subspace
    /// port `sub` of an embedding into `space`: `V(..., sub)` for an explicit
    /// slot, the scalar product `V_space . W` when the port holds a compact
    /// vector `W` (left there by a rank-one contraction). Of a full port `b` the
    /// projection stays: `V(..., y) Pi(b, y)`.
    fn substitute_vector_slot(
        &self,
        vector: AtomView<'_>,
        space: LorentzSpace,
        sub: AtomView<'_>,
        dummies: &ParseState<AbstractIndex>,
    ) -> Atom {
        if self.vector_space(sub).is_some() {
            ETS.metric_literal(self.compact_vector_in(vector, space), sub)
        } else {
            let (port, beside) = self.port_in(space, sub, dummies);
            beside * Self::with_last_argument(vector, port)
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
    /// [`BmhvError::VectorInsideArgument`] if one of `vectors` stands in the data of a scalar in the full or the hatted
    /// space: `F(phat.phat)` is a label and not `F(0)`, and the vector would stay in it.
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
            // the hatted part of a declared vector, in either place
            if let Some((LorentzSpace::Hat, first, second)) = self.embedding_parts(node)
                && [first, second].into_iter().any(|port| {
                    self.vector_space(port).is_some()
                        && matches!(port, AtomView::Fun(vector) if vectors.contains(&vector.get_symbol()))
                })
            {
                return Some(Atom::Zero);
            }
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
        let in_label =
            Self::first_in_label(tensor.expression.as_view(), &|part| declare(part).is_some());
        if let Some((factor, vector)) = in_label {
            return Err(BmhvError::VectorInsideArgument { vector, factor });
        }
        let expression = tensor.expression.replace_map(|node, _, out| {
            if Self::is_label(node) {
                **out = node.to_owned();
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
    /// [`BmhvError::VectorInsideArgument`] if a selected vector is one of several summands of an argument, or has a
    /// coefficient there, and the head does not multiply it out: `epsilon(a, b, c, k + q)`. Only the head next to the
    /// vector is asked: a function around it that is not linear, `f(k.q)`, is the caller's to keep out. In the data of a
    /// scalar only a selected vector of the barred or the hatted space is refused, a full one stays as it is.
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
                !Self::is_label(inner)
            });
            found
        };
        // A selected compact vector below `node` that a slot cannot replace: one of the summands of an argument, one with a
        // coefficient, or one in a function that is itself a summand or below a power. `alone`: `node` is an argument. The
        // data of a scalar have a question of their own below.
        fn not_alone(
            node: AtomView<'_>,
            selected: &dyn Fn(AtomView<'_>) -> bool,
            alone: bool,
            in_sum: bool,
        ) -> Option<Atom> {
            let below = |part, in_sum| not_alone(part, selected, false, in_sum);
            match node {
                _ if selected(node) => (in_sum || !alone).then(|| node.to_owned()),
                _ if BmhvSpaces::is_label(node) => None,
                AtomView::Fun(function) => {
                    let mut arguments = function.iter();
                    arguments.find_map(|part| not_alone(part, selected, true, in_sum))
                }
                AtomView::Add(sum) => sum.iter().find_map(|part| below(part, true)),
                AtomView::Mul(product) => product.iter().find_map(|part| below(part, in_sum)),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    below(base, true).or_else(|| below(exponent, true))
                }
                _ => None,
            }
        }
        let is_compact = |node: AtomView<'_>| -> bool {
            is_vector(node)
                && matches!(node, AtomView::Fun(vector) if vector.iter().last()
                    .is_some_and(|last| matches!(self.compact_space(last), Some(Some(_)))))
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
                if Self::is_label(node) {
                    **out = node.to_owned();
                } else if is_vector(node)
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
        // The data of a scalar are not rewritten. A selected vector of a subspace would stay in them, with an index or not.
        let in_part = |node: AtomView<'_>| {
            is_vector(node)
                && matches!(node, AtomView::Fun(vector) if vector.iter().last().is_some_and(|last| {
                    matches!(self.port_space(last), Some(LorentzSpace::Bar | LorentzSpace::Hat))
                }))
        };
        if let Some((factor, vector)) = Self::first_in_label(tensor.expression.as_view(), &in_part)
        {
            return Err(BmhvError::VectorInsideArgument { vector, factor });
        }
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
                let base = match factor {
                    AtomView::Pow(power) => power.get_base_exp().0,
                    factor => factor,
                };
                if let AtomView::Fun(_) = base
                    && let Some(vector) = not_alone(base, &is_compact, true, false)
                {
                    return Err(BmhvError::VectorInsideArgument {
                        vector: vector.to_canonical_string(),
                        factor: base.to_canonical_string(),
                    });
                }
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
    /// since the projection does not commute with contractions; also one between the letters of a word, and a closed cycle
    /// of three or more `PiHat`, of which [`SymbolicTensor::simplify_algebra`] gives the number;
    /// [`BmhvError::OneNameInTwoSpaces`] if the name of an open full or hatted index stands in the barred space too;
    /// [`BmhvError::HattedInsideFactor`] if a term with a hatted external object does not vanish with that object, which
    /// then stands in a sum that the expansion leaves (below a negative power, in an argument);
    /// [`TensorInferenceError::IndexInScalarData`] if the data of a scalar hold an index, and
    /// [`TensorInferenceError::WordInScalarData`] if they hold a spinor or a word of another space than the Lorentz one;
    /// [`BmhvError::MayHaveNoValue`] if a denominator, or a function that is not linear, holds a hatted object, or full and
    /// barred ones, or stands beside a hatted external object and holds full ones;
    /// [`BmhvError::HattedEndWithoutName`] if a term is left with an open hatted end that has no name;
    /// [`BmhvError::ScalarWithDataOfTheScheme`] if a term is left with a scalar that has a vector or a port of the full or of
    /// the hatted space in its data;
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
        crate::index_watch::word_powers::facts(
            "physical_projection, start",
            tensor.expression.as_view(),
            self.full,
        );
        crate::index_watch::word_powers::sums_inside(
            "sums at the start of physical_projection",
            tensor.expression.as_view(),
        );
        let step = "at the start of the physical projection";
        Self::refuse_in_label(tensor.expression.as_view(), step)?;
        let fixed = RefCell::new(HashSet::new());
        let own = tensor.with_names_apart(step)?;
        let tensor = self.apply_tensor_rules(own.as_ref().unwrap_or(tensor), None, &fixed)?;
        let tensor = &tensor
            .with_names_apart("before the physical projection multiplies out")?
            .unwrap_or(tensor);
        // Per expanded term (a product of sums repeats a free index once per
        // term): a term with a hatted external object vanishes, or is refused
        // if it does not; a remaining summed full or hatted index is refused.
        let expanded = self.with_metric_squares_closed(&tensor.expression.expand());
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            view => vec![view],
        };
        let hatted_port = tensor.structure().logical_slots().into_iter().any(|slot| {
            let end = slot.rep().to_symbolic([]);
            self.compact_space(end.as_view()).flatten() == Some(LorentzSpace::Hat)
        });
        let mut kept = Vec::with_capacity(terms.len());
        for term in terms.into_iter().filter(|term| !term.is_zero()) {
            let summed = self.summed_over_copies(term);
            if crate::index_watch::is_on() {
                crate::index_watch::report("physical_projection", term, summed.clone());
            }
            if let Some((slot, _)) = summed {
                return Err(BmhvError::OpenDummy(slot.to_canonical_string()));
            }
            let mut counts = HashMap::<AtomView<'_>, usize>::new();
            let mut barred = HashMap::<AtomView<'_>, (AtomView<'_>, usize)>::new();
            let mut slots = SlotMatcher::default();
            let mut word = None;
            term.visitor(&mut |node| {
                if let SlotMatch::Explicit(_) = slots.classify(node) {
                    match self.slot_parts(node) {
                        Some((Some(LorentzSpace::Full | LorentzSpace::Hat), _)) => {
                            *counts.entry(node).or_default() += 1;
                        }
                        Some((Some(LorentzSpace::Bar), name)) => {
                            barred.entry(name).or_insert((node, 0)).1 += 1;
                        }
                        _ => {}
                    }
                    return false;
                }
                if word.is_none() && self.sums_between_letters(node) {
                    word = Some(node);
                }
                !Self::is_label(node)
            });
            // a hatted vector, an open hatted slot, or `PiHat` with an open port in either place
            let free = |slot: AtomView<'_>| counts.get(&slot).copied() == Some(1);
            let open = |port: AtomView<'_>| free(port) || self.compact_space(port).is_some();
            let is_hatted = |node: AtomView<'_>| -> bool {
                self.vector_space(node) == Some(LorentzSpace::Hat)
                    || matches!(self.embedding_parts(node),
                        Some((LorentzSpace::Hat, first, second)) if open(first) || open(second))
                    || free(node)
                        && matches!(self.slot_parts(node), Some((Some(LorentzSpace::Hat), _)))
            };
            let first_hatted = |value: AtomView<'_>| Self::first_node(value, &is_hatted);
            let hatted_external = first_hatted(term);
            if let Some(hatted) = &hatted_external
                && Self::vanishes(term, &is_hatted) != Some(true)
            {
                let stays = |factor: &AtomView<'_>| {
                    first_hatted(*factor).is_some()
                        && Self::vanishes(*factor, &is_hatted) != Some(true)
                };
                let factor = match term {
                    AtomView::Mul(product) => product.iter().find(stays),
                    _ => None,
                };
                let hatted = factor.and_then(first_hatted).unwrap_or(hatted.clone());
                return Err(BmhvError::HattedInsideFactor {
                    hatted: hatted.to_canonical_string(),
                    factor: factor.unwrap_or(term).to_canonical_string(),
                });
            }
            let hatted_external = hatted_external.is_some();
            // the partner of a slot in another space, by its name alone; a pair of each space under one name is right
            let namesake = |once: bool| {
                counts.iter().find_map(|(slot, count)| {
                    let (_, name) = self.slot_parts(*slot)?;
                    let (barred, times) = barred.get(&name)?;
                    (!once || *count == 1 && *times == 1).then_some((slot, barred))
                })
            };
            let summed = counts.iter().find(|(_, count)| **count > 1);
            let summed = summed.map(|(slot, _)| *slot).or(word);
            if let Some(slot) = summed.filter(|_| !hatted_external) {
                return Err(BmhvError::OpenDummy(slot.to_canonical_string()));
            }
            if let Some((full, barred)) = namesake(hatted_external) {
                crate::index_watch::report(
                    "one_name_in_two_spaces",
                    term,
                    Some(((*full).to_owned(), 1)),
                );
                return Err(BmhvError::OneNameInTwoSpaces {
                    full: full.to_canonical_string(),
                    barred: barred.to_canonical_string(),
                });
            }
            let uncertain = |node: AtomView<'_>| self.may_have_no_value(node, hatted_external);
            let without_value =
                Self::first_node(term, &uncertain).map(|factor| BmhvError::MayHaveNoValue {
                    factor: factor.to_canonical_string(),
                });
            if hatted_external {
                without_value.map_or(Ok(()), Err)?;
                continue;
            }
            // An open hatted end with a name has made the term zero. What is left of the hatted space is a number; the typed
            // interface tells of an end that has no name, and the head of an embedding in a word.
            let is_embedding = |node: AtomView<'_>| {
                matches!(self.embedding_parts(node), Some((LorentzSpace::Hat, ..)))
            };
            if hatted_port || Self::first_node(term, &is_embedding).is_some() {
                return Err(BmhvError::HattedEndWithoutName {
                    term: term.to_canonical_string(),
                });
            }
            let unread_label = |node: AtomView<'_>| {
                Self::is_label(node)
                    && self.has_port_in(node, &[LorentzSpace::Full, LorentzSpace::Hat])
            };
            if let Some(scalar) = Self::first_node(term, &unread_label) {
                return Err(BmhvError::ScalarWithDataOfTheScheme {
                    scalar: scalar.to_canonical_string(),
                });
            }
            without_value.map_or(Ok(()), Err)?;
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
            if Self::is_label(node) {
                **out = node.to_owned();
            } else if let Some((LorentzSpace::Bar, first, second)) = self.embedding_parts(node) {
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
mod steps_between_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
mod two_dimensions_tests;
#[cfg(test)]
mod word_powers_tests;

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
