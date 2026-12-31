//! Spenso-facing covariant tensor reduction of loop numerators.
//!
//! The reducer consumes admitted symbolic tensors whose declared heads use
//! Spenso slots, for example
//! `K(1, spenso::mink(D, mu))`.  Integrated vectors are selected by their head
//! or by their compact indexed-free form `K(1, spenso::mink(D))`.  Results use
//! the same ecosystem notation: scalar contractions are emitted as
//! `spenso::dot(...)` and uncontracted Lorentz pairs as `spenso::g(...)`.
//! Explicit Spenso metric chains are first contracted with Idenso.  In
//! particular, users may pass the natural
//! `g(mu,nu) K(mu) K(nu)` representation without a separate normalization
//! step; genuinely free indices are retained in the output metric slots.
//!
//! Repeated vectors are represented by contraction orbits.  For vector
//! multiplicities `N_i`, an orbit stores the upper-triangular exponents
//! `alpha_ij` in
//! `prod_(i <= j) dot(p_i, p_j)^alpha_ij`.  This is the symmetry reduction used
//! by modern high-rank tensor projectors: a rank-20 product of one loop vector
//! projected on one external vector has one orbit instead of `19!!` labeled
//! pairings.  The internal/projector orbit construction follows Sections
//! 2.6--2.7 of Goode *et al.*,
//! [arXiv:2408.05137](https://arxiv.org/abs/2408.05137).
//!
//! Partially symmetric, fully contracted projectors also avoid the Cartesian
//! product of labeled pairings.  If `S_A` and `S_B` are raw matching-to-orbit
//! incidence matrices, `G` is the metric-pairing Gram matrix, and `W=G^-1`,
//! the desired coefficients are `C=S_A^T W S_B`.  On an orbit space,
//! `G S_A=S_A H_A`, so exactly
//! `C=H_A^-T N=N H_B^-1`, with `N=S_A^T S_B`.  FeynKit builds `N` by a
//! joint-color dynamic program, builds `H` from alternating cycles, and solves
//! whichever side has fewer contraction orbits.  Only residual free-index
//! output uses the explicitly budgeted labeled-pairing path.

use feynkit_kinematics::symbols as kinematics_symbols;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use feynkit_graph::FeynmanDiagram;
use feynkit_graph::symbols;
use idenso::tensor::{ContractSettings, SymbolicTensor};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
use spenso::structure::CanonicalLayout;
use spenso::structure::dimension::{DIMENSION_SYMBOLS, Dimension};
use spenso::{
    shadowing::TensorCollectFilter,
    structure::{
        partial::{PartialStructure, PartialStructureExt},
        representation::{BaseRepName, LibraryRep, Minkowski},
        slot::IsAbstractSlot,
    },
};
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use thiserror::Error;

mod blocks;
mod external;

use crate::orbit_projector::{OrbitProjector, OrbitProjectorError};
use crate::{OrthogonalWeingarten, WeingartenError};

// Closed single-vector angular moments need no universal Weingarten table.
// 31!! still fits the reducer's signed 64-bit multiplicity conversion.
const MAX_ISOTROPIC_RANK: usize = 32;
const DEFAULT_PAIRING_LIMIT: u128 = 20_000;
const DEFAULT_PAIRING_PRODUCT_LIMIT: u128 = 120_000_000;
const DEFAULT_OUTPUT_TERM_LIMIT: usize = 100_000;

/// One invariant contraction class of repeated vectors.
///
/// If `vectors = [k1, k2]`, then `alpha = [a11, a12, a22]` represents
/// `dot(k1,k1)^a11 dot(k1,k2)^a12 dot(k2,k2)^a22`.  The degree constraints are
/// `2 a_ii + sum_(j != i) a_ij = N_i`, where `N_i` is the corresponding entry
/// of [`Self::multiplicities`].
///
/// # Examples
///
/// A rank-six numerator containing two powers of one loop momentum and four
/// of another has only two contraction orbits, rather than 15 labeled
/// pairings.
///
/// ```no_run
/// use feynkit_tensor::TensorReducer;
/// use symbolica::{parse, symbol};
///
/// let _ = (spenso::vector_symbol!("k"), spenso::vector_symbol!("q"), spenso::vector_symbol!("p"));
/// let numerator = parse!(
///     "k(spenso::mink(D,m1))*k(spenso::mink(D,m2))
///      *q(spenso::mink(D,m3))*q(spenso::mink(D,m4))
///      *q(spenso::mink(D,m5))*q(spenso::mink(D,m6))
///      *p(spenso::mink(D,m1))*p(spenso::mink(D,m2))
///      *p(spenso::mink(D,m3))*p(spenso::mink(D,m4))
///      *p(spenso::mink(D,m5))*p(spenso::mink(D,m6))"
/// );
/// let reduced = TensorReducer::new(parse!("D"))
///     .with_integrated_head(symbol!("k"))
///     .with_integrated_head(symbol!("q"))
///     .reduce(&idenso::tensor::SymbolicTensor::infer(numerator)?)?;
/// let orbit = reduced.terms()[0].integrated_orbit().unwrap();
/// println!("alpha = {:?}", orbit.alpha());
/// # Ok::<(), feynkit_tensor::TensorReductionError>(())
/// ```
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct ContractionOrbit {
    vectors: Box<[Atom]>,
    multiplicities: Box<[usize]>,
    alpha: Box<[u16]>,
    labeled_pairings: u128,
}

impl ContractionOrbit {
    /// Distinct compact vectors in canonical order.
    pub fn vectors(&self) -> &[Atom] {
        &self.vectors
    }

    /// Number of occurrences of every distinct vector.
    pub fn multiplicities(&self) -> &[usize] {
        &self.multiplicities
    }

    /// Upper-triangular `alpha_ij` entries in row-major order.
    pub fn alpha(&self) -> &[u16] {
        &self.alpha
    }

    /// Number of labeled perfect matchings represented by this orbit.
    pub fn labeled_pairings(&self) -> u128 {
        self.labeled_pairings
    }

    /// Convert the orbit to a product of standard Spenso dot products.
    pub fn invariant(&self) -> Atom {
        let mut invariant = Atom::one();
        let mut alpha = 0;
        for left in 0..self.vectors.len() {
            for right in left..self.vectors.len() {
                let exponent = self.alpha[alpha];
                alpha += 1;
                if exponent == 0 {
                    continue;
                }
                let dot = dot(&self.vectors[left], &self.vectors[right]);
                invariant *= if exponent == 1 {
                    dot
                } else {
                    dot.pow(Atom::num(i64::from(exponent)))
                };
            }
        }
        invariant
    }
}

/// One compact contribution to a tensor reduction.
///
/// A term keeps the exact projector coefficient separate from its scalar
/// invariant so callers can inspect symmetry orbits before materializing the
/// product with [`Self::expression`].
///
/// # Examples
///
/// ```no_run
/// use feynkit_tensor::TensorReducer;
/// use symbolica::{parse, symbol};
///
/// let _ = (spenso::vector_symbol!("k"), spenso::vector_symbol!("q"), spenso::vector_symbol!("p"));
/// let numerator = parse!(
///     "k(spenso::mink(D,mu))*k(spenso::mink(D,nu))
///      *p(spenso::mink(D,mu))*p(spenso::mink(D,nu))"
/// );
/// let reduction = TensorReducer::new(parse!("D"))
///     .with_integrated_head(symbol!("k"))
///     .reduce(&idenso::tensor::SymbolicTensor::infer(numerator)?)?;
/// let scalar_graph_numerator = reduction.terms()[0].expression()?;
/// println!("{scalar_graph_numerator}");
/// # Ok::<(), feynkit_tensor::TensorReductionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct TensorReductionTerm {
    coefficient: Atom,
    tensor: SymbolicTensor<PartialStructure>,
    integrated_orbit: Option<ContractionOrbit>,
    projector_orbit: Option<ContractionOrbit>,
}

/// A projector recipe whose boundary belongs to the selected source tensor.
/// Keep intermediate longitudinal/transverse factors symbolic until the whole
/// recipe has been assembled; partial factors need not have that boundary.
struct ProjectedTerm {
    coefficient: Atom,
    tensor: Atom,
    integrated_orbit: Option<ContractionOrbit>,
    projector_orbit: Option<ContractionOrbit>,
}

impl TensorReductionTerm {
    /// Exact rational coefficient, including orbit multiplicities.
    pub fn coefficient(&self) -> &Atom {
        &self.coefficient
    }

    /// Scalar invariant or residual metric tensor multiplying the coefficient.
    pub fn tensor(&self) -> &SymbolicTensor<PartialStructure> {
        &self.tensor
    }

    /// Symmetry orbit of contractions among integrated vectors, when retained.
    pub fn integrated_orbit(&self) -> Option<&ContractionOrbit> {
        self.integrated_orbit.as_ref()
    }

    /// Symmetry orbit of the external projector vectors, when fully contracted.
    pub fn projector_orbit(&self) -> Option<&ContractionOrbit> {
        self.projector_orbit.as_ref()
    }

    /// Apply the scalar weight without discarding the retained tensor interface.
    pub fn expression(&self) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        Ok(self
            .tensor
            .with_produced_expression(&self.coefficient * self.tensor.expression())?)
    }
}

/// Symmetry-aware result of reducing a tensor expression.
///
/// # Examples
///
/// Materialize compact symmetry orbits as a standard Spenso/Symbolica scalar
/// expression suitable for the next stage of a QFT calculation.
///
/// ```no_run
/// use feynkit_tensor::TensorReducer;
/// use symbolica::{parse, symbol};
///
/// let _ = (spenso::vector_symbol!("k"), spenso::vector_symbol!("q"), spenso::vector_symbol!("p"));
/// let numerator = parse!(
///     "k(spenso::mink(D,mu))*k(spenso::mink(D,nu))
///      *p(spenso::mink(D,mu))*p(spenso::mink(D,nu))"
/// );
/// let scalar = TensorReducer::new(parse!("D"))
///     .with_integrated_head(symbol!("k"))
///     .reduce(&idenso::tensor::SymbolicTensor::infer(numerator)?)?
///     .into_expression()?;
/// println!("{scalar}");
/// # Ok::<(), feynkit_tensor::TensorReductionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct TensorReduction {
    terms: Vec<TensorReductionTerm>,
    source: SymbolicTensor<PartialStructure>,
    max_rank: usize,
    fully_contracted: bool,
}

impl TensorReduction {
    /// Compact reduction terms before their final sum is materialized.
    pub fn terms(&self) -> &[TensorReductionTerm] {
        &self.terms
    }

    /// Largest residual projector rank after direct Einstein contractions.
    pub fn max_rank(&self) -> usize {
        self.max_rank
    }

    /// Whether the result contains no dangling Minkowski slots.
    pub fn is_fully_contracted(&self) -> bool {
        self.fully_contracted
    }

    /// Materialize all terms as one standard Spenso/Symbolica expression,
    /// retaining the source's declared logical port order.
    ///
    /// # Examples
    ///
    /// The returned atom includes every exact projector coefficient and is
    /// ready to use as a scalar-graph numerator.
    ///
    /// ```no_run
    /// use feynkit_tensor::TensorReduction;
    /// use symbolica::atom::Atom;
    ///
    /// fn scalar_numerator(reduction: &TensorReduction) -> Result<Atom, feynkit_tensor::TensorReductionError> {
    ///     Ok(reduction.expression()?.into_expression())
    /// }
    /// ```
    pub fn expression(&self) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        let terms = self
            .terms
            .iter()
            .map(TensorReductionTerm::expression)
            .collect::<Result<Vec<_>, _>>()?;
        let sum = Self::sum_terms(&self.source, terms)?;
        Self::restore_layout(sum, self.source.structure().layout())
    }

    /// Consume the compact result while preserving its declared source interface.
    pub fn into_expression(self) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        let terms = self
            .terms
            .into_iter()
            .map(|term| term.expression())
            .collect::<Result<Vec<_>, _>>()?;
        let sum = Self::sum_terms(&self.source, terms)?;
        Self::restore_layout(sum, self.source.structure().layout())
    }

    fn sum_terms(
        source: &SymbolicTensor<PartialStructure>,
        mut terms: Vec<SymbolicTensor<PartialStructure>>,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        if terms.is_empty() {
            return Ok(source.with_checked_expression(Atom::Zero)?);
        }
        if terms.len() == 1 {
            let zero = source.with_checked_expression(Atom::Zero)?;
            return Ok(zero.try_add(&terms[0])?);
        }
        // Balanced pairwise reduction keeps left-to-right operand precedence
        // while avoiding O(N^2) repeated projection over growing sums.
        while terms.len() > 1 {
            let mut next = Vec::with_capacity(terms.len().div_ceil(2));
            let mut iter = terms.into_iter();
            while let Some(left) = iter.next() {
                if let Some(right) = iter.next() {
                    next.push(left.try_add(&right)?);
                } else {
                    next.push(left);
                }
            }
            terms = next;
        }
        Ok(terms.pop().expect("non-empty reduced term"))
    }

    fn restore_layout(
        sum: SymbolicTensor<PartialStructure>,
        declared: &CanonicalLayout,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        let actual = sum.structure().layout();
        if actual == declared {
            return Ok(sum);
        }
        // Checked addition keeps the zero's canonical rows, but gives named
        // results canonical axes. Restore only their layout: rewrapping through
        // the zero would discard the sum's correctly scoped index history.
        // Positional interfaces retain their layout and return above.
        let axes = (0..sum.rank())
            .map(|position| {
                actual
                    .canonical_to_logical_position(declared.logical_to_canonical_position(position))
            })
            .collect::<Vec<_>>();
        Ok(sum.permuted(&axes)?)
    }
}

/// A tensor reducer configured by dimension and integrated-vector selectors.
///
/// The primary high-rank path is a fully contracted expression.  For example,
/// selecting `K` as integrated in
/// `K(mu) K(nu) p(mu) p(nu)` directly produces a scalar polynomial in
/// `dot(K,K)` and `dot(p,p)`.  Internal and projector repetitions are both used
/// to avoid generating equivalent labeled pairings.
///
/// # Examples
///
/// Reduce a one-loop rank-two vacuum numerator in dimensional regularization.
/// The metric is normalized automatically; no preliminary Idenso call is
/// required.
///
/// ```no_run
/// use feynkit_tensor::TensorReducer;
/// use symbolica::{parse, symbol};
///
/// let _ = (spenso::vector_symbol!("k"), spenso::vector_symbol!("q"), spenso::vector_symbol!("p"));
/// let numerator = parse!(
///     "spenso::g(spenso::mink(D,mu),spenso::mink(D,nu))
///      *k(spenso::mink(D,mu))*k(spenso::mink(D,nu))"
/// );
/// let reduced = TensorReducer::new(parse!("D"))
///     .with_integrated_head(symbol!("k"))
///     .reduce(&idenso::tensor::SymbolicTensor::infer(numerator)?)?;
/// println!("{}", reduced.expression()?);
/// # Ok::<(), feynkit_tensor::TensorReductionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct TensorReducer {
    // Slot identity: the exact `spenso::mink` dimension, including a slice.
    dimension: Atom,
    // Number of averaged coordinates: the length of a slice dimension, and
    // only the transverse complement in an external-basis reduction.
    cardinality: Atom,
    integrated_heads: BTreeSet<String>,
    // Exact admitted integrated vectors.
    integrated_vectors: BTreeSet<Atom>,
    // Exact admitted external basis vectors.
    external_vectors: BTreeSet<Atom>,
    pairing_limit: u128,
    pairing_product_limit: u128,
    output_term_limit: usize,
}

impl TensorReducer {
    /// Construct a reducer in `dimension` with no integrated vectors selected.
    ///
    /// `dimension` must exactly match the dimension of every indexed vector and
    /// every scalar product, including native composite dimensions such as
    /// `4 - 2*eps`; metrics and other tensors may have slots in other spaces.
    /// Thus generated four-dimensional FeynKit rules use `4`, while a symbolic
    /// R-operation numerator whose slots carry `D` uses `D`. Mixed high-rank
    /// projectors should retain a symbolic dimension until after reduction: a
    /// fixed positive integer dimension below half the tensor rank makes the
    /// universal metric basis singular. The all-equal isotropic fast path
    /// remains available there. A slice dimension such as
    /// `spenso::slice(D, 4, D - 4)` identifies its slots exactly, while projector
    /// coefficients use its length `D - 4`. If a fixed dimension or length is not
    /// positive, an average over an even number of integrated vectors not
    /// contracted with each other is refused.
    ///
    /// Fully contracted vacuum monomials with one repeated integrated vector
    /// additionally support even ranks through 32. General and external-basis
    /// projectors retain the rank-20 limit.
    ///
    /// Add selectors with [`Self::with_integrated_head`] or
    /// [`Self::with_integrated_vector`].
    pub fn new(dimension: Atom) -> Self {
        let cardinality = Dimension::try_from(dimension.as_view())
            .map_or_else(|_| dimension.clone(), |native| native.size().to_symbolic());
        Self {
            dimension,
            cardinality,
            integrated_heads: BTreeSet::new(),
            integrated_vectors: BTreeSet::new(),
            external_vectors: BTreeSet::new(),
            pairing_limit: DEFAULT_PAIRING_LIMIT,
            pairing_product_limit: DEFAULT_PAIRING_PRODUCT_LIMIT,
            output_term_limit: DEFAULT_OUTPUT_TERM_LIMIT,
        }
    }

    /// Construct a reducer for every canonical diagram `gammalooprs::Q` vector.
    ///
    /// This constructor stores the qualified head name without registering a
    /// bare Symbolica symbol, so FeynKit's tensor tags remain initialization
    /// order independent.
    pub fn feynkit(dimension: Atom) -> Self {
        Self::new(dimension).with_integrated_head(kinematics_symbols::momentum())
    }

    /// Select every vector with this Symbolica function head.
    pub fn with_integrated_head(mut self, head: Symbol) -> Self {
        self.integrated_heads.insert(head.get_name().to_owned());
        self
    }

    /// Select every vector with a qualified Symbolica head name.
    pub fn with_integrated_head_name(mut self, head: impl Into<String>) -> Self {
        self.integrated_heads.insert(head.into());
        self
    }

    /// Admit one exact compact source vector, such as `K(1,spenso::mink(D))`.
    /// Shared source admission normalizes index labels and keeps a composite
    /// dimension such as `4 - 2*eps` as its native slot dimension, so the
    /// vector is selected exactly where admitted tensors carry it.
    /// A compact vector of another Minkowski dimension than the reducer's is refused.
    /// A vector with an index selects nothing.
    pub fn with_integrated_vector(mut self, vector: Atom) -> Result<Self, TensorReductionError> {
        let vector = feynkit_graph::NumeratorInterface::admit(vector, None)?.into_expression();
        // A vector of another space would select nothing. `reduce` checks the external ones.
        self.compact_vector(vector.as_view())?;
        self.integrated_vectors.insert(vector);
        Ok(self)
    }

    /// Add an independent external momentum appearing in the denominators.
    ///
    /// Pass compact Spenso vectors such as `p(spenso::mink(D))`. The reducer
    /// resolves loop vectors along this basis and averages only their
    /// transverse components, reusing the vacuum projector in `D - n`
    /// dimensions. The external Gram matrix must be invertible. Include an
    /// auxiliary vector for a degenerate basis, such as one lightlike momentum.
    /// The resulting scalar products are left for integral-family reduction.
    /// External vectors take precedence over integrated-head selectors and are
    /// admitted as for [`Self::with_integrated_vector`]. [`Self::reduce`] checks
    /// their labels for integrated vectors as it does the arguments of a function.
    pub fn with_external_vector(mut self, vector: Atom) -> Result<Self, TensorReductionError> {
        let vector = feynkit_graph::NumeratorInterface::admit(vector, None)?.into_expression();
        self.external_vectors.insert(vector);
        Ok(self)
    }

    /// Bound labeled pairings generated by the generic/free-index path.
    ///
    /// Symmetric contraction-orbit fast paths do not consume this budget.
    pub fn with_pairing_limit(mut self, limit: u128) -> Self {
        self.pairing_limit = limit;
        self
    }

    /// Bound the labeled matching product in the residual-free-index path.
    pub fn with_pairing_product_limit(mut self, limit: u128) -> Self {
        self.pairing_product_limit = limit;
        self
    }

    /// Bound the number of distinct materialized invariant terms.
    pub fn with_output_term_limit(mut self, limit: usize) -> Self {
        self.output_term_limit = limit;
        self
    }

    /// Dimension used by Spenso slots. Projector coefficients use its number of
    /// coordinates: the length of a slice such as `spenso::slice(D, 0, 4)`.
    pub fn dimension(&self) -> &Atom {
        &self.dimension
    }

    /// Admit a newly constructed numerator at an external source boundary.
    ///
    /// The expression must already use native Spenso representation syntax,
    /// with indices encoded by their source adapter and composite dimensions
    /// written natively. This method does not cook source notation or reduce a
    /// tensor. Native
    /// admission remains authoritative; rejected inputs receive the reducer's
    /// established index and power diagnostics when its parser can refine them.
    pub fn admit(
        &self,
        expression: Atom,
    ) -> Result<SymbolicTensor<PartialStructure>, TensorReductionError> {
        SymbolicTensor::infer(expression.clone())
            .map_err(|error| self.input_error(expression.as_view(), error))
    }

    fn input_error(
        &self,
        expression: AtomView<'_>,
        error: idenso::tensor::inference::TensorInferenceError,
    ) -> TensorReductionError {
        self.parse_monomial(expression)
            .err()
            .unwrap_or_else(|| TensorReductionError::TensorAlgebra(error.to_string()))
    }

    /// Reduce a tensor expression to compact invariant terms.
    ///
    /// Explicit Spenso metric contractions are normalized first with Idenso.
    /// This contracts chains such as `g(mu,nu) K(mu) K(nu)` while preserving
    /// any residual free index in its full `spenso::mink(D,index)` slot.  Each
    /// selected Lorentz sector is then treated independently; its scalar and
    /// foreign-representation coefficient remains factored. Compact Spenso dots between an
    /// integrated vector and a spectator are projected directly, including
    /// nonnegative integer powers, without allocating dummy indices. Dots
    /// between integrated vectors or with declared external basis vectors stay
    /// scalar invariants. Negative or noninteger powers of spectator contractions
    /// are not polynomial tensor numerators and are rejected.
    /// Odd-rank vacuum tensors vanish;
    /// already-contracted integrated pairs become Spenso dots before the
    /// projector is built. A single index occurrence inside an otherwise
    /// opaque tensor is retained as an external projector leg; expressions
    /// with more than two occurrences of one Minkowski index are rejected as
    /// ambiguous rather than silently dropping a contraction.
    ///
    /// An integrated vector without an index inside another tensor, and any inside a function, an
    /// exponent or a negative or fractional power, counts as a constant. So does one in a `dot`
    /// whose operands are not both vectors without an index, and a fixed component such as
    /// `K(1,spenso::cind(0))`. If its dimension or this reducer's is
    /// a slice, it is refused there: with [`TensorReductionError::DimensionMismatch`] if the two
    /// differ, else with [`TensorReductionError::UnaveragedIntegratedVector`]. In a function, an
    /// exponent or such a power, only its `dot` with an integrated or a declared external vector
    /// may stand then, which the average leaves unchanged. Without a slice there is no such check.
    /// Give the vector an index first, for example with `SymbolicTensor::undo_shorthands`;
    /// `BmhvSpaces::embed_in_full_space` of Idenso writes barred and hatted vectors through full
    /// ones. Neither helps inside a function. If the source has a
    /// sum with a Lorentz slot, even inside a function, every scalar product inside a function must
    /// have this reducer's dimension too.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use feynkit_tensor::TensorReducer;
    /// use symbolica::{parse, symbol};
    ///
    /// let _ = (spenso::vector_symbol!("k"), spenso::vector_symbol!("q"), spenso::vector_symbol!("p"));
    /// let numerator = parse!(
    ///     "k(spenso::mink(D,mu))*k(spenso::mink(D,nu))
    ///      *p(spenso::mink(D,mu))*p(spenso::mink(D,nu))"
    /// );
    /// let reduction = TensorReducer::new(parse!("D"))
    ///     .with_integrated_head(symbol!("k"))
    ///     .reduce(&idenso::tensor::SymbolicTensor::infer(numerator)?)?;
    /// assert!(reduction.is_fully_contracted());
    /// # Ok::<(), feynkit_tensor::TensorReductionError>(())
    /// ```
    pub fn reduce(
        &self,
        source: &SymbolicTensor<PartialStructure>,
    ) -> Result<TensorReduction, TensorReductionError> {
        if self.integrated_heads.is_empty() && self.integrated_vectors.is_empty() {
            return Err(TensorReductionError::NoIntegratedVectorsSelected);
        }
        let external = self.external_projector()?;
        // The shared collector distributes only selected Lorentz structures.
        // Scalar and foreign-representation coefficients retain their original
        // factorization, and a capped selection cannot publish partial rows.
        let normalized = source
            .contract(ContractSettings {
                rank_one: false,
                collect_chains: false,
                collect_traces: false,
                expand: false,
                ..Default::default()
            })
            // Contract validates through the shared cached owner; diagnostic
            // refinement never accepts a source that native validation rejects.
            .map_err(|error| self.input_error(source.expression().as_view(), error))?;
        let normalized = normalized
            .to_dots()
            .map_err(|error| TensorReductionError::TensorAlgebra(error.to_string()))?;
        self.refuse_split_momenta(normalized.expression().as_view())?;
        if Self::has_tensor_sum(normalized.expression().as_view()) {
            return self.reduce_blocks(&normalized, external.as_ref());
        }
        let rows = normalized
            .coefficient_list(TensorCollectFilter::Reps([LibraryRep::from(Minkowski {})]))
            .map_err(|error| TensorReductionError::TensorAlgebra(error.to_string()))?;
        if rows.len() > self.output_term_limit {
            return Err(TensorReductionError::OutputLimit {
                terms: rows.len(),
                limit: self.output_term_limit,
            });
        }

        let mut terms = Vec::new();
        let mut max_rank = 0;
        for (selected, coefficient) in rows {
            let monomial = self.parse_monomial(selected.expression().as_view())?;
            max_rank = max_rank.max(monomial.integrated.len());
            let extended_isotropic = external.is_none()
                && monomial.integrated.len() <= MAX_ISOTROPIC_RANK
                && monomial.integrated.len() % 2 == 0
                && monomial
                    .integrated
                    .windows(2)
                    .all(|pair| pair[0] == pair[1])
                && monomial
                    .outside
                    .iter()
                    .all(|outside| matches!(outside, Outside::Vector(_)));
            if monomial.integrated.len() > OrthogonalWeingarten::MAX_RANK && !extended_isotropic {
                return Err(TensorReductionError::UnsupportedRank {
                    rank: monomial.integrated.len(),
                    maximum: OrthogonalWeingarten::MAX_RANK,
                });
            }
            let projected = if let Some(external) = &external {
                self.reduce_external_monomial(monomial, external)?
            } else if monomial.integrated.len() % 2 == 0 {
                self.reduce_monomial(monomial)?
            } else {
                Vec::new()
            };
            for term in projected {
                let projected = selected.with_produced_expression(term.tensor)?;
                let tensor = coefficient.try_mul(&projected)?;
                terms.push(TensorReductionTerm {
                    coefficient: term.coefficient,
                    tensor: source.with_produced_expression(tensor.into_expression())?,
                    integrated_orbit: term.integrated_orbit,
                    projector_orbit: term.projector_orbit,
                });
            }
            if terms.len() > self.output_term_limit {
                return Err(TensorReductionError::OutputLimit {
                    terms: terms.len(),
                    limit: self.output_term_limit,
                });
            }
        }
        let fully_contracted = source
            .structure()
            .logical_slots()
            .iter()
            .all(|slot| slot.rep().rep != LibraryRep::from(Minkowski {}));

        Ok(TensorReduction {
            terms,
            source: source.clone(),
            max_rank,
            fully_contracted,
        })
    }

    /// Refuse an integrated vector that the average would miss, if its space or this reducer's is
    /// a slice: one of another space, and one of the same space inside another factor, where it
    /// would count as a constant.
    fn refuse_split_momenta(&self, expression: AtomView<'_>) -> Result<(), TensorReductionError> {
        if !self.may_split_momenta(expression) {
            return Ok(());
        }
        self.refuse_unaveraged_momenta(expression, None)
    }

    /// [`Self::refuse_split_momenta`] for the labels of an external basis vector. The projector
    /// multiplies the numerator by the basis after the check of the numerator itself.
    fn refuse_split_labels(&self, vector: &Atom) -> Result<(), TensorReductionError> {
        let vector = vector.as_view();
        let AtomView::Fun(function) = vector else {
            return Ok(());
        };
        if !self.may_split_momenta(vector) {
            return Ok(());
        }
        function
            .iter()
            .try_for_each(|argument| self.refuse_unaveraged_momenta(argument, Some(vector)))
    }

    /// Whether this reducer's space is a slice, or `expression` has one.
    fn may_split_momenta(&self, expression: AtomView<'_>) -> bool {
        is_slice(self.dimension.as_view()) || expression.contains_symbol(DIMENSION_SYMBOLS.slice)
    }

    /// The recursion of [`Self::refuse_split_momenta`]. `factor` is the outermost function or
    /// power with `expression` inside an argument, the exponent or the base of a power that is not
    /// natural, or `None` if there is none.
    fn refuse_unaveraged_momenta(
        &self,
        expression: AtomView<'_>,
        factor: Option<AtomView<'_>>,
    ) -> Result<(), TensorReductionError> {
        let refuse = |vector: AtomView<'_>, factor: AtomView<'_>| {
            Err(TensorReductionError::UnaveragedIntegratedVector {
                vector: vector.to_owned(),
                factor: factor.to_owned(),
            })
        };
        match expression {
            AtomView::Num(_) | AtomView::Var(_) => Ok(()),
            AtomView::Add(_) | AtomView::Mul(_) => expression
                .children()
                .try_for_each(|child| self.refuse_unaveraged_momenta(child, factor)),
            AtomView::Pow(power) => {
                let inside = factor.or(Some(expression));
                // The collector expands only natural powers and keeps others whole.
                let is_natural = i64::try_from(power.get_exp()).is_ok_and(|exponent| exponent >= 0);
                let base_factor = if is_natural { factor } else { inside };
                self.refuse_unaveraged_momenta(power.get_base(), base_factor)?;
                self.refuse_unaveraged_momenta(power.get_exp(), inside)
            }
            AtomView::Fun(function)
                if function.get_symbol() == SPENSO_TAG.dot && function.get_nargs() == 2 =>
            {
                let [left, right] = [function.get(0), function.get(1)];
                let ends = [
                    (left, self.is_integrated_in_slice(left)?),
                    (right, self.is_integrated_in_slice(right)?),
                ];
                let inside = factor.or(Some(expression));
                for (end, is_integrated) in ends {
                    match end {
                        // The product below settles the vector itself, but not its labels.
                        AtomView::Fun(vector) if is_integrated => vector
                            .iter()
                            .try_for_each(|label| self.refuse_unaveraged_momenta(label, inside))?,
                        // A vector inside a sum, for example, is no end of this product.
                        _ => self.refuse_unaveraged_momenta(end, inside)?,
                    }
                }
                let Some((vector, _)) = ends.into_iter().find(|(_, is_integrated)| *is_integrated)
                else {
                    return Ok(());
                };
                let (Some(left), Some(right)) =
                    (self.compact_vector(left)?, self.compact_vector(right)?)
                else {
                    // `parse_monomial` takes such a product for a constant.
                    return refuse(vector, factor.unwrap_or(expression));
                };
                // The average rotates all integrated vectors together and keeps external ones.
                let is_invariant = [left, right]
                    .iter()
                    .all(|end| self.is_integrated(end) || self.is_external(&end.compact));
                match factor {
                    Some(factor) if !is_invariant => refuse(vector, factor),
                    _ => Ok(()),
                }
            }
            AtomView::Fun(function) => {
                // `parse_monomial` averages only what `indexed_vector` reads.
                if self.is_integrated_in_slice(expression)?
                    && (factor.is_some() || self.indexed_vector(expression)?.is_none())
                {
                    return refuse(expression, factor.unwrap_or(expression));
                }
                function.iter().try_for_each(|argument| {
                    self.refuse_unaveraged_momenta(argument, factor.or(Some(expression)))
                })
            }
        }
    }

    /// Whether `value` is an integrated vector in the slice that this reducer averages over. One
    /// of another space is an error if either space is a slice. A fixed component such as
    /// `K(1,cind(0))` counts as its vector, and so does any other call to an integrated head that
    /// is no vector with one trailing slot.
    fn is_integrated_in_slice(&self, value: AtomView<'_>) -> Result<bool, TensorReductionError> {
        let AtomView::Fun(function) = value else {
            return Ok(false);
        };
        let own_dimension = self.dimension.as_view();
        let found = vector_dimension(value);
        if !is_slice(own_dimension) && !found.is_some_and(is_slice) {
            return Ok(false);
        }
        // Compare the arguments with the selectors. Rebuilding `value` with another slot would run
        // the normalization of its head, which may return an integrated vector for a function
        // that is none.
        let is_named_in = |selectors: &BTreeSet<Atom>| {
            selectors
                .iter()
                .any(|selector| self.has_labels_of(function, selector))
        };
        let has_integrated_head = self
            .integrated_heads
            .contains(function.get_symbol().get_name());
        let arguments = function.iter().collect::<Vec<_>>();
        let is_integrated = match arguments.split_last() {
            Some((AtomView::Fun(_), labels)) if !labels.iter().any(contains_representation) => {
                (has_integrated_head || is_named_in(&self.integrated_vectors))
                    && !is_named_in(&self.external_vectors)
            }
            // Only a head selects a call that is no vector.
            _ => has_integrated_head,
        };
        match found {
            Some(found) if is_integrated && found != own_dimension => {
                Err(TensorReductionError::DimensionMismatch {
                    expected: self.dimension.clone(),
                    found: found.to_owned(),
                })
            }
            _ => Ok(is_integrated),
        }
    }

    /// Whether `function` has the head and the labels of `selector`, a compact vector of this
    /// reducer's space such as `K(1,mink(D))`. The last argument of `function` may differ.
    fn has_labels_of(&self, function: FunView<'_>, selector: &Atom) -> bool {
        let AtomView::Fun(selector) = selector.as_view() else {
            return false;
        };
        if selector.get_symbol() != function.get_symbol()
            || selector.get_nargs() != function.get_nargs()
        {
            return false;
        }
        let arguments = selector.iter().collect::<Vec<_>>();
        // A selector with an index, `K(1,mink(D,mu))`, names no vector.
        let Some((AtomView::Fun(representation), labels)) = arguments.split_last() else {
            return false;
        };
        representation.get_nargs() == 1
            && minkowski_dimension(representation.as_view()) == Some(self.dimension.as_view())
            && function
                .iter()
                .zip(labels)
                .all(|(argument, label)| argument == *label)
    }

    fn parse_monomial(&self, term: AtomView<'_>) -> Result<TensorMonomial, TensorReductionError> {
        let factors = match term {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            factor => vec![factor],
        };
        let mut scalar_factors = Vec::new();
        let mut indexed_vectors = Vec::new();
        let mut opaque_factors = Vec::new();
        let mut integrated_rank = 0_usize;
        let mut integrated = Vec::new();
        let mut outside = Vec::new();

        for factor in factors {
            let (base, exponent) = match factor {
                AtomView::Pow(power) => (power.get_base(), power.get_exp().to_owned()),
                base => (base, Atom::one()),
            };
            if let AtomView::Fun(function) = base
                && function.get_symbol() == SPENSO_TAG.dot
                && function.get_nargs() == 2
            {
                // Classify the two endpoints. No dummy index enters the
                // numerator: the contraction is already explicit in dot.
                let vectors = function
                    .iter()
                    .map(|argument| self.compact_vector(argument))
                    .collect::<Result<Vec<_>, _>>()?;
                if let [Some(left), Some(right)] = vectors.as_slice() {
                    let pair = match (self.is_integrated(left), self.is_integrated(right)) {
                        (true, false) => Some((left, right)),
                        (false, true) => Some((right, left)),
                        _ => None,
                    };
                    if let Some((internal, external)) = pair
                        && !self.is_external(&external.compact)
                    {
                        let count = i64::try_from(exponent.as_view())
                            .ok()
                            .and_then(|count| usize::try_from(count).ok())
                            .ok_or(TensorReductionError::InvalidVectorPower(exponent))?;
                        integrated_rank = integrated_rank.saturating_add(count);
                        if integrated_rank > MAX_ISOTROPIC_RANK {
                            return Err(TensorReductionError::UnsupportedRank {
                                rank: integrated_rank,
                                maximum: MAX_ISOTROPIC_RANK,
                            });
                        }
                        integrated.extend(std::iter::repeat_n(internal.compact.clone(), count));
                        outside.extend(std::iter::repeat_n(
                            Outside::Vector(external.compact.clone()),
                            count,
                        ));
                        continue;
                    }
                }
            }
            if let AtomView::Pow(power) = factor
                && let Some(indexed) = self.indexed_vector(power.get_base())?
            {
                let exponent = i64::try_from(power.get_exp()).map_err(|_| {
                    TensorReductionError::InvalidVectorPower(power.get_exp().to_owned())
                })?;
                let exponent = usize::try_from(exponent).map_err(|_| {
                    TensorReductionError::InvalidVectorPower(power.get_exp().to_owned())
                })?;
                let integrated = self.is_integrated(&indexed.vector);
                if exponent > MAX_ISOTROPIC_RANK {
                    return Err(TensorReductionError::UnsupportedRank {
                        rank: exponent,
                        maximum: MAX_ISOTROPIC_RANK,
                    });
                }
                if integrated {
                    integrated_rank = integrated_rank.checked_add(exponent).ok_or(
                        TensorReductionError::UnsupportedRank {
                            rank: usize::MAX,
                            maximum: MAX_ISOTROPIC_RANK,
                        },
                    )?;
                    if integrated_rank > MAX_ISOTROPIC_RANK {
                        return Err(TensorReductionError::UnsupportedRank {
                            rank: integrated_rank,
                            maximum: MAX_ISOTROPIC_RANK,
                        });
                    }
                }
                indexed_vectors.extend(std::iter::repeat_n(indexed, exponent));
                continue;
            }
            if let Some(indexed) = self.indexed_vector(factor)? {
                if self.is_integrated(&indexed.vector) {
                    integrated_rank += 1;
                    if integrated_rank > MAX_ISOTROPIC_RANK {
                        return Err(TensorReductionError::UnsupportedRank {
                            rank: integrated_rank,
                            maximum: MAX_ISOTROPIC_RANK,
                        });
                    }
                }
                indexed_vectors.push(indexed);
            } else {
                let factor = factor.to_owned();
                opaque_factors.push(factor.clone());
                scalar_factors.push(factor);
            }
        }

        let mut by_slot: BTreeMap<Atom, IndexOccupants> = BTreeMap::new();
        for indexed in indexed_vectors {
            let IndexedVector {
                vector,
                index,
                slot,
            } = indexed;
            let integrated = self.is_integrated(&vector);
            let occupants = by_slot.entry(slot).or_insert_with(|| IndexOccupants {
                index,
                integrated: Vec::new(),
                outside: Vec::new(),
            });
            if integrated {
                occupants.integrated.push(vector.compact);
            } else {
                occupants.outside.push(vector.compact);
            }
        }

        for (slot, occupants) in by_slot {
            let opaque_occurrences =
                opaque_factors
                    .iter()
                    .try_fold(0_usize, |occurrences, factor| {
                        Ok::<usize, TensorReductionError>(
                            occurrences.saturating_add(count_minkowski_slot(
                                factor.as_view(),
                                &slot,
                                1,
                            )?),
                        )
                    })?;
            let total_occurrences = occupants
                .integrated
                .len()
                .saturating_add(occupants.outside.len())
                .saturating_add(opaque_occurrences);
            if opaque_occurrences > 0 && total_occurrences > 2 {
                return Err(TensorReductionError::AmbiguousMinkowskiIndex {
                    index: occupants.index,
                    occurrences: total_occurrences,
                });
            }
            match (
                occupants.integrated.as_slice(),
                occupants.outside.as_slice(),
            ) {
                ([], [vector]) => scalar_factors.push(vector_with_representation(vector, &slot)),
                ([], [left, right]) => scalar_factors.push(dot(left, right)),
                ([left, right], []) => scalar_factors.push(dot(left, right)),
                ([vector], []) => {
                    integrated.push(vector.clone());
                    outside.push(Outside::Index { slot });
                }
                ([internal], [external]) => {
                    integrated.push(internal.clone());
                    outside.push(Outside::Vector(external.clone()));
                }
                (internal, external) => {
                    return Err(TensorReductionError::AmbiguousIndex {
                        index: occupants.index,
                        integrated: internal.len(),
                        outside: external.len(),
                    });
                }
            }
        }

        let monomial = TensorMonomial {
            scalar: Atom::product(scalar_factors),
            integrated,
            outside,
        };
        ensure_uniform_minkowski_representation(&monomial)?;
        Ok(monomial)
    }

    fn is_integrated(&self, vector: &CompactVector) -> bool {
        !self.is_external(&vector.compact)
            && (self.integrated_heads.contains(vector.head.get_name())
                || self.integrated_vectors.contains(&vector.compact))
    }

    fn is_external(&self, compact: &Atom) -> bool {
        self.external_vectors.contains(compact)
    }

    /// Parse a vector without an index, such as an operand of `dot`. One with an index is `None`.
    ///
    /// This builds no function: normalization may rewrite the same vector once it has an index.
    fn compact_vector(
        &self,
        vector: AtomView<'_>,
    ) -> Result<Option<CompactVector>, TensorReductionError> {
        let AtomView::Fun(function) = vector else {
            return Ok(None);
        };
        let representation = self.vector_representation(function, 1)?;
        Ok(representation.map(|_| CompactVector {
            head: function.get_symbol(),
            compact: vector.to_owned(),
        }))
    }

    fn indexed_vector(
        &self,
        factor: AtomView<'_>,
    ) -> Result<Option<IndexedVector>, TensorReductionError> {
        let AtomView::Fun(function) = factor else {
            return Ok(None);
        };
        let Some(representation) = self.vector_representation(function, 2)? else {
            return Ok(None);
        };
        let compact_representation = FunctionBuilder::new(representation.get_symbol())
            .add_arg(representation.get(0))
            .finish();
        let compact = function
            .iter()
            .take(function.get_nargs() - 1)
            .fold(
                FunctionBuilder::new(function.get_symbol()),
                |builder, argument| builder.add_arg(argument),
            )
            .add_arg(compact_representation)
            .finish();
        Ok(Some(IndexedVector {
            vector: CompactVector {
                head: function.get_symbol(),
                compact,
            },
            index: representation.get(1).to_owned(),
            slot: representation.as_view().to_owned(),
        }))
    }

    /// The trailing `mink` of `function`, if it has `argument_count` arguments and no other
    /// argument is a representation. One argument is the dimension in `K(1,mink(D))`, and the
    /// second is the index in `K(1,mink(D,index))`. Another dimension than this reducer's is an
    /// error.
    fn vector_representation<'a>(
        &self,
        function: FunView<'a>,
        argument_count: usize,
    ) -> Result<Option<FunView<'a>>, TensorReductionError> {
        let arguments = function.iter().collect::<Vec<_>>();
        let Some((AtomView::Fun(representation), labels)) = arguments.split_last() else {
            return Ok(None);
        };
        if representation.get_symbol() != Minkowski::selfless_symbol()
            || representation.get_nargs() != argument_count
            || labels.iter().any(contains_representation)
        {
            return Ok(None);
        }
        let dimension = representation.get(0);
        if dimension != self.dimension.as_view() {
            return Err(TensorReductionError::DimensionMismatch {
                expected: self.dimension.clone(),
                found: dimension.to_owned(),
            });
        }
        Ok(Some(*representation))
    }

    fn reduce_monomial(
        &self,
        monomial: TensorMonomial,
    ) -> Result<Vec<ProjectedTerm>, TensorReductionError> {
        let rank = monomial.integrated.len();
        if rank == 0 {
            return Ok(vec![ProjectedTerm {
                coefficient: Atom::one(),
                tensor: monomial.scalar,
                integrated_orbit: None,
                projector_orbit: None,
            }]);
        }
        let pair_count = rank / 2;
        let all_integrated_equal = monomial
            .integrated
            .windows(2)
            .all(|pair| pair[0] == pair[1]);
        let projector_vectors = monomial
            .outside
            .iter()
            .map(|outside| match outside {
                Outside::Vector(vector) => Some(vector.clone()),
                Outside::Index { .. } => None,
            })
            .collect::<Option<Vec<_>>>();

        if all_integrated_equal {
            return self.reduce_isotropic_internal(monomial, projector_vectors);
        }
        if let Some(projector_vectors) = &projector_vectors
            && projector_vectors.windows(2).all(|pair| pair[0] == pair[1])
        {
            return self.reduce_isotropic_projector(monomial, projector_vectors);
        }
        if let Some(projector_vectors) = projector_vectors {
            return self.reduce_orbit_projector(monomial, projector_vectors);
        }

        // Residual free indices are not repeated-vector color classes, so the
        // orbit projector cannot compact them.  Keep this explicitly bounded
        // labeled path only for tensor-valued output.
        let pairing_count = perfect_matching_count(rank);
        if pairing_count > self.pairing_limit {
            return Err(TensorReductionError::PairingLimit {
                rank,
                pairings: pairing_count,
                limit: self.pairing_limit,
            });
        }
        let pairing_products = pairing_count.saturating_mul(pairing_count);
        if pairing_products > self.pairing_product_limit {
            return Err(TensorReductionError::PairingProductLimit {
                rank,
                products: pairing_products,
                limit: self.pairing_product_limit,
            });
        }

        let pairings = perfect_matchings(rank);
        let internal_classes = classified_pairings(&monomial.integrated, &pairings)?;
        let outside_classes = classified_outside(&monomial.outside, &pairings)?;
        let output_classes = internal_classes.orbits.len() * outside_classes.atoms.len();
        if output_classes > self.output_term_limit {
            return Err(TensorReductionError::OutputLimit {
                terms: output_classes,
                limit: self.output_term_limit,
            });
        }

        let table = OrthogonalWeingarten::new(pair_count, self.cardinality.clone())?;
        let mut coefficient_by_key = BTreeMap::new();
        let mut coset_index = BTreeMap::new();
        for (index, (coset, coefficient)) in table.coefficients().enumerate() {
            coset_index.insert(coset_key_from_parts(coset.parts()), index);
            coefficient_by_key.insert(index, coefficient.clone());
        }
        let coefficient_count = coefficient_by_key.len();
        let mut counts =
            vec![
                0_u128;
                internal_classes.orbits.len() * outside_classes.atoms.len() * coefficient_count
            ];
        for (left_index, left) in pairings.iter().enumerate() {
            let internal = internal_classes.class_of_pairing[left_index];
            for (right_index, right) in pairings.iter().enumerate() {
                let outside = outside_classes.class_of_pairing[right_index];
                let key = matching_coset_key(left, right);
                let coefficient = coset_index[&key];
                let offset = (internal * outside_classes.atoms.len() + outside) * coefficient_count
                    + coefficient;
                counts[offset] += 1;
            }
        }

        let mut terms = Vec::new();
        for (integrated_index, integrated_orbit) in internal_classes.orbits.into_iter().enumerate()
        {
            for outside_index in 0..outside_classes.atoms.len() {
                let mut coefficient = Atom::Zero;
                for coefficient_index in 0..coefficient_count {
                    let offset = (integrated_index * outside_classes.atoms.len() + outside_index)
                        * coefficient_count
                        + coefficient_index;
                    let count = counts[offset];
                    if count != 0 {
                        coefficient += atom_from_count(count)?
                            * coefficient_by_key[&coefficient_index].clone();
                    }
                }
                if coefficient.is_zero() {
                    continue;
                }
                terms.push(ProjectedTerm {
                    coefficient,
                    tensor: monomial.scalar.clone()
                        * integrated_orbit.invariant()
                        * outside_classes.atoms[outside_index].clone(),
                    integrated_orbit: Some(integrated_orbit.clone()),
                    projector_orbit: outside_classes.orbits[outside_index].clone(),
                });
            }
        }
        Ok(terms)
    }

    fn reduce_orbit_projector(
        &self,
        monomial: TensorMonomial,
        projector_vectors: Vec<Atom>,
    ) -> Result<Vec<ProjectedTerm>, TensorReductionError> {
        OrthogonalWeingarten::validate_inverse_dimension(
            monomial.integrated.len() / 2,
            &self.cardinality,
        )?;
        let (integrated_vectors, integrated_multiplicities, integrated_colors) =
            classified_colors(&monomial.integrated);
        let (projector_vectors, projector_multiplicities, projector_colors) =
            classified_colors(&projector_vectors);
        let projector = OrbitProjector::new(
            &integrated_colors,
            &projector_colors,
            self.cardinality.clone(),
            self.output_term_limit,
        )?;

        projector
            .terms()
            .iter()
            .map(|term| {
                let integrated_orbit = ContractionOrbit {
                    vectors: integrated_vectors.clone().into_boxed_slice(),
                    multiplicities: integrated_multiplicities.clone().into_boxed_slice(),
                    alpha: term.internal_alpha().to_vec().into_boxed_slice(),
                    labeled_pairings: term.internal_labeled_pairings(),
                };
                let projector_orbit = ContractionOrbit {
                    vectors: projector_vectors.clone().into_boxed_slice(),
                    multiplicities: projector_multiplicities.clone().into_boxed_slice(),
                    alpha: term.projector_alpha().to_vec().into_boxed_slice(),
                    labeled_pairings: term.projector_labeled_pairings(),
                };
                Ok(ProjectedTerm {
                    coefficient: term.coefficient().clone(),
                    tensor: monomial.scalar.clone()
                        * integrated_orbit.invariant()
                        * projector_orbit.invariant(),
                    integrated_orbit: Some(integrated_orbit),
                    projector_orbit: Some(projector_orbit),
                })
            })
            .collect()
    }

    fn reduce_isotropic_internal(
        &self,
        monomial: TensorMonomial,
        projector_vectors: Option<Vec<Atom>>,
    ) -> Result<Vec<ProjectedTerm>, TensorReductionError> {
        let pair_count = monomial.integrated.len() / 2;
        OrthogonalWeingarten::validate_isotropic_dimension(pair_count, &self.cardinality)?;
        let coefficient = OrthogonalWeingarten::isotropic_pairing_coefficient(
            pair_count,
            self.cardinality.clone(),
        );
        let integrated_orbit = repeated_orbit(monomial.integrated[0].clone(), pair_count)?;
        let internal = integrated_orbit.invariant();

        if let Some(projector_vectors) = projector_vectors {
            let orbits = contraction_orbits(&projector_vectors, self.output_term_limit)?;
            return orbits
                .into_iter()
                .map(|projector_orbit| {
                    Ok(ProjectedTerm {
                        coefficient: coefficient.clone()
                            * atom_from_count(projector_orbit.labeled_pairings)?,
                        tensor: monomial.scalar.clone()
                            * internal.clone()
                            * projector_orbit.invariant(),
                        integrated_orbit: Some(integrated_orbit.clone()),
                        projector_orbit: Some(projector_orbit),
                    })
                })
                .collect();
        }

        let outside = outside_pairing_atoms(
            &monomial.outside,
            self.pairing_limit,
            self.output_term_limit,
        )?;
        outside
            .into_iter()
            .map(|(tensor, multiplicity)| {
                Ok(ProjectedTerm {
                    coefficient: coefficient.clone() * atom_from_count(multiplicity)?,
                    tensor: monomial.scalar.clone() * internal.clone() * tensor,
                    integrated_orbit: Some(integrated_orbit.clone()),
                    projector_orbit: None,
                })
            })
            .collect()
    }

    fn reduce_isotropic_projector(
        &self,
        monomial: TensorMonomial,
        projector_vectors: &[Atom],
    ) -> Result<Vec<ProjectedTerm>, TensorReductionError> {
        let pair_count = monomial.integrated.len() / 2;
        OrthogonalWeingarten::validate_isotropic_dimension(pair_count, &self.cardinality)?;
        let coefficient = OrthogonalWeingarten::isotropic_pairing_coefficient(
            pair_count,
            self.cardinality.clone(),
        );
        let projector_orbit = repeated_orbit(projector_vectors[0].clone(), pair_count)?;
        let projector = projector_orbit.invariant();
        contraction_orbits(&monomial.integrated, self.output_term_limit)?
            .into_iter()
            .map(|integrated_orbit| {
                Ok(ProjectedTerm {
                    coefficient: coefficient.clone()
                        * atom_from_count(integrated_orbit.labeled_pairings)?,
                    tensor: monomial.scalar.clone()
                        * integrated_orbit.invariant()
                        * projector.clone(),
                    integrated_orbit: Some(integrated_orbit),
                    projector_orbit: Some(projector_orbit.clone()),
                })
            })
            .collect()
    }
}

/// Tensor-reduction methods added to FeynKit diagrams without wrapping them.
///
/// # Examples
///
/// Reduce the numerator already stored on a generated diagram while keeping
/// FeynKit's native graph type.
///
/// ```no_run
/// use feynkit_graph::FeynmanDiagram;
/// use feynkit_tensor::{FeynmanDiagramTensorExt, TensorReducer, TensorReductionError};
/// use symbolica::{atom::Atom, parse};
///
/// fn scalar_numerator(diagram: &FeynmanDiagram) -> Result<Atom, TensorReductionError> {
///     diagram
///         .reduce_tensor_numerator(&TensorReducer::feynkit(parse!("4")))
///         .and_then(|reduction| reduction.into_expression())
///         .map(idenso::tensor::SymbolicTensor::into_expression)
/// }
///
/// fn scalar_graphs(
///     diagram: &FeynmanDiagram,
/// ) -> Result<Vec<FeynmanDiagram>, TensorReductionError> {
///     diagram.reduce_tensor_graphs(&TensorReducer::feynkit(parse!("4")))
/// }
/// ```
pub trait FeynmanDiagramTensorExt {
    /// Reduce the numerator and projector, selecting exactly the graph's internal edge momenta.
    /// Four-dimensional Lorentz slots are promoted to `dimension` before reduction.
    /// External momenta remain projector vectors; the scalar numerator prefactor is separate.
    /// As with `TensorReducer`, reduction requires at least one integrated vector.
    fn tensor_reduce(&self, dimension: Atom) -> Result<TensorReduction, TensorReductionError>;

    /// Reduce a selected region using an explicitly supplied projector and its
    /// paired internal momenta; boundary and external-state momenta stay fixed.
    /// The projector owns the contractions it closes, as scoped by
    /// [`symbols::projector_scope`], before it multiplies the selected numerator.
    /// A supplied expression replaces the selected numerator and projector,
    /// allowing reduction after tensor contractions or a UV expansion.
    fn tensor_reduce_of(
        &self,
        subgraph: &SuBitGraph,
        dimension: Atom,
        projector: &SymbolicTensor<PartialStructure>,
        expression: Option<&SymbolicTensor<PartialStructure>>,
    ) -> Result<TensorReduction, TensorReductionError>;

    /// Reduce the finalized diagram numerator and external-state projector.
    ///
    /// The request-wide numerator prefactor is intentionally kept separate
    /// from the returned tensor reduction.
    fn reduce_tensor_numerator(
        &self,
        reducer: &TensorReducer,
    ) -> Result<TensorReduction, TensorReductionError>;

    /// Split a fully contracted tensor numerator into scalar contributions.
    ///
    /// Every nonzero compact reduction term becomes one cloned diagram whose
    /// numerator contains both the exact tensor-projector coefficient and its
    /// scalar invariant. The external-state projector is consumed and reset to
    /// one, while the scalar numerator prefactor is retained. Topology IDs are
    /// deliberately preserved. When a name exists, derived names are
    /// `name.tensor[0]`, `name.tensor[1]`, and so on; unnamed inputs stay unnamed.
    /// Interaction and particle assignments remain available as provenance; the
    /// original numerator fragments are replaced by the scalar contribution.
    /// A numerator with residual free indices is rejected; use
    /// [`Self::reduce_tensor_numerator`] to retain its metric-tensor output.
    fn reduce_tensor_graphs(
        &self,
        reducer: &TensorReducer,
    ) -> Result<Vec<FeynmanDiagram>, TensorReductionError>;
}

impl FeynmanDiagramTensorExt for FeynmanDiagram {
    fn tensor_reduce(&self, dimension: Atom) -> Result<TensorReduction, TensorReductionError> {
        self.tensor_reduce_of(
            &self.underlying().full_filter(),
            dimension,
            self.projector(),
            None,
        )
    }

    fn tensor_reduce_of(
        &self,
        subgraph: &SuBitGraph,
        dimension: Atom,
        projector: &SymbolicTensor<PartialStructure>,
        expression: Option<&SymbolicTensor<PartialStructure>>,
    ) -> Result<TensorReduction, TensorReductionError> {
        let representation = FunctionBuilder::new(Minkowski::selfless_symbol())
            .add_arg(&dimension)
            .finish();
        let mut reducer = TensorReducer::new(dimension.clone());
        for (pair, edge, data) in self.underlying().iter_edges_of(subgraph) {
            if pair.is_paired() && data.data.external.is_none() && !data.data.is_dummy {
                let vector = FunctionBuilder::new(kinematics_symbols::momentum())
                    .add_arg(edge.0)
                    .add_arg(&representation)
                    .finish();
                reducer = reducer.with_integrated_vector(vector)?;
            }
        }
        let projected = if let Some(expression) = expression {
            expression.clone()
        } else {
            let numerator = if *subgraph == self.underlying().full_filter() {
                self.numerator()?.clone()
            } else {
                self.numerator_of(subgraph, &SuBitGraph::empty(self.underlying().n_hedges()))?
            };
            // The projector is written independently of the numerator fragments.
            numerator.try_mul(&projector.claim_private_indices(symbols::projector_scope())?)?
        };
        let projected = projected.map_representation_dimensions(|representation, current| {
            if representation == LibraryRep::from(Minkowski {}) && current == Atom::num(4).as_view()
            {
                dimension.clone()
            } else {
                current.to_owned()
            }
        })?;
        reducer.reduce(&projected)
    }

    fn reduce_tensor_numerator(
        &self,
        reducer: &TensorReducer,
    ) -> Result<TensorReduction, TensorReductionError> {
        let projector = self
            .projector()
            .claim_private_indices(symbols::projector_scope())?;
        let projected_numerator = self.numerator()?.try_mul(&projector)?;
        reducer.reduce(&projected_numerator)
    }

    fn reduce_tensor_graphs(
        &self,
        reducer: &TensorReducer,
    ) -> Result<Vec<FeynmanDiagram>, TensorReductionError> {
        let reduction = self.reduce_tensor_numerator(reducer)?;
        if !reduction.is_fully_contracted() {
            return Err(TensorReductionError::ResidualFreeIndices);
        }
        reduction
            .terms
            .into_iter()
            .map(|term| term.expression())
            .collect::<Result<Vec<_>, _>>()?
            .into_iter()
            .filter(|numerator| !numerator.is_zero())
            .enumerate()
            .map(|(index, numerator)| {
                let mut graph = self.clone();
                if let Some(name) = self.name() {
                    graph = graph.with_name(format!("{name}.tensor[{index}]"));
                }
                graph
                    .with_projector(SymbolicTensor::from_produced_parts(
                        Atom::one(),
                        PartialStructure::from_logical_slots([]),
                    )?)
                    .with_numerator(numerator)
                    .map_err(TensorReductionError::Diagram)
            })
            .collect()
    }
}

/// Failures while parsing or materializing a tensor reduction.
#[derive(Debug, Error)]
pub enum TensorReductionError {
    /// External basis entries must be compact Lorentz vectors.
    #[error("invalid compact external vector: {0}")]
    InvalidExternalVector(Atom),
    /// A nondegenerate external span is required for covariant projection.
    #[error(
        "cannot invert the external Gram matrix; choose an independent nondegenerate basis: {0}"
    )]
    ExternalGram(String),
    /// A reduction requires at least one loop/integrated-momentum selector.
    #[error("no integrated vectors selected; add a head or exact-vector selector")]
    NoIntegratedVectorsSelected,
    /// Scalar graph splitting cannot retain residual metric indices.
    #[error(
        "tensor reduction has residual free indices; use reduce_tensor_numerator for tensor-valued output"
    )]
    ResidualFreeIndices,
    /// A selected vector used a Lorentz dimension different from the reducer.
    #[error("Minkowski slot has dimension {found}, expected {expected}")]
    DimensionMismatch { expected: Atom, found: Atom },
    /// A selected vector in a slice stands inside another factor, without an index or as a fixed
    /// component, where the average would take it for a constant.
    #[error(
        "the integrated vector {vector} is not averaged in {factor}; write it as a factor with an index"
    )]
    UnaveragedIntegratedVector { vector: Atom, factor: Atom },
    /// Tensor factors carrying Minkowski indices must have a non-negative
    /// integer exponent.
    #[error("tensor factor has unsupported exponent {0}")]
    InvalidVectorPower(Atom),
    /// More than one Einstein contraction was attached to an index.
    #[error("index {index} has {integrated} integrated and {outside} outside vector occurrences")]
    AmbiguousIndex {
        index: Atom,
        integrated: usize,
        outside: usize,
    },
    /// Generic/free-index expansion exceeded its labeled-pairing budget.
    #[error("rank-{rank} reduction needs {pairings} pairings, above limit {limit}")]
    PairingLimit {
        rank: usize,
        pairings: u128,
        limit: u128,
    },
    /// The generic projector would require too many relative matching pairs.
    #[error("rank-{rank} reduction needs {products} pairing products, above limit {limit}")]
    PairingProductLimit {
        rank: usize,
        products: u128,
        limit: u128,
    },
    /// Symmetry reduction still produced too many distinct invariant terms.
    #[error("tensor reduction produces at least {terms} terms, above limit {limit}")]
    OutputLimit { terms: usize, limit: usize },
    /// Checked tensor admission, contraction, or complete coefficient collection failed.
    #[error("tensor reduction algebra failed: {0}")]
    TensorAlgebra(String),
    /// A combinatorial multiplicity did not fit Symbolica's integer boundary.
    #[error("pairing multiplicity {0} does not fit a signed 64-bit coefficient")]
    MultiplicityOverflow(u128),
    /// The native matching representation is intentionally bounded to the
    /// high-rank target validated by this API.
    #[error("tensor rank {rank} exceeds the supported maximum {maximum}")]
    UnsupportedRank { rank: usize, maximum: usize },
    /// The orthogonal-Weingarten coefficient engine failed.
    #[error(transparent)]
    Weingarten(#[from] WeingartenError),
    /// A scalar contribution could not be represented by a valid native graph.
    #[error(transparent)]
    Diagram(#[from] feynkit_graph::DiagramError),
    /// More than one Einstein contraction reused the same Minkowski index.
    #[error("Minkowski index {index} occurs {occurrences} times in one tensor term")]
    AmbiguousMinkowskiIndex { index: Atom, occurrences: usize },
    /// A symmetry-reduced multiplicity exceeded the exact rank-20 counter.
    #[error("pairing multiplicity overflowed the rank-20 exact counter")]
    CounterOverflow,
    /// Internal and projector color lists must describe the same tensor rank.
    #[error("internal colors have rank {internal}, but projector colors have rank {projector}")]
    ProjectorRankMismatch { internal: usize, projector: usize },
}

impl From<idenso::tensor::inference::TensorInferenceError> for TensorReductionError {
    fn from(error: idenso::tensor::inference::TensorInferenceError) -> Self {
        Self::TensorAlgebra(error.to_string())
    }
}

impl From<idenso::tensor::composition::TensorCompositionError> for TensorReductionError {
    fn from(error: idenso::tensor::composition::TensorCompositionError) -> Self {
        Self::TensorAlgebra(error.to_string())
    }
}

impl From<OrbitProjectorError> for TensorReductionError {
    fn from(error: OrbitProjectorError) -> Self {
        match error {
            OrbitProjectorError::ColorLengthMismatch {
                internal,
                projector,
            } => Self::ProjectorRankMismatch {
                internal,
                projector,
            },
            OrbitProjectorError::OddRank(rank) => Self::Weingarten(WeingartenError::OddRank(rank)),
            OrbitProjectorError::UnsupportedRank { rank, maximum } => {
                Self::UnsupportedRank { rank, maximum }
            }
            OrbitProjectorError::OutputLimit { terms, limit } => Self::OutputLimit { terms, limit },
            OrbitProjectorError::MultiplicityOverflow(count) => Self::MultiplicityOverflow(count),
            OrbitProjectorError::CounterOverflow => Self::CounterOverflow,
            OrbitProjectorError::Solve { rank, source } => {
                Self::Weingarten(WeingartenError::Solve { rank, source })
            }
        }
    }
}

#[derive(Clone, Debug)]
struct CompactVector {
    head: Symbol,
    compact: Atom,
}

#[derive(Clone, Debug)]
struct IndexedVector {
    vector: CompactVector,
    index: Atom,
    slot: Atom,
}

struct IndexOccupants {
    index: Atom,
    integrated: Vec<Atom>,
    outside: Vec<Atom>,
}

struct TensorMonomial {
    scalar: Atom,
    integrated: Vec<Atom>,
    outside: Vec<Outside>,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Outside {
    Vector(Atom),
    Index { slot: Atom },
}

struct ClassifiedPairings {
    orbits: Vec<ContractionOrbit>,
    class_of_pairing: Vec<usize>,
}

struct ClassifiedOutside {
    atoms: Vec<Atom>,
    orbits: Vec<Option<ContractionOrbit>>,
    class_of_pairing: Vec<usize>,
}

fn contains_representation(argument: &AtomView<'_>) -> bool {
    matches!(argument, AtomView::Fun(function) if function.get_symbol().has_tag(&SPENSO_TAG.representation))
}

fn is_slice(dimension: AtomView<'_>) -> bool {
    matches!(Dimension::try_from(dimension), Ok(Dimension::Slice(_)))
}

/// The dimension in `mink(D)` or `mink(D,index)`.
fn minkowski_dimension(representation: AtomView<'_>) -> Option<AtomView<'_>> {
    let AtomView::Fun(function) = representation else {
        return None;
    };
    (function.get_symbol() == Minkowski::selfless_symbol())
        .then(|| function.iter().next())
        .flatten()
}

/// The dimension of a vector such as `K(1,mink(D))`, whose last argument is its representation.
fn vector_dimension(vector: AtomView<'_>) -> Option<AtomView<'_>> {
    let AtomView::Fun(function) = vector else {
        return None;
    };
    function.iter().last().and_then(minkowski_dimension)
}

fn ensure_uniform_minkowski_representation(
    monomial: &TensorMonomial,
) -> Result<(), TensorReductionError> {
    let mut expected: Option<AtomView<'_>> = None;
    for dimension in monomial
        .integrated
        .iter()
        .filter_map(|vector| vector_dimension(vector.as_view()))
        .chain(monomial.outside.iter().filter_map(|outside| match outside {
            Outside::Vector(vector) => vector_dimension(vector.as_view()),
            Outside::Index { slot } => minkowski_dimension(slot.as_view()),
        }))
    {
        if let Some(expected) = expected {
            if expected != dimension {
                return Err(TensorReductionError::TensorAlgebra(format!(
                    "projected Minkowski sector mixes incompatible dimension representations `{expected}` and `{dimension}`"
                )));
            }
        } else {
            expected = Some(dimension);
        }
    }
    Ok(())
}

fn count_minkowski_slot(
    expression: AtomView<'_>,
    slot: &Atom,
    multiplicity: usize,
) -> Result<usize, TensorReductionError> {
    if expression == slot.as_view() {
        return Ok(multiplicity);
    }
    if let AtomView::Pow(power) = expression {
        let base_occurrences = count_minkowski_slot(power.get_base(), slot, multiplicity)?;
        if base_occurrences == 0 {
            return Ok(0);
        }
        let exponent = i64::try_from(power.get_exp())
            .map_err(|_| TensorReductionError::InvalidVectorPower(power.get_exp().to_owned()))?;
        let exponent = usize::try_from(exponent)
            .map_err(|_| TensorReductionError::InvalidVectorPower(power.get_exp().to_owned()))?;
        return Ok(base_occurrences.saturating_mul(exponent));
    }
    expression
        .children()
        .try_fold(0_usize, |occurrences, child| {
            Ok(occurrences.saturating_add(count_minkowski_slot(child, slot, multiplicity)?))
        })
}

#[cfg(test)]
fn count_minkowski_index(
    expression: AtomView<'_>,
    dimension: &Atom,
    index: &Atom,
    multiplicity: usize,
) -> Result<usize, TensorReductionError> {
    if let AtomView::Fun(function) = expression
        && function.get_symbol().get_namespace() == "spenso"
        && function.get_symbol().get_stripped_name() == "mink"
    {
        let arguments = function.iter().collect::<Vec<_>>();
        if let [slot_dimension, slot_index] = arguments.as_slice()
            && *slot_index == index.as_view()
            && *slot_dimension == dimension.as_view()
        {
            return Ok(multiplicity);
        }
    }
    if let AtomView::Pow(power) = expression {
        let base_occurrences =
            count_minkowski_index(power.get_base(), dimension, index, multiplicity)?;
        if base_occurrences == 0 {
            return Ok(0);
        }
        let exponent = i64::try_from(power.get_exp())
            .map_err(|_| TensorReductionError::InvalidVectorPower(power.get_exp().to_owned()))?;
        let exponent = usize::try_from(exponent)
            .map_err(|_| TensorReductionError::InvalidVectorPower(power.get_exp().to_owned()))?;
        return Ok(base_occurrences.saturating_mul(exponent));
    }
    expression
        .children()
        .try_fold(0_usize, |occurrences, child| {
            Ok(occurrences.saturating_add(count_minkowski_index(
                child,
                dimension,
                index,
                multiplicity,
            )?))
        })
}

#[cfg(test)]
fn contains_metric_pair(
    expression: AtomView<'_>,
    dimension: &Atom,
    left: &Atom,
    right: &Atom,
) -> bool {
    if let AtomView::Fun(function) = expression
        && function.get_symbol() == ETS.metric
    {
        let arguments = function.iter().collect::<Vec<_>>();
        let left_slot = minkowski_slot(dimension, left);
        let right_slot = minkowski_slot(dimension, right);
        if arguments.as_slice() == [left_slot.as_view(), right_slot.as_view()]
            || arguments.as_slice() == [right_slot.as_view(), left_slot.as_view()]
        {
            return true;
        }
    }
    expression
        .children()
        .any(|child| contains_metric_pair(child, dimension, left, right))
}

#[cfg(test)]
fn indexed_vector(compact: &Atom, index: &Atom) -> Atom {
    let AtomView::Fun(function) = compact.as_view() else {
        return compact.clone();
    };
    let Some(AtomView::Fun(representation)) = function.iter().last() else {
        return compact.clone();
    };
    let slot = FunctionBuilder::new(representation.get_symbol())
        .add_args(representation.iter())
        .add_arg(index)
        .finish();
    vector_with_representation(compact, &slot)
}

/// Replace the trailing representation of a compact vector by `representation`,
/// an indexed slot or a compact representation, whose dimension spelling it keeps.
fn vector_with_representation(compact: &Atom, representation: &Atom) -> Atom {
    let AtomView::Fun(function) = compact.as_view() else {
        return compact.clone();
    };
    let arguments = function.iter().collect::<Vec<_>>();
    let Some((AtomView::Fun(_), labels)) = arguments.split_last() else {
        return compact.clone();
    };
    FunctionBuilder::new(function.get_symbol())
        .add_args(labels.iter().copied())
        .add_arg(representation)
        .finish()
}

fn dot(left: &Atom, right: &Atom) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.dot)
        .add_arg(left)
        .add_arg(right)
        .finish()
}

fn outside_pair(left: &Outside, right: &Outside) -> Atom {
    match (left, right) {
        (Outside::Vector(left), Outside::Vector(right)) => dot(left, right),
        (Outside::Index { slot: left }, Outside::Index { slot: right }) => {
            FunctionBuilder::new(ETS.metric)
                .add_arg(left)
                .add_arg(right)
                .finish()
        }
        // An open port keeps the source slot, including its dimension spelling.
        (Outside::Vector(vector), Outside::Index { slot })
        | (Outside::Index { slot }, Outside::Vector(vector)) => {
            vector_with_representation(vector, slot)
        }
    }
}

#[cfg(test)]
fn minkowski_slot(dimension: &Atom, index: &Atom) -> Atom {
    FunctionBuilder::new(Minkowski::selfless_symbol())
        .add_arg(dimension)
        .add_arg(index)
        .finish()
}

fn repeated_orbit(
    vector: Atom,
    pair_count: usize,
) -> Result<ContractionOrbit, TensorReductionError> {
    Ok(ContractionOrbit {
        vectors: vec![vector].into_boxed_slice(),
        multiplicities: vec![2 * pair_count].into_boxed_slice(),
        alpha: vec![
            u16::try_from(pair_count).map_err(|_| TensorReductionError::OutputLimit {
                terms: pair_count,
                limit: usize::from(u16::MAX),
            })?,
        ]
        .into_boxed_slice(),
        labeled_pairings: perfect_matching_count(2 * pair_count),
    })
}

fn classified_colors(colors: &[Atom]) -> (Vec<Atom>, Vec<usize>, Vec<usize>) {
    let mut counts = BTreeMap::<Atom, usize>::new();
    for color in colors {
        *counts.entry(color.clone()).or_default() += 1;
    }
    let vectors = counts.keys().cloned().collect::<Vec<_>>();
    let multiplicities = counts.values().copied().collect::<Vec<_>>();
    let positions = vectors
        .iter()
        .enumerate()
        .map(|(index, vector)| (vector, index))
        .collect::<BTreeMap<_, _>>();
    let classes = colors.iter().map(|color| positions[color]).collect();
    (vectors, multiplicities, classes)
}

fn contraction_orbits(
    colors: &[Atom],
    limit: usize,
) -> Result<Vec<ContractionOrbit>, TensorReductionError> {
    let (vectors, multiplicities, _) = classified_colors(colors);
    let mut cache = HashMap::new();
    let multiplicities_u16 = multiplicities
        .iter()
        .map(|count| {
            u16::try_from(*count).map_err(|_| TensorReductionError::UnsupportedRank {
                rank: colors.len(),
                maximum: usize::from(u16::MAX),
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let alpha = orbit_alpha(&multiplicities_u16, &mut cache, limit)?;
    Ok(alpha
        .into_iter()
        .map(|(alpha, labeled_pairings)| ContractionOrbit {
            vectors: vectors.clone().into_boxed_slice(),
            multiplicities: multiplicities.clone().into_boxed_slice(),
            alpha: alpha.into_boxed_slice(),
            labeled_pairings,
        })
        .collect())
}

fn orbit_alpha(
    counts: &[u16],
    cache: &mut HashMap<Vec<u16>, BTreeMap<Vec<u16>, u128>>,
    limit: usize,
) -> Result<BTreeMap<Vec<u16>, u128>, TensorReductionError> {
    if let Some(cached) = cache.get(counts) {
        return Ok(cached.clone());
    }
    let alpha_len = counts.len() * (counts.len() + 1) / 2;
    let Some(left) = counts.iter().position(|count| *count != 0) else {
        return Ok(BTreeMap::from([(vec![0; alpha_len], 1)]));
    };

    let mut after_left = counts.to_vec();
    after_left[left] -= 1;
    let mut result = BTreeMap::<Vec<u16>, u128>::new();
    for right in left..counts.len() {
        let choices = after_left[right];
        if choices == 0 {
            continue;
        }
        let mut remaining = after_left.clone();
        remaining[right] -= 1;
        for (mut alpha, multiplicity) in orbit_alpha(&remaining, cache, limit)? {
            alpha[upper_triangle_index(left, right, counts.len())] += 1;
            *result.entry(alpha).or_default() += multiplicity * u128::from(choices);
            if result.len() > limit {
                return Err(TensorReductionError::OutputLimit {
                    terms: result.len(),
                    limit,
                });
            }
        }
    }
    cache.insert(counts.to_vec(), result.clone());
    Ok(result)
}

fn upper_triangle_index(left: usize, right: usize, size: usize) -> usize {
    left * size - left * left.saturating_sub(1) / 2 + right - left
}

fn perfect_matching_count(rank: usize) -> u128 {
    (1..rank).step_by(2).map(|factor| factor as u128).product()
}

fn perfect_matchings(rank: usize) -> Vec<Vec<usize>> {
    fn generate(mask: u32, partners: &mut [usize], output: &mut Vec<Vec<usize>>) {
        if mask == 0 {
            output.push(partners.to_vec());
            return;
        }
        let left = mask.trailing_zeros() as usize;
        let without_left = mask & !(1 << left);
        let mut candidates = without_left;
        while candidates != 0 {
            let right = candidates.trailing_zeros() as usize;
            partners[left] = right;
            partners[right] = left;
            generate(without_left & !(1 << right), partners, output);
            candidates &= !(1 << right);
        }
    }

    let mut output = Vec::with_capacity(perfect_matching_count(rank) as usize);
    generate((1_u32 << rank) - 1, &mut vec![0; rank], &mut output);
    output
}

fn classified_pairings(
    colors: &[Atom],
    pairings: &[Vec<usize>],
) -> Result<ClassifiedPairings, TensorReductionError> {
    let mut counts = BTreeMap::<Atom, usize>::new();
    for color in colors {
        *counts.entry(color.clone()).or_default() += 1;
    }
    let vectors = counts.keys().cloned().collect::<Vec<_>>();
    let multiplicities = counts.values().copied().collect::<Vec<_>>();
    let vector_index = vectors
        .iter()
        .enumerate()
        .map(|(index, vector)| (vector.clone(), index))
        .collect::<BTreeMap<_, _>>();
    let mut class_by_alpha = BTreeMap::<Vec<u16>, usize>::new();
    let mut class_of_pairing = Vec::with_capacity(pairings.len());
    let mut class_counts = Vec::<u128>::new();
    for pairing in pairings {
        let alpha = pairing_alpha(colors, &vector_index, pairing);
        let next = class_by_alpha.len();
        let class = *class_by_alpha.entry(alpha).or_insert(next);
        if class == class_counts.len() {
            class_counts.push(0);
        }
        class_counts[class] += 1;
        class_of_pairing.push(class);
    }
    let mut orbits = class_by_alpha
        .into_iter()
        .map(|(alpha, class)| {
            (
                class,
                ContractionOrbit {
                    vectors: vectors.clone().into_boxed_slice(),
                    multiplicities: multiplicities.clone().into_boxed_slice(),
                    alpha: alpha.into_boxed_slice(),
                    labeled_pairings: class_counts[class],
                },
            )
        })
        .collect::<Vec<_>>();
    orbits.sort_unstable_by_key(|(class, _)| *class);
    Ok(ClassifiedPairings {
        orbits: orbits.into_iter().map(|(_, orbit)| orbit).collect(),
        class_of_pairing,
    })
}

fn pairing_alpha(
    colors: &[Atom],
    color_index: &BTreeMap<Atom, usize>,
    pairing: &[usize],
) -> Vec<u16> {
    let mut alpha = vec![0; color_index.len() * (color_index.len() + 1) / 2];
    for left in 0..pairing.len() {
        let right = pairing[left];
        if left >= right {
            continue;
        }
        let left = color_index[&colors[left]];
        let right = color_index[&colors[right]];
        let (left, right) = if left <= right {
            (left, right)
        } else {
            (right, left)
        };
        alpha[upper_triangle_index(left, right, color_index.len())] += 1;
    }
    alpha
}

fn classified_outside(
    outside: &[Outside],
    pairings: &[Vec<usize>],
) -> Result<ClassifiedOutside, TensorReductionError> {
    if let Some(vectors) = outside
        .iter()
        .map(|outside| match outside {
            Outside::Vector(vector) => Some(vector.clone()),
            Outside::Index { .. } => None,
        })
        .collect::<Option<Vec<_>>>()
    {
        let classified = classified_pairings(&vectors, pairings)?;
        let atoms = classified
            .orbits
            .iter()
            .map(ContractionOrbit::invariant)
            .collect();
        return Ok(ClassifiedOutside {
            atoms,
            orbits: classified.orbits.into_iter().map(Some).collect(),
            class_of_pairing: classified.class_of_pairing,
        });
    }

    let mut class_by_atom = BTreeMap::<Atom, usize>::new();
    let mut class_of_pairing = Vec::with_capacity(pairings.len());
    for pairing in pairings {
        let atom = outside_pairing_atom(outside, pairing);
        let next = class_by_atom.len();
        class_of_pairing.push(*class_by_atom.entry(atom).or_insert(next));
    }
    let mut atoms = vec![Atom::Zero; class_by_atom.len()];
    for (atom, class) in class_by_atom {
        atoms[class] = atom;
    }
    Ok(ClassifiedOutside {
        orbits: vec![None; atoms.len()],
        atoms,
        class_of_pairing,
    })
}

fn outside_pairing_atoms(
    outside: &[Outside],
    pairing_limit: u128,
    output_limit: usize,
) -> Result<BTreeMap<Atom, u128>, TensorReductionError> {
    let pairings = perfect_matching_count(outside.len());
    if pairings > pairing_limit {
        return Err(TensorReductionError::PairingLimit {
            rank: outside.len(),
            pairings,
            limit: pairing_limit,
        });
    }
    let mut atoms = BTreeMap::<Atom, u128>::new();
    for pairing in perfect_matchings(outside.len()) {
        *atoms
            .entry(outside_pairing_atom(outside, &pairing))
            .or_default() += 1;
        if atoms.len() > output_limit {
            return Err(TensorReductionError::OutputLimit {
                terms: atoms.len(),
                limit: output_limit,
            });
        }
    }
    Ok(atoms)
}

fn outside_pairing_atom(outside: &[Outside], pairing: &[usize]) -> Atom {
    Atom::product(
        (0..pairing.len())
            .filter(|left| *left < pairing[*left])
            .map(|left| outside_pair(&outside[left], &outside[pairing[left]])),
    )
}

fn coset_key_from_parts(parts: &[usize]) -> u64 {
    parts
        .iter()
        .fold(parts.len() as u64, |key, part| (key << 5) | *part as u64)
}

fn matching_coset_key(left: &[usize], right: &[usize]) -> u64 {
    let mut seen = 0_u32;
    let all = (1_u32 << left.len()) - 1;
    let mut part_multiplicities = [0_u8; OrthogonalWeingarten::MAX_RANK / 2 + 1];
    let mut part_count = 0_u64;
    while seen != all {
        let start = (!seen & all).trailing_zeros() as usize;
        let mut current = start;
        let mut size = 0;
        loop {
            seen |= 1 << current;
            let partner = left[current];
            seen |= 1 << partner;
            current = right[partner];
            size += 1;
            if current == start {
                break;
            }
        }
        part_multiplicities[size] += 1;
        part_count += 1;
    }
    let mut key = part_count;
    for size in (1..part_multiplicities.len()).rev() {
        for _ in 0..part_multiplicities[size] {
            key = (key << 5) | size as u64;
        }
    }
    key
}

fn atom_from_count(count: u128) -> Result<Atom, TensorReductionError> {
    let count =
        i64::try_from(count).map_err(|_| TensorReductionError::MultiplicityOverflow(count))?;
    Ok(Atom::num(count))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CosetType;
    use feynkit_graph::{DiagramEdge, DiagramVertex, FeynmanDiagramBuilder, NumeratorInterface};
    use feynkit_model::Model;
    use idenso::dirac::{AGS, BmhvSpaces};
    use idenso::epsilon;
    use idenso::representations::Bispinor;
    use idenso::shorthands::UndoShorthands;
    use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
    use spenso::structure::dimension::Dimension;
    use spenso::structure::representation::RepName;
    use spenso::{tensor_symbol, vector_symbol};
    use std::sync::{Arc, Mutex};
    use symbolica::{function, symbol};

    fn vectors() -> (Symbol, Symbol, Symbol, Symbol) {
        (
            vector_symbol!("feynkit_tensor_test::k"),
            vector_symbol!("feynkit_tensor_test::q"),
            vector_symbol!("feynkit_tensor_test::p"),
            vector_symbol!("feynkit_tensor_test::r"),
        )
    }

    /// The barred and hatted subspaces of the Lorentz dimension.
    fn lorentz_spaces() -> BmhvSpaces {
        let hat_dimension = symbol!("feynkit_tensor_test::dim_hat");
        BmhvSpaces::new(symbols::dimension(), hat_dimension).unwrap()
    }

    fn compact(head: Symbol, label: i64, dimension: &Atom) -> Atom {
        FunctionBuilder::new(head)
            .add_arg(label)
            .add_arg(
                FunctionBuilder::new(symbol!("spenso::mink"))
                    .add_arg(dimension)
                    .finish(),
            )
            .finish()
    }

    fn indexed(head: Symbol, label: i64, dimension: &Atom, index: &Atom) -> Atom {
        FunctionBuilder::new(head)
            .add_arg(label)
            .add_arg(
                FunctionBuilder::new(symbol!("spenso::mink"))
                    .add_arg(dimension)
                    .add_arg(index)
                    .finish(),
            )
            .finish()
    }

    fn metric(dimension: &Atom, left: &Atom, right: &Atom) -> Atom {
        FunctionBuilder::new(ETS.metric)
            .add_arg(minkowski_slot(dimension, left))
            .add_arg(minkowski_slot(dimension, right))
            .finish()
    }

    #[test]
    fn source_admission_preserves_domain_errors_without_accepting_invalid_tensors() {
        let (k, q, p, _) = vectors();
        let dimension = Atom::num(4);
        let mu = Atom::var(symbol!("feynkit_tensor_test::admission_mu"));
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        let vector = indexed(k, 1, &dimension, &mu);
        let source = reducer.admit(vector.clone()).unwrap();
        assert_eq!(source.rank(), 1);
        assert_eq!(source.expression(), &vector);
        let odd = reducer.reduce(&source).unwrap().into_expression().unwrap();
        assert!(odd.is_zero());
        assert_eq!(odd.structure(), source.structure());

        let malformed = vector * indexed(p, 1, &dimension, &mu) * indexed(q, 1, &dimension, &mu);
        assert!(SymbolicTensor::infer(malformed.clone()).is_err());
        assert!(matches!(
            reducer.admit(malformed),
            Err(TensorReductionError::AmbiguousIndex {
                index,
                integrated: 1,
                outside: 2,
            }) if index == mu
        ));
        let invalid_rank_one = FunctionBuilder::new(
            SPENSO_TAG.rank_one_tensor_symbol("feynkit_tensor_test::invalid_admission_vector"),
        )
        .add_arg(1)
        .finish();
        assert!(
            matches!(
                reducer.admit(invalid_rank_one),
                Err(TensorReductionError::TensorAlgebra(message))
                    if message.contains("requires exactly one final structural port")
            ),
            "a successful monomial parse must never override failed native admission"
        );
    }

    #[test]
    fn composite_dimensions_keep_native_slots_and_scalar_projector_coefficients() {
        let (k, q, _, _) = vectors();
        let epsilon = Atom::var(symbol!("feynkit_tensor_test::composite_epsilon"));
        let dimension = Atom::num(4) - Atom::num(2) * &epsilon;
        let native = Dimension::try_from(dimension.as_view()).unwrap();
        assert!(matches!(native, Dimension::Expr(_)));
        let mu = Atom::num(0);
        let nu = Atom::num(1);
        let vector = compact(k, 1, &dimension);
        let expected = metric(&dimension, &mu, &nu) * dot(&vector, &vector) / &dimension;
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        for second in [
            indexed(k, 1, &dimension, &nu),
            indexed(k, 1, &dimension, &nu) + indexed(q, 1, &dimension, &nu),
        ] {
            let source =
                NumeratorInterface::admit(indexed(k, 1, &dimension, &mu) * second, None).unwrap();
            assert!(
                source
                    .structure()
                    .logical_slots()
                    .iter()
                    .all(|slot| slot.dim() == native)
            );
            let result = reducer.reduce(&source).unwrap().into_expression().unwrap();
            assert_eq!(
                result.structure().logical_slots(),
                source.structure().logical_slots()
            );
            assert_eq!(result.rank(), 2);
            assert!((result.expression() - &expected).together().is_zero());
            let zero = source.with_checked_expression(Atom::Zero).unwrap();
            let reduced_zero = reducer.reduce(&zero).unwrap().into_expression().unwrap();
            assert!(reduced_zero.is_zero());
            assert_eq!(reduced_zero.structure(), source.structure());
            assert!(matches!(
                TensorReducer::new(Atom::num(6) - Atom::num(2) * &epsilon)
                    .with_integrated_head(k)
                    .reduce(&source),
                Err(TensorReductionError::DimensionMismatch { .. })
            ));
        }
        let opaque = tensor_symbol!("feynkit_tensor_test::composite_opaque");
        let opaque = FunctionBuilder::new(opaque)
            .add_arg(minkowski_slot(&dimension, &mu))
            .finish();
        assert_eq!(
            count_minkowski_index(opaque.as_view(), &dimension, &mu, 1).unwrap(),
            1
        );
    }

    #[test]
    fn slice_dimensions_keep_slots_and_average_over_their_length() {
        let (k, q, p, r) = vectors();
        let root_symbol = symbol!("feynkit_tensor_test::slice_root");
        let root = Dimension::from(root_symbol);
        let extra_length = Atom::var(root_symbol) - Atom::num(4);
        let mu = Atom::num(0);
        let nu = Atom::num(1);
        for (slice, length) in [
            (root.slice(0, 4).unwrap(), Atom::num(4)),
            (
                root.slice(4, Dimension::try_from(extra_length.as_view()).unwrap())
                    .unwrap(),
                extra_length.clone(),
            ),
        ] {
            assert!(matches!(slice, Dimension::Slice(_)));
            let dimension = slice.to_symbolic();
            let reducer = TensorReducer::new(dimension.clone())
                .with_integrated_head(k)
                .with_integrated_head(q);
            let reduce = |numerator: Atom| {
                let source = NumeratorInterface::admit(numerator, None).unwrap();
                let result = reducer.reduce(&source).unwrap().into_expression().unwrap();
                assert_eq!(
                    result.structure().logical_slots(),
                    source.structure().logical_slots()
                );
                assert!(
                    result
                        .structure()
                        .logical_slots()
                        .iter()
                        .all(|slot| slot.dim() == slice)
                );
                result.expression().clone()
            };
            let [kc, qc, pc, rc] = [k, q, p, r].map(|head| compact(head, 1, &dimension));
            let metric = metric(&dimension, &mu, &nu);

            // Isotropic path: one repeated integrated vector.
            let isotropic = reduce(indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu));
            let expected = &metric * dot(&kc, &kc) / &length;
            assert!((isotropic - expected).together().is_zero());

            // General free-index path through the Weingarten table.
            let general = reduce(indexed(k, 1, &dimension, &mu) * indexed(q, 1, &dimension, &nu));
            let expected = &metric * dot(&kc, &qc) / &length;
            assert!((general - expected).together().is_zero());

            // Contracted orbit-projector path.
            let orbit = reduce(
                indexed(k, 1, &dimension, &mu)
                    * indexed(q, 1, &dimension, &nu)
                    * indexed(p, 1, &dimension, &mu)
                    * indexed(r, 1, &dimension, &nu),
            );
            let expected = dot(&kc, &qc) * dot(&pc, &rc) / &length;
            assert!((orbit - expected).together().is_zero());
        }

        // A zero-length slice has no coordinates to average over.
        let empty = root.slice(0, 0).unwrap();
        assert!(matches!(empty, Dimension::Slice(_)));
        let dimension = empty.to_symbolic();
        let reducer = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let pair = |left: Symbol, right: Symbol| {
            indexed(left, 1, &dimension, &mu) * indexed(right, 1, &dimension, &nu)
        };
        // Isotropic internal, Weingarten, isotropic projector and orbit-projector paths.
        for numerator in [
            pair(k, k),
            pair(k, q),
            pair(k, q) * pair(p, p),
            pair(k, q) * pair(p, r),
        ] {
            let source = NumeratorInterface::admit(numerator, None).unwrap();
            assert!(matches!(
                reducer.reduce(&source),
                Err(TensorReductionError::Weingarten(
                    WeingartenError::NonPositiveDimension { rank: 2, ref dimension }
                )) if dimension.is_zero()
            ));
        }
    }

    #[test]
    fn reduction_keeps_declared_spectator_axes_and_zero_interfaces() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::num(4);
        let mu = Atom::var(symbol!("retained_reduction_mu"));
        let nu = Atom::var(symbol!("retained_reduction_nu"));
        let left = Atom::var(symbol!("retained_reduction_left"));
        let right = Atom::var(symbol!("retained_reduction_right"));
        let spectator = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("retained_reduction_spin"))
            .add_arg(Bispinor {}.new_rep(4).to_symbolic([left]))
            .add_arg(Bispinor {}.new_rep(4).to_symbolic([right]))
            .finish();
        let source = SymbolicTensor::infer(
            &spectator * indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu),
        )
        .unwrap();
        let mut slots = source.structure().logical_slots();
        slots.reverse();
        let source = SymbolicTensor::from_declared_parts(
            source.expression().clone(),
            PartialStructure::from_logical_slots(slots),
        )
        .unwrap();
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        let reduced = reducer.reduce(&source).unwrap();
        assert_eq!(reduced.source.structure(), source.structure());
        for term in reduced.terms() {
            assert_eq!(term.tensor().structure(), source.structure());
            assert_eq!(term.expression().unwrap().structure(), source.structure());
        }
        let result = reduced.expression().unwrap();
        let consumed = reduced.clone().into_expression().unwrap();
        assert_eq!(consumed.expression(), result.expression());
        assert_eq!(consumed.structure(), result.structure());
        assert_eq!(result.structure(), source.structure());
        assert_eq!(result.rank(), 4);
        assert!(result.expression().contains(&spectator));
        let vector = compact(k, 1, &dimension);
        let expected =
            &spectator * dot(&vector, &vector) * metric(&dimension, &mu, &nu) / &dimension;
        assert!((result.expression() - expected).together().is_zero());

        let parameter = Atom::var(symbol!("retained_reduction_parameter"));
        let q = vectors().1;
        let p = vectors().2;
        let indices = (0..6)
            .map(|index| Atom::var(symbol!(format!("retained_reduction_multi_{index}"))))
            .collect::<Vec<_>>();
        let integrated = [k, k, q, q, q, q].map(|head| compact(head, 1, &dimension));
        let projectors = [p; 6].map(|head| compact(head, 1, &dimension));
        let mut multi_expression = &spectator * &parameter;
        for (position, index) in indices.iter().enumerate() {
            let head = if position < 2 { k } else { q };
            multi_expression *= indexed(head, 1, &dimension, index);
            multi_expression *= indexed(p, 1, &dimension, index);
        }
        let multi_source = SymbolicTensor::infer(multi_expression).unwrap();
        let mut slots = multi_source.structure().logical_slots();
        slots.reverse();
        let multi_source = SymbolicTensor::from_declared_parts(
            multi_source.expression().clone(),
            PartialStructure::from_logical_slots(slots),
        )
        .unwrap();
        let multi_reducer = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let multi = multi_reducer.reduce(&multi_source).unwrap();
        assert_eq!(multi.terms().len(), 2);
        for term in multi.terms() {
            assert_eq!(term.tensor().structure(), multi_source.structure());
            assert_eq!(
                term.expression().unwrap().structure(),
                multi_source.structure()
            );
        }
        let borrowed = multi.expression().unwrap();
        let consumed = multi.into_expression().unwrap();
        assert_eq!(borrowed.expression(), consumed.expression());
        assert_eq!(borrowed.structure(), multi_source.structure());
        assert_eq!(consumed.structure(), multi_source.structure());
        let expected = parameter
            * &spectator
            * brute_projected_expression(&integrated, &projectors, &dimension);
        assert!((borrowed.expression() - expected).together().is_zero());

        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let result = reducer.reduce(&zero).unwrap().into_expression().unwrap();
        assert!(result.is_zero());
        assert_eq!(result.structure(), source.structure());
        let odd = SymbolicTensor::infer(&spectator * indexed(k, 1, &dimension, &mu)).unwrap();
        let reduced = reducer.reduce(&odd).unwrap();
        assert!(!reduced.is_fully_contracted());
        let result = reduced.into_expression().unwrap();
        assert!(result.is_zero());
        assert_eq!(result.structure(), odd.structure());
    }

    #[test]
    fn materialization_restores_declared_axes_with_the_sums_scoped_index_history() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::num(4);
        let hidden = AbstractIndex::Normal(71);
        let contracted = Atom::num(71);
        let spectator = FunctionBuilder::new(SPENSO_TAG.tensor_symbol("reduction_history_spin"))
            .add_arg(Bispinor {}.new_rep(4).to_symbolic([Atom::num(9)]))
            .add_arg(Bispinor {}.new_rep(4).to_symbolic([Atom::num(3)]))
            .finish();
        let source =
            SymbolicTensor::infer(&spectator * indexed(k, 1, &dimension, &contracted).pow(2))
                .unwrap()
                .permuted(&[1, 0])
                .unwrap();
        // The squared pair is recorded, so a third, free use of its name is
        // renamed apart instead of written beside it.
        let probe = SymbolicTensor::infer(indexed(k, 1, &dimension, &contracted)).unwrap();
        let product = source.try_mul(&probe).unwrap();
        assert_eq!(product.rank(), source.rank() + 1);
        assert!(SymbolicTensor::infer(product.expression().clone()).is_ok());
        let reduced = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .reduce(&source)
            .unwrap();
        assert_eq!(reduced.terms().len(), 1);
        // The reduced source keeps its pair, which a zero rewrite would retire.
        assert!(
            reduced
                .source
                .explicit_indices()
                .unwrap()
                .any(|index| index == hidden)
        );
        let mut cancelled = reduced.clone();
        let mut opposite = cancelled.terms[0].clone();
        opposite.coefficient = -opposite.coefficient;
        cancelled.terms.push(opposite);
        for reduced in [reduced, cancelled] {
            let mut sum = reduced.source.with_checked_expression(Atom::Zero).unwrap();
            for term in reduced.terms() {
                let weighted = term.expression().unwrap();
                assert_eq!(weighted.structure(), source.structure());
                // Compact dot output erases the contracted dummy index.
                assert!(
                    !weighted
                        .explicit_indices()
                        .unwrap()
                        .any(|index| index == hidden)
                );
                sum = sum.try_add(&weighted).unwrap();
            }
            assert!(!sum.explicit_indices().unwrap().any(|index| index == hidden));
            for result in [
                reduced.expression().unwrap(),
                reduced.into_expression().unwrap(),
            ] {
                assert_eq!(result.expression(), sum.expression());
                assert_eq!(result.presentation_atom(), sum.presentation_atom());
                assert_eq!(
                    result.explicit_indices().unwrap().collect::<Vec<_>>(),
                    sum.explicit_indices().unwrap().collect::<Vec<_>>()
                );
                assert!(result.try_mul(&probe).is_ok());
                assert_eq!(result.structure(), source.structure());
            }
        }
    }

    #[test]
    fn closed_single_vector_rank_32_preserves_general_rank_20_limit() {
        let (k, q, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_isotropic_32"));
        let kc = compact(k, 1, &dimension);
        let qc = compact(q, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        let reducer = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let input = dot(&kc, &pc).pow(32);
        let actual = reducer
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let multiplicity = (1..32)
            .step_by(2)
            .fold(Atom::one(), |a, n| a * Atom::num(n));
        let expected = multiplicity
            * dot(&kc, &kc).pow(16)
            * dot(&pc, &pc).pow(16)
            * OrthogonalWeingarten::isotropic_pairing_coefficient(16, dimension);
        assert!(actual.is_fully_contracted());
        assert!(
            (actual.expression().unwrap().into_expression() - expected)
                .together()
                .is_zero()
        );
        let mixed = dot(&kc, &pc).pow(2) * dot(&qc, &pc).pow(20);
        assert!(matches!(
            reducer.reduce(&SymbolicTensor::infer((mixed.as_view()).to_owned()).unwrap()),
            Err(TensorReductionError::UnsupportedRank {
                rank: 22,
                maximum: 20
            })
        ));
        assert!(matches!(
            reducer.reduce(
                &SymbolicTensor::infer((dot(&kc, &pc).pow(34).as_view()).to_owned()).unwrap()
            ),
            Err(TensorReductionError::UnsupportedRank {
                rank: 34,
                maximum: 32
            })
        ));
    }

    #[test]
    fn weighted_compact_dots_use_the_isotropic_second_moment() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("weighted_dot_D"));
        let k_vector = compact(k, 1, &dimension);
        let p_vector = compact(p, 1, &dimension);
        let inner = dot(&k_vector, &p_vector);
        let coefficient = (Atom::var(symbol!("weighted_dot_coefficient")) + Atom::one()).pow(20);
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        // Rotational invariance gives <k_mu k_nu> = k^2 g_mu_nu / D.
        let expected =
            &coefficient * dot(&k_vector, &k_vector) * dot(&p_vector, &p_vector) / &dimension;
        let mu = Atom::var(symbol!("weighted_dot_mu"));
        let components = indexed(k, 1, &dimension, &mu) * indexed(p, 1, &dimension, &mu);
        for scalar in [inner, components] {
            let input = dot(&(&coefficient * scalar * &k_vector), &p_vector);
            let result = reducer
                .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
                .unwrap()
                .into_expression()
                .unwrap()
                .into_expression();
            assert_eq!(result, expected);
        }
    }

    fn diagram_with_numerator(name: Option<&str>, numerator: Atom) -> FeynmanDiagram {
        diagram_with_payload(name, numerator, Atom::one(), Atom::one())
    }

    fn diagram_with_payload(
        name: Option<&str>,
        numerator: Atom,
        numerator_prefactor: Atom,
        projector: Atom,
    ) -> FeynmanDiagram {
        let model = Model::from_json(include_str!(
            "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
        ))
        .unwrap();
        let rule = model.vertex_rule_id("V_3_SCALAR_000").unwrap();
        let particle = model.particle_id("scalar_0").unwrap();
        // The builder derives the aggregate from this single fragment, which
        // owns the contractions it closes.
        let mut left = DiagramVertex::interaction("left", rule);
        left.numerator = NumeratorInterface::admit(numerator, None).unwrap().into();
        let mut builder = FeynmanDiagramBuilder::new(model, name.map(str::to_owned))
            .numerator_prefactor(NumeratorInterface::admit(numerator_prefactor, None).unwrap())
            .projector(NumeratorInterface::admit(projector, None).unwrap());
        let left = builder.add_vertex(left);
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        for _ in 0..3 {
            builder
                .add_edge(left, right, DiagramEdge::new(particle, false))
                .unwrap();
        }
        let diagram = builder.build().unwrap();
        diagram.validate().unwrap();
        diagram
    }

    fn brute_projected_expression(
        integrated: &[Atom],
        projector: &[Atom],
        dimension: &Atom,
    ) -> Atom {
        let pairings = perfect_matchings(integrated.len());
        let table = OrthogonalWeingarten::for_rank(integrated.len(), dimension.clone()).unwrap();
        let mut result = Atom::Zero;
        for left in &pairings {
            let internal = (0..left.len())
                .filter(|index| *index < left[*index])
                .fold(Atom::one(), |product, index| {
                    product * dot(&integrated[index], &integrated[left[index]])
                });
            for right in &pairings {
                let outside = (0..right.len())
                    .filter(|index| *index < right[*index])
                    .fold(Atom::one(), |product, index| {
                        product * dot(&projector[index], &projector[right[index]])
                    });
                let coset = CosetType::between_matchings(left, right).unwrap();
                result += table.coefficient(&coset).unwrap() * &internal * outside;
            }
        }
        result
    }

    #[test]
    fn reduction_requires_an_integrated_vector_selector() {
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_no_selector"));
        let error = TensorReducer::new(dimension)
            .reduce(&SymbolicTensor::infer((Atom::one().as_view()).to_owned()).unwrap())
            .unwrap_err();
        assert!(matches!(
            error,
            TensorReductionError::NoIntegratedVectorsSelected
        ));
    }

    #[test]
    fn allocation_free_coset_keys_match_the_public_definition() {
        let pairings = perfect_matchings(6);
        for left in &pairings {
            for right in &pairings {
                let coset = CosetType::between_matchings(left, right).unwrap();
                assert_eq!(
                    matching_coset_key(left, right),
                    coset_key_from_parts(coset.parts())
                );
            }
        }
    }

    #[test]
    fn exact_compound_dimension_selectors_preserve_unselected_vectors_and_open_ports() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::num(4)
            - Atom::num(2) * Atom::var(symbol!("feynkit_tensor_test::selector_epsilon"));
        let [mu, nu] = [Atom::num(7), Atom::num(11)];
        let k0 = compact(k, 0, &dimension);
        let k1 = compact(k, 1, &dimension);
        let unselected = indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu);
        let source = NumeratorInterface::admit(
            indexed(k, 0, &dimension, &mu) * indexed(k, 0, &dimension, &nu) + &unselected,
            None,
        )
        .unwrap();
        let source = SymbolicTensor::from_declared_parts(
            source.expression().clone(),
            PartialStructure::from_logical_slots(
                source.structure().logical_slots().into_iter().rev(),
            ),
        )
        .unwrap();
        let reducer = TensorReducer::new(dimension.clone())
            .with_integrated_vector(k0.clone())
            .unwrap();
        let reduced = reducer.reduce(&source).unwrap();
        assert_eq!(reduced.source.structure(), source.structure());
        for term in reduced.terms() {
            assert_eq!(term.tensor().structure(), source.structure());
            assert_eq!(term.expression().unwrap().structure(), source.structure());
        }
        let result = reduced.into_expression().unwrap();
        let expected_k0 = NumeratorInterface::admit(k0, None)
            .unwrap()
            .into_expression();
        let expected_k1 = NumeratorInterface::admit(k1.clone(), None)
            .unwrap()
            .into_expression();
        let expected = NumeratorInterface::admit(
            dot(&expected_k0, &expected_k0) * metric(&dimension, &mu, &nu) / &dimension
                + &unselected,
            None,
        )
        .unwrap();
        assert_eq!(
            result.structure().logical_slots(),
            source.structure().logical_slots()
        );
        assert!(
            (result.expression() - expected.expression())
                .together()
                .is_zero()
        );
        let head = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&source)
            .unwrap()
            .into_expression()
            .unwrap();
        let expected_head = NumeratorInterface::admit(
            (dot(&expected_k0, &expected_k0) + dot(&expected_k1, &expected_k1))
                * metric(&dimension, &mu, &nu)
                / &dimension,
            None,
        )
        .unwrap();
        assert!(
            (head.expression() - expected_head.expression())
                .together()
                .is_zero()
        );
        assert_ne!(
            result.expression(),
            head.expression(),
            "the exact selector must leave k(1) outside"
        );
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let zero_result = reducer.reduce(&zero).unwrap().into_expression().unwrap();
        assert!(zero_result.is_zero());
        assert_eq!(zero_result.structure(), source.structure());

        let vector = NumeratorInterface::admit(indexed(k, 0, &dimension, &mu), None).unwrap();
        let external = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_external_vector(k1)
            .unwrap();
        let actual = external.reduce(&vector).unwrap().into_expression().unwrap();
        let expected = NumeratorInterface::admit(
            dot(&expected_k0, &expected_k1) / dot(&expected_k1, &expected_k1)
                * indexed(k, 1, &dimension, &mu),
            None,
        )
        .unwrap();
        assert_eq!(actual.structure(), vector.structure());
        assert!(
            (actual.expression() - expected.expression())
                .together()
                .is_zero()
        );
    }

    #[test]
    fn native_compound_dimensions_match_admitted_selectors_and_keep_their_spelling() {
        let (k, q, _, _) = vectors();
        let dimension = Atom::num(4)
            - Atom::num(2) * Atom::var(symbol!("feynkit_tensor_test::native_selector_epsilon"));
        let native = Dimension::try_from(dimension.as_view()).unwrap();
        assert!(matches!(native, Dimension::Expr(_)));
        // Inference and source admission both keep the composite dimension native.
        let infer = |expression: Atom| {
            let tensor = SymbolicTensor::infer(expression).unwrap();
            assert!(
                tensor
                    .structure()
                    .logical_slots()
                    .iter()
                    .all(|slot| slot.dim() == native)
            );
            tensor
        };
        let [mu, nu] = [Atom::num(7), Atom::num(11)];
        let k0 = compact(k, 0, &dimension);
        let k1 = compact(k, 1, &dimension);
        assert_eq!(
            NumeratorInterface::admit(k0.clone(), None)
                .unwrap()
                .expression(),
            &k0
        );
        let selected = TensorReducer::new(dimension.clone())
            .with_integrated_vector(k0.clone())
            .unwrap();

        // An odd-rank vacuum tensor vanishes instead of becoming a spectator.
        let odd = infer(indexed(k, 0, &dimension, &mu));
        let result = selected.reduce(&odd).unwrap().into_expression().unwrap();
        assert!(result.is_zero());
        assert_eq!(result.rank(), 1);
        assert_eq!(result.structure(), odd.structure());

        // The selected k(0) is reduced, while k(1) remains a native spectator.
        let spectator = indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu);
        let source =
            infer(indexed(k, 0, &dimension, &mu) * indexed(k, 0, &dimension, &nu) + &spectator);
        let result = selected.reduce(&source).unwrap().into_expression().unwrap();
        let expected = dot(&k0, &k0) * metric(&dimension, &mu, &nu) / &dimension + spectator;
        assert_eq!(
            result.structure().logical_slots(),
            source.structure().logical_slots()
        );
        assert!((result.expression() - expected).together().is_zero());

        // A native basis vector projects a single vector and a retained tensor
        // sum, with native dots and open ports.
        let external = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_external_vector(k1.clone())
            .unwrap();
        let longitudinal = dot(&k0, &k1) / dot(&k1, &k1) * indexed(k, 1, &dimension, &mu);
        let fixed = indexed(q, 0, &dimension, &nu) + indexed(k, 1, &dimension, &nu);
        let q0 = compact(q, 0, &dimension);
        let scalar_spectator = SymbolicTensor::infer(dot(&q0, &q0)).unwrap();
        let admitted = NumeratorInterface::admit(indexed(k, 0, &dimension, &mu), None).unwrap();
        assert!(admitted.same_value(&infer(indexed(k, 0, &dimension, &mu))));
        for (source, expected) in [
            (infer(indexed(k, 0, &dimension, &mu)), longitudinal.clone()),
            (
                infer(indexed(k, 0, &dimension, &mu) * &fixed),
                &longitudinal * &fixed,
            ),
            // A scalar spectator stays factored outside the projected vector or block.
            (
                infer(indexed(k, 0, &dimension, &mu))
                    .try_mul(&scalar_spectator)
                    .unwrap(),
                &longitudinal * scalar_spectator.expression(),
            ),
            (
                infer(indexed(k, 0, &dimension, &mu) * &fixed)
                    .try_mul(&scalar_spectator)
                    .unwrap(),
                &longitudinal * &fixed * scalar_spectator.expression(),
            ),
            (
                admitted.try_mul(&scalar_spectator).unwrap(),
                &longitudinal * scalar_spectator.expression(),
            ),
        ] {
            let result = external.reduce(&source).unwrap().into_expression().unwrap();
            assert_eq!(
                result.structure().logical_slots(),
                source.structure().logical_slots()
            );
            assert!((result.expression() - expected).together().is_zero());
        }
    }

    #[test]
    fn graph_compound_dimension_preserves_selected_edge_and_declared_ports() {
        use linnet::half_edge::involution::EdgeIndex;
        use linnet::half_edge::subgraph::ModifySubSet;
        let momentum = kinematics_symbols::momentum();
        let [mu, nu] = [Atom::num(7), Atom::num(11)];
        let four = Atom::num(4);
        let numerator = indexed(momentum, 0, &four, &mu) * indexed(momentum, 0, &four, &nu)
            + indexed(momentum, 1, &four, &mu) * indexed(momentum, 1, &four, &nu);
        let diagram = diagram_with_numerator(Some("compound-selected-edge"), numerator);
        let source = SymbolicTensor::from_declared_parts(
            diagram.numerator().unwrap().expression().clone(),
            PartialStructure::from_logical_slots(
                diagram
                    .numerator()
                    .unwrap()
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .rev(),
            ),
        )
        .unwrap();
        let mut selected: SuBitGraph = diagram.underlying().empty_subgraph();
        selected.add(diagram.underlying()[&EdgeIndex(0)].1);
        let dimension = Atom::num(4)
            - Atom::num(2) * Atom::var(symbol!("feynkit_tensor_test::graph_selector_epsilon"));
        let reduced = diagram
            .tensor_reduce_of(
                &selected,
                dimension.clone(),
                diagram.projector(),
                Some(&source),
            )
            .unwrap();
        assert_eq!(
            reduced.source.structure().layout(),
            source.structure().layout()
        );
        for term in reduced.terms() {
            assert_eq!(term.tensor().structure(), reduced.source.structure());
            assert_eq!(
                term.expression().unwrap().structure(),
                reduced.source.structure()
            );
        }
        let result = reduced.into_expression().unwrap();
        let k = NumeratorInterface::admit(compact(momentum, 0, &dimension), None)
            .unwrap()
            .into_expression();
        let expected = NumeratorInterface::admit(
            dot(&k, &k) * metric(&dimension, &mu, &nu) / &dimension
                + indexed(momentum, 1, &dimension, &mu) * indexed(momentum, 1, &dimension, &nu),
            None,
        )
        .unwrap();
        let expected_ports = expected
            .structure()
            .logical_slots()
            .into_iter()
            .rev()
            .collect::<Vec<_>>();
        assert_eq!(result.structure().logical_slots(), expected_ports);
        assert!(
            (result.expression() - expected.expression())
                .together()
                .is_zero()
        );
        // A native promotion retains its composite slots. The admitted edge
        // selector still selects k(0); k(1) remains a native spectator.
        let native = diagram
            .numerator()
            .unwrap()
            .with_lorentz_dimension(Dimension::try_from(dimension.as_view()).unwrap())
            .unwrap();
        let native_result = diagram
            .tensor_reduce_of(
                &selected,
                dimension.clone(),
                diagram.projector(),
                Some(&native),
            )
            .unwrap()
            .into_expression()
            .unwrap();
        let native_k = compact(momentum, 0, &dimension);
        let native_expected = dot(&native_k, &native_k) * metric(&dimension, &mu, &nu) / &dimension
            + indexed(momentum, 1, &dimension, &mu) * indexed(momentum, 1, &dimension, &nu);
        assert_eq!(
            native_result.structure().logical_slots(),
            native.structure().logical_slots()
        );
        assert!(
            native_result
                .structure()
                .logical_slots()
                .iter()
                .all(|slot| matches!(slot.dim(), Dimension::Expr(_)))
        );
        assert!(
            (native_result.expression() - native_expected)
                .together()
                .is_zero()
        );
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let zero = diagram
            .tensor_reduce_of(&selected, dimension, diagram.projector(), Some(&zero))
            .unwrap()
            .into_expression()
            .unwrap();
        assert!(zero.is_zero());
        assert_eq!(zero.structure().logical_slots(), expected_ports);
        assert_eq!(source.rank(), 2);
        assert!(
            source
                .structure()
                .logical_slots()
                .iter()
                .all(|slot| slot.dim().to_symbolic() == four)
        );
    }

    #[test]
    fn graph_tensor_reduce_selects_internal_edges_and_promotes_lorentz_slots() {
        let model = Model::from_json(include_str!(
            "../../feynkit-model/tests/fixtures/scalars_2p_3p.json"
        ))
        .unwrap();
        let rule = model.vertex_rule_id("V_3_SCALAR_000").unwrap();
        let particle = model.particle_id("scalar_0").unwrap();
        let mut builder = FeynmanDiagram::builder(model, "internal-selection");
        let left = builder.add_vertex(DiagramVertex::interaction("left", rule));
        let right = builder.add_vertex(DiagramVertex::interaction("right", rule));
        let mut incoming = DiagramEdge::new(particle, false);
        incoming.external = Some(feynkit_graph::ExternalLeg {
            name: "in".into(),
            index: 0,
            state: feynkit_graph::ExternalState::Incoming,
            connection: 0,
        });
        let internal = builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        builder
            .add_edge(left, right, DiagramEdge::new(particle, false))
            .unwrap();
        let outside = builder.add_edge(None, left, incoming).unwrap();
        let mut outgoing = DiagramEdge::new(particle, false);
        outgoing.external = Some(feynkit_graph::ExternalLeg {
            name: "out".into(),
            index: 1,
            state: feynkit_graph::ExternalState::Outgoing,
            connection: 1,
        });
        builder.add_edge(right, None, outgoing).unwrap();
        let momentum = kinematics_symbols::momentum();
        let d = Atom::var(symbol!("graph_reduce_D"));
        let mu = Atom::var(symbol!("graph_reduce_mu"));
        let nu = Atom::var(symbol!("graph_reduce_nu"));
        let four = Atom::num(4);
        let numerator = indexed(momentum, internal.0 as i64, &four, &mu)
            * indexed(momentum, internal.0 as i64, &four, &nu);
        let projector = indexed(momentum, outside.0 as i64, &four, &mu)
            * indexed(momentum, outside.0 as i64, &four, &nu);
        let diagram = builder
            .numerator(NumeratorInterface::admit(numerator, None).unwrap())
            .projector(NumeratorInterface::admit(projector, None).unwrap())
            .numerator_prefactor(SymbolicTensor::infer(Atom::num(7)).unwrap())
            .build()
            .unwrap();
        let result = diagram
            .tensor_reduce(d.clone())
            .unwrap()
            .into_expression()
            .unwrap()
            .into_expression();
        let k = compact(momentum, internal.0 as i64, &d);
        let p = compact(momentum, outside.0 as i64, &d);
        let expected = dot(&k, &k) * dot(&p, &p) / &d;
        assert_eq!(result, expected);
        assert_eq!(diagram.numerator_prefactor().expression(), &Atom::num(7));

        use linnet::half_edge::involution::{EdgeIndex, HedgePair};
        use linnet::half_edge::subgraph::ModifySubSet;
        let pair = diagram.underlying()[&EdgeIndex(internal.0)].1;
        let mut selected: SuBitGraph = diagram.underlying().empty_subgraph();
        selected.add(pair);
        let partial = diagram
            .tensor_reduce_of(
                &selected,
                d.clone(),
                diagram.projector(),
                Some(
                    &diagram
                        .numerator()
                        .unwrap()
                        .try_mul(diagram.projector())
                        .unwrap(),
                ),
            )
            .unwrap()
            .into_expression()
            .unwrap()
            .into_expression();
        assert_eq!(partial, expected);
        let product = diagram
            .numerator()
            .unwrap()
            .try_mul(diagram.projector())
            .unwrap();
        let expanded = product
            .with_checked_expression(Atom::num(3) + Atom::num(2) * product.expression())
            .unwrap();
        let reduced_expansion = diagram
            .tensor_reduce_of(&selected, d.clone(), diagram.projector(), Some(&expanded))
            .unwrap()
            .into_expression()
            .unwrap()
            .into_expression();
        assert_eq!(reduced_expansion, Atom::num(3) + Atom::num(2) * &expected);
        let HedgePair::Paired { source, .. } = pair else {
            panic!("internal propagator")
        };
        let mut boundary: SuBitGraph = diagram.underlying().empty_subgraph();
        boundary.add(source);
        assert!(matches!(
            diagram.tensor_reduce_of(&boundary, d, diagram.projector(), None),
            Err(TensorReductionError::NoIntegratedVectorsSelected)
        ));
    }

    #[test]
    fn fully_contracted_reduction_preserves_optional_scalar_graph_names() {
        let (k, q, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_graph_split"));
        let outside = compact(p, 1, &dimension);
        // Author the contracted input as dots so its source has no hidden indices.
        let numerator = dot(&compact(k, 1, &dimension), &outside).pow(2)
            * dot(&compact(q, 1, &dimension), &outside).pow(2);
        for name in [None, Some(""), Some("vacuum")] {
            let diagram = diagram_with_numerator(name, numerator.clone());
            let reducer = TensorReducer::new(dimension.clone())
                .with_integrated_head(k)
                .with_integrated_head(q);
            let reduction = diagram.reduce_tensor_numerator(&reducer).unwrap();
            let expected_numerators = reduction
                .terms()
                .iter()
                .map(TensorReductionTerm::expression)
                .collect::<Result<Vec<_>, _>>()
                .unwrap();
            let graphs = diagram.reduce_tensor_graphs(&reducer).unwrap();

            assert_eq!(graphs.len(), 2);
            assert_eq!(
                graphs
                    .iter()
                    .map(|graph| graph.numerator().unwrap().clone())
                    .collect::<Vec<_>>(),
                expected_numerators
            );
            for (index, graph) in graphs.iter().enumerate() {
                assert_eq!(graph.id().unwrap(), diagram.id().unwrap());
                assert_eq!(
                    graph.name(),
                    name.map(|name| format!("{name}.tensor[{index}]"))
                        .as_deref()
                );
                graph.validate().unwrap();
                let json = graph.to_json().unwrap();
                let dot = graph.to_dot().unwrap();
                FeynmanDiagram::from_json(graph.model_arc(), &json).unwrap();
                FeynmanDiagram::from_dot(graph.model_arc(), &dot).unwrap();
            }
        }
    }

    #[test]
    fn diagram_reduction_consumes_projector_and_retains_scalar_prefactor() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_projected_graph"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::projected_graph_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::projected_graph_nu"));
        let prefactor = Atom::var(symbol!("feynkit_tensor_test::projected_graph_prefactor"));
        let numerator = indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu);
        let projector = indexed(p, 1, &dimension, &mu) * indexed(p, 1, &dimension, &nu);
        let diagram = diagram_with_payload(
            Some("projected-vacuum"),
            numerator,
            prefactor.clone(),
            projector.clone(),
        );
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        let expected = dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
            * dot(&compact(p, 1, &dimension), &compact(p, 1, &dimension))
            / dimension;

        let reduction = diagram.reduce_tensor_numerator(&reducer).unwrap();
        assert_eq!(reduction.expression().unwrap().into_expression(), expected);
        let graphs = diagram.reduce_tensor_graphs(&reducer).unwrap();
        assert_eq!(graphs.len(), 1);
        let graph = &graphs[0];
        assert_eq!(graph.projector().expression(), &Atom::one());
        assert_eq!(graph.numerator_prefactor().expression(), &prefactor);
        assert_eq!(graph.numerator().unwrap().expression(), &expected);
        assert_eq!(diagram.projector().expression(), &projector);
        graph.validate().unwrap();
        let term = reduction.terms()[0].expression().unwrap();
        assert!(graph.numerator().unwrap().same_value(&term));
        assert_eq!(
            graph
                .numerator()
                .unwrap()
                .explicit_indices()
                .unwrap()
                .collect::<Vec<_>>(),
            term.explicit_indices().unwrap().collect::<Vec<_>>()
        );
        // Compact dot reduction carries no dead collision history and exports cleanly.
        let from_json =
            FeynmanDiagram::from_json(graph.model_arc(), &graph.to_json().unwrap()).unwrap();
        let from_dot =
            FeynmanDiagram::from_dot(graph.model_arc(), &graph.to_dot().unwrap()).unwrap();
        for restored in [from_json, from_dot] {
            assert_eq!(restored.numerator().unwrap().expression(), &expected);
            assert_eq!(restored.numerator_prefactor().expression(), &prefactor);
            assert_eq!(restored.projector().expression(), &Atom::one());
        }

        // A separately authored scalar contribution has a fresh index scope.
        let authored = graph
            .clone()
            .with_numerator(NumeratorInterface::admit(expected.clone(), None).unwrap())
            .unwrap();
        let from_json =
            FeynmanDiagram::from_json(authored.model_arc(), &authored.to_json().unwrap()).unwrap();
        let from_dot =
            FeynmanDiagram::from_dot(authored.model_arc(), &authored.to_dot().unwrap()).unwrap();
        for restored in [from_json, from_dot] {
            assert_eq!(restored.numerator().unwrap().expression(), &expected);
            assert_eq!(restored.numerator_prefactor().expression(), &prefactor);
            assert_eq!(restored.projector().expression(), &Atom::one());
        }
    }

    #[test]
    fn scalar_graph_split_rejects_residual_free_indices() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_graph_free"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::graph_free_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::graph_free_nu"));
        let numerator = indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu);
        let diagram = diagram_with_numerator(Some("tensor-vacuum"), numerator);
        let reducer = TensorReducer::new(dimension).with_integrated_head(k);

        let tensor_result = diagram.reduce_tensor_numerator(&reducer).unwrap();
        assert!(!tensor_result.is_fully_contracted());
        assert!(matches!(
            diagram.reduce_tensor_graphs(&reducer),
            Err(TensorReductionError::ResidualFreeIndices)
        ));
    }

    #[test]
    fn rank_two_contracted_projection_uses_spenso_dots() {
        let (k, _, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::nu"));
        let input = indexed(k, 1, &dimension, &mu)
            * indexed(k, 2, &dimension, &nu)
            * indexed(p, 1, &dimension, &mu)
            * indexed(r, 1, &dimension, &nu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let expected = dot(&compact(k, 1, &dimension), &compact(k, 2, &dimension))
            * dot(&compact(p, 1, &dimension), &compact(r, 1, &dimension))
            / dimension;
        assert_eq!(result.expression().unwrap().into_expression(), expected);
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn squared_dot_expansion_preserves_rank_two_angular_average() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_squared_dot"));
        let loop_vector = compact(k, 1, &dimension);
        let external_vector = compact(p, 1, &dimension);
        let input = dot(&loop_vector, &external_vector)
            .pow(Atom::num(2))
            .undo_dots::<AbstractIndex>()
            .unwrap();
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        // Independent contractions in (k.p)^2 give <k_mu k_nu> = k^2 g_mu_nu / D.
        let expected =
            dot(&loop_vector, &loop_vector) * dot(&external_vector, &external_vector) / dimension;
        assert_eq!(result.expression().unwrap().into_expression(), expected);
    }

    #[test]
    fn compact_spectator_dots_match_explicit_projection_through_rank_eight() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_compact"));
        let kc = compact(k, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        let mut even_expected = Atom::one();
        for rank in 1..=8 {
            let input = dot(&kc, &pc).pow(Atom::num(rank));
            let compact_result = reducer
                .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
                .unwrap();
            let explicit = input.undo_dots::<AbstractIndex>().unwrap();
            let explicit_result = reducer
                .reduce(&SymbolicTensor::infer((explicit.as_view()).to_owned()).unwrap())
                .unwrap();
            assert_eq!(
                compact_result.expression().unwrap().into_expression(),
                explicit_result.expression().unwrap().into_expression()
            );
            let expected = if rank % 2 == 0 {
                even_expected *= Atom::num(rank - 1) * dot(&kc, &kc) * dot(&pc, &pc)
                    / (&dimension + Atom::num(rank - 2));
                even_expected.clone()
            } else {
                Atom::Zero
            };
            assert!(
                (compact_result.expression().unwrap().into_expression() - expected)
                    .together()
                    .is_zero()
            );
            assert_eq!(compact_result.max_rank(), rank as usize);
        }
    }

    #[test]
    fn compact_dots_mix_with_free_indices_and_preserve_scalar_weights() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_compact_free"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::mu_compact_free"));
        let kc = compact(k, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        let weight = (Atom::one() + dot(&kc, &kc)).pow(Atom::num(-2));
        let input = &weight * dot(&kc, &pc) * indexed(k, 1, &dimension, &mu);
        let expected = weight * dot(&kc, &kc) * indexed(p, 1, &dimension, &mu) / dimension;
        let result = reducer
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(
            (result.expression().unwrap().into_expression() - expected)
                .together()
                .is_zero()
        );
        assert!(!result.is_fully_contracted());
    }

    #[test]
    fn compact_dot_external_projection_is_idempotent() {
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_compact_external"));
        let kc = compact(k, 1, &dimension);
        let qc = compact(q, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        let rc = compact(r, 1, &dimension);
        let reducer = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .with_external_vector(pc.clone())
            .unwrap();
        let input = dot(&kc, &rc) * dot(&qc, &rc);
        let parallel = dot(&kc, &pc) * dot(&qc, &pc) * dot(&rc, &pc).pow(Atom::num(2))
            / dot(&pc, &pc).pow(Atom::num(2));
        let transverse = (dot(&kc, &qc) - dot(&kc, &pc) * dot(&qc, &pc) / dot(&pc, &pc))
            * (dot(&rc, &rc) - dot(&rc, &pc).pow(Atom::num(2)) / dot(&pc, &pc))
            / (dimension - Atom::one());
        let result = reducer
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap()
            .expression()
            .unwrap()
            .into_expression();
        assert!((&result - parallel - transverse).together().is_zero());
        let repeated = reducer
            .reduce(&SymbolicTensor::infer((result.as_view()).to_owned()).unwrap())
            .unwrap()
            .expression()
            .unwrap()
            .into_expression();
        assert!((result - repeated).together().is_zero());
        // Rational longitudinal weights are invariants of the transverse average.
        let invariant = dot(&kc, &pc).pow(Atom::num(-1)) * dot(&kc, &qc);
        assert_eq!(
            reducer
                .reduce(&SymbolicTensor::infer((invariant.as_view()).to_owned()).unwrap())
                .unwrap()
                .expression()
                .unwrap()
                .into_expression(),
            invariant
        );
    }

    #[test]
    fn compact_spectator_dots_enforce_power_rank_and_dimension_limits() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_compact_limits"));
        let kc = compact(k, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        let reducer = TensorReducer::new(dimension).with_integrated_head(k);
        for exponent in [Atom::num(-1), Atom::num(1) / Atom::num(2)] {
            let input = dot(&kc, &pc).pow(exponent);
            assert!(matches!(
                reducer.reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap()),
                Err(TensorReductionError::InvalidVectorPower(_))
            ));
        }
        let input = dot(&kc, &pc).pow(Atom::num(OrthogonalWeingarten::MAX_RANK + 1));
        assert!(matches!(
            reducer.reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap()),
            Err(TensorReductionError::UnsupportedRank { .. })
        ));
        let wrong_dimension = dot(&kc, &compact(p, 1, &Atom::num(3)));
        assert!(matches!(
            reducer.parse_monomial(wrong_dimension.as_view()),
            Err(TensorReductionError::DimensionMismatch { .. })
        ));
    }

    /// A momentum in a barred or hatted slot needs an explicit embedding first.
    #[test]
    fn momenta_with_split_indices_are_refused() {
        let (symbol, _, _, _) = vectors();
        let spaces = lorentz_spaces();
        let dimension = Atom::var(spaces.full());
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(symbol);
        for space in [spaces.bar_rep(), spaces.hat_rep()] {
            let split = |index: i64| space.to_symbolic([Atom::num(index)]);
            let vector = |index| symbol.call((1, split(index)));
            let k = compact(symbol, 1, &space.dim.to_symbolic());
            for input in [vector(1) * vector(2), dot(&k, &k)] {
                let source = reducer.admit(input).unwrap();
                assert!(matches!(
                    reducer.reduce(&source),
                    Err(TensorReductionError::DimensionMismatch { .. })
                ));
            }
            let embedded = |full: i64, index| {
                let full = Atom::num(full);
                let slot = minkowski_slot(&dimension, &full);
                indexed(symbol, 1, &dimension, &full) * function!(ETS.proj, slot, split(index))
            };
            let source = reducer.admit(embedded(3, 1) * embedded(4, 2)).unwrap();
            let reduced = reducer.reduce(&source).unwrap().expression().unwrap();
            let reduced = reduced.contract(ContractSettings::default()).unwrap();
            // k^mu k^nu -> k^2 g^(mu nu) / d, with both indices in the subspace.
            let k = compact(symbol, 1, &dimension);
            let expected = dot(&k, &k) * function!(ETS.metric, split(1), split(2)) / &dimension;
            let difference = (reduced.expression() - &expected).together();
            assert!(difference.is_zero(), "{difference}");

            // A reducer in the subspace itself divides by the number of its dimensions.
            let subspace = space.dim.to_symbolic();
            let reducer = TensorReducer::new(subspace.clone()).with_integrated_head(symbol);
            let source = reducer.admit(vector(1) * vector(2)).unwrap();
            let reduced = reducer.reduce(&source).unwrap().expression().unwrap();
            let k = compact(symbol, 1, &subspace);
            let size = space.dim.size().to_symbolic();
            let expected = dot(&k, &k) * function!(ETS.metric, split(1), split(2)) / size;
            let difference = (reduced.expression() - &expected).together();
            assert!(difference.is_zero(), "{difference}");
        }
    }

    /// A metric does not depend on the loop momentum. Only one of the reducer's own space takes
    /// part in the average.
    #[test]
    fn metrics_of_another_space_stay_outside_the_average() {
        let (symbol, _, _, _) = vectors();
        let spaces = lorentz_spaces();
        let full = Atom::var(spaces.full());
        let metric = |space: &Atom, i, j| metric(space, &Atom::num(i), &Atom::num(j));
        let square = |space: &Atom| {
            let k = compact(symbol, 1, space);
            dot(&k, &k)
        };
        let assert_reduces = |space: &Atom, input: Atom, expected: &Atom| {
            let reducer = TensorReducer::new(space.clone()).with_integrated_head(symbol);
            let source = reducer.admit(input).unwrap();
            let result = reducer.reduce(&source).unwrap().expression().unwrap();
            let difference = (result.expression() - expected).together();
            assert!(difference.is_zero(), "{difference}");
        };
        let sum = square(&full) + 1;
        let own = metric(&full, 1, 2) * &sum;
        assert_reduces(&full, own.clone(), &own);
        for space in [spaces.bar_dim(), spaces.hat_dim(), Dimension::Concrete(4)] {
            let space = space.to_symbolic();
            let other = metric(&space, 1, 2);
            // The other way round, the reducer works in the smaller space.
            let reverse = metric(&full, 1, 2) * (square(&space) + 1);
            for (space, input) in [
                (&full, &other * &sum),
                (&full, &other * metric(&space, 3, 4) * &sum),
                (&space, reverse),
            ] {
                assert_reduces(space, input.clone(), &input);
            }
            // Beside two open loop momenta: k^mu k^nu -> k^2 g^(mu nu) / d.
            let vector = |index: i64| indexed(symbol, 1, &full, &Atom::num(index));
            let input = &other * vector(3) * vector(4) * &sum;
            let expected = &other * metric(&full, 3, 4) * square(&full) * &sum / &full;
            assert_reduces(&full, input, &expected);
            // The same inputs multiplied out, where each term has the metric as its own factor.
            let open = &other * vector(3) * vector(4);
            for (input, expected) in [
                (&other + &other * square(&full), &other * &sum),
                (&open + &open * square(&full), expected),
            ] {
                let source = TensorReducer::new(full.clone()).admit(input.clone());
                assert!(matches!(
                    source.unwrap().expression().as_view(),
                    AtomView::Add(_)
                ));
                assert_reduces(&full, input, &expected);
            }
        }
    }

    /// The barred or hatted part of a vacuum polarization, `Π(μ,a) Π(ν,b) k(a) k(b) + g(μ,ν) (m² - k²)`.
    /// In a sum the contraction absorbs the embeddings before the average, and the reducer refuses
    /// the split momenta. Its terms are therefore reduced one by one.
    #[test]
    fn a_split_vacuum_polarization_is_reduced_term_by_term() {
        let (symbol, _, _, _) = vectors();
        let spaces = lorentz_spaces();
        let full = Atom::var(spaces.full());
        let mass = Atom::var(symbol!("feynkit_tensor_test::m")).pow(2);
        let k = compact(symbol, 1, &full);
        let square = dot(&k, &k);
        let reducer = TensorReducer::new(full.clone()).with_integrated_head(symbol);
        let reduce = |input: Atom| {
            let source = reducer.admit(input).unwrap();
            let reduced = reducer.reduce(&source)?.expression()?;
            let closed = reduced.contract(ContractSettings::default())?;
            Ok::<_, TensorReductionError>(closed.into_expression())
        };
        for space in [spaces.bar_rep(), spaces.hat_rep()] {
            let slot = |index: i64| space.to_symbolic([Atom::num(index)]);
            let embedded = |open: i64, summed: i64| {
                let summed = Atom::num(summed);
                let embedding = function!(ETS.proj, slot(open), minkowski_slot(&full, &summed));
                embedding * indexed(symbol, 1, &full, &summed)
            };
            let metric = function!(ETS.metric, slot(1), slot(2));
            let first = embedded(1, 5) * embedded(2, 6);
            let second = &metric * (&mass - &square);
            let whole = &first + &second;
            assert!(matches!(
                reduce(whole.clone()),
                Err(TensorReductionError::DimensionMismatch { .. })
            ));
            let expanded = whole.expand();
            let AtomView::Add(sum) = expanded.as_view() else {
                panic!("three terms");
            };
            let expected = metric * (&square / &full + &mass - &square);
            for terms in [
                vec![first, second],
                sum.iter().map(|term| term.to_owned()).collect(),
            ] {
                let result = terms.into_iter().map(|term| reduce(term).unwrap());
                let difference = (result.sum::<Atom>() - &expected).expand();
                assert!(difference.is_zero(), "{difference}");
            }
        }
    }

    /// A space without components has no average. In one with few components, equal loop momenta
    /// have.
    #[test]
    fn a_space_without_components_is_refused() {
        let (k, q, p, _) = vectors();
        let subspace = |length: usize| Dimension::Concrete(8).slice(4, length).unwrap();
        let reduce = |space: &Atom, input: Atom| {
            let reducer = TensorReducer::new(space.clone())
                .with_integrated_head(k)
                .with_integrated_head(q);
            let source = reducer.admit(input).unwrap();
            Ok::<_, TensorReductionError>(reducer.reduce(&source)?.expression()?.into_expression())
        };
        let vectors = |space: &Atom, count: i64| {
            Atom::product((1..=count).map(|index| indexed(k, 1, space, &Atom::num(index))))
        };
        for space in [subspace(0).to_symbolic(), Atom::Zero] {
            let [kc, qc, pc] = [k, q, p].map(|head| compact(head, 1, &space));
            for input in [vectors(&space, 2), dot(&kc, &pc) * dot(&qc, &pc)] {
                assert!(matches!(
                    reduce(&space, input),
                    Err(TensorReductionError::Weingarten(
                        WeingartenError::NonPositiveDimension { rank: 2, .. }
                    ))
                ));
            }
        }
        // Four equal momenta: each of the three pairings by 1 / (n (n + 2)).
        for (length, denominator) in [(1, 3), (2, 8)] {
            let space = subspace(length).to_symbolic();
            let kc = compact(k, 1, &space);
            let metric = |i, j| metric(&space, &Atom::num(i), &Atom::num(j));
            let pairings = metric(1, 2) * metric(3, 4)
                + metric(1, 3) * metric(2, 4)
                + metric(1, 4) * metric(2, 3);
            let expected = dot(&kc, &kc).pow(2) * pairings / denominator;
            let result = reduce(&space, vectors(&space, 4)).unwrap();
            assert!((result - expected).together().is_zero());
        }
    }

    /// A loop momentum inside another tensor or a function counts as a constant. One of another space
    /// is refused there if either space is a slice.
    #[test]
    fn split_momenta_inside_other_factors_are_refused() {
        let (symbol, _, external, _) = vectors();
        let spaces = lorentz_spaces();
        let full = Atom::var(spaces.full());
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let plain = symbol!("feynkit_tensor_test::plain_factor");
        let slot = |space: &Atom, index: i64| minkowski_slot(space, &Atom::num(index));
        let vector = |space: &Atom, index: i64| indexed(symbol, 1, space, &Atom::num(index));
        let slash = |momentum: Atom| {
            let [i, j] = [11, 12].map(|i| Bispinor {}.to_symbolic([Atom::num(4), Atom::num(i)]));
            function!(AGS.gamma, i, j, momentum)
        };
        let reduce = |space: &Atom, basis: Option<&Atom>, input: Atom| {
            let mut reducer = TensorReducer::new(space.clone()).with_integrated_head(symbol);
            if let Some(vector) = basis {
                reducer = reducer.with_external_vector(vector.clone()).unwrap();
            }
            let source = reducer.admit(input).unwrap();
            Ok::<_, TensorReductionError>(reducer.reduce(&source)?.expression()?.into_expression())
        };
        let bar = spaces.bar_dim().to_symbolic();
        let axes = [1, 2, 3].map(|index| slot(&bar, index));
        let epsilon = epsilon::epsilon(axes.iter().chain([&compact(symbol, 1, &bar)]));
        let mut refused = vec![(&full, epsilon * vector(&full, 4))];
        let k = compact(symbol, 1, &full);
        let sum = dot(&k, &k) + 1;
        let split = [bar.clone(), spaces.hat_dim().to_symbolic()];
        for space in &split {
            let k = compact(symbol, 1, space);
            let embedding = function!(ETS.proj, slot(&full, 1), &k);
            let pair = vector(&full, 1) * vector(&full, 2);
            refused.extend([
                (&full, embedding * vector(&full, 2)),
                (&full, slash(k.clone())),
                (&full, slash(k.clone()) * vector(&full, 2)),
                (&full, slash(k.clone()) * vector(&full, 2) * &sum),
                (&full, scalar.call((dot(&k, &k),)) * &pair),
                (&full, plain.call((dot(&k, &k),)) * pair),
                // The full momentum, where the reducer works in the subspace.
                (space, slash(compact(symbol, 1, &full)) * vector(space, 1)),
                // And one of `mink(4)`.
                (
                    space,
                    slash(compact(symbol, 1, &Atom::num(4))) * vector(space, 1),
                ),
            ]);
        }
        for (space, input) in refused {
            let outcome = reduce(space, None, input.clone());
            let mismatch = matches!(outcome, Err(TensorReductionError::DimensionMismatch { .. }));
            assert!(mismatch, "{input}: {outcome:?}");
        }
        // Momenta that are not averaged may stand there, and so may, without a subspace, any other.
        let four = compact(symbol, 1, &Atom::num(4));
        let average = dot(&k, &k) * metric(&full, &Atom::num(1), &Atom::num(2)) / &full;
        let mut spectators = vec![scalar.call((dot(&four, &four),))];
        for space in &split {
            spectators.push(slash(compact(external, 1, space)));
            // An external vector stays one under a selected head.
            let p = compact(symbol, 5, &full);
            let embedding = function!(ETS.proj, slot(&full, 1), compact(symbol, 5, space));
            let along = indexed(symbol, 5, &full, &Atom::num(2)) * dot(&k, &p) / dot(&p, &p);
            let result = reduce(&full, Some(&p), &embedding * vector(&full, 2)).unwrap();
            assert!((result - embedding * along).together().is_zero());
        }
        for spectator in spectators {
            let input = &spectator * vector(&full, 1) * vector(&full, 2);
            let result = reduce(&full, None, input).unwrap();
            assert!((result - spectator * &average).together().is_zero());
        }
    }

    /// A reducer in a slice averages its own loop momentum only as a factor with an index or in a
    /// scalar product. Elsewhere the momentum would count as a constant: a slash `γ(k)` times
    /// `k(μ)` would have odd rank and vanish, instead of giving `k² γ(μ) / 4`.
    #[test]
    fn momenta_of_a_slice_inside_other_factors_are_refused() {
        let (k, q, p, r) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let plain = symbol!("feynkit_tensor_test::plain_factor");
        let base = Atom::var(symbol!("feynkit_tensor_test::base"));
        let reducer = TensorReducer::new(space.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let reduce = |input: Atom| {
            let source = reducer.admit(input).unwrap();
            let reduced = reducer.reduce(&source)?.expression()?;
            let closed = reduced.contract(ContractSettings::default())?;
            Ok::<_, TensorReductionError>(closed.into_expression())
        };
        let slot = |index: i64| minkowski_slot(&space, &Atom::num(index));
        let vector = |index: i64| indexed(k, 1, &space, &Atom::num(index));
        let slash = |momentum: Atom| {
            let [i, j] = [11, 12].map(|i| Bispinor {}.to_symbolic([Atom::num(4), Atom::num(i)]));
            function!(AGS.gamma, i, j, momentum)
        };
        let [kc, qc, pc, rc] = [k, q, p, r].map(|head| compact(head, 1, &space));
        let square = dot(&kc, &kc);
        let axes = [1, 2, 3].map(slot);
        let full = minkowski_slot(&Atom::var(symbols::dimension()), &Atom::num(5));
        let pair = vector(1) * vector(2);
        for input in [
            slash(kc.clone()),
            slash(kc.clone()) * vector(1),
            slash(kc.clone()) * vector(1) * (&square + 1),
            epsilon::epsilon(axes.iter().chain([&kc])) * vector(4),
            function!(ETS.proj, full, &kc) * vector(1),
            scalar.call((dot(&kc, &pc),)) * &pair,
            plain.call((dot(&kc, &pc),)) * &pair,
            scalar.call((scalar.call((dot(&kc, &pc),)) + &square,)) * &pair,
            base.pow(dot(&kc, &pc)) * &pair,
            (dot(&kc, &pc) + 1).pow(-1) * &pair,
            (dot(&kc, &pc) + 1).pow(Atom::num((1, 2))) * &pair,
            (dot(&kc, &pc) * dot(&kc, &rc)).pow(Atom::num((1, 2))),
            (dot(&kc, &pc) * dot(&kc, &rc)).pow(Atom::num((1, 2))) * &pair,
            (dot(&kc, &pc) * &square).pow(&base) * &pair,
            dot(&kc, &pc).pow(-1) * &pair,
        ] {
            let outcome = reduce(input.clone());
            assert!(
                matches!(
                    &outcome,
                    Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. })
                        if *vector == kc
                ),
                "{input}: {outcome:?}"
            );
        }
        // With an index the slash is averaged.
        let gamma = |index: i64| slash(slot(index));
        let result = reduce(gamma(3) * vector(3) * vector(1)).unwrap();
        assert!((result - gamma(1) * &square / 4).together().is_zero());
        // Rotations keep products of integrated momenta, and move no other momentum.
        let average = &square * metric(&space, &Atom::num(1), &Atom::num(2)) / 4;
        for spectator in [
            scalar.call((square.clone(),)),
            scalar.call((dot(&kc, &qc),)),
            (&square + 1).pow(-1),
            square.pow(-1),
            square.pow(Atom::num((1, 2))),
            (&square * dot(&kc, &qc)).pow(Atom::num((1, 2))),
            scalar.call((dot(&pc, &pc),)),
            slash(pc),
        ] {
            let result = reduce(&spectator * &pair).unwrap();
            assert!((result - spectator * &average).together().is_zero());
        }
    }

    /// The average keeps the components along declared external vectors, so a scalar product with
    /// one may stand in a function or in any power.
    #[test]
    fn products_with_external_vectors_may_stand_inside_other_factors() {
        let (k, _, p, r) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let mass = Atom::var(symbol!("feynkit_tensor_test::m")).pow(2);
        let [kc, pc, rc] = [k, p, r].map(|head| compact(head, 1, &space));
        let reduce = |basis: &[&Atom], input: Atom| {
            let reducer = TensorReducer::new(space.clone()).with_integrated_head(k);
            let reducer = basis.iter().try_fold(reducer, |reducer, vector| {
                reducer.with_external_vector((*vector).clone())
            })?;
            let reduced = reducer.reduce(&reducer.admit(input)?)?.expression()?;
            Ok::<_, TensorReductionError>(reduced.into_expression())
        };
        let vector = |head, index: i64| indexed(head, 1, &space, &Atom::num(index));
        let pair = vector(k, 1) * vector(k, 2);
        let (square, along, norm) = (dot(&kc, &kc), dot(&kc, &pc), dot(&pc, &pc));
        // One external direction leaves three transverse coordinates.
        let pp = vector(p, 1) * vector(p, 2);
        let transverse = metric(&space, &Atom::num(1), &Atom::num(2)) - &pp / &norm;
        let average =
            (&square - along.pow(2) / &norm) * transverse / 3 + along.pow(2) * pp / norm.pow(2);
        let root = (&along * dot(&kc, &rc)).pow(Atom::num((1, 2)));
        let both = reduce(&[&pc, &rc], pair.clone()).unwrap();
        let one: &[&Atom] = &[&pc];
        for (basis, spectator, average) in [
            (one, scalar.call((along.clone(),)), &average),
            (one, (&along - &mass).pow(-1), &average),
            (one, along.pow(-1), &average),
            (&[&pc, &rc], root.clone(), &both),
        ] {
            assert_eq!(reduce(basis, spectator.clone()).unwrap(), spectator);
            let result = reduce(basis, &spectator * &pair).unwrap();
            let difference = (result - &spectator * average).together();
            assert!(difference.is_zero(), "{spectator}: {difference}");
            // Each vector must be declared.
            for input in [spectator.clone(), &spectator * &pair] {
                let outcome = reduce(&basis[1..], input.clone());
                assert!(
                    matches!(
                        &outcome,
                        Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. })
                            if *vector == kc
                    ),
                    "{input}: {outcome:?}"
                );
            }
        }
    }

    /// The average reads a scalar product of two vectors without an index. Any other would count
    /// as a constant, and `dot(k(i), p(i)) k(j)` would vanish instead of giving `k² p(j) / 4`.
    #[test]
    fn scalar_products_of_other_operands_are_refused() {
        let (k, q, p, _) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let reducer = TensorReducer::new(space.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let reduce = |input: Atom| {
            let reduced = reducer.reduce(&reducer.admit(input)?)?.expression()?;
            Ok::<_, TensorReductionError>(reduced.into_expression())
        };
        let vector = |head, index: i64| indexed(head, 1, &space, &Atom::num(index));
        let [kc, qc, pc] = [k, q, p].map(|head| compact(head, 1, &space));
        let sum = dot(&kc, &kc) + 1;
        for (product, refused) in [
            (dot(&vector(k, 1), &vector(p, 1)), vector(k, 1)),
            (dot(&vector(p, 1), &vector(k, 1)), vector(k, 1)),
            (dot(&vector(k, 1), &vector(q, 1)), vector(k, 1)),
            (dot(&kc, &vector(p, 1)), kc.clone()),
            (dot(&vector(k, 1), &pc), vector(k, 1)),
        ] {
            for input in [&product * vector(k, 2), &product * vector(k, 2) * &sum] {
                let outcome = reduce(input.clone());
                assert!(
                    matches!(
                        &outcome,
                        Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. })
                            if *vector == refused
                    ),
                    "{input}: {outcome:?}"
                );
            }
        }
        // Without the indices the product is averaged, and one of two loop momenta is kept.
        let average = |other: &Atom| dot(&kc, &kc) * other / 4;
        let result = reduce(dot(&kc, &pc) * vector(k, 2)).unwrap();
        assert!((result - average(&vector(p, 2))).together().is_zero());
        assert!(reduce(dot(&kc, &qc) * vector(k, 2)).unwrap().is_zero());
        // Spenso writes the product with a sum as a sum of products.
        let result = reduce(dot(&kc, &(&pc + compact(p, 2, &space))) * vector(k, 2)).unwrap();
        let other = vector(p, 2) + indexed(p, 2, &space, &Atom::num(2));
        assert!((result - average(&other)).expand().is_zero());
        // An operand that is no vector is none of the reducer's either.
        let scalar = Atom::var(symbol!("feynkit_tensor_test::base"));
        assert!(matches!(
            reducer.refuse_split_momenta(dot(&kc, &scalar).as_view()),
            Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. }) if vector == kc
        ));
        // A vector of another space is still a mismatch.
        let other = compact(k, 1, &Atom::num(4));
        for product in [dot(&vector(p, 1), &other), dot(&other, &vector(k, 1))] {
            assert!(matches!(
                reducer.refuse_split_momenta(product.as_view()),
                Err(TensorReductionError::DimensionMismatch { .. })
            ));
        }
    }

    /// A fixed component `k(1,cind(0))` has no slot to average, and neither has any other call to
    /// an integrated head without one trailing slot. As a constant it would leave `k(j)` with odd
    /// rank, and the product would vanish.
    #[test]
    fn calls_to_an_integrated_head_without_one_trailing_slot_are_refused() {
        let (k, q, p, _) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let component = |head, label: i64| function!(head, label, function!(AIND_SYMBOLS.cind, 0));
        let vector = |head, index: i64| indexed(head, 1, &space, &Atom::num(index));
        let slot = |index: i64| minkowski_slot(&space, &Atom::num(index));
        let [kc, pc, other] = [(k, 1), (p, 1), (k, 5)].map(|(k, i)| compact(k, i, &space));
        let by_head = TensorReducer::new(space.clone()).with_integrated_head(k);
        let by_vector = TensorReducer::new(space.clone())
            .with_integrated_vector(kc.clone())
            .unwrap();
        let reduce = |reducer: &TensorReducer, input: Atom| {
            let reduced = reducer.reduce(&reducer.admit(input)?)?.expression()?;
            Ok::<_, TensorReductionError>(reduced.into_expression())
        };
        let fixed = component(k, 1);
        for reducer in [&by_head, &by_vector] {
            for input in [
                fixed.clone(),
                &fixed * vector(k, 1),
                &fixed * dot(&kc, &pc),
                fixed.pow(2),
                &fixed + dot(&kc, &kc),
                (&fixed + 1) * vector(k, 1),
                scalar.call((fixed.clone(),)) * vector(k, 1) * vector(k, 2),
            ] {
                let outcome = reduce(reducer, input.clone());
                assert!(
                    matches!(
                        &outcome,
                        Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. })
                            if *vector == fixed
                    ),
                    "{input}: {outcome:?}"
                );
            }
        }
        let cind = function!(AIND_SYMBOLS.cind, 0);
        for call in [
            function!(k, 1),
            function!(k, 1, function!(AIND_SYMBOLS.cind, 0, 1)),
            function!(k, slot(1), &cind),
            function!(k, &cind, slot(1)) * vector(k, 2) * function!(k, slot(3), slot(4)),
            function!(k, slot(1), slot(2)),
            dot(&fixed, &pc),
            dot(&pc, &function!(k, slot(1), slot(2))),
        ] {
            let outcome = by_head.refuse_split_momenta(call.as_view());
            let refused = matches!(
                outcome,
                Err(TensorReductionError::UnaveragedIntegratedVector { .. })
            );
            assert!(refused, "{call}: {outcome:?}");
        }
        // Another space is still a mismatch.
        let four = Atom::num(4);
        for call in [
            indexed(k, 1, &four, &Atom::num(1)),
            function!(k, slot(1), minkowski_slot(&four, &Atom::num(2))),
        ] {
            assert!(matches!(
                by_head.refuse_split_momenta(call.as_view()),
                Err(TensorReductionError::DimensionMismatch { .. })
            ));
        }
        // Components of other vectors are constants, and so are those of a declared external one.
        let with_external = by_head.clone().with_external_vector(other).unwrap();
        for (reducer, spectator) in [
            (&by_head, component(p, 1)),
            (&by_head, component(q, 1)),
            (&by_vector, component(k, 5)),
            (&with_external, component(k, 5)),
        ] {
            assert_eq!(reduce(reducer, spectator.clone()).unwrap(), spectator);
        }
    }

    /// The labels of a vector in a scalar product are arguments of a function like any other.
    #[test]
    fn labels_of_vectors_in_scalar_products_are_checked() {
        let (k, q, p, r) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let reducer = TensorReducer::new(space.clone())
            .with_integrated_head(k)
            .with_integrated_head(q);
        let [kc, pc, rc] = [k, p, r].map(|head| compact(head, 1, &space));
        let mink = function!(Minkowski::selfless_symbol(), &space);
        let labeled = |head, label: &Atom| function!(head, label, &mink);
        let product = dot(&kc, &pc);
        for vector in [
            labeled(q, &product),
            labeled(q, &(&product + 1)),
            labeled(p, &product),
            labeled(p, &dot(&kc, &rc)),
        ] {
            let nested = dot(&kc, &vector);
            for input in [nested.clone(), scalar.call((nested,))] {
                let outcome = reducer
                    .admit(input.clone())
                    .and_then(|source| reducer.reduce(&source));
                assert!(
                    matches!(
                        &outcome,
                        Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. })
                            if *vector == kc
                    ),
                    "{input}: {outcome:?}"
                );
            }
        }
        // Admission refuses a tensor as a label, and the guard does too.
        let nested = dot(&kc, &labeled(q, &kc));
        assert!(matches!(
            reducer.refuse_split_momenta(nested.as_view()),
            Err(TensorReductionError::UnaveragedIntegratedVector { vector, .. }) if vector == kc
        ));
        // An invariant label stays one.
        let nested = scalar.call((dot(&kc, &labeled(q, &dot(&kc, &kc))),));
        let reduced = reducer
            .reduce(&reducer.admit(nested.clone()).unwrap())
            .unwrap();
        assert_eq!(reduced.expression().unwrap().expression(), &nested);
    }

    /// The projector multiplies the numerator by the external basis, and so by its labels.
    #[test]
    fn labels_of_external_vectors_are_checked() {
        let (k, q, p, r) = vectors();
        let spaces = lorentz_spaces();
        let full = Atom::var(spaces.full());
        let own = spaces.bar_dim().to_symbolic();
        let product =
            |left, right, space: &Atom| dot(&compact(left, 1, space), &compact(right, 1, space));
        let reduce = |space: &Atom, basis: &Atom| {
            let reducer = TensorReducer::new(space.clone())
                .with_integrated_head(k)
                .with_external_vector(basis.clone())?;
            let source = reducer.admit(indexed(k, 1, space, &Atom::num(1)))?;
            let reduced = reducer.reduce(&source)?.expression()?;
            Ok::<_, TensorReductionError>(reduced.into_expression())
        };
        let labeled = |label: &Atom, space: &Atom| {
            function!(q, label, function!(Minkowski::selfless_symbol(), space))
        };
        let along = product(k, p, &own);
        for label in [along.clone(), &along + 1, along.pow(-1)] {
            let basis = labeled(&label, &own);
            let outcome = reduce(&own, &basis);
            assert!(
                matches!(
                    &outcome,
                    Err(TensorReductionError::UnaveragedIntegratedVector { vector, factor })
                        if *vector == compact(k, 1, &own) && *factor == basis
                ),
                "{basis}: {outcome:?}"
            );
        }
        // A loop momentum of another space, for a reducer in the slice and in the full space.
        for (space, other) in [(&own, &full), (&full, &own)] {
            let basis = labeled(&product(k, k, other), space);
            let outcome = reduce(space, &basis);
            assert!(
                matches!(&outcome, Err(TensorReductionError::DimensionMismatch { expected, found })
                    if expected == space && found == other),
                "{basis}: {outcome:?}"
            );
        }
        // Without a slice there is no check. Rotations keep the other labels.
        for (space, label) in [
            (&full, product(k, p, &full)),
            (&own, Atom::num(1)),
            (&own, product(p, r, &own)),
            (&own, product(k, k, &own)),
        ] {
            let basis = labeled(&label, space);
            let kc = compact(k, 1, space);
            let expected =
                dot(&kc, &basis) * indexed_vector(&basis, &Atom::num(1)) / dot(&basis, &basis);
            let result = reduce(space, &basis).unwrap();
            assert!((result - expected).together().is_zero(), "{basis}");
        }
        // The label is invariant once its spectator belongs to the basis.
        let reducer = TensorReducer::new(own.clone()).with_integrated_head(k);
        let basis = labeled(&along, &own);
        assert!(reducer.refuse_split_labels(&basis).is_err());
        let reducer = reducer.with_external_vector(compact(p, 1, &own)).unwrap();
        reducer.refuse_split_labels(&basis).unwrap();
    }

    /// The guard compares arguments and builds no function, whose normalization could return an
    /// integrated vector.
    #[test]
    fn unselected_functions_are_not_rebuilt_with_a_slot() {
        let (k, _, p, _) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let calls = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&calls);
        let rewriting = symbol!("feynkit_tensor_test::rewriting_factor"; Scalar;
            norm = move |value, out| {
                recorded.lock().unwrap().push(value.to_owned());
                if let AtomView::Fun(function) = value
                    && let Some(slot) = function.iter().last()
                    && minkowski_dimension(slot).is_some()
                {
                    **out = function!(k, 1, slot);
                }
            }
        );
        let vector = |index: i64| indexed(k, 1, &space, &Atom::num(index));
        assert_eq!(
            function!(rewriting, minkowski_slot(&space, &Atom::num(1))),
            vector(1)
        );
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let spectator = function!(rewriting, scalar.call((1,)));
        let kc = compact(k, 1, &space);
        let average = dot(&kc, &kc) * metric(&space, &Atom::num(1), &Atom::num(2)) / 4;
        let by_vector = TensorReducer::new(space.clone())
            .with_integrated_vector(kc)
            .unwrap();
        for reducer in [
            TensorReducer::new(space.clone()).with_integrated_head(k),
            by_vector,
        ] {
            let source = reducer.admit(&spectator * vector(1) * vector(2)).unwrap();
            calls.lock().unwrap().clear();
            let result = reducer.reduce(&source).unwrap().expression().unwrap();
            // Products may normalize the factor itself again, but never with a slot.
            assert!(calls.lock().unwrap().iter().all(|call| *call == spectator));
            let difference = (result.expression() - &spectator * &average).together();
            assert!(difference.is_zero(), "{difference}");
            calls.lock().unwrap().clear();
            reducer.refuse_split_momenta(spectator.as_view()).unwrap();
            assert!(calls.lock().unwrap().is_empty());
        }

        // Neither is a selected head, for any last argument.
        let recorded = Arc::clone(&calls);
        let selected = vector_symbol!(
            "feynkit_tensor_test::recorded_vector",
            norm = move |value, _| recorded.lock().unwrap().push(value.to_owned())
        );
        let cind = function!(AIND_SYMBOLS.cind, 0);
        let by_head = TensorReducer::new(space.clone())
            .with_integrated_head(selected)
            .with_external_vector(compact(selected, 5, &space))
            .unwrap();
        let by_vector = TensorReducer::new(space.clone())
            .with_integrated_vector(compact(selected, 1, &space))
            .unwrap();
        for (reducer, call, expected) in [
            (&by_head, function!(selected, 1, &cind), true),
            (&by_head, function!(selected, 1), true),
            (&by_head, compact(selected, 1, &space), true),
            (&by_head, function!(selected, 5, &cind), false),
            (&by_head, function!(p, 1, &cind), false),
            (&by_vector, function!(selected, 1, &cind), true),
            (&by_vector, compact(selected, 1, &space), true),
            (&by_vector, function!(selected, 1), false),
            (&by_vector, function!(selected, 5, &cind), false),
        ] {
            calls.lock().unwrap().clear();
            let is_integrated = reducer.is_integrated_in_slice(call.as_view()).unwrap();
            assert_eq!(is_integrated, expected, "{call}");
            assert!(calls.lock().unwrap().is_empty(), "{call}");
        }
        let other = compact(selected, 1, &Atom::num(4));
        for reducer in [&by_head, &by_vector] {
            calls.lock().unwrap().clear();
            assert!(matches!(
                reducer.is_integrated_in_slice(other.as_view()),
                Err(TensorReductionError::DimensionMismatch { .. })
            ));
            assert!(calls.lock().unwrap().is_empty());
        }
    }

    /// A vector without an index is read as it is, although its head rewrites the one with an index.
    #[test]
    fn compact_vectors_are_not_rebuilt_with_an_index() {
        let (_, q, p, _) = vectors();
        let space = Dimension::from(symbols::dimension()).slice(0, 4).unwrap();
        let space = space.to_symbolic();
        let calls = Arc::new(Mutex::new(Vec::new()));
        let recorded = Arc::clone(&calls);
        let k = vector_symbol!(
            "feynkit_tensor_test::relabeled_vector",
            norm = move |value, out| {
                recorded.lock().unwrap().push(value.to_owned());
                if let AtomView::Fun(function) = value
                    && let [label, AtomView::Fun(slot)] =
                        function.iter().collect::<Vec<_>>().as_slice()
                    && *label == Atom::one().as_view()
                    && slot.get_nargs() == 2
                {
                    **out = -function!(function.get_symbol(), 2, slot.as_view());
                }
            }
        );
        let one = Atom::num(1);
        assert_eq!(indexed(k, 1, &space, &one), -indexed(k, 2, &space, &one));
        let [kc, pc] = [k, p].map(|head| compact(head, 1, &space));
        assert_ne!(kc, -compact(k, 2, &space));
        let invariant = dot(&kc, &kc);
        let scalar = symbol!("feynkit_tensor_test::form_factor"; Scalar);
        let form_factor = scalar.call((&invariant,));
        let basis = function!(
            q,
            &invariant,
            function!(Minkowski::selfless_symbol(), &space)
        );
        let vacuum = TensorReducer::new(space.clone())
            .with_integrated_head(k)
            .with_integrated_head(p);
        let external = vacuum.clone().with_external_vector(basis.clone()).unwrap();

        calls.lock().unwrap().clear();
        external.refuse_split_labels(&basis).unwrap();
        external
            .refuse_split_momenta(form_factor.as_view())
            .unwrap();
        for vector in [&kc, &basis] {
            let parsed = external.compact_vector(vector.as_view()).unwrap().unwrap();
            assert_eq!(parsed.compact, *vector);
        }
        assert!(calls.lock().unwrap().is_empty());

        let reduce = |reducer: &TensorReducer, input: &Atom| {
            let source = reducer.admit(input.clone()).unwrap();
            let reduced = reducer.reduce(&source).unwrap().expression().unwrap();
            reduced.into_expression()
        };
        for reducer in [&vacuum, &external] {
            assert_eq!(reduce(reducer, &form_factor), form_factor);
        }
        let result = reduce(&external, &(&form_factor * indexed(p, 1, &space, &one)));
        let expected =
            &form_factor * dot(&pc, &basis) * indexed_vector(&basis, &one) / dot(&basis, &basis);
        assert!((result - expected).together().is_zero());
    }

    /// An exact selector names a vector in the space of the reducer. One of another space would
    /// select nothing, and the momentum would come back without an average.
    #[test]
    fn exact_selectors_of_another_space_are_refused() {
        let (symbol, _, _, _) = vectors();
        let spaces = lorentz_spaces();
        let full = Atom::var(spaces.full());
        let [bar, hat] = [spaces.bar_dim(), spaces.hat_dim()].map(|space| space.to_symbolic());
        let four = Atom::num(4);
        let select = |space: &Atom, other: &Atom| {
            TensorReducer::new(space.clone()).with_integrated_vector(compact(symbol, 1, other))
        };
        for (space, other) in [
            (&full, &bar),
            (&full, &hat),
            (&full, &four),
            (&bar, &full),
            (&hat, &full),
            (&bar, &hat),
        ] {
            let outcome = select(space, other).map(|_| ());
            assert!(
                matches!(&outcome, Err(TensorReductionError::DimensionMismatch { expected, found })
                    if expected == space && found == other),
                "{outcome:?}"
            );
        }
        // One of its own space selects its label alone, in a hatted slash too.
        assert!(select(&bar, &bar).is_ok() && select(&hat, &hat).is_ok());
        let reducer = select(&full, &full).unwrap();
        let slash = |label: i64| {
            let [i, j] = [11, 12].map(|i| Bispinor {}.to_symbolic([Atom::num(4), Atom::num(i)]));
            function!(AGS.gamma, i, j, compact(symbol, label, &hat))
        };
        let reduce = |label: i64| reducer.reduce(&reducer.admit(slash(label)).unwrap());
        assert!(matches!(
            reduce(1),
            Err(TensorReductionError::DimensionMismatch { .. })
        ));
        let other = reduce(2).unwrap().expression().unwrap();
        assert_eq!(other.expression(), &slash(2));
    }

    #[test]
    fn rank_six_two_vector_symmetry_has_two_internal_orbits() {
        let (k, q, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D6"));
        let indices = (0..6)
            .map(|index| Atom::var(symbol!(format!("feynkit_tensor_test::mu{index}"))))
            .collect::<Vec<_>>();
        let mut input = Atom::one();
        for (position, index) in indices.iter().enumerate() {
            let head = if position < 2 { k } else { q };
            input *= indexed(head, 1, &dimension, index);
            input *= indexed(p, 1, &dimension, index);
        }
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert_eq!(result.terms().len(), 2);
        let multiplicities = result
            .terms()
            .iter()
            .map(|term| term.integrated_orbit().unwrap().labeled_pairings())
            .collect::<BTreeSet<_>>();
        assert_eq!(multiplicities, BTreeSet::from([3, 12]));
    }

    #[test]
    fn rank_four_mixed_projection_matches_the_inverse_gram_matrix() {
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D4"));
        let indices = (0..4)
            .map(|index| Atom::var(symbol!(format!("feynkit_tensor_test::nu{index}"))))
            .collect::<Vec<_>>();
        let internal = [k, k, q, q];
        let external = [p, p, r, r];
        let mut input = Atom::one();
        for position in 0..4 {
            input *= indexed(internal[position], 1, &dimension, &indices[position]);
            input *= indexed(external[position], 1, &dimension, &indices[position]);
        }
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();

        let k = compact(k, 1, &dimension);
        let q = compact(q, 1, &dimension);
        let p = compact(p, 1, &dimension);
        let r = compact(r, 1, &dimension);
        let denominator = dimension.clone()
            * (dimension.clone() - Atom::one())
            * (dimension.clone() + Atom::num(2));
        let diagonal = (dimension.clone() + Atom::one()) / denominator.clone();
        let crossed = -Atom::one() / denominator;
        let aa_bb = dot(&k, &k) * dot(&q, &q);
        let ab_ab = dot(&k, &q).pow(Atom::num(2));
        let pp_rr = dot(&p, &p) * dot(&r, &r);
        let pr_pr = dot(&p, &r).pow(Atom::num(2));
        let expected = diagonal.clone() * &aa_bb * &pp_rr
            + Atom::num(2) * crossed.clone() * &aa_bb * &pr_pr
            + Atom::num(2) * crossed.clone() * &ab_ab * &pp_rr
            + Atom::num(2) * (diagonal + crossed) * ab_ab * pr_pr;
        let difference = (result.expression().unwrap().into_expression() - &expected).together();
        assert!(
            difference.is_zero(),
            "result: {}\nexpected: {expected}\ndifference: {difference}",
            result.expression().unwrap().into_expression()
        );
    }

    #[test]
    fn rank_twenty_repeated_projection_stays_one_term() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D20"));
        let mut input = Atom::one();
        for position in 0..20 {
            let index = Atom::var(symbol!(format!("feynkit_tensor_test::rho{position}")));
            input *= indexed(k, 1, &dimension, &index);
            input *= indexed(p, 1, &dimension, &index);
        }
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert_eq!(result.max_rank(), 20);
        assert_eq!(result.terms().len(), 1);
        assert_eq!(
            result.terms()[0]
                .projector_orbit()
                .unwrap()
                .labeled_pairings(),
            654_729_075
        );
        let k = compact(k, 1, &dimension);
        let p = compact(p, 1, &dimension);
        let denominator = (0..10).fold(Atom::one(), |product, offset| {
            product * (dimension.clone() + Atom::num(2 * offset))
        });
        let expected = Atom::num(654_729_075_i64)
            * dot(&k, &k).pow(Atom::num(10))
            * dot(&p, &p).pow(Atom::num(10))
            / denominator;
        assert!(
            (result.expression().unwrap().into_expression() - expected)
                .together()
                .is_zero()
        );
    }

    #[test]
    fn rank_twenty_partial_internal_and_projector_symmetries_are_practical() {
        let started = std::time::Instant::now();
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D20_partial"));
        let mut input = Atom::one();
        for position in 0..20 {
            let index = Atom::var(symbol!(format!(
                "feynkit_tensor_test::partial_rho{position}"
            )));
            let integrated = if position < 2 { k } else { q };
            let projector = if position < 18 { p } else { r };
            input *= indexed(integrated, 1, &dimension, &index);
            input *= indexed(projector, 1, &dimension, &index);
        }
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let elapsed = started.elapsed();

        // The default labeled budget is only 20,000, whereas rank 20 has
        // 654,729,075 pairings.  Reaching this compact four-term result proves
        // that both partial symmetries used the orbit projector.
        assert_eq!(result.max_rank(), 20);
        assert_eq!(result.terms().len(), 4);
        assert!(result.is_fully_contracted());
        let internal_sizes = result
            .terms()
            .iter()
            .map(|term| term.integrated_orbit().unwrap().labeled_pairings())
            .collect::<BTreeSet<_>>();
        let projector_sizes = result
            .terms()
            .iter()
            .map(|term| term.projector_orbit().unwrap().labeled_pairings())
            .collect::<BTreeSet<_>>();
        assert_eq!(internal_sizes, BTreeSet::from([34_459_425, 620_269_650]));
        assert_eq!(projector_sizes, internal_sizes);

        // Setting every scalar invariant to one sums every entry of
        // S_A^T W S_B.  Every W row has the closed isotropic row sum.
        let coefficient_sum = result
            .terms()
            .iter()
            .fold(Atom::Zero, |sum, term| sum + term.coefficient().clone());
        let expected_sum = Atom::num(654_729_075_i64)
            * OrthogonalWeingarten::isotropic_pairing_coefficient(10, dimension);
        assert!((coefficient_sum - expected_sum).together().is_zero());
        eprintln!("public rank-20 [2,18] x [2,18] reduction: {elapsed:?}");
    }

    #[test]
    fn isotropic_fast_paths_match_labeled_projectors_at_low_rank() {
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_fast_oracle"));
        let s = vector_symbol!("feynkit_tensor_test::s_fast_oracle");
        let indices = (0..6)
            .map(|position| {
                Atom::var(symbol!(format!(
                    "feynkit_tensor_test::fast_oracle_mu{position}"
                )))
            })
            .collect::<Vec<_>>();

        let internal_compact = vec![compact(k, 1, &dimension); 6];
        let projector_compact = [p, p, r, r, s, s].map(|head| compact(head, 1, &dimension));
        let mut isotropic_internal_input = Atom::one();
        for position in 0..6 {
            isotropic_internal_input *= indexed(k, 1, &dimension, &indices[position]);
            isotropic_internal_input *= indexed(
                [p, p, r, r, s, s][position],
                1,
                &dimension,
                &indices[position],
            );
        }
        let isotropic_internal = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(
                &SymbolicTensor::infer((isotropic_internal_input.as_view()).to_owned()).unwrap(),
            )
            .unwrap()
            .expression()
            .unwrap()
            .into_expression();
        let brute_internal =
            brute_projected_expression(&internal_compact, &projector_compact, &dimension);
        assert!((isotropic_internal - brute_internal).together().is_zero());

        let internal_heads = [k, k, q, q, q, q];
        let integrated_compact = internal_heads.map(|head| compact(head, 1, &dimension));
        let projector_compact = vec![compact(p, 1, &dimension); 6];
        let mut isotropic_projector_input = Atom::one();
        for position in 0..6 {
            isotropic_projector_input *=
                indexed(internal_heads[position], 1, &dimension, &indices[position]);
            isotropic_projector_input *= indexed(p, 1, &dimension, &indices[position]);
        }
        let isotropic_projector = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(
                &SymbolicTensor::infer((isotropic_projector_input.as_view()).to_owned()).unwrap(),
            )
            .unwrap()
            .expression()
            .unwrap()
            .into_expression();
        let brute_projector =
            brute_projected_expression(&integrated_compact, &projector_compact, &dimension);
        assert!((isotropic_projector - brute_projector).together().is_zero());
    }

    #[test]
    fn rank_twelve_multiloop_projection_uses_orbits() {
        let (k, q, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D12"));
        let third = vector_symbol!("feynkit_tensor_test::l");
        let mut input = Atom::one();
        for position in 0..12 {
            let index = Atom::var(symbol!(format!("feynkit_tensor_test::tau{position}")));
            let internal = match position / 4 {
                0 => k,
                1 => q,
                _ => third,
            };
            input *= indexed(internal, 1, &dimension, &index);
            input *= indexed(p, 1, &dimension, &index);
        }
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .with_integrated_head(q)
            .with_integrated_head(third)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(result.terms().len() < 100);
        assert_eq!(
            result
                .terms()
                .iter()
                .map(|term| term.integrated_orbit().unwrap().labeled_pairings())
                .sum::<u128>(),
            10_395
        );
    }

    #[test]
    fn rank_twelve_partial_symmetries_use_orbit_projector() {
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D12_generic"));
        let mut input = Atom::one();
        for position in 0..12 {
            let index = Atom::var(symbol!(format!(
                "feynkit_tensor_test::generic_mu{position}"
            )));
            let internal = if position < 6 { k } else { q };
            let external = if position % 2 == 0 { p } else { r };
            input *= indexed(internal, 1, &dimension, &index);
            input *= indexed(external, 1, &dimension, &index);
        }
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let materialized = result.expression().unwrap().into_expression();
        eprintln!(
            "generic rank-12 output: {} compact terms, {} canonical characters",
            result.terms().len(),
            materialized.to_canonical_string().len()
        );
        assert_eq!(result.max_rank(), 12);
        assert_eq!(result.terms().len(), 16);
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn already_contracted_integrated_vectors_become_a_dot() {
        let (k, q, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::Dc"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::muc"));
        let input = indexed(k, 1, &dimension, &mu) * indexed(q, 2, &dimension, &mu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_integrated_head(q)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert_eq!(
            result.expression().unwrap().into_expression(),
            dot(&compact(k, 1, &dimension), &compact(q, 2, &dimension))
        );
    }

    #[test]
    fn external_only_contractions_use_spenso_dots() {
        let (k, _, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_external_dot"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::external_dot_mu"));
        let input = indexed(p, 1, &dimension, &mu) * indexed(r, 2, &dimension, &mu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();

        assert_eq!(
            result.expression().unwrap().into_expression(),
            dot(&compact(p, 1, &dimension), &compact(r, 2, &dimension))
        );
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn external_only_free_indices_prevent_scalar_graph_splitting() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_external_free"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::external_free_mu"));
        let input = indexed(p, 1, &dimension, &mu);
        let diagram = diagram_with_numerator(Some("external-free"), input.clone());
        let reducer = TensorReducer::new(dimension).with_integrated_head(k);

        let result = reducer
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(!result.is_fully_contracted());
        assert!(matches!(
            diagram.reduce_tensor_graphs(&reducer),
            Err(TensorReductionError::ResidualFreeIndices)
        ));
    }

    #[test]
    fn external_only_triple_index_is_ambiguous() {
        let (k, _, p, r) = vectors();
        let third = vector_symbol!("feynkit_tensor_test::s_external_triple");
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_external_triple"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::external_triple_mu"));
        let input = indexed(p, 1, &dimension, &mu)
            * indexed(r, 1, &dimension, &mu)
            * indexed(third, 1, &dimension, &mu);
        assert!(SymbolicTensor::infer(input.clone()).is_err());
        assert!(matches!(
            TensorReducer::new(dimension)
                .with_integrated_head(k)
                .parse_monomial(input.as_view())
                .map(|_| ()),
            Err(TensorReductionError::AmbiguousIndex {
                integrated: 0,
                outside: 3,
                ..
            })
        ));
    }

    #[test]
    fn opaque_free_minkowski_slots_prevent_scalar_graph_splitting() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_opaque_free"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::opaque_free_mu"));
        let opaque = FunctionBuilder::new(spenso::broadcast_symbol!("feynkit_tensor_test::opaque"))
            .add_arg(indexed(p, 1, &dimension, &mu))
            .finish();
        let diagram = diagram_with_numerator(Some("opaque-free"), opaque.clone());
        let reducer = TensorReducer::new(dimension).with_integrated_head(k);

        let result = reducer
            .reduce(&SymbolicTensor::infer((opaque.as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(!result.is_fully_contracted());
        assert!(matches!(
            diagram.reduce_tensor_graphs(&reducer),
            Err(TensorReductionError::ResidualFreeIndices)
        ));
    }

    #[test]
    fn ambiguous_opaque_consumers_cannot_share_a_recognized_vector_index() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_opaque_consumer"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::opaque_consumer_mu"));
        let opaque = FunctionBuilder::new(spenso::broadcast_symbol!(
            "feynkit_tensor_test::opaque_consumer"
        ))
        .add_arg(indexed(p, 1, &dimension, &mu))
        .finish();
        let input = indexed(k, 1, &dimension, &mu) * indexed(k, 2, &dimension, &mu) * opaque;
        assert!(SymbolicTensor::infer(input.clone()).is_err());
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .parse_monomial(input.as_view())
            .map(|_| ());
        assert!(
            matches!(
                result,
                Err(TensorReductionError::AmbiguousMinkowskiIndex { occurrences: 3, .. })
            ),
            "unexpected ambiguous opaque-consumer result: {result:?}"
        );
    }

    #[test]
    fn opaque_external_tensor_legs_are_preserved_by_the_projector() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_opaque_projector"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::opaque_projector_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::opaque_projector_nu"));
        let tensor = spenso::tensor_symbol!("feynkit_tensor_test::opaque_projector_tensor");
        let tensor_mu = FunctionBuilder::new(tensor)
            .add_arg(minkowski_slot(&dimension, &mu))
            .finish();
        let loop_squared = dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension));
        let input = indexed(k, 1, &dimension, &mu)
            * indexed(k, 1, &dimension, &nu)
            * &tensor_mu
            * indexed(p, 1, &dimension, &nu);
        let expected = loop_squared
            * dot(
                &FunctionBuilder::new(tensor)
                    .add_arg(
                        FunctionBuilder::new(symbol!("spenso::mink"))
                            .add_arg(&dimension)
                            .finish(),
                    )
                    .finish(),
                &compact(p, 1, &dimension),
            )
            / &dimension;

        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let difference = (result.expression().unwrap().into_expression() - expected).together();
        assert!(
            difference.is_zero(),
            "opaque external tensor projector differs by {difference}"
        );
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn repeated_opaque_tensor_slot_is_reported_as_ambiguous() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_opaque_power"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::opaque_power_mu"));
        let spin = Atom::var(symbol!("feynkit_tensor_test::opaque_power_spin"));
        let tensor = FunctionBuilder::new(spenso::tensor_symbol!(
            "feynkit_tensor_test::opaque_power_tensor"
        ))
        .add_arg(minkowski_slot(&dimension, &spin))
        .add_arg(minkowski_slot(&dimension, &mu))
        .finish();
        let input = indexed(k, 1, &dimension, &mu) * tensor.pow(Atom::num(2));

        assert!(SymbolicTensor::infer(input.clone()).is_err());
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .parse_monomial(input.as_view())
            .map(|_| ());
        assert!(
            matches!(
                result,
                Err(TensorReductionError::AmbiguousMinkowskiIndex { occurrences: 3, .. })
            ),
            "unexpected repeated opaque-slot result: {result:?}"
        );
    }

    #[test]
    fn symbolic_opaque_tensor_powers_are_rejected() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_opaque_symbolic_power"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::opaque_symbolic_power_mu"));
        let spin = Atom::var(symbol!("feynkit_tensor_test::opaque_symbolic_power_spin"));
        let exponent = Atom::var(symbol!("feynkit_tensor_test::opaque_symbolic_power_n"));
        let tensor = FunctionBuilder::new(spenso::tensor_symbol!(
            "feynkit_tensor_test::opaque_symbolic_power_tensor"
        ))
        .add_arg(minkowski_slot(&dimension, &spin))
        .add_arg(minkowski_slot(&dimension, &mu))
        .finish();
        let input = indexed(k, 1, &dimension, &mu) * tensor.pow(exponent);

        assert!(SymbolicTensor::infer(input.clone()).is_err());
        assert!(matches!(
            TensorReducer::new(dimension)
                .with_integrated_head(k)
                .parse_monomial(input.as_view())
                .map(|_| ()),
            Err(TensorReductionError::InvalidVectorPower(_))
        ));
    }

    #[test]
    fn parser_rejects_large_vector_powers_before_materialization() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_large_power"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::large_power_mu"));
        let input = indexed(k, 1, &dimension, &mu).pow(Atom::num(1_000_000));
        let reducer = TensorReducer::new(dimension).with_integrated_head(k);
        let result = reducer.parse_monomial(input.as_view());
        assert!(matches!(
            &result,
            Err(TensorReductionError::UnsupportedRank {
                rank: 1_000_000,
                maximum: 32
            })
        ));
    }

    #[test]
    fn scalar_spectators_do_not_consume_the_selected_term_budget() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_expansion_budget"));
        let variables = (0..6)
            .map(|index| {
                Atom::var(symbol!(&format!(
                    "feynkit_tensor_test::expansion_budget_{index}"
                )))
            })
            .collect::<Vec<_>>();
        let input = (variables[0].clone() + &variables[1])
            * (variables[2].clone() + &variables[3])
            * (variables[4].clone() + &variables[5]);
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .with_output_term_limit(7)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert_eq!(result.terms().len(), 1);
        assert_eq!(result.expression().unwrap().into_expression(), input);
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn reduction_keeps_factored_scalar_and_foreign_tensor_spectators() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_factored_coefficient"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::coefficient_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::coefficient_nu"));
        let x = Atom::var(symbol!("feynkit_tensor_test::coefficient_x"));
        let y = Atom::var(symbol!("feynkit_tensor_test::coefficient_y"));
        let foreign = spenso::tensor!(
            spenso::tensor_symbol!("feynkit_tensor_test::coefficient_foreign"),
            spenso::euc!(3, 93201)
        );
        let spectator = (&x + &y).pow(30) * foreign;
        let input = &spectator
            * indexed(k, 1, &dimension, &mu)
            * indexed(k, 1, &dimension, &nu)
            * indexed(p, 1, &dimension, &mu)
            * indexed(p, 1, &dimension, &nu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let expected = spectator
            * dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
            * dot(&compact(p, 1, &dimension), &compact(p, 1, &dimension))
            / dimension;
        assert_eq!(result.expression().unwrap().into_expression(), expected);
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn reduction_keeps_repeated_factored_summands() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_repeated_summands"));
        let spectator = Atom::var(symbol!("feynkit_tensor_test::repeated_a"))
            + Atom::var(symbol!("feynkit_tensor_test::repeated_b"));
        let kc = compact(k, 1, &dimension);
        let pc = compact(p, 1, &dimension);
        // The rank-two row reduces to the same factored scalar as the constant row.
        let input = &spectator
            * (Atom::one() + &dimension * dot(&kc, &pc).pow(2) / (dot(&kc, &kc) * dot(&pc, &pc)));
        let result = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer(input).unwrap())
            .unwrap();
        let expected = Atom::num(2) * spectator;
        assert_eq!(result.expression().unwrap().expression(), &expected);
        assert_eq!(result.into_expression().unwrap().expression(), &expected);
    }

    #[test]
    fn incomplete_selected_tensor_collection_is_refused() {
        let (k, q, p, r) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_refused_collection"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::refused_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::refused_nu"));
        let left = indexed(k, 1, &dimension, &mu) * indexed(p, 1, &dimension, &mu);
        let right = indexed(q, 1, &dimension, &nu) * indexed(r, 1, &dimension, &nu);
        let input = (left + right).pow(32);
        let error = TensorReducer::new(dimension)
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap_err();
        assert!(
            matches!(error, TensorReductionError::TensorAlgebra(ref message)
            if message.contains("did not complete")),
            "{error}"
        );
    }

    #[test]
    fn explicit_metric_contractions_are_normalized_automatically() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::Dg"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::mug"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::nug"));
        let input = metric(&dimension, &mu, &nu)
            * indexed(k, 1, &dimension, &mu)
            * indexed(k, 1, &dimension, &nu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        assert_eq!(
            result.expression().unwrap().into_expression(),
            dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
        );
        assert!(result.is_fully_contracted());
    }

    #[test]
    fn products_of_generated_vertex_sums_are_sewn_by_the_shared_collector() {
        let (k, _, p, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::D_vertex_sums"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_mu"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_nu"));
        let a = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_a"));
        let b = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_b"));
        let c = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_c"));
        let d = Atom::var(symbol!("feynkit_tensor_test::vertex_sums_d"));
        let left = metric(&dimension, &mu, &a) * indexed(k, 1, &dimension, &a)
            + metric(&dimension, &mu, &b) * indexed(k, 1, &dimension, &b);
        let right = metric(&dimension, &nu, &c) * indexed(k, 1, &dimension, &c)
            + metric(&dimension, &nu, &d) * indexed(k, 1, &dimension, &d);
        let input = left * right * indexed(p, 1, &dimension, &mu) * indexed(p, 1, &dimension, &nu);

        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap()
            .expression()
            .unwrap()
            .into_expression();
        let expected = Atom::num(4)
            * dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
            * dot(&compact(p, 1, &dimension), &compact(p, 1, &dimension))
            / dimension;
        assert_eq!(result, expected);
    }

    #[test]
    fn metric_normalization_preserves_residual_free_indices() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::Dgr"));
        let contracted = Atom::var(symbol!("feynkit_tensor_test::mugr"));
        let left_free = Atom::var(symbol!("feynkit_tensor_test::rhogr"));
        let right_free = Atom::var(symbol!("feynkit_tensor_test::nugr"));
        let input = metric(&dimension, &contracted, &left_free)
            * indexed(k, 1, &dimension, &contracted)
            * indexed(k, 1, &dimension, &right_free);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let expected = dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
            * metric(&dimension, &left_free, &right_free)
            / dimension.clone();
        let expression = result.expression().unwrap().into_expression();
        assert_eq!(expression, expected);
        assert!(
            count_minkowski_index(expression.as_view(), &dimension, &left_free, 1).unwrap() > 0
        );
        assert!(
            count_minkowski_index(expression.as_view(), &dimension, &right_free, 1).unwrap() > 0
        );
        assert!(!result.is_fully_contracted());
    }

    #[test]
    fn free_indices_emit_dimensioned_spenso_metrics() {
        let (k, _, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::Df"));
        let mu = Atom::var(symbol!("feynkit_tensor_test::muf"));
        let nu = Atom::var(symbol!("feynkit_tensor_test::nuf"));
        let input = indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu);
        let result = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .reduce(&SymbolicTensor::infer((input.as_view()).to_owned()).unwrap())
            .unwrap();
        let expected = dot(&compact(k, 1, &dimension), &compact(k, 1, &dimension))
            * FunctionBuilder::new(ETS.metric)
                .add_arg(minkowski_slot(&dimension, &mu))
                .add_arg(minkowski_slot(&dimension, &nu))
                .finish()
            / dimension.clone();
        let expression = result.expression().unwrap().into_expression();
        assert_eq!(expression, expected);
        assert!(contains_metric_pair(
            expression.as_view(),
            &dimension,
            &mu,
            &nu
        ));
        assert!(!result.is_fully_contracted());
    }

    #[test]
    fn contraction_orbit_multiplicities_sum_to_all_pairings() {
        let (k, q, _, _) = vectors();
        let dimension = Atom::var(symbol!("feynkit_tensor_test::Do"));
        let colors = vec![
            compact(k, 1, &dimension),
            compact(k, 1, &dimension),
            compact(q, 1, &dimension),
            compact(q, 1, &dimension),
            compact(q, 1, &dimension),
            compact(q, 1, &dimension),
        ];
        let orbits = contraction_orbits(&colors, 100).unwrap();
        assert_eq!(orbits.len(), 2);
        assert_eq!(
            orbits
                .iter()
                .map(ContractionOrbit::labeled_pairings)
                .sum::<u128>(),
            15
        );
    }
}
