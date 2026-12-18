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
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use feynkit_graph::FeynmanDiagram;
use feynkit_graph::symbols;
use idenso::CookSettings;
use idenso::tensor::{ContractSettings, SymbolicTensor};
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike};
use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
use spenso::structure::CanonicalLayout;
use spenso::{
    shadowing::TensorCollectFilter,
    structure::{
        partial::{PartialStructure, PartialStructureExt},
        representation::{BaseRepName, LibraryRep, Minkowski},
        slot::IsAbstractSlot,
    },
};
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
    dimension: Atom,
    integrated_heads: BTreeSet<String>,
    // Selector keys of exact integrated vectors; see `Self::selector_key`.
    integrated_vectors: BTreeSet<Atom>,
    // Admitted external basis vectors, by selector key.
    external_vectors: BTreeMap<Atom, Atom>,
    pairing_limit: u128,
    pairing_product_limit: u128,
    output_term_limit: usize,
}

impl TensorReducer {
    /// Construct a reducer in `dimension` with no integrated vectors selected.
    ///
    /// `dimension` must exactly match the source dimension of every input
    /// `spenso::mink(dimension,index)` slot, including reversibly encoded
    /// compound dimensions. Thus generated four-dimensional
    /// FeynKit rules use `4`, while a symbolic R-operation numerator whose
    /// slots carry `D` uses `D`. Mixed high-rank projectors should retain a
    /// symbolic dimension until after reduction: a fixed positive integer
    /// dimension below half the tensor rank makes the universal metric basis
    /// singular. The all-equal isotropic fast path remains available there.
    ///
    /// Fully contracted vacuum monomials with one repeated integrated vector
    /// additionally support even ranks through 32. General and external-basis
    /// projectors retain the rank-20 limit.
    ///
    /// Add selectors with [`Self::with_integrated_head`] or
    /// [`Self::with_integrated_vector`].
    pub fn new(dimension: Atom) -> Self {
        Self {
            dimension,
            integrated_heads: BTreeSet::new(),
            integrated_vectors: BTreeSet::new(),
            external_vectors: BTreeMap::new(),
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
    /// Shared source admission normalizes index labels and encodes a composite
    /// dimension such as `4 - 2*eps` reversibly. Selection compares source
    /// dimensions, so the vector is selected in admitted and native tensors alike.
    pub fn with_integrated_vector(mut self, vector: Atom) -> Result<Self, TensorReductionError> {
        let vector = feynkit_graph::NumeratorInterface::admit(vector, None)?.into_expression();
        self.integrated_vectors
            .insert(Self::selector_key(&vector).into_owned());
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
    /// External vectors take precedence over integrated-head selectors. As for
    /// [`Self::with_integrated_vector`], selection compares source dimensions;
    /// emitted basis vectors take the reduced tensor's own dimension spelling.
    pub fn with_external_vector(mut self, vector: Atom) -> Result<Self, TensorReductionError> {
        let vector = feynkit_graph::NumeratorInterface::admit(vector, None)?.into_expression();
        self.external_vectors
            .insert(Self::selector_key(&vector).into_owned(), vector);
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

    /// Dimension used by Spenso slots and projector coefficients.
    pub fn dimension(&self) -> &Atom {
        &self.dimension
    }

    /// Admit a newly constructed numerator at an external source boundary.
    ///
    /// The expression must already use native Spenso representation syntax,
    /// with indices encoded by their source adapter. A compound dimension may be
    /// native or reversibly encoded; vector selectors match either spelling.
    /// This method does not cook source notation or reduce a tensor. Native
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
                // Reuse the indexed-vector parser solely to validate compact
                // slots and classify the two endpoints. No dummy index enters
                // the numerator: the contraction is already explicit in dot.
                let vectors = function
                    .iter()
                    .map(|argument| {
                        let compact = argument.to_owned();
                        let indexed = indexed_vector(&compact, &Atom::Zero);
                        self.indexed_vector(indexed.as_view())
                    })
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
                && let Some(vector) = self.indexed_vector(power.get_base())?
            {
                let exponent = i64::try_from(power.get_exp()).map_err(|_| {
                    TensorReductionError::InvalidVectorPower(power.get_exp().to_owned())
                })?;
                let exponent = usize::try_from(exponent).map_err(|_| {
                    TensorReductionError::InvalidVectorPower(power.get_exp().to_owned())
                })?;
                let integrated = self.is_integrated(&vector);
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
                indexed_vectors.extend(std::iter::repeat_n(vector, exponent));
                continue;
            }
            if let Some(vector) = self.indexed_vector(factor)? {
                if self.is_integrated(&vector) {
                    integrated_rank += 1;
                    if integrated_rank > MAX_ISOTROPIC_RANK {
                        return Err(TensorReductionError::UnsupportedRank {
                            rank: integrated_rank,
                            maximum: MAX_ISOTROPIC_RANK,
                        });
                    }
                }
                indexed_vectors.push(vector);
            } else {
                let factor = factor.to_owned();
                opaque_factors.push(factor.clone());
                scalar_factors.push(factor);
            }
        }

        let mut by_slot: BTreeMap<Atom, IndexOccupants> = BTreeMap::new();
        for vector in indexed_vectors {
            let integrated = self.is_integrated(&vector);
            let occupants = by_slot
                .entry(vector.slot.clone())
                .or_insert_with(|| IndexOccupants {
                    index: vector.index.clone(),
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

    fn is_integrated(&self, vector: &IndexedVector) -> bool {
        let key = Self::selector_key(&vector.compact);
        !self.external_vectors.contains_key(key.as_ref())
            && (self.integrated_heads.contains(vector.head.get_name())
                || self.integrated_vectors.contains(key.as_ref()))
    }

    fn is_external(&self, compact: &Atom) -> bool {
        self.external_vectors
            .contains_key(Self::selector_key(compact).as_ref())
    }

    /// Selector identity of a compact vector such as `K(1, spenso::mink(D))`.
    ///
    /// Source admission encodes a composite dimension such as `4 - 2*eps`
    /// reversibly, while native tensors retain it. The key decodes the trailing
    /// Minkowski dimension, so both spellings select the same vector.
    fn selector_key(compact: &Atom) -> Cow<'_, Atom> {
        if let AtomView::Fun(function) = compact.as_view()
            && let Some(AtomView::Fun(representation)) = function.iter().last()
            && representation.get_symbol() == Minkowski::selfless_symbol()
            && representation.get_nargs() == 1
            && let Some(dimension) = representation
                .iter()
                .next()
                .and_then(|dimension| dimension.get_symbol())
                .and_then(CookSettings::dimension_payload)
        {
            let representation = FunctionBuilder::new(representation.get_symbol())
                .add_arg(&dimension)
                .finish();
            return Cow::Owned(vector_with_representation(compact, &representation));
        }
        Cow::Borrowed(compact)
    }

    fn indexed_vector(
        &self,
        factor: AtomView<'_>,
    ) -> Result<Option<IndexedVector>, TensorReductionError> {
        let AtomView::Fun(function) = factor else {
            return Ok(None);
        };
        let arguments = function.iter().collect::<Vec<_>>();
        let Some(AtomView::Fun(representation)) = arguments.last() else {
            return Ok(None);
        };
        if representation.get_symbol().get_namespace() != "spenso"
            || representation.get_symbol().get_stripped_name() != "mink"
            || representation.get_nargs() != 2
        {
            return Ok(None);
        }
        if arguments[..arguments.len() - 1]
            .iter()
            .any(|argument| contains_representation(argument))
        {
            return Ok(None);
        }
        let representation_arguments = representation.iter().collect::<Vec<_>>();
        let dimension = representation_arguments[0]
            .get_symbol()
            .and_then(CookSettings::dimension_payload)
            .unwrap_or_else(|| representation_arguments[0].to_owned());
        if dimension != self.dimension {
            return Err(TensorReductionError::DimensionMismatch {
                expected: self.dimension.clone(),
                found: dimension,
            });
        }

        let compact_representation = FunctionBuilder::new(representation.get_symbol())
            .add_arg(representation_arguments[0])
            .finish();
        let compact = arguments[..arguments.len() - 1]
            .iter()
            .fold(
                FunctionBuilder::new(function.get_symbol()),
                |builder, argument| builder.add_arg(*argument),
            )
            .add_arg(compact_representation)
            .finish();
        Ok(Some(IndexedVector {
            head: function.get_symbol(),
            compact,
            index: representation_arguments[1].to_owned(),
            slot: representation.as_view().to_owned(),
        }))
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

        let table = OrthogonalWeingarten::new(pair_count, self.dimension.clone())?;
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
            &self.dimension,
        )?;
        let (integrated_vectors, integrated_multiplicities, integrated_colors) =
            classified_colors(&monomial.integrated);
        let (projector_vectors, projector_multiplicities, projector_colors) =
            classified_colors(&projector_vectors);
        let projector = OrbitProjector::new(
            &integrated_colors,
            &projector_colors,
            self.dimension.clone(),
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
        let coefficient =
            OrthogonalWeingarten::isotropic_pairing_coefficient(pair_count, self.dimension.clone());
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
        let coefficient =
            OrthogonalWeingarten::isotropic_pairing_coefficient(pair_count, self.dimension.clone());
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
struct IndexedVector {
    head: Symbol,
    compact: Atom,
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

fn compact_minkowski_dimension(compact: &Atom) -> Option<Atom> {
    let AtomView::Fun(function) = compact.as_view() else {
        return None;
    };
    let Some(AtomView::Fun(representation)) = function.iter().last() else {
        return None;
    };
    (representation.get_symbol() == Minkowski::selfless_symbol() && representation.get_nargs() == 1)
        .then(|| representation.iter().next().map(|arg| arg.to_owned()))
        .flatten()
}

fn slot_minkowski_dimension(slot: &Atom) -> Option<Atom> {
    let AtomView::Fun(representation) = slot.as_view() else {
        return None;
    };
    (representation.get_symbol() == Minkowski::selfless_symbol() && representation.get_nargs() == 2)
        .then(|| representation.iter().next().map(|arg| arg.to_owned()))
        .flatten()
}

fn ensure_uniform_minkowski_representation(
    monomial: &TensorMonomial,
) -> Result<(), TensorReductionError> {
    let mut expected: Option<Atom> = None;
    for dimension in monomial
        .integrated
        .iter()
        .filter_map(compact_minkowski_dimension)
        .chain(monomial.outside.iter().filter_map(|outside| match outside {
            Outside::Vector(vector) => compact_minkowski_dimension(vector),
            Outside::Index { slot } => slot_minkowski_dimension(slot),
        }))
    {
        if let Some(expected) = &expected {
            if *expected != dimension {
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
        {
            let source_dimension = slot_dimension
                .get_symbol()
                .and_then(CookSettings::dimension_payload)
                .unwrap_or_else(|| slot_dimension.to_owned());
            if source_dimension == *dimension {
                return Ok(multiplicity);
            }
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
    use idenso::representations::Bispinor;
    use idenso::shorthands::UndoShorthands;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::representation::RepName;
    use spenso::vector_symbol;
    use symbolica::symbol;

    fn vectors() -> (Symbol, Symbol, Symbol, Symbol) {
        (
            vector_symbol!("feynkit_tensor_test::k"),
            vector_symbol!("feynkit_tensor_test::q"),
            vector_symbol!("feynkit_tensor_test::p"),
            vector_symbol!("feynkit_tensor_test::r"),
        )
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
    fn encoded_dimensions_keep_native_slots_and_scalar_projector_coefficients() {
        let (k, q, _, _) = vectors();
        let epsilon = Atom::var(symbol!("feynkit_tensor_test::encoded_epsilon"));
        let dimension = Atom::num(4) - Atom::num(2) * &epsilon;
        let mu = Atom::num(0);
        let nu = Atom::num(1);
        let cooking = idenso::CookSettings::indices()
            .with_mode(idenso::CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        // Dot's scalar payload is opaque to cooking, so prepare its operands first.
        let expected_vector = cooking
            .try_cook(compact(k, 1, &dimension).as_view())
            .unwrap();
        let expected = cooking
            .try_cook(
                (metric(&dimension, &mu, &nu) * dot(&expected_vector, &expected_vector)
                    / &dimension)
                    .as_view(),
            )
            .unwrap();
        let reducer = TensorReducer::new(dimension.clone()).with_integrated_head(k);
        for second in [
            indexed(k, 1, &dimension, &nu),
            indexed(k, 1, &dimension, &nu) + indexed(q, 1, &dimension, &nu),
        ] {
            let source = reducer
                .admit(
                    cooking
                        .try_cook((indexed(k, 1, &dimension, &mu) * second).as_view())
                        .unwrap(),
                )
                .unwrap();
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
        let opaque = spenso::tensor_symbol!("feynkit_tensor_test::encoded_opaque");
        let opaque = FunctionBuilder::new(opaque)
            .add_arg(minkowski_slot(&dimension, &mu))
            .finish();
        let opaque = cooking.try_cook(opaque.as_view()).unwrap();
        assert_eq!(
            count_minkowski_index(opaque.as_view(), &dimension, &mu, 1).unwrap(),
            1
        );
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
        // Inference keeps the composite dimension native. Only the selectors
        // pass through source admission, which encodes it.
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
        assert_ne!(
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
        let [encoded_k0, encoded_k1, encoded_q0] = [&k0, &k1, &q0].map(|vector| {
            NumeratorInterface::admit(vector.clone(), None)
                .unwrap()
                .into_expression()
        });
        let encoded_spectator = SymbolicTensor::infer(dot(&encoded_q0, &encoded_q0)).unwrap();
        assert_ne!(encoded_spectator.expression(), &dot(&q0, &q0));
        for (source, expected) in [
            (infer(indexed(k, 0, &dimension, &mu)), longitudinal.clone()),
            (
                infer(indexed(k, 0, &dimension, &mu) * &fixed),
                &longitudinal * &fixed,
            ),
            // An encoded scalar spectator does not force an encoded basis onto
            // a native vector or block being projected.
            (
                infer(indexed(k, 0, &dimension, &mu))
                    .try_mul(&encoded_spectator)
                    .unwrap(),
                &longitudinal * encoded_spectator.expression(),
            ),
            (
                infer(indexed(k, 0, &dimension, &mu) * &fixed)
                    .try_mul(&encoded_spectator)
                    .unwrap(),
                &longitudinal * fixed * encoded_spectator.expression(),
            ),
        ] {
            let result = external.reduce(&source).unwrap().into_expression().unwrap();
            assert_eq!(
                result.structure().logical_slots(),
                source.structure().logical_slots()
            );
            assert!((result.expression() - expected).together().is_zero());
        }
        let native_spectator = SymbolicTensor::infer(dot(&q0, &q0)).unwrap();
        let encoded_vector = NumeratorInterface::admit(indexed(k, 0, &dimension, &mu), None)
            .unwrap()
            .try_mul(&native_spectator)
            .unwrap();
        let encoded_expected = dot(&encoded_k0, &encoded_k1) / dot(&encoded_k1, &encoded_k1)
            * NumeratorInterface::admit(indexed(k, 1, &dimension, &mu), None)
                .unwrap()
                .into_expression()
            * native_spectator.expression();
        let encoded_result = external
            .reduce(&encoded_vector)
            .unwrap()
            .into_expression()
            .unwrap();
        assert_eq!(
            encoded_result.structure().logical_slots(),
            encoded_vector.structure().logical_slots()
        );
        assert!(
            (encoded_result.expression() - encoded_expected)
                .together()
                .is_zero()
        );
    }

    #[test]
    fn mixed_native_and_encoded_slots_keep_distinct_axes_and_reject_mixed_metrics() {
        let (k, q, _, _) = vectors();
        let epsilon = Atom::var(symbol!("feynkit_tensor_test::mixed_slot_epsilon"));
        let dimension = Atom::num(4) - Atom::num(2) * &epsilon;
        let [mu, nu] = [Atom::num(13), Atom::num(17)];
        let cooking = CookSettings::indices()
            .with_mode(idenso::CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let [native_mu, native_nu] = [&mu, &nu].map(|index| minkowski_slot(&dimension, index));
        let [encoded_mu, encoded_nu] =
            [&native_mu, &native_nu].map(|slot| cooking.try_cook(slot.as_view()).unwrap());
        assert_ne!(native_mu, encoded_mu);

        let k0 = compact(k, 0, &dimension);
        let k1 = compact(k, 1, &dimension);
        let [encoded_k0, encoded_k1] = [&k0, &k1].map(|vector| {
            NumeratorInterface::admit(vector.clone(), None)
                .unwrap()
                .into_expression()
        });

        let selected = TensorReducer::new(dimension.clone())
            .with_integrated_vector(k0.clone())
            .unwrap();
        let native_pair =
            SymbolicTensor::infer(indexed(k, 0, &dimension, &mu) * indexed(k, 0, &dimension, &nu))
                .unwrap();
        let encoded_spectator = NumeratorInterface::admit(
            indexed(k, 1, &dimension, &mu) * indexed(k, 1, &dimension, &nu),
            None,
        )
        .unwrap();
        let rank_four = native_pair.try_mul(&encoded_spectator).unwrap();
        assert_eq!(rank_four.rank(), 4);
        let reduced_four = selected
            .reduce(&rank_four)
            .unwrap()
            .into_expression()
            .unwrap();
        assert_eq!(reduced_four.rank(), 4);
        assert_eq!(
            reduced_four.structure().logical_slots(),
            rank_four.structure().logical_slots()
        );
        assert_eq!(
            SymbolicTensor::infer(reduced_four.expression().clone())
                .unwrap()
                .structure()
                .logical_slots(),
            rank_four.structure().logical_slots()
        );
        for slot in [&native_mu, &native_nu, &encoded_mu, &encoded_nu] {
            assert!(
                reduced_four.expression().contains(slot),
                "missing written slot {slot} in {}",
                reduced_four.expression()
            );
        }
        let expected_four = dot(&k0, &k0) * metric(&dimension, &mu, &nu) / &dimension
            * encoded_spectator.expression();
        assert!(
            (reduced_four.expression() - expected_four)
                .together()
                .is_zero()
        );

        let external = TensorReducer::new(dimension.clone())
            .with_integrated_head(k)
            .with_external_vector(k1.clone())
            .unwrap();
        let native_k0_mu = SymbolicTensor::infer(indexed(k, 0, &dimension, &mu)).unwrap();
        let native_k1_mu = SymbolicTensor::infer(indexed(k, 1, &dimension, &mu)).unwrap();
        let encoded_k0_mu =
            NumeratorInterface::admit(indexed(k, 0, &dimension, &mu), None).unwrap();
        let encoded_k1_mu =
            NumeratorInterface::admit(indexed(k, 1, &dimension, &mu), None).unwrap();
        for (source, expected) in [
            (
                native_k0_mu.try_mul(&encoded_k1_mu).unwrap(),
                dot(&k0, &k1) / dot(&k1, &k1)
                    * native_k1_mu.expression()
                    * encoded_k1_mu.expression(),
            ),
            (
                encoded_k0_mu.try_mul(&native_k1_mu).unwrap(),
                dot(&encoded_k0, &encoded_k1) / dot(&encoded_k1, &encoded_k1)
                    * encoded_k1_mu.expression()
                    * native_k1_mu.expression(),
            ),
        ] {
            assert_eq!(source.rank(), 2);
            let result = external.reduce(&source).unwrap().into_expression().unwrap();
            assert_eq!(result.rank(), 2);
            assert_eq!(
                result.structure().logical_slots(),
                source.structure().logical_slots()
            );
            assert_eq!(
                SymbolicTensor::infer(result.expression().clone())
                    .unwrap()
                    .structure()
                    .logical_slots(),
                source.structure().logical_slots()
            );
            assert!(result.expression().contains(&native_mu));
            assert!(result.expression().contains(&encoded_mu));
            assert!((result.expression() - expected).together().is_zero());
        }

        let opaque_head = spenso::tensor_symbol!("feynkit_tensor_test::mixed_encoded_opaque");
        let opaque = SymbolicTensor::infer(
            FunctionBuilder::new(opaque_head)
                .add_arg(&encoded_mu)
                .finish(),
        )
        .unwrap();
        let with_opaque =
            SymbolicTensor::infer(indexed(k, 0, &dimension, &mu) * indexed(k, 0, &dimension, &mu))
                .unwrap()
                .try_mul(&opaque)
                .unwrap();
        let reduced_opaque = selected
            .reduce(&with_opaque)
            .unwrap()
            .into_expression()
            .unwrap();
        assert_eq!(reduced_opaque.rank(), 1);
        assert_eq!(
            SymbolicTensor::infer(reduced_opaque.expression().clone())
                .unwrap()
                .structure()
                .logical_slots(),
            with_opaque.structure().logical_slots()
        );
        assert!(reduced_opaque.expression().contains(&encoded_mu));

        let mixed_integrated = native_k0_mu.try_mul(&encoded_k0_mu).unwrap();
        assert_eq!(mixed_integrated.rank(), 2);
        let mixed_block =
            SymbolicTensor::infer(indexed(k, 0, &dimension, &mu) + indexed(q, 0, &dimension, &mu))
                .unwrap()
                .try_mul(&encoded_k0_mu)
                .unwrap();
        for reducer in [&selected, &external] {
            assert!(matches!(
                reducer.reduce(&mixed_integrated),
                Err(TensorReductionError::TensorAlgebra(_))
            ));
            assert!(matches!(
                reducer.reduce(&mixed_block),
                Err(TensorReductionError::TensorAlgebra(_))
            ));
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
