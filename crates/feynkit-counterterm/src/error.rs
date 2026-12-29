//! Typed failures of the extraction.

use std::fmt::{Display, Formatter, Result as FmtResult};

use feynkit_graph::DiagramError;
use feynkit_tensor::TensorReductionError;
use idenso::CanonicalizationError;
use idenso::dirac::BmhvError;
use idenso::tensor::inference::TensorInferenceError;
use thiserror::Error;

/// A part of the order-`l` construction that is declared in the interface but
/// not implemented yet. See [`CountertermRequest`](crate::CountertermRequest).
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::Unimplemented;
///
/// let missing = Unimplemented::LoopOrder { requested: 2 };
/// assert!(missing.to_string().contains("loop order 2"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Unimplemented {
    /// A total loop order `l > 1` (forest subtraction `Rbar` and the
    /// insertion of lower-order counterterm vertices).
    LoopOrder {
        /// The requested total loop order.
        requested: usize,
    },
    /// A forest element with more than one loop (multi-loop vacuum integrals).
    SubgraphLoops {
        /// The number of loops of the selected forest element.
        loops: usize,
    },
    /// Counterterm vertices of lower order inserted into the graph.
    Insertions {
        /// The number of insertions passed.
        count: usize,
    },
}

impl Display for Unimplemented {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        match self {
            Self::LoopOrder { requested } => write!(
                f,
                "total loop order {requested}: only loop order 1 is implemented \
                 (the forest of Rbar and lower-order insertions are missing)"
            ),
            Self::SubgraphLoops { loops } => write!(
                f,
                "a forest element with {loops} loops: only one-loop vacuum integrals are implemented"
            ),
            Self::Insertions { count } => write!(
                f,
                "{count} counterterm insertion(s): insertions enter from loop order 2 on"
            ),
        }
    }
}

/// Failures of [`CountertermExtractor::extract`](crate::CountertermExtractor::extract)
/// and of the operations of [`CountertermLaurent`](crate::CountertermLaurent).
///
/// # Examples
///
/// ```
/// use feynkit_counterterm::{ExtractionError, Unimplemented};
///
/// let error = ExtractionError::NotImplemented(Unimplemented::Insertions { count: 1 });
/// assert!(error.to_string().starts_with("not implemented"));
/// ```
#[derive(Debug, Error)]
pub enum ExtractionError {
    /// The request asks for a part of the order-`l` construction that is not
    /// implemented.
    #[error("not implemented: {0}")]
    NotImplemented(Unimplemented),
    /// A symbol of the scheme is neither given nor declared by the model's
    /// regularisation block.
    #[error("the {0} symbol is neither given nor declared by the model's regularization block")]
    MissingSymbol(&'static str),
    /// A denominator of the expanded integrand is not the vacuum propagator
    /// `1/(k^2 - M_UV^2)` of the forest element's loop momentum.
    #[error("unexpected denominator after the Taylor operator: {0}")]
    UnexpectedDenominator(String),
    /// The model file gives an inner line that enters the integral another
    /// denominator than the one that is calculated with, `P^2 - M^2` with the
    /// mass of the particle, or no propagator at all.
    #[error(
        "edge {edge}: the model file has {found} for the particle {particle}; the line is \
         calculated with the denominator P^2 - M^2 of the particle's mass, beside which only the \
         width term of the particle may stand in the file"
    )]
    UnsupportedPropagator {
        /// The edge of the diagram.
        edge: usize,
        /// The particle of the line.
        particle: String,
        /// What the model file has.
        found: String,
    },
    /// The model file has a form in the numerator of an inner line that is not
    /// calculated with: `Mass(id)` or `Width(id)`, which would stay in the value
    /// as unknown functions, or a momentum that names a line or its end.
    #[error(
        "edge {edge}: the propagator {propagator} of the particle {particle} has {part} in its \
         numerator {numerator}, which is not supported there; write the mass and the width \
         by the names of their parameters and the momentum of the line as P(mu) or PSlash(i,j)"
    )]
    UnreadPropagatorNumerator {
        /// The edge of the diagram.
        edge: usize,
        /// The particle of the line.
        particle: String,
        /// The part, for example `Mass(id)`.
        part: String,
        /// The numerator of the entry.
        numerator: String,
        /// The name of the entry.
        propagator: String,
    },
    /// A supplied numerator is not a valid tensor expression: an index slot
    /// occurs more than twice in a term, or twice with the same orientation in
    /// a representation that is not self-dual (two upper colour indices).
    #[error("invalid numerator: {0}")]
    InvalidNumerator(String),
    /// The integrand has Minkowski slots of a dimension that is neither `4` nor
    /// one of the scheme's symbols (typically symbols that are not the model's
    /// own).
    #[error(
        "the integrand has Minkowski slots of dimension {found}, which is neither 4 nor the \
         scheme's full dimension {full} or hat dimension {hat}; pass the symbols of the \
         model's regularization block"
    )]
    ForeignDimension {
        /// The dimension found, with its namespace.
        found: String,
        /// The scheme's full dimension, with its namespace.
        full: String,
        /// The scheme's hat dimension, with its namespace.
        hat: String,
    },
    /// A term needs more splits of full gamma matrices into barred and hatted
    /// parts than the request allows (the cost grows like `2^n`; see
    /// [`CountertermRequest::with_max_split_gammas`](crate::CountertermRequest::with_max_split_gammas)).
    #[error(
        "a term of the reduced integrand has {units} full gamma matrices to split into barred \
         and hatted parts, more than the limit {limit} (the cost grows like 2^n; raise the \
         limit with max_split_gammas if the cost is acceptable): {term}"
    )]
    SplitLimit {
        /// The full gamma matrices of the term (a contracted pair counts once).
        units: usize,
        /// The limit of the request.
        limit: usize,
        /// The term, truncated.
        term: String,
    },
    /// The loop momentum survived the tensor reduction outside `k^2`.
    #[error("the loop momentum is left after the tensor reduction in {0}")]
    LoopMomentumLeft(String),
    /// The Laurent expansion in `eps` failed.
    #[error("the Laurent expansion in eps failed: {0}")]
    Series(String),
    /// A one-loop accessor was called on a result of another loop count.
    #[error("{accessor} is defined for one-loop results; this result has {loops} loops")]
    NotOneLoop {
        /// The accessor called.
        accessor: &'static str,
        /// The loop count of the result.
        loops: usize,
    },
    /// The diagram could not provide its numerator, routing or expansion.
    #[error(transparent)]
    Diagram(#[from] DiagramError),
    /// The tensor interface of an intermediate result could not be established.
    #[error(transparent)]
    Tensor(#[from] TensorInferenceError),
    /// The BMHV scheme refused an operation.
    #[error(transparent)]
    Bmhv(#[from] BmhvError),
    /// The canonical relabelling of dummy indices failed.
    #[error(transparent)]
    Canonicalization(#[from] CanonicalizationError),
    /// The tensor reduction failed.
    #[error(transparent)]
    Reduction(#[from] TensorReductionError),
}
