//! Lorentz and Dirac scheme of analytically integrated UV counterterms.
//!
//! The scheme decides how the numerator of an analytically integrated UV
//! subgraph is continued to `d = 4 - 2 epsilon` dimensions. The local
//! counterterms are evaluated numerically in four dimensions under every
//! scheme; only the analytic addback depends on it.
//!
//! - [`UvLorentzScheme::Conventional`] keeps one `d`-dimensional Lorentz space
//!   and refuses `gamma5` and chiral projectors inside an integrated subgraph.
//!   Chiral factors of the cograph and of external-state projectors are
//!   evaluated in four dimensions and are always allowed.
//! - [`UvLorentzScheme::Bmhv`] (Breitenlohner-Maison-'t Hooft-Veltman) admits
//!   one recognized insertion: a one-loop subgraph whose only chiral factor is
//!   one vertex on an open fermion line, with its current leaving the subgraph
//!   (a non-singlet axial current, such as the QCD vertex correction of a
//!   `Z f f~` coupling). The current's Lorentz port is barred (four-dimensional),
//!   the loop momentum and internal gluons stay `d`-dimensional, and the
//!   numerator is reduced with Idenso's BMHV algebra before the Laurent
//!   expansion. The finite non-singlet renormalization
//!   `Z_5^{ns} = 1 - 4 C_F alpha_s / (4 pi)` restores the anticommuting Ward
//!   identity of the renormalized current.
//! - [`UvLorentzScheme::Ndr`] (naive dimensional regularization) anticommutes
//!   `gamma5` with every `d`-dimensional gamma matrix. It admits subgraphs of
//!   one to three loops per connected chiral component whose chiral factors sit
//!   on open fermion lines, at most one per line and monomial; vector-only
//!   closed fermion loops may accompany them. A chiral factor on a closed
//!   fermion loop, where the anticommuting trace is inconsistent, is refused
//!   before any numerator algebra. The anticommuting Ward identity holds
//!   without a finite axial renormalization.
//! - [`UvLorentzScheme::NdrLarin`] is the mixed prescription of Bernreuther et
//!   al. (hep-ph/0504190, Eqs. 11-15; arXiv:1611.07942, section 3.2): open
//!   fermion lines keep NDR's anticommuting `gamma5` with NDR's admission,
//!   while the axial-vector current of a closed fermion loop is lowered to
//!   Idenso's typed Larin current `epsilon(mu, a, b, c) gamma^a gamma^b
//!   gamma^c / 6` before its cyclic trace is reduced. It admits the one-loop
//!   axial triangle, the two-loop singlet vertex that encloses it and their
//!   QCD corrections up to three loops outside the closed current or by one
//!   gluon on its loop: a quark self-energy, a correction of a gluon vertex
//!   or a gluon across its axial vertex. The integrated counterterm is the MS-bar
//!   subtraction of the Larin-continued numerator, with no finite singlet
//!   renormalization: the singlet pole and finite `Z_5^s` restoration of a
//!   closed loop are independent of its mass and cancel in every anomaly-free
//!   doublet sum, the qualified use. The finite non-singlet renormalization
//!   does not cancel: it multiplies the mass-dependent lower-order singlet
//!   amplitude. The one-loop gluon correction of the closed current, cut open
//!   from its loop, is therefore reduced with the same Larin current and
//!   restored with `Z_5^{ns,(1)} = -4 C_F alpha_s / (4 pi)`.

mod fermion_lines;
mod levi_civita;
#[cfg(test)]
pub(in crate::uv) mod tests;

use std::collections::BTreeSet;
use std::fmt;

use bincode_trait_derive::{Decode, Encode};
use eyre::{Result, eyre};
use idenso::dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings, Larin};
use idenso::epsilon::EPSILON_SYMBOL;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::network::library::symbolic::ETS;
use spenso::structure::IndexedStructure;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use spenso::structure::slot::{IsAbstractSlot, ParseableAind, SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::function;
use thiserror::Error;

use self::fermion_lines::ChiralLines;
pub(crate) use self::levi_civita::distribute_levi_civita_vectors;
use crate::graph::{Edge, Graph};
use crate::model::Model;
use crate::numerator::aind::Aind;
use crate::numerator::ufo::UFO;
use crate::utils::{GS, W_};
use crate::uv::UltravioletGraph;

/// Lorentz and Dirac scheme of analytically integrated UV subgraphs.
///
/// ```
/// use gammalooprs::uv::{UVgenerationSettings, lorentz::UvLorentzScheme};
///
/// assert_eq!(UVgenerationSettings::default().lorentz_scheme, UvLorentzScheme::Conventional);
/// let bmhv: UvLorentzScheme = serde_json::from_str(r#""bmhv""#)?;
/// assert_eq!(bmhv, UvLorentzScheme::Bmhv);
/// let ndr: UvLorentzScheme = serde_json::from_str(r#""ndr""#)?;
/// assert_eq!(ndr, UvLorentzScheme::Ndr);
/// let mixed: UvLorentzScheme = serde_json::from_str(r#""ndr_larin""#)?;
/// assert_eq!(mixed, UvLorentzScheme::NdrLarin);
/// assert_eq!(mixed.to_string(), "ndr_larin");
/// # Ok::<(), serde_json::Error>(())
/// ```
#[derive(
    Debug,
    Clone,
    Copy,
    Default,
    Serialize,
    Deserialize,
    Encode,
    Decode,
    PartialEq,
    Eq,
    Hash,
    PartialOrd,
    Ord,
    JsonSchema,
)]
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[serde(rename_all = "snake_case", deny_unknown_fields)]
pub enum UvLorentzScheme {
    /// One `d`-dimensional Lorentz space; `gamma5` and chiral projectors are
    /// refused inside an integrated UV subgraph.
    #[default]
    Conventional,
    /// Anticommuting `gamma5` for chiral factors on open fermion lines of
    /// one- to three-loop subgraphs; closed chiral fermion loops are refused.
    #[serde(rename = "ndr")]
    Ndr,
    /// NDR on open fermion lines and Larin's axial current on the closed
    /// fermion loops of one- to three-loop singlet subgraphs, with the finite
    /// non-singlet renormalization of one gluon across that current and
    /// without a finite singlet renormalization; qualified for anomaly-free
    /// doublet sums.
    #[serde(rename = "ndr_larin")]
    NdrLarin,
    /// BMHV for one-loop non-singlet axial insertions, with the finite
    /// non-singlet axial renormalization; other chiral subgraphs are refused.
    Bmhv,
}

impl fmt::Display for UvLorentzScheme {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Conventional => write!(f, "conventional"),
            Self::Ndr => write!(f, "ndr"),
            Self::NdrLarin => write!(f, "ndr_larin"),
            Self::Bmhv => write!(f, "bmhv"),
        }
    }
}

/// Where a chiral factor of an integrated UV subgraph was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChiralSource {
    /// A propagator numerator.
    Edge(usize),
    /// A vertex numerator.
    Vertex(usize),
}

impl fmt::Display for ChiralSource {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Edge(index) => write!(f, "edge {index}"),
            Self::Vertex(index) => write!(f, "vertex {index}"),
        }
    }
}

/// Why the BMHV scheme refuses a chiral UV subgraph.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BmhvRefusal {
    /// Only one-loop subgraphs are qualified.
    Multiloop(usize),
    /// A chiral propagator numerator, rather than a vertex insertion.
    ChiralPropagator,
    /// More than one chiral vertex in the subgraph.
    SeveralInsertions(usize),
    /// The insertion's current does not leave the subgraph.
    InternalCurrent,
    /// Every loop line is a fermion: a closed (singlet) fermion loop.
    SingletLoop,
    /// The loop exchanges a boson other than a vector, or has no fermion line.
    NonVectorExchange,
    /// A chiral monomial of the insertion is not an axial-vector current: it
    /// has no gamma matrix carrying the Lorentz port of a vector boson leaving
    /// the subgraph, as for a pseudoscalar or scalar Yukawa insertion.
    NonAxialCurrent,
}

impl fmt::Display for BmhvRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Multiloop(loops) => write!(
                f,
                "it has {loops} loops; only one-loop insertions are qualified"
            ),
            Self::ChiralPropagator => write!(f, "a propagator numerator is chiral"),
            Self::SeveralInsertions(count) => write!(f, "it has {count} chiral vertices"),
            Self::InternalCurrent => {
                write!(f, "the chiral vertex has no current leaving the subgraph")
            }
            Self::SingletLoop => write!(
                f,
                "the chiral vertex lies on a closed (singlet) fermion loop"
            ),
            Self::NonVectorExchange => write!(
                f,
                "the loop is not a fermion line with a vector-boson exchange, whose finite axial renormalization is qualified"
            ),
            Self::NonAxialCurrent => write!(
                f,
                "the chiral vertex is not an axial-vector current gamma^mu gamma5 of a vector boson leaving the subgraph, whose finite axial renormalization is qualified"
            ),
        }
    }
}

/// Why the NDR scheme refuses a chiral UV subgraph.
///
/// ```
/// use gammalooprs::uv::lorentz::NdrRefusal;
///
/// assert!(NdrRefusal::ClosedChiralLoop.to_string().contains("closed fermion loop"));
/// assert!(NdrRefusal::Multiloop(4).to_string().contains("4 loops"));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum NdrRefusal {
    /// A connected chiral component has more than three loops.
    Multiloop(usize),
    /// A chiral factor, or an even number of them, lies on a closed fermion
    /// loop, whose anticommuting trace is inconsistent in `d` dimensions.
    ClosedChiralLoop,
    /// One monomial puts this many chiral factors on one open fermion line.
    MultipleInsertionsOnLine(usize),
    /// A chiral propagator numerator, rather than a vertex insertion.
    ChiralPropagator,
    /// The fermion legs of this vertex are not one incoming and one outgoing
    /// Dirac fermion, so its spinor path is ambiguous.
    UnsupportedFermionFlow(usize),
    /// A chiral factor closes a Dirac trace inside a single vertex, or sits at
    /// a vertex without fermion legs.
    ExplicitClosedChiralTrace,
}

impl fmt::Display for NdrRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Multiloop(loops) => write!(
                f,
                "a connected chiral component has {loops} loops; only one to three loops are qualified"
            ),
            Self::ClosedChiralLoop => write!(
                f,
                "a chiral factor lies on a closed fermion loop, whose anticommuting gamma5 trace is inconsistent; uv.lorentz_scheme = \"ndr_larin\" lowers closed-loop axial currents to Larin's"
            ),
            Self::MultipleInsertionsOnLine(count) => write!(
                f,
                "one monomial has {count} chiral factors on one open fermion line; one is qualified"
            ),
            Self::ChiralPropagator => write!(f, "a propagator numerator is chiral"),
            Self::UnsupportedFermionFlow(vertex) => write!(
                f,
                "vertex {vertex} is not a Dirac bilinear with one incoming and one outgoing fermion"
            ),
            Self::ExplicitClosedChiralTrace => {
                write!(f, "a chiral factor closes a Dirac trace inside one vertex")
            }
        }
    }
}

/// Why the NDR-Larin scheme refuses a chiral UV subgraph.
///
/// ```
/// use gammalooprs::uv::lorentz::{LarinRefusal, NdrRefusal};
///
/// assert!(LarinRefusal::Multiloop(4).to_string().contains("4 loops"));
/// let line = LarinRefusal::Line(NdrRefusal::MultipleInsertionsOnLine(2));
/// assert!(line.to_string().contains("open fermion line"));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LarinRefusal {
    /// An open line or spinor path that the NDR admission refuses.
    Line(NdrRefusal),
    /// A connected component with a closed chiral loop has more than three
    /// loops.
    Multiloop(usize),
    /// Chiral factors on open lines and on closed loops of the same subgraph.
    OpenAndClosedChiral,
    /// One monomial puts this many chiral factors on one closed loop, whose
    /// several Levi-Civita tensors would need a pairing prescription.
    SeveralInsertionsOnLoop(usize),
    /// A closed-loop chiral vertex is not an axial-vector current
    /// `gamma^mu gamma5` of a vector boson leaving the subgraph.
    NonAxialCurrent,
    /// One connected component has this many closed chiral loops, whose
    /// contracted Levi-Civita tensors would need a pairing prescription.
    SeveralChiralLoops(usize),
    /// A boson, or a part of the component that does not leave it, joins two
    /// vertices of the closed chiral loop, other than one gluon: the one-loop
    /// QCD corrections, of which only the gluon between the neighbors of the
    /// axial vertex needs a finite non-singlet `Z_5`, qualified on a loop with
    /// no further color-singlet current. Also a vertex subgraph of such a
    /// loop, cut open, other than this one-loop correction alone.
    CurrentCorrection,
    /// The three-loop connected component around the closed chiral loop has
    /// this superficial degree of divergence, above one: its counterterm may
    /// depend on the loop mass and survive the anomaly-free doublet sum.
    PowerDivergent(i32),
}

impl fmt::Display for LarinRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Line(reason) => reason.fmt(f),
            Self::Multiloop(loops) => write!(
                f,
                "a closed chiral fermion loop lies in a connected component with {loops} loops; one to three loops are qualified"
            ),
            Self::OpenAndClosedChiral => write!(
                f,
                "it has chiral factors on both open fermion lines and closed fermion loops"
            ),
            Self::SeveralInsertionsOnLoop(count) => write!(
                f,
                "one monomial has {count} chiral factors on one closed fermion loop; one is qualified"
            ),
            Self::NonAxialCurrent => write!(
                f,
                "a closed-loop chiral vertex is not an axial-vector current gamma^mu gamma5 of a vector boson leaving the subgraph"
            ),
            Self::SeveralChiralLoops(count) => write!(
                f,
                "one connected component has {count} closed chiral fermion loops, whose contracted Levi-Civita tensors would need a pairing prescription; one is qualified"
            ),
            Self::CurrentCorrection => write!(
                f,
                "it corrects the current of a closed chiral fermion loop beyond one loop of QCD, or by one gluon across the axial vertex of a loop with a further current; only the finite non-singlet Z_5 of the one-loop gluon across a singlet current is qualified"
            ),
            Self::PowerDivergent(degree) => write!(
                f,
                "the three-loop component around a closed chiral fermion loop has degree of divergence {degree}, whose counterterm may depend on the loop mass; at most one is qualified"
            ),
        }
    }
}

/// Refusals of the Lorentz-scheme layer, distinguishable by callers and tests.
///
/// ```
/// use gammalooprs::uv::lorentz::{BmhvRefusal, LorentzError};
///
/// let error = LorentzError::UnsupportedBmhvInsertion {
///     subgraph: "{1,2}".into(),
///     graph: "GL0".into(),
///     reason: BmhvRefusal::SingletLoop,
/// };
/// assert!(error.to_string().contains("singlet"));
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum LorentzError {
    /// The conventional scheme has no `gamma5` prescription.
    #[error(
        "Cannot analytically integrate UV subgraph {subgraph} of graph '{graph}': {source_location} contains {symbol}. Gamma5 and chiral projectors are unsupported in d-dimensional analytic UV numerator algebra under the conventional Lorentz scheme; uv.lorentz_scheme = \"ndr\" admits chiral factors on open fermion lines of one- to three-loop subgraphs, uv.lorentz_scheme = \"ndr_larin\" also admits closed-loop axial currents of one- to three-loop singlet subgraphs, and uv.lorentz_scheme = \"bmhv\" admits one-loop non-singlet axial insertions."
    )]
    ConventionalChiral {
        subgraph: String,
        graph: String,
        source_location: ChiralSource,
        symbol: String,
    },
    /// The BMHV scheme does not qualify this chiral subgraph.
    #[error(
        "The BMHV Lorentz scheme cannot analytically integrate UV subgraph {subgraph} of graph '{graph}': {reason}"
    )]
    UnsupportedBmhvInsertion {
        subgraph: String,
        graph: String,
        reason: BmhvRefusal,
    },
    /// The NDR scheme does not qualify this chiral subgraph.
    #[error(
        "The NDR Lorentz scheme cannot analytically integrate UV subgraph {subgraph} of graph '{graph}': {reason}"
    )]
    UnsupportedNdrInsertion {
        subgraph: String,
        graph: String,
        reason: NdrRefusal,
    },
    /// The NDR-Larin scheme does not qualify this chiral subgraph.
    #[error(
        "The NDR-Larin Lorentz scheme cannot analytically integrate UV subgraph {subgraph} of graph '{graph}': {reason}"
    )]
    UnsupportedNdrLarinInsertion {
        subgraph: String,
        graph: String,
        reason: LarinRefusal,
    },
}

/// The algebra of one analytically integrated UV subgraph, resolved from
/// [`UvLorentzScheme`] and the subgraph's chiral content.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum LorentzCtx {
    /// One `d`-dimensional space and Idenso's default Dirac algebra.
    Conventional,
    /// Chiral factors on open fermion lines, with anticommuting `gamma5`.
    Ndr,
    /// Axial-vector currents on closed fermion loops, lowered to Idenso's
    /// typed Larin current and reduced with Idenso's Larin algebra.
    ClosedLarin,
    /// The one-loop gluon correction of the axial-vector current of a fermion
    /// loop that the complete graph closes, cut open from that loop: reduced
    /// with the current of [`Self::ClosedLarin`], in which the enclosing
    /// subgraph reinserts its counterterm, and with Larin's finite non-singlet
    /// renormalization.
    LarinCurrentVertex,
    /// A qualified one-loop non-singlet axial insertion in the BMHV scheme.
    BmhvAxial(BmhvSpaces),
}

impl LorentzCtx {
    /// The chiral symbols that select a `gamma5` prescription.
    fn chiral_symbols() -> [Symbol; 6] {
        [
            AGS.gamma5, AGS.projm, AGS.projp, UFO.gamma5, UFO.projm, UFO.projp,
        ]
    }

    /// The BMHV spaces of GammaLoop: full dimension `d` and hatted dimension `dh`.
    pub(crate) fn bmhv_spaces() -> BmhvSpaces {
        BmhvSpaces::new(GS.dim, GS.dim_hat).expect("d and dh are distinct symbols")
    }

    /// Resolve the algebra of `subgraph`, inspecting its original propagator
    /// and vertex factors before multiplication, zero-sector pruning or Dirac
    /// simplification can hide a `gamma5` pair. Cograph factors and
    /// external-state projectors are outside the integral. In a nested forest
    /// `subgraph` is the complete current subgraph, so a child's chiral vertex
    /// is inspected once, in its enclosing fermion paths, rather than through
    /// its reinserted counterterm. The selected `cutkosky_cuts` of a
    /// forward-scattering graph tell its final-state fermion lines from the
    /// closed loops of its amplitudes.
    ///
    /// # Errors
    ///
    /// [`LorentzError::ConventionalChiral`] for a chiral factor under the
    /// conventional scheme, [`LorentzError::UnsupportedNdrInsertion`],
    /// [`LorentzError::UnsupportedNdrLarinInsertion`] and
    /// [`LorentzError::UnsupportedBmhvInsertion`] for a chiral subgraph that
    /// NDR, NDR-Larin or BMHV does not qualify.
    pub(crate) fn resolve(
        scheme: UvLorentzScheme,
        graph: &Graph,
        subgraph: &SuBitGraph,
        cutkosky_cuts: &[SuBitGraph],
    ) -> Result<Self, LorentzError> {
        let chiral = |numerator: &Atom| {
            Self::chiral_symbols()
                .into_iter()
                .find(|symbol| numerator.contains_symbol(*symbol))
        };
        let edges = graph
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .filter_map(|(_, edge, data)| {
                chiral(data.data.num.value.expression())
                    .map(|symbol| (ChiralSource::Edge(edge.0), symbol))
            });
        let vertices = graph
            .underlying
            .iter_nodes_of(subgraph)
            .filter_map(|(vertex, _, data)| {
                chiral(data.num.value.expression())
                    .map(|symbol| (ChiralSource::Vertex(vertex.0), symbol))
            });
        let sources = edges.chain(vertices).collect::<Vec<_>>();
        let Some(&(first, symbol)) = sources.first() else {
            return Ok(Self::Conventional);
        };
        let chiral_propagator = sources
            .iter()
            .any(|(source, _)| matches!(source, ChiralSource::Edge(_)));
        let chiral_vertices = || {
            sources
                .iter()
                .filter_map(|(source, _)| match source {
                    ChiralSource::Vertex(vertex) => Some(NodeIndex(*vertex)),
                    ChiralSource::Edge(_) => None,
                })
                .collect::<BTreeSet<_>>()
        };
        match scheme {
            UvLorentzScheme::Conventional => Err(LorentzError::ConventionalChiral {
                subgraph: subgraph.string_label(),
                graph: graph.name.clone(),
                source_location: first,
                symbol: symbol.get_name().to_owned(),
            }),
            UvLorentzScheme::Ndr => if chiral_propagator {
                Err(NdrRefusal::ChiralPropagator)
            } else {
                fermion_lines::admit_ndr(graph, subgraph, &chiral_vertices())
            }
            .map(|()| Self::Ndr)
            .map_err(|reason| LorentzError::UnsupportedNdrInsertion {
                subgraph: subgraph.string_label(),
                graph: graph.name.clone(),
                reason,
            }),
            UvLorentzScheme::NdrLarin => if chiral_propagator {
                Err(LarinRefusal::Line(NdrRefusal::ChiralPropagator))
            } else {
                fermion_lines::admit_ndr_larin(graph, subgraph, &chiral_vertices(), cutkosky_cuts)
            }
            .map(|lines| match lines {
                ChiralLines::Open => Self::Ndr,
                ChiralLines::ClosedCurrentVertex => Self::LarinCurrentVertex,
                ChiralLines::Closed => Self::ClosedLarin,
            })
            .map_err(|reason| LorentzError::UnsupportedNdrLarinInsertion {
                subgraph: subgraph.string_label(),
                graph: graph.name.clone(),
                reason,
            }),
            UvLorentzScheme::Bmhv => {
                Self::admit_bmhv(graph, subgraph, first, sources.len(), chiral_propagator)
                    .map(|()| Self::BmhvAxial(Self::bmhv_spaces()))
                    .map_err(|reason| LorentzError::UnsupportedBmhvInsertion {
                        subgraph: subgraph.string_label(),
                        graph: graph.name.clone(),
                        reason,
                    })
            }
        }
    }

    /// Qualify a BMHV subgraph with chiral factors at `first` and `count - 1`
    /// further sources: one loop, one chiral vertex that is an axial-vector
    /// current leaving the subgraph, on a fermion line with a vector exchange.
    fn admit_bmhv(
        graph: &Graph,
        subgraph: &SuBitGraph,
        first: ChiralSource,
        count: usize,
        chiral_propagator: bool,
    ) -> Result<(), BmhvRefusal> {
        let loops = graph.n_loops(subgraph);
        if loops != 1 {
            return Err(BmhvRefusal::Multiloop(loops));
        }
        if chiral_propagator {
            return Err(BmhvRefusal::ChiralPropagator);
        }
        if count != 1 {
            return Err(BmhvRefusal::SeveralInsertions(count));
        }
        let (vertex, mut hedges, _) = graph
            .underlying
            .iter_nodes_of(subgraph)
            .find(|(vertex, _, _)| ChiralSource::Vertex(vertex.0) == first)
            .expect("the chiral vertex belongs to the subgraph");
        if hedges.all(|hedge| subgraph.includes(&hedge)) {
            return Err(BmhvRefusal::InternalCurrent);
        }
        let model = &graph.model;
        let (fermions, bosons): (Vec<_>, Vec<_>) = graph
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, _, data)| data.data)
            .partition(|edge| edge.particle.is_fermion(model));
        if bosons.is_empty() {
            return Err(BmhvRefusal::SingletLoop);
        }
        // The finite restoration assumes a vectorially coupled vector-boson
        // exchange in Feynman gauge.
        if fermions.is_empty() || !bosons.iter().all(|edge| Self::is_vector(edge, model)) {
            return Err(BmhvRefusal::NonVectorExchange);
        }
        // The restoration -4 R_A is the Ward identity of an axial-vector
        // current.
        if !Self::is_axial_current(graph, subgraph, vertex) {
            return Err(BmhvRefusal::NonAxialCurrent);
        }
        Ok(())
    }

    /// Whether every chiral monomial of the numerator of `vertex` is an
    /// axial-vector current, read from its Dirac structure: a gamma matrix
    /// whose Lorentz index is the port of a vector boson leaving `subgraph`.
    fn is_axial_current(graph: &Graph, subgraph: &SuBitGraph, vertex: NodeIndex) -> bool {
        let model = &graph.model;
        let Some((_, hedges, data)) = graph
            .underlying
            .iter_nodes_of(subgraph)
            .find(|(node, _, _)| *node == vertex)
        else {
            return false;
        };
        let ports = hedges
            .filter(|hedge| !subgraph.includes(hedge))
            .filter(|hedge| Self::is_vector(&graph[graph.underlying[hedge]], model))
            .filter_map(|hedge| u16::try_from(hedge.0).ok())
            .collect::<BTreeSet<_>>();
        let minkowski = LibraryRep::from(Minkowski {}).symbol();
        let carries_current = |term: AtomView<'_>| {
            let mut current = false;
            term.visitor(&mut |node| {
                if let AtomView::Fun(gamma) = node
                    && gamma.get_symbol() == AGS.gamma
                    && gamma.get_nargs() == 3
                    && let AtomView::Fun(lorentz) = gamma.get(2)
                    && lorentz.get_symbol() == minkowski
                    && let Some(index) = lorentz.iter().last()
                    && let Ok(Aind::Hedge(hedge, _)) = Aind::try_from(index)
                {
                    current |= ports.contains(&hedge);
                }
                !current
            });
            current
        };
        let is_chiral = |term: &AtomView<'_>| {
            Self::chiral_symbols()
                .into_iter()
                .any(|symbol| term.contains_symbol(symbol))
        };
        let numerator = data.num.value.expression().expand();
        match numerator.as_view() {
            AtomView::Add(sum) => sum.iter().filter(is_chiral).all(carries_current),
            term => carries_current(term),
        }
    }

    /// Whether `edge` carries a vector boson of `model`.
    fn is_vector(edge: &Edge, model: &Model) -> bool {
        model
            .particle_by_id(edge.particle.particle())
            .is_ok_and(|particle| particle.is_vector())
    }

    /// Whether `edge` carries a gluon of `model`, a color-octet vector.
    fn is_gluon(edge: &Edge, model: &Model) -> bool {
        model
            .particle_by_id(edge.particle.particle())
            .is_ok_and(|particle| particle.is_vector() && particle.color.abs() == 8)
    }

    /// The finite non-singlet axial renormalization of a one-loop BMHV or
    /// Larin vertex subgraph, as an addend to its integrated counterterm, given
    /// the `1/epsilon` residue of that counterterm.
    ///
    /// The renormalized current is `Z_5^{ns} Z_5^{MS} J_5` with
    /// `Z_5^{ns} = 1 - 4 C_F alpha_s/(4 pi)`, which restores the anticommuting
    /// Ward identity `d_mu J^mu_5 = 2 m P`. For the qualified one-loop vertex
    /// with a vector exchange (QCD: the Feynman-gauge MS-bar residue of the axial part is
    /// `R_A = C_F alpha_s/(4 pi)` times the tree insertion), the restoration is
    /// `-4 R_A`. Equivalently, the BMHV Dirac factor `(2 - dh)^2` of the axial
    /// vertex differs from the anticommuting `(2 + dh)^2` by `-8 dh`, which turns
    /// the pole into exactly `+4 R_A` at order `epsilon^0`. Larin's current has
    /// the same factor, `(6 - d)^2 = (2 - dh)^2` from the two contractions of
    /// its three antisymmetrized gamma matrices, and the same `Z_5^{ns}` at
    /// one loop.
    ///
    /// The axial part of a BMHV residue keeps the `gamma5` of each term and the
    /// `+-gamma5/2` of a chiral projector `P+-` (the BMHV canonical form has at
    /// most one per term). The axial part of a [`Self::LarinCurrentVertex`] residue is its
    /// terms with the Levi-Civita tensor of Larin's current, whose vector
    /// monomials have none; the restored counterterm thus stays in the
    /// representation in which the enclosing closed trace reads the vertex. The
    /// conventional scheme returns zero, and so does NDR: its
    /// anticommuting `gamma5` already satisfies the Ward identity, so
    /// `Z_5^{ns} = 1` at every admitted loop order. A closed Larin loop also
    /// returns zero: the restoration of a gluon across its current belongs to
    /// that vertex subgraph alone, while its overall MS-bar pole and the finite
    /// singlet renormalization `Z_5^s` (at two loops
    /// `3 C_F T_R / 4 (alpha_s / (2 pi))^2` per flavour,
    /// hep-ph/0504190) do not depend on the loop mass, so they cancel in the
    /// anomaly-free doublet sums for which the scheme is qualified.
    pub(crate) fn restore_axial_ward_identity(&self, residue: &Atom) -> Atom {
        let (axial, marker) = match self {
            Self::Conventional | Self::Ndr | Self::ClosedLarin => return Atom::Zero,
            Self::LarinCurrentVertex => (residue.expand(), *EPSILON_SYMBOL),
            Self::BmhvAxial(_) => {
                let gamma5 = function!(AGS.gamma5, W_.x_, W_.y_);
                let axial = residue
                    .replace(function!(AGS.projp, W_.x_, W_.y_))
                    .with(&gamma5 / Atom::num(2))
                    .replace(function!(AGS.projm, W_.x_, W_.y_))
                    .with(-&gamma5 / Atom::num(2))
                    .expand();
                (axial, AGS.gamma5)
            }
        };
        let axial_terms = match axial.as_view() {
            AtomView::Add(sum) => sum
                .iter()
                .filter(|term| term.contains_symbol(marker))
                .map(|term| term.to_owned())
                .collect::<Vec<_>>(),
            view => [view.to_owned()]
                .into_iter()
                .filter(|term| term.contains_symbol(marker))
                .collect(),
        };
        Atom::num(-4) * Atom::add_many(&axial_terms)
    }

    /// The Dirac algebra of the analytic UV numerator.
    pub(crate) fn gamma_settings(&self) -> GammaSimplifySettings {
        match self {
            Self::Conventional => GammaSimplifySettings::canonical(),
            Self::Ndr => GammaSimplifySettings::canonical().with_scheme(GammaScheme::Ndr),
            Self::ClosedLarin | Self::LarinCurrentVertex => {
                GammaSimplifySettings::canonical().with_scheme(GammaScheme::Larin)
            }
            Self::BmhvAxial(spaces) => {
                GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))
            }
        }
    }

    /// Lower the closed-loop axial currents of a [`Self::ClosedLarin`] or
    /// [`Self::LarinCurrentVertex`] integrand to Idenso's typed Larin current
    /// `J^mu = epsilon(mu, a, b, c) gamma^a gamma^b gamma^c / 6`, before the Dirac algebra closes the loop
    /// into a cyclic trace and can no longer tell which gamma matrix belongs to
    /// the vertex.
    ///
    /// Chiral projectors become `(1 +- gamma5) / 2`, so the vector part of the
    /// vertex is kept unchanged. A `gamma^mu gamma5` pair whose `mu` is an
    /// open Lorentz port of the integrand, as admitted from the vertex's Dirac
    /// structure, becomes `J^mu` with the same spinor row and column, and
    /// `gamma5 gamma^mu` becomes `-J^mu`. Both agree with the original product
    /// in four dimensions, so the coupling, its normalization, the fermion
    /// orientation and the model's Levi-Civita phase are preserved; only the
    /// `d`-dimensional continuation is Larin's. The four-dimensional local
    /// counterterms keep the original vertex. Any other `gamma5` is reduced as
    /// Larin's pseudoscalar four-form by the subgraph algebra. Other contexts
    /// return the integrand unchanged.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn lower_closed_axial_currents(
        &self,
        integrand: &SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        if !matches!(self, Self::ClosedLarin | Self::LarinCurrentVertex) {
            return Ok(integrand.clone());
        }
        let current = Self::larin_current_head()?;
        let minkowski = LibraryRep::from(Minkowski {}).symbol();
        let ports = integrand
            .structure()
            .logical_slots()
            .iter()
            .map(|slot| slot.to_atom())
            .filter(|port| matches!(port.as_view(), AtomView::Fun(rep) if rep.get_symbol() == minkowski))
            .collect::<Vec<_>>();
        let port = W_
            .c_
            .filter(move |index| ports.iter().any(|port| port.as_view() == index));
        let identity = function!(ETS.metric, W_.x_, W_.y_);
        let gamma5 = function!(AGS.gamma5, W_.x_, W_.y_);
        let lowered = integrand
            .expression()
            .replace(function!(AGS.projp, W_.x_, W_.y_))
            .with((&identity + &gamma5) / Atom::num(2))
            .replace(function!(AGS.projm, W_.x_, W_.y_))
            .with((&identity - &gamma5) / Atom::num(2))
            .expand_in(Atom::var(AGS.gamma5))
            .replace(
                function!(AGS.gamma, W_.a_, W_.x_, W_.c_) * function!(AGS.gamma5, W_.x_, W_.b_),
            )
            .when(port.clone())
            .with(function!(current, W_.a_, W_.b_, W_.c_))
            .replace(
                function!(AGS.gamma5, W_.a_, W_.x_) * function!(AGS.gamma, W_.x_, W_.b_, W_.c_),
            )
            .when(port)
            .with(-function!(current, W_.a_, W_.b_, W_.c_));
        Ok(integrand.with_checked_expression(lowered)?)
    }

    /// The head of Idenso's typed Larin axial current, whose leaf carries the
    /// spinor row, the spinor column and the Lorentz slot of the current.
    fn larin_current_head() -> Result<Symbol> {
        let current = Larin::axial_current(GS.dim.into())?;
        match current.expression().as_view() {
            AtomView::Fun(leaf) if leaf.get_nargs() == 3 => Ok(leaf.get_symbol()),
            leaf => Err(eyre!(
                "Idenso's Larin axial current is not a rank-three leaf: {leaf}"
            )),
        }
    }

    /// Bar the open Lorentz ports of a BMHV numerator: every free
    /// `mink(d, mu)` becomes `PiBar(mink(d, mu), mink(4, x)) [...]_x`, so the
    /// physical current is four-dimensional while its port is unchanged. The
    /// identity under [`Self::project_physical_ports`] restores `mu`.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn bar_open_ports(
        &self,
        integrand: &SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        let Self::BmhvAxial(_) = self else {
            return Ok(integrand.clone());
        };
        let full = LibraryRep::from(Minkowski {});
        let dummies = SymbolicTensor::<IndexedStructure>::reserved_dummies([integrand]);
        let mut expression = integrand.expression().clone();
        for slot in integrand.structure().logical_slots() {
            let port = slot.to_atom();
            let mut slots = SlotMatcher::default();
            let SlotMatch::Explicit(explicit) = slots.classify(port.as_view()) else {
                continue;
            };
            let representation = explicit.representation();
            if representation.head() != full.symbol()
                || explicit.dimension() != Atom::var(GS.dim).as_view()
            {
                continue;
            }
            let barred = full.to_symbolic([Atom::num(4), dummies.fresh_index().to_atom()]);
            expression = expression
                .replace(port.to_pattern())
                .with(barred.to_pattern())
                * FunctionBuilder::new(BMHV.bar)
                    .add_arg(&port)
                    .add_arg(&barred)
                    .finish();
        }
        Ok(integrand.with_checked_expression(expression)?)
    }

    /// Write the barred and hatted components of every loop momentum through
    /// its full components and the embedding tensors,
    /// [`BmhvSpaces::embed_in_full_space`], so that Vakint's `d`-dimensional
    /// angular projection sees full vectors only. The BMHV algebra after the
    /// projection closes the embeddings into `gbar`, `ghat` and the tag `dh`.
    ///
    /// # Errors
    ///
    /// Propagates embedding and tensor-interface failures.
    pub(crate) fn embed_loop_momenta(
        &self,
        integrand: &SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        let Self::BmhvAxial(spaces) = self else {
            return Ok(integrand.clone());
        };
        let minkowski = LibraryRep::from(Minkowski {});
        let full = minkowski.to_symbolic([Atom::var(GS.dim)]);
        let hat_dimension = Atom::var(GS.dim_hat);
        let mut vectors = Vec::new();
        integrand.expression().visitor(&mut |node| {
            if let AtomView::Fun(vector) = node
                && [GS.emr_mom, GS.loop_mom].contains(&vector.get_symbol())
                && let Some(AtomView::Fun(representation)) = vector.iter().last()
                && representation.get_symbol() == minkowski.symbol()
                && representation.get_nargs() > 0
                && (representation.get(0) == Atom::num(4).as_view()
                    || representation.get(0) == hat_dimension.as_view())
            {
                let compact_full = FunctionBuilder::new(vector.get_symbol())
                    .add_args(vector.iter().take(vector.get_nargs() - 1))
                    .add_arg(&full)
                    .finish();
                if !vectors.contains(&compact_full) {
                    vectors.push(compact_full);
                }
            }
            true
        });
        if vectors.is_empty() {
            return Ok(integrand.clone());
        }
        let partial = SymbolicTensor::<PartialStructure>::from(integrand.clone());
        Ok(spaces
            .embed_in_full_space(&partial, vectors)?
            .try_into_indexed()?)
    }

    /// Undo [`Self::bar_open_ports`] after the BMHV algebra: in every term,
    /// each `PiBar(mink(d, mu), mink(4, x))` identifies `x` with the port `mu`.
    /// Every contraction is closed by then, so this is the physical projection
    /// of the open ports.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn project_physical_ports(
        &self,
        integrand: &SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        let Self::BmhvAxial(_) = self else {
            return Ok(integrand.clone());
        };
        let expanded = integrand.expression().expand();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect::<Vec<_>>(),
            view => vec![view.to_owned()],
        };
        let projected = terms.into_iter().map(|mut term| {
            // Each port's dummy is local to its term after the algebra
            // renamed dummies, so identify the ports term by term.
            while let Some((embedding, port, barred)) = Self::first_bar_embedding(&term) {
                term = term
                    .replace(embedding.to_pattern())
                    .with(Atom::one())
                    .replace(barred.to_pattern())
                    .with(port.to_pattern());
            }
            term
        });
        Ok(integrand.with_checked_expression(Atom::add_many(projected))?)
    }

    /// The first `PiBar(full, barred)` factor of `term` and its two ports.
    fn first_bar_embedding(term: &Atom) -> Option<(Atom, Atom, Atom)> {
        let mut found = None;
        term.visitor(&mut |node| {
            if found.is_none()
                && let AtomView::Fun(function) = node
                && function.get_symbol() == BMHV.bar
                && function.get_nargs() == 2
            {
                found = Some((
                    node.to_owned(),
                    function.get(0).to_owned(),
                    function.get(1).to_owned(),
                ));
            }
            found.is_none()
        });
        found
    }
}
