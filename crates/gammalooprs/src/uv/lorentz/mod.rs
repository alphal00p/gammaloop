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
//!   axial triangle and the two-loop singlet vertex that encloses it. The
//!   integrated counterterm is the MS-bar subtraction of the Larin-continued
//!   numerator, with no finite singlet renormalization: the singlet pole and
//!   finite `Z_5^s` restoration of a closed loop are independent of its mass
//!   and cancel in every anomaly-free doublet sum, the qualified use.

mod bmhv;
mod fermion_lines;
mod larin;
mod levi_civita;
#[cfg(test)]
pub(in crate::uv) mod tests;

use std::collections::BTreeSet;
use std::fmt;

use bincode_trait_derive::{Decode, Encode};
use eyre::Result;
use feynkit_graph::symbols::lorentz_spaces;
use idenso::dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::NodeIndex;
use linnet::half_edge::subgraph::{Inclusion, SuBitGraph, SubSetLike};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::structure::IndexedStructure;
use spenso::structure::representation::{LibraryRep, Minkowski};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use thiserror::Error;

use self::fermion_lines::ChiralLines;
pub(crate) use self::levi_civita::distribute_levi_civita_vectors;
use crate::graph::{Edge, Graph};
use crate::model::Model;
use crate::numerator::aind::Aind;
use crate::numerator::ufo::UFO;

/// Lorentz and Dirac scheme of analytically integrated UV subgraphs.
///
/// ```
/// use gammalooprs::uv::UVgenerationSettings;
/// use gammalooprs::uv::lorentz::UvLorentzScheme;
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
    Ndr,
    /// NDR on open fermion lines and Larin's axial current on the closed
    /// fermion loops of one- and two-loop singlet subgraphs, without a finite
    /// singlet renormalization; qualified for anomaly-free doublet sums.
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
///
/// ```
/// use gammalooprs::uv::lorentz::ChiralSource;
///
/// assert_eq!(ChiralSource::Edge(2).to_string(), "edge 2");
/// assert_eq!(ChiralSource::Vertex(5).to_string(), "vertex 5");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
///
/// ```
/// use gammalooprs::uv::lorentz::BmhvRefusal;
///
/// assert!(BmhvRefusal::SingletLoop.to_string().contains("singlet"));
/// assert!(BmhvRefusal::Multiloop(2).to_string().contains("2 loops"));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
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
    /// The fermion and ghost legs of this vertex are not the two ends of one line, as at a
    /// four-fermion contact.
    Contact(usize),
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
            Self::Contact(vertex) => write!(
                f,
                "the fermion and ghost legs of vertex {vertex} are not the two ends of one line; the finite axial renormalization of one fermion line is qualified"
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
/// assert!(LarinRefusal::Multiloop(3).to_string().contains("3 loops"));
/// let line = LarinRefusal::Line(NdrRefusal::MultipleInsertionsOnLine(2));
/// assert!(line.to_string().contains("open fermion line"));
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum LarinRefusal {
    /// An open line or spinor path that the NDR admission refuses.
    Line(NdrRefusal),
    /// A connected component with a closed chiral loop has more than two loops.
    Multiloop(usize),
    /// Chiral factors on open lines and on closed loops of the same subgraph.
    OpenAndClosedChiral,
    /// One monomial puts this many chiral factors on one closed loop, whose
    /// several Levi-Civita tensors would need a pairing prescription.
    SeveralInsertionsOnLoop(usize),
    /// A closed-loop chiral vertex is not an axial-vector current
    /// `gamma^mu gamma5` of a vector boson leaving the subgraph.
    NonAxialCurrent,
    /// A boson joins two vertices of the closed chiral loop: a correction to
    /// the closed current that needs Larin's finite non-singlet `Z_5`.
    CurrentCorrection,
}

impl fmt::Display for LarinRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Line(reason) => reason.fmt(f),
            Self::Multiloop(loops) => write!(
                f,
                "a closed chiral fermion loop lies in a connected component with {loops} loops; one and two loops are qualified"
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
            Self::CurrentCorrection => write!(
                f,
                "a boson joins two vertices of a closed chiral fermion loop, whose current correction needs the finite non-singlet Z_5"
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
#[derive(Debug, Clone, PartialEq, Eq, Hash, Error)]
pub enum LorentzError {
    /// The conventional scheme has no `gamma5` prescription.
    #[error(
        "Cannot analytically integrate UV subgraph {subgraph} of graph '{graph}': {source_location} contains {symbol}. Gamma5 and chiral projectors are unsupported in d-dimensional analytic UV numerator algebra under the conventional Lorentz scheme; uv.lorentz_scheme = \"ndr\" admits chiral factors on open fermion lines of one- to three-loop subgraphs, uv.lorentz_scheme = \"ndr_larin\" also admits closed-loop axial currents of one- and two-loop singlet subgraphs, and uv.lorentz_scheme = \"bmhv\" admits one-loop non-singlet axial insertions."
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
    #[cfg(test)]
    pub(crate) fn bmhv_spaces() -> BmhvSpaces {
        lorentz_spaces()
    }

    /// Resolve the algebra of `subgraph`, inspecting its original propagator
    /// and vertex factors before multiplication, zero-sector pruning or Dirac
    /// simplification can hide a `gamma5` pair. Cograph factors and
    /// external-state projectors are outside the integral. In a nested forest
    /// `subgraph` is the complete current subgraph, so a child's chiral vertex
    /// is inspected once, in its enclosing fermion paths, rather than through
    /// its reinserted counterterm.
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
                fermion_lines::admit_ndr_larin(graph, subgraph, &chiral_vertices())
            }
            .map(|lines| match lines {
                ChiralLines::Open => Self::Ndr,
                ChiralLines::Closed => Self::ClosedLarin,
            })
            .map_err(|reason| LorentzError::UnsupportedNdrLarinInsertion {
                subgraph: subgraph.string_label(),
                graph: graph.name.clone(),
                reason,
            }),
            UvLorentzScheme::Bmhv => {
                bmhv::admit(graph, subgraph, first, sources.len(), chiral_propagator)
                    .map(|()| Self::BmhvAxial(lorentz_spaces()))
                    .map_err(|reason| LorentzError::UnsupportedBmhvInsertion {
                        subgraph: subgraph.string_label(),
                        graph: graph.name.clone(),
                        reason,
                    })
            }
        }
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

    /// Whether this context requires extracting the `1/epsilon` residue for
    /// [`Self::restore_axial_ward_identity`].
    pub(crate) fn needs_axial_ward_restoration(&self) -> bool {
        matches!(self, Self::BmhvAxial(_))
    }

    /// The finite non-singlet axial renormalization of a BMHV subgraph, as an
    /// addend to its integrated counterterm, given the `1/epsilon` residue of
    /// that counterterm.
    ///
    /// The renormalized current is `Z_5^{ns} Z_5^{MS} J_5` with
    /// `Z_5^{ns} = 1 - 4 C_F alpha_s/(4 pi)`, which restores the anticommuting
    /// Ward identity `d_mu J^mu_5 = 2 m P`. For the qualified one-loop vertex
    /// with a vector exchange (QCD: the Feynman-gauge MS-bar residue of the
    /// axial part is `R_A = C_F alpha_s/(4 pi)` times the tree insertion), the
    /// restoration is `-4 R_A`. Equivalently, the BMHV Dirac factor `(2 - dh)^2`
    /// of the axial vertex differs from the anticommuting `(2 + dh)^2` by
    /// `-8 dh`, which turns the pole into exactly `+4 R_A` at order `epsilon^0`.
    ///
    /// Other contexts return zero: NDR already satisfies the anticommuting Ward
    /// identity (`Z_5^{ns} = 1`), and for a closed Larin loop the MS-bar pole
    /// and finite `Z_5^s` are mass-independent and cancel in anomaly-free
    /// doublet sums.
    pub(crate) fn restore_axial_ward_identity(&self, residue: &Atom) -> Atom {
        match self {
            Self::BmhvAxial(_) => bmhv::restore_axial_ward_identity(residue),
            Self::Conventional | Self::Ndr | Self::ClosedLarin => Atom::Zero,
        }
    }

    /// The Dirac algebra of the analytic UV numerator.
    pub(crate) fn gamma_settings(&self) -> GammaSimplifySettings {
        match self {
            Self::Conventional => GammaSimplifySettings::canonical(),
            Self::Ndr => GammaSimplifySettings::canonical().with_scheme(GammaScheme::Ndr),
            Self::ClosedLarin => GammaSimplifySettings::canonical().with_scheme(GammaScheme::Larin),
            Self::BmhvAxial(spaces) => {
                GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(*spaces))
            }
        }
    }

    /// Lower the closed-loop axial currents of a [`Self::ClosedLarin`]
    /// integrand to Idenso's typed Larin current `J^mu = epsilon(mu, a, b, c)
    /// gamma^a gamma^b gamma^c / 6` before the Dirac algebra closes the loop
    /// into a cyclic trace. Other contexts return `integrand` unchanged.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn lower_closed_axial_currents(
        &self,
        integrand: SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        match self {
            Self::ClosedLarin => larin::lower_closed_axial_currents(integrand),
            Self::Conventional | Self::Ndr | Self::BmhvAxial(_) => Ok(integrand),
        }
    }

    /// Bar the open Lorentz ports of a BMHV numerator: every free
    /// `mink(d, mu)` becomes `proj(mink(d, mu), mink(slice(d, 0, 4), x)) [...]_x`,
    /// so the physical current is four-dimensional while its port is unchanged.
    /// Other contexts return `integrand` unchanged.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn bar_open_ports(
        &self,
        integrand: SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        match self {
            Self::BmhvAxial(spaces) => bmhv::bar_open_ports(*spaces, integrand),
            Self::Conventional | Self::Ndr | Self::ClosedLarin => Ok(integrand),
        }
    }

    /// Write the barred and hatted components of every loop momentum through
    /// its full components and the embedding tensors so that Vakint's
    /// `d`-dimensional angular projection sees full vectors only.
    ///
    /// # Errors
    ///
    /// Propagates embedding and tensor-interface failures.
    pub(crate) fn embed_loop_momenta(
        &self,
        integrand: &SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        match self {
            Self::BmhvAxial(spaces) => bmhv::embed_loop_momenta(*spaces, integrand),
            Self::Conventional | Self::Ndr | Self::ClosedLarin => Ok(integrand.clone()),
        }
    }

    /// Undo [`Self::bar_open_ports`] after the BMHV algebra closes the
    /// embeddings, restoring open ports in both indexed and compacted vector
    /// spellings. Other contexts return `integrand` unchanged.
    ///
    /// # Errors
    ///
    /// Propagates tensor-interface failures.
    pub(crate) fn project_physical_ports(
        &self,
        integrand: SymbolicTensor<IndexedStructure>,
    ) -> Result<SymbolicTensor<IndexedStructure>> {
        match self {
            Self::BmhvAxial(spaces) => bmhv::project_physical_ports(*spaces, integrand),
            Self::Conventional | Self::Ndr | Self::ClosedLarin => Ok(integrand),
        }
    }
}
