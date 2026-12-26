use std::hash::{Hash, Hasher};

use gammaloop_tracing_filter::LogMessage;
use linnet::half_edge::{
    HedgeGraph,
    subgraph::{Inclusion, InternalSubGraph, SuBitGraph, SubSetLike},
};
use tracing::debug;

use crate::{
    graph::{LMBext, LoopMomentumBasis, cuts::CutSet},
    uv::{ApproximationType, UltravioletGraph},
};

/// A divergent subgraph whose loop-momentum basis cannot be built. It has no
/// counterterm without one, so the graph is refused; it is never read as
/// convergent.
///
/// ```
/// use gammalooprs::uv::DivergentWithoutBasis;
///
/// let refusal = DivergentWithoutBasis {
///     graph: "bubble".into(),
///     lines: vec![2, 3],
///     dod: 2,
///     reason: "no basis".into(),
/// };
/// assert!(refusal.to_string().starts_with("DivergentWithoutBasis: graph bubble"));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error(
    "DivergentWithoutBasis: graph {graph}: the subgraph of the lines {lines:?} is divergent (degree {dod}) and has no loop-momentum basis: {reason}"
)]
pub struct DivergentWithoutBasis {
    pub graph: String,
    /// The internal lines of the subgraph.
    pub lines: Vec<usize>,
    pub dod: i32,
    /// The error of the basis.
    pub reason: String,
}

/// A divergent union of disjoint loops that the forest cannot write as the
/// product of the counterterms of its parts, because a rule of the prescription
/// leaves a part unsubtracted. The union has no basis of its own to be expanded
/// on: a line between two parts is an external line of both, and the basis
/// keeps its momentum in one of them only. So the graph is refused.
///
/// ```
/// use gammalooprs::uv::UnionNotFactorized;
///
/// let refusal = UnionNotFactorized {
///     graph: "ring".into(),
///     lines: vec![3, 4, 7, 8],
/// };
/// assert!(refusal.to_string().starts_with("UnionNotFactorized: graph ring"));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error(
    "UnionNotFactorized: graph {graph}: the union of disjoint loops with the lines {lines:?} is subtracted, but one of its parts is not"
)]
pub struct UnionNotFactorized {
    pub graph: String,
    /// The internal lines of the union.
    pub lines: Vec<usize>,
}

#[derive(Clone, Debug, Eq)]
pub struct Spinney {
    pub subgraph: InternalSubGraph,
    components: Vec<SuBitGraph>,
    pub dod: i32,
    pub lmb: LoopMomentumBasis,
    pub renormalization_scheme: ApproximationType,
    max_comp_loop_count: usize,
}

impl LogMessage for Spinney {
    fn log_display(&self) -> String {
        format!(
            "Spinney {{ dod: {}, components: {}, max_comp_loop_count: {},subgraph: {} }}",
            self.dod,
            self.components.len(),
            self.max_comp_loop_count,
            self.subgraph.string_label(),
        )
    }
}

impl Spinney {
    pub fn compatible_with(&self, cut: &CutSet) -> bool {
        !self.subgraph.filter.intersects(&cut.union)
    }

    pub fn empty<E, V, H, G: AsRef<HedgeGraph<E, V, H>> + LMBext + ?Sized>(g: &G) -> Self {
        Self {
            subgraph: InternalSubGraph::empty(g.as_ref().n_hedges()),
            components: vec![],
            dod: 0,
            lmb: g.empty_lmb(),
            renormalization_scheme: ApproximationType::MUV,
            max_comp_loop_count: 0,
        }
    }

    pub fn new<E, V, H, G: UltravioletGraph + AsRef<HedgeGraph<E, V, H>> + ?Sized>(
        subgraph: InternalSubGraph,
        g: &G,
        lmb: &LoopMomentumBasis,
    ) -> Result<Option<Self>, DivergentWithoutBasis> {
        let dod = g.compute_dod(&subgraph);
        Self::with_scheme(subgraph, g, lmb, ApproximationType::MUV, dod)
    }

    pub fn with_scheme<E, V, H, G: UltravioletGraph + AsRef<HedgeGraph<E, V, H>> + ?Sized>(
        subgraph: InternalSubGraph,
        g: &G,
        lmb: &LoopMomentumBasis,
        renormalization_scheme: ApproximationType,
        dod: i32,
    ) -> Result<Option<Self>, DivergentWithoutBasis> {
        Self::with_scheme_and_degree(
            subgraph,
            g,
            lmb,
            renormalization_scheme,
            dod,
            &|component| g.compute_dod(component),
        )
    }

    /// [`Self::with_scheme`] whose component check counts the degree of a
    /// connected component with `component_dod` (the classifier's degree of
    /// the Lorentz scheme).
    ///
    /// `None` has one reason: a connected component has a negative degree.
    ///
    /// # Errors
    ///
    /// The subgraph is divergent and has no loop-momentum basis.
    pub(crate) fn with_scheme_and_degree<
        E,
        V,
        H,
        G: UltravioletGraph + AsRef<HedgeGraph<E, V, H>> + ?Sized,
    >(
        subgraph: InternalSubGraph,
        g: &G,
        lmb: &LoopMomentumBasis,
        renormalization_scheme: ApproximationType,
        dod: i32,
        component_dod: &dyn Fn(&SuBitGraph) -> i32,
    ) -> Result<Option<Self>, DivergentWithoutBasis> {
        let components = g.as_ref().connected_components(&subgraph);
        // A UV spinney is a product of counterterms for its connected
        // components. A divergent component cannot compensate the negative
        // degree of another component whose local UV counterterm vanishes.
        if dod < 0
            || (components.len() > 1
                && components
                    .iter()
                    .any(|component| component_dod(component) < 0))
        {
            return Ok(None);
        }
        let max_comp_loop_count = components
            .iter()
            .map(|component| g.as_ref().cyclotomatic_number(component))
            .max()
            .unwrap_or(0);
        let lmb = g
            .try_compatible_sub_lmb(&subgraph, g.dummy_less_full_crown(&subgraph), lmb)
            .map_err(|error| DivergentWithoutBasis {
                graph: g.graph_name().to_owned(),
                lines: g
                    .as_ref()
                    .iter_edges_of(&subgraph)
                    .filter(|(pair, _, _)| pair.is_paired())
                    .map(|(_, edge, _)| usize::from(edge))
                    .collect(),
                dod,
                reason: error.to_string(),
            })?;

        debug!(
            dod = %dod,
            graph = %g.dot_lmb_of(&subgraph,&lmb),
            renormalization_scheme = %renormalization_scheme,
            string_label =%subgraph.string_label(),
            "Constucted spinney with scheme: {:?}",
            renormalization_scheme
        );

        Ok(Some(Self {
            components,
            dod,
            lmb,
            subgraph,
            renormalization_scheme,
            max_comp_loop_count,
        }))
    }

    pub fn filter(&self) -> &SuBitGraph {
        &self.subgraph.filter
    }

    pub fn max_comp_loop_count(&self) -> usize {
        self.max_comp_loop_count
    }

    pub fn n_components(&self) -> usize {
        self.components.len()
    }
}

impl Hash for Spinney {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.subgraph.hash(state);
    }
}

impl PartialEq for Spinney {
    fn eq(&self, other: &Self) -> bool {
        self.subgraph == other.subgraph
    }
}

impl PartialOrd for Spinney {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        if self.subgraph == other.subgraph {
            Some(std::cmp::Ordering::Equal)
        } else if self.subgraph.includes(&other.subgraph) {
            Some(std::cmp::Ordering::Greater)
        } else if other.subgraph.includes(&self.subgraph) {
            Some(std::cmp::Ordering::Less)
        } else {
            None
        }
    }
}
