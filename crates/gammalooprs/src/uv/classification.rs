//! GammaLoop-specific UV component checks and inventory wrappers.
//!
//! The physical component classification types and scheme resolver live in
//! [`feynkit_uv`] and are re-exported here.

use std::fmt::{self, Display, Formatter};

use idenso::dirac::AGS;
use linnet::half_edge::subgraph::SuBitGraph;
use symbolica::atom::{AtomCore, Symbol};

pub use feynkit_uv::{
    ComponentScheme, ComponentTopology, DivergenceBucket, LineMasses, OnShellPortError,
    OnShellQuarkPorts, ParseComponentTopologyError, RenormalizationRole, SchemeInventory,
    SchemeResolution, SchemeResolver, SchemeSource, SpinneyClass,
};

use feynkit_uv::UvGraphError;

use crate::graph::Graph;
use crate::model::Model;
use crate::numerator::ufo::UFO;
use crate::uv::settings::DuplicateOverrideError;
use crate::uv::{UVgenerationSettings, UvGraph};

/// The first numerator of a component that contains `gamma5` or a chiral projector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ChiralNumerator {
    kind: &'static str,
    index: usize,
    symbol: Symbol,
}

impl Display for ChiralNumerator {
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        write!(f, "{} {} contains {}", self.kind, self.index, self.symbol)
    }
}

impl Graph {
    /// Search the original factors of the component for `gamma5`, before
    /// multiplication, zero-sector pruning or Dirac simplification can hide a
    /// pair. Chiral projectors contain it implicitly. Cograph factors and
    /// external-state projectors are outside the component.
    pub(crate) fn chiral_numerator(&self, component: &SuBitGraph) -> Option<ChiralNumerator> {
        let chiral = [
            AGS.gamma5, AGS.projm, AGS.projp, UFO.gamma5, UFO.projm, UFO.projp,
        ];
        let edges = self
            .underlying
            .iter_edges_of(component)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, data)| ("edge", edge.0, &data.data.num.value));
        let vertices = self
            .underlying
            .iter_nodes_of(component)
            .map(|(vertex, _, data)| ("vertex", vertex.0, &data.num.value));
        edges.chain(vertices).find_map(|(kind, index, numerator)| {
            chiral
                .into_iter()
                .find(|symbol| numerator.expression().contains_symbol(*symbol))
                .map(|symbol| ChiralNumerator {
                    kind,
                    index,
                    symbol,
                })
        })
    }

    pub(crate) fn on_shell_quark_ports(
        &self,
        model: &Model,
        component: &SuBitGraph,
    ) -> Result<OnShellQuarkPorts, OnShellPortError> {
        <Self as UvGraph>::on_shell_quark_ports(self, component, model)
            .expect("GammaLoop Graph particle lookup is infallible")
    }

    /// Classify every divergent connected component of `subgraph` with the
    /// graph's model and record the scheme that `settings` assign to it. The
    /// inventory is empty when UV subtraction is disabled.
    ///
    /// # Errors
    ///
    /// Fails if two overrides select the same components of the model.
    ///
    /// ```
    /// use gammalooprs::graph::Graph;
    /// use gammalooprs::uv::{ApproximationType, RenormalizationPreset, UVgenerationSettings};
    /// use gammalooprs::{initialisation, utils};
    ///
    /// # fn main() -> color_eyre::Result<()> {
    /// initialisation::initialise()?;
    /// let graph = Graph::from_dot(
    ///     r#"digraph top_self_energy {
    ///         ext [style=invis]
    ///         ext -> v1:0 [id=0 particle=t]
    ///         v2:1 -> ext [id=1 particle=t]
    ///         v1 -> v2 [id=2 particle=t lmb_id=0]
    ///         v1 -> v2 [id=3 particle=g]
    ///     }"#,
    ///     &utils::load_generic_model("sm"),
    /// )?
    /// .remove(0);
    /// let mut settings = UVgenerationSettings::default();
    /// settings.renormalization_prescription.preset = RenormalizationPreset::QcdHybrid;
    ///
    /// let inventory = graph.uv_scheme_inventory(&graph.full_filter(), &settings)?;
    /// let [component] = inventory.components.as_slice() else {
    ///     panic!("one divergent component expected");
    /// };
    /// assert_eq!(component.resolution.scheme, ApproximationType::OS);
    /// # Ok(())
    /// # }
    /// ```
    pub fn uv_scheme_inventory(
        &self,
        subgraph: &SuBitGraph,
        settings: &UVgenerationSettings,
    ) -> Result<SchemeInventory, DuplicateOverrideError> {
        if !settings.subtract_uv {
            return Ok(SchemeInventory::default());
        }
        match <Self as UvGraph>::uv_scheme_inventory(
            self,
            &self.name,
            subgraph,
            &self.model,
            &settings.renormalization_prescription,
        ) {
            Ok(inventory) => Ok(inventory),
            Err(UvGraphError::DuplicateOverride(error)) => Err(*error),
            Err(error) => unreachable!(
                "GammaLoop Graph UV inventory queries cannot fail unexpectedly: {error}"
            ),
        }
    }
}
