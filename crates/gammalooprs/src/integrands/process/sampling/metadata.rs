//! Serializable inputs to the production sampling catalogue, without graphs or evaluators.

use super::selection;
use super::selection::{
    ResolvedSamplingChannelSelection, SamplingChannelCatalogue, SamplingChannelSelector,
    SamplingSelectionError,
};
use crate::settings::runtime::ParameterizationSettings;
use serde::{Deserialize, Serialize};

/// Graph-local facts needed to resolve channels without decoding a graph.
/// Both runtime sampling and saved-state description use [`Self::resolve`].
///
/// ```
/// use gammalooprs::integrands::process::sampling::{self, SamplingCatalogueInputs, SamplingSelectionError};
/// use gammalooprs::settings::runtime::ParameterizationSettings;
/// let facts = SamplingCatalogueInputs {
///     graph_name: "bubble".into(), all_lmbs: vec![(0, vec![0])],
///     optimized_lmbs: vec![0], parent_lmb: vec![0], massless_edges: Vec::new(),
/// };
/// let settings = ParameterizationSettings::default();
/// let selected = sampling::resolve_sampling_channel_selection("bubble", &settings.sampling_channels)?;
/// let catalogue = facts.resolve(&selected, &settings, &[])?;
/// assert_eq!(catalogue.entries[0].label(), "lmb[0] [0]");
/// # Ok::<(), SamplingSelectionError>(())
/// ```
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct SamplingCatalogueInputs {
    pub graph_name: String,
    pub all_lmbs: Vec<(usize, Vec<usize>)>,
    pub optimized_lmbs: Vec<usize>,
    pub parent_lmb: Vec<usize>,
    pub massless_edges: Vec<usize>,
}

impl SamplingCatalogueInputs {
    /// Resolve the production channel order from saved facts. No maps are compiled.
    /// See the type-level example.
    ///
    /// # Errors
    /// Rejects unknown/excluded bases and invalid selectors, as runtime sampling does.
    pub fn resolve(
        &self,
        resolved: &ResolvedSamplingChannelSelection,
        settings: &ParameterizationSettings,
        surface_edges: &[Vec<usize>],
    ) -> Result<SamplingChannelCatalogue, SamplingSelectionError> {
        let explicit = settings.lmb_basis_ids.get(&self.graph_name);
        let selected;
        let all_lmbs = if let Some(ids) = explicit {
            // Explicit basis selection is exact and ordered. Automatic soft-coverage
            // augmentation applies only when the user has not selected the bases.
            selected = ids
                .iter()
                .map(|id| {
                    self.all_lmbs
                        .iter()
                        .find(|(candidate, _)| candidate == id)
                        .cloned()
                        .ok_or_else(|| SamplingSelectionError::InvalidBasisId {
                            graph: self.graph_name.clone(),
                            basis_id: *id,
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;
            for selector in &resolved.selectors {
                if let SamplingChannelSelector::Lmb(edges) = selector
                    && !selected.iter().any(|(_, candidate)| candidate == edges)
                {
                    let ids = self
                        .all_lmbs
                        .iter()
                        .filter_map(|(id, candidate)| (candidate == edges).then_some(*id))
                        .collect::<Vec<_>>();
                    if !ids.is_empty() {
                        return Err(SamplingSelectionError::ExcludedLmb {
                            graph: self.graph_name.clone(),
                            edges: edges.clone(),
                            basis_ids: ids,
                            available: selected,
                        });
                    }
                }
            }
            &selected
        } else {
            &self.all_lmbs
        };
        selection::build_sampling_channel_catalogue_with_surfaces_and_coverage(
            resolved,
            all_lmbs,
            explicit.map(Vec::as_slice).unwrap_or(&self.optimized_lmbs),
            surface_edges,
            &self.parent_lmb,
            if explicit.is_some() {
                &[]
            } else {
                &self.massless_edges
            },
        )
    }
}
