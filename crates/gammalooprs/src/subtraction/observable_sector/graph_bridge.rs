//! Connections between a cut family and GammaLoop's cross-section graphs, threshold subspaces
//! and DOT `threshold_counterterms` metadata.

use color_eyre::Result;
use eyre::{Context, eyre};
use itertools::Itertools;
use typed_index_collections::TiVec;

use crate::graph::threshold_counterterms::ThresholdCountertermVariant;
use crate::graph::{Graph, LmbIndex, LoopMomentumBasis};
use crate::momentum::sample::SubspaceData;
use crate::processes::{CrossSectionGraph, CutId};

use super::cut_family::{CutFamily, CutSides, ReducedGraph};

impl CutFamily {
    /// The family formed by the selected physical cuts `cuts` of a cross-section graph.
    ///
    /// # Errors
    ///
    /// Returns an error for an unknown cut identifier or when the cuts do not form a
    /// cross-free family (see [`CutFamily::try_new`]).
    pub fn from_cross_section_cuts(
        cross_section: &CrossSectionGraph,
        cuts: impl IntoIterator<Item = CutId>,
    ) -> Result<Self> {
        let sides = cuts
            .into_iter()
            .map(|cut_id| {
                cross_section
                    .cuts
                    .get(cut_id)
                    .map(CutSides::from)
                    .ok_or_else(|| {
                        eyre!(
                            "graph '{}' has no selected cut {cut_id}",
                            cross_section.graph.name
                        )
                    })
            })
            .collect::<Result<Vec<_>>>()?;
        Self::try_new(&cross_section.graph.underlying, sides).with_context(|| {
            format!(
                "selected cuts of graph '{}' do not form a cross-free family",
                cross_section.graph.name
            )
        })
    }
}

impl ReducedGraph {
    /// The threshold subspace spanned by the loops of `G^o_J`, embedded in the parent basis
    /// `parent_lmb`.
    ///
    /// # Errors
    ///
    /// Returns an error when the parent basis is not topologically compatible with `G^o_J`,
    /// in which case no compatible loop basis of `G^o_J` embeds in its defining edges.
    pub fn subspace_data(
        &self,
        graph: &Graph,
        parent_lmb: LmbIndex,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
    ) -> Result<SubspaceData> {
        SubspaceData::new_with_user_selected_lmb(
            self.one_particle_irreducible().clone(),
            parent_lmb,
            graph,
            all_lmbs,
        )
    }

    /// An explicit DOT threshold-counterterm variant subtracting a threshold in `G^o_J`.
    ///
    /// The variant names the basis edges of [`Self::subspace_data`] as its `subspace` and the
    /// parent basis as its `parent_lmb`. Every cut of `J` shares the subtraction space, so the
    /// variants emitted for the remaining thresholds of all those cuts should carry one common
    /// `group_id`. Observable-dependent factors, such as the sector selection and Eq. (5), are
    /// not static metadata and are left to the runtime.
    ///
    /// # Errors
    ///
    /// Returns an error when `G^o_J` has no loop or the parent basis is incompatible with it.
    pub fn threshold_counterterm_variant(
        &self,
        graph: &Graph,
        parent_lmb: LmbIndex,
        all_lmbs: &TiVec<LmbIndex, LoopMomentumBasis>,
        group_id: Option<usize>,
    ) -> Result<ThresholdCountertermVariant> {
        if self.loop_count() == 0 {
            return Err(eyre!(
                "G^o for cuts {} has no loop to host a threshold subtraction",
                self.cuts()
            ));
        }
        let subspace = self.subspace_data(graph, parent_lmb, all_lmbs)?;
        let mut basis_edges = subspace.iter_basis_edges(all_lmbs).collect::<Vec<_>>();
        basis_edges.sort();
        Ok(ThresholdCountertermVariant {
            name: Some(format!(
                "observable_sector_{}",
                self.cuts().iter().map(|cut| cut.0).join("_")
            )),
            group_id,
            subspace: Some(basis_edges),
            parent_lmb: Some(all_lmbs[parent_lmb].loop_edges.iter().copied().collect()),
            disable: false,
            multiplier: None,
        })
    }
}
