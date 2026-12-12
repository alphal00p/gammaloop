//! Resolved clustering programs shared by quantities and selectors.

use crate::events::PreparedEvent;
use crate::settings::ResolvedJetClusteringSettings;
use crate::{JetClustering, JetClusteringSettings, ObservableScalar, Result};
use serde::Serialize;

pub(crate) type ClusteringHandle = usize;

#[derive(Debug, Clone, Serialize)]
struct CompiledClustering {
    settings: ResolvedJetClusteringSettings,
    #[serde(skip)]
    clustering: JetClustering,
}

#[derive(Debug, Clone, Default, Serialize)]
pub(crate) struct CompiledClusteringRegistry {
    entries: Vec<CompiledClustering>,
}

impl CompiledClusteringRegistry {
    pub(crate) fn register(
        &mut self,
        settings: &JetClusteringSettings,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<ClusteringHandle> {
        let resolved_settings = settings.resolve(default_clustered_pdgs)?;
        if let Some(index) = self
            .entries
            .iter()
            .position(|entry| entry.settings == resolved_settings)
        {
            Ok(index)
        } else {
            let index = self.entries.len();
            self.entries.push(CompiledClustering {
                clustering: JetClustering::new(
                    resolved_settings.algorithm,
                    resolved_settings.d_r,
                    resolved_settings.min_jpt,
                    resolved_settings.clustered_pdgs.clone(),
                ),
                settings: resolved_settings,
            });
            Ok(index)
        }
    }

    fn get(&self, handle: ClusteringHandle) -> &JetClustering {
        &self.entries[handle].clustering
    }

    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }
}

impl CompiledClusteringRegistry {
    pub(crate) fn prepare_event<Scalar: ObservableScalar>(
        &self,
        event: &mut PreparedEvent<'_, Scalar>,
        clustering_handle: ClusteringHandle,
    ) {
        if event.cached_clustering(clustering_handle).is_some() {
            return;
        }

        let clustering = self.get(clustering_handle);
        let clustering_result = clustering.process_event(event);
        event.clustered_jets[clustering_handle] = Some(clustering_result);
    }
}
