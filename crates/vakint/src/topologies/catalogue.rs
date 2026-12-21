//! Immutable optional matching data, prepared at the saved-artifact boundary.

use std::sync::Arc;
use std::time::Instant;
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{Topologies, Topology, five_loop, unknown_loop_count};
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{Integral, VakintError};

/// One-time catalogue preparation, separate from artifact loading and reduction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FiveLoopCatalogueStatistics {
    pub topology_count: usize,
    pub preparation_seconds: f64,
}

#[derive(Debug)]
pub(crate) struct FiveLoopCatalogue {
    topologies: Vec<Topology>,
    statistics: FiveLoopCatalogueStatistics,
}

impl FiveLoopCatalogue {
    pub(crate) fn prepare() -> Result<Arc<Self>, VakintError> {
        let started = Instant::now();
        log::debug!(target: "vakint::saved_application", "phase=five_loop_catalogue_begin");
        let topologies = five_loop::generate()?;
        let statistics = FiveLoopCatalogueStatistics {
            topology_count: topologies.len(),
            preparation_seconds: started.elapsed().as_secs_f64(),
        };
        log::debug!(target: "vakint::saved_application", "phase=five_loop_catalogue_end topology_count={} elapsed_seconds={:.6}", statistics.topology_count, statistics.preparation_seconds);
        Ok(Arc::new(Self {
            topologies,
            statistics,
        }))
    }
}

impl Topologies {
    /// This only decides whether artifact loading is relevant, never entry
    /// admission. Long forms reuse the Unknown lane's propagator pattern and
    /// validated loop census, including five-loop forms outside the saved
    /// catalogue. Propagator ids are irrelevant to that census: native
    /// five-loop and FeynKit ingress emit sparse, zero-based ids, which the
    /// Unknown matcher's contiguous-id requirement would reject.
    ///
    /// # Errors
    ///
    /// [`VakintError::InvalidIntegralFormat`] when the propagator momenta are
    /// not combinations of the contiguous loop momenta `k(1)..=k(n)`.
    pub(crate) fn needs_five_loop_catalogue(input: AtomView) -> Result<bool, VakintError> {
        if five_loop::is_known_short_form(input) {
            return Ok(true);
        }
        let unknown = Integral::default();
        let pattern = &unknown.generic_pattern;
        let undirected = input
            .replace(
                vk_parse!("edge(x_,y_)")
                    .expect("static edge pattern parses")
                    .to_pattern(),
            )
            .with(
                vk_parse!("uedge(x_,y_)")
                    .expect("static edge pattern parses")
                    .to_pattern(),
            );
        if undirected
            .pattern_match(
                &pattern.pattern,
                Some(&pattern.conditions),
                Some(&pattern.match_settings),
            )
            .next()
            .is_none()
        {
            return Ok(false);
        }
        let momentum_pattern = vk_parse!("prop(id_,edge(nl_,nr_),q_,m_,power_)")
            .expect("static propagator pattern parses")
            .to_pattern();
        let momenta = input
            .pattern_match(&momentum_pattern, None, None)
            .map(|matched| matched[&vk_symbol!("q_")].clone())
            .collect::<Vec<_>>();
        Ok(unknown_loop_count(momenta.iter().map(Atom::as_view))? == 5)
    }

    /// Observe preparation without creating a catalogue or opening an artifact.
    pub fn five_loop_catalogue_statistics(&self) -> Option<FiveLoopCatalogueStatistics> {
        self.1.get().map(|catalogue| catalogue.statistics)
    }

    pub(crate) fn five_loop_catalogue(&self) -> Option<&Arc<FiveLoopCatalogue>> {
        self.1.get()
    }

    pub(crate) fn install_five_loop_catalogue(&self, catalogue: Arc<FiveLoopCatalogue>) {
        // The compiled catalogue is independent of application/cache options.
        // Publication is immutable and matching never holds the loader mutex.
        let _ = self.1.set(catalogue);
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &Topology> {
        // Preserve custom/base order and keep the unknown fallback last.
        self.0
            .iter()
            .filter(|t| !matches!(t, Topology::Unknown(_)))
            .chain(self.1.get().into_iter().flat_map(|c| c.topologies.iter()))
            .chain(self.0.iter().filter(|t| matches!(t, Topology::Unknown(_))))
    }

    /// Independent native census tests do not load reduction publications.
    #[cfg(test)]
    pub(crate) fn prepare_five_loop_catalogue_for_tests(&self) -> Result<(), VakintError> {
        if self.1.get().is_none() {
            self.install_five_loop_catalogue(FiveLoopCatalogue::prepare()?);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
