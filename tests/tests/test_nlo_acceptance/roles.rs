use std::collections::{BTreeMap, BTreeSet};

use color_eyre::Result;
use color_eyre::eyre::{ensure, eyre};
use gammaloop_api::state::{ProcessRef, State};
use gammalooprs::integrands::process::ProcessIntegrand;
use gammalooprs::uv::uv_graph::UVE;
use linnet::half_edge::involution::HedgePair;

#[derive(Debug)]
pub(super) struct NloRoles {
    pub self_energy: String,
    pub vertex: String,
}

impl NloRoles {
    pub fn resolve(state: &State, process: &str, name: &str, quark_pdg: isize) -> Result<Self> {
        let process_ref = ProcessRef::Unqualified(process.to_string());
        let (process_id, name) =
            state.find_integrand_ref(Some(&process_ref), Some(&name.to_string()))?;
        let resolved = state.process_list.get_integrand(process_id, &name)?;
        let ProcessIntegrand::CrossSection(integrand) = resolved.require_generated()? else {
            return Err(eyre!("{process} must be a cross section"));
        };
        let info = state.get_integrand_info(Some(&process_ref), Some(&name))?;
        let masters = info
            .graph_groups
            .iter()
            .flat_map(|group| &group.graphs)
            .filter(|graph| graph.is_master)
            .map(|graph| graph.name.as_str())
            .collect::<BTreeSet<_>>();
        ensure!(
            masters.len() == 2,
            "{process} must have exactly two masters: {masters:?}"
        );
        let mut self_energy = None;
        let mut vertex = None;
        for master in &masters {
            let graph = &integrand
                .data
                .graph_terms
                .iter()
                .find(|term| term.graph.name == *master)
                .ok_or_else(|| eyre!("missing generated master {master}"))?
                .graph;
            let mut quarks = Vec::new();
            let mut gluons = Vec::new();
            let mut photons = Vec::new();
            for (pair, edge_id, edge) in graph.underlying.iter_edges() {
                let (source, sink) = match pair {
                    HedgePair::Paired { source, sink } | HedgePair::Split { source, sink, .. } => (
                        graph.underlying.node_id(source),
                        graph.underlying.node_id(sink),
                    ),
                    HedgePair::Unpaired { .. } => continue,
                };
                let pdg = edge.data.particle_pdg_code(&graph.model).unwrap().abs();
                let record = (source, sink, edge_id.0);
                if pdg == quark_pdg {
                    quarks.push(record);
                } else if pdg == 21 {
                    gluons.push(record);
                } else if pdg == 22 {
                    photons.push(record);
                }
            }
            ensure!(
                quarks.len() == 4 && gluons.len() == 1,
                "unsupported {process} {master} quark/gluon inventory: {quarks:?} {gluons:?}"
            );
            let mut degree = BTreeMap::new();
            for &(a, b, _) in &quarks {
                ensure!(a != b, "quark tadpole in {process} {master}");
                *degree.entry(a).or_insert(0) += 1;
                *degree.entry(b).or_insert(0) += 1;
            }
            ensure!(
                degree.len() == 4 && degree.values().all(|&d| d == 2),
                "{process} {master} must have a four-quark cycle: {quarks:?}"
            );
            let mut reached = BTreeSet::from([quarks[0].0]);
            for _ in 0..4 {
                for &(a, b, _) in &quarks {
                    if reached.contains(&a) || reached.contains(&b) {
                        reached.insert(a);
                        reached.insert(b);
                    }
                }
            }
            ensure!(
                reached.len() == 4,
                "disconnected quark cycle in {process} {master}"
            );
            let (a, b, gluon_edge) = gluons[0];
            ensure!(
                a != b && degree.contains_key(&a) && degree.contains_key(&b),
                "gluon must join distinct quark vertices in {process} {master}"
            );
            let attachment_nodes = degree
                .keys()
                .copied()
                .filter(|&n| n != a && n != b)
                .collect::<Vec<_>>();
            ensure!(
                attachment_nodes.iter().all(|&n| photons
                    .iter()
                    .filter(|&&(s, t, _)| s == n || t == n)
                    .count()
                    == 1),
                "{process} {master} must have one photon at each remaining quark vertex"
            );
            let parallel = quarks
                .iter()
                .filter(|&&(s, t, _)| (s == a && t == b) || (s == b && t == a))
                .collect::<Vec<_>>();
            let slot = if parallel.len() == 1 {
                // A quark and gluon with the same endpoints witness the two-point insertion.
                &mut self_energy
            } else {
                // Validate both quark-photon-quark paths of the vertex topology independently.
                ensure!(
                    parallel.is_empty()
                        && attachment_nodes.iter().all(|&n| quarks
                            .iter()
                            .any(|&(s, t, _)| (s == a && t == n) || (s == n && t == a))
                            && quarks
                                .iter()
                                .any(|&(s, t, _)| (s == b && t == n) || (s == n && t == b))),
                    "unsupported vertex topology in {process} {master}: {quarks:?}"
                );
                &mut vertex
            };
            ensure!(slot.is_none(), "ambiguous physical role in {process}");
            println!(
                "NLO_ROLE process={process} integrand={name} graph={master} role={} quark_pdg={quark_pdg} quarks={quarks:?} gluon={gluon_edge} endpoints=({a:?},{b:?}) photon_vertices={attachment_nodes:?} parallel={parallel:?}",
                if parallel.len() == 1 {
                    "self_energy"
                } else {
                    "vertex"
                }
            );
            *slot = Some(master.to_string());
        }
        let roles = Self {
            self_energy: self_energy.ok_or_else(|| eyre!("missing self-energy in {process}"))?,
            vertex: vertex.ok_or_else(|| eyre!("missing vertex in {process}"))?,
        };
        ensure!(roles.self_energy != roles.vertex, "roles must be distinct");
        Ok(roles)
    }

    pub fn names(&self) -> [&str; 2] {
        [&self.self_energy, &self.vertex]
    }

    pub fn inventory(&self) -> BTreeSet<String> {
        self.names().map(str::to_string).into_iter().collect()
    }
}
