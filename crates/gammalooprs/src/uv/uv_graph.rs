use feynkit_graph::DOD;
use std::{cell::RefCell, collections::BTreeSet, ops::Deref};

use ahash::{AHashMap, AHashSet};
use color_eyre::Result;
use eyre::eyre;
use linnet::half_edge::{
    HedgeGraph, PowersetIterator,
    involution::{Flow, Hedge},
    subgraph::{
        Cycle, InternalSubGraph, ModifySubSet, PairwiseSubSetOps, SuBitGraph, SubGraphLike,
        SubGraphOps, SubSetLike, SubSetOps, subset::SubSet,
    },
};
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    domains::atom::AtomField,
    function,
    poly::series::Series,
};
use tracing::debug;

use crate::{
    graph::{Edge, FeynmanGraph, Graph, HedgeData, LMBext, LoopMomentumBasis, Vertex},
    integrands::process::param_builder::ParamBuilderGraph,
    model::Model,
    momentum::sample::LoopIndex,
    numerator::{AppliedFeynmanRule, GetSingleAtom, Numerator},
    settings::global::MediumSettings,
    utils::{GS, W_},
    uv::{ApproximationType, UVgenerationSettings, settings::CTIdentifier},
};

use super::{Spinney, Wood};

pub trait UltravioletGraph: LMBext + FeynmanGraph + ParamBuilderGraph {
    fn n_loops<S: SubGraphLike, E, V, H>(&self, subgraph: &S) -> usize
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        self.as_ref().cyclotomatic_number(subgraph)
    }

    // fn concretize_spinney<S: SubGraphLike<Base = SuBitGraph>>(&self, subgraph: &S) -> Graph;

    fn dummy_less_full_crown<S: SubGraphLike>(&self, subgraph: &S) -> S::Base
    where
        S::Base: ModifySubSet<Hedge> + SubGraphOps;

    ///Get the numerator of the graph.
    /// If multiply_prefactor is true, the numerator is multiplied by the global  prefactor. (just num not projector)
    fn numerator<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
    ) -> Result<Numerator<AppliedFeynmanRule>>;
    fn denominator<S: SubGraphLike, T: Fn(&Edge) -> isize>(
        &self,
        subgraph: &S,
        model: &Model,
        edge_powers: T,
    ) -> Atom;

    fn boundary_pdg_set<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> BTreeSet<isize>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let graph = self.as_ref();
        graph
            .full_crown(subgraph)
            .included_iter()
            .filter_map(|hedge| {
                let edge_id = graph[&hedge];
                graph[edge_id].particle_pdg_code(model).map(|pdg| {
                    if graph.flow(hedge) == Flow::Source {
                        -pdg
                    } else {
                        pdg
                    }
                })
            })
            .collect()
    }

    fn internal_pdg_set<E: UVE, V, H, S: SubGraphLike>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> BTreeSet<isize>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        self.as_ref()
            .iter_edges_of(subgraph)
            .filter_map(|(pair, edge_id, _)| {
                pair.is_paired()
                    .then(|| self.as_ref()[edge_id].particle_pdg_code(model))
                    .flatten()
            })
            .collect()
    }

    fn has_massive_boundary_external<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> bool
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let graph = self.as_ref();
        graph.full_crown(subgraph).included_iter().any(|hedge| {
            let edge_id = graph[&hedge];
            graph[edge_id].is_massive(model)
        })
    }

    fn ct_identifier<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> CTIdentifier
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        CTIdentifier::new(
            self.boundary_pdg_set(subgraph, model),
            Some(self.internal_pdg_set(subgraph, model)),
        )
    }

    fn approximation_scheme<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
        settings: &UVgenerationSettings,
        dod: i32,
    ) -> ApproximationType
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        settings.approximation_scheme_for(
            &self.ct_identifier(subgraph, model),
            dod,
            self.has_massive_boundary_external(subgraph, model),
        )
    }

    fn classify_spinney<E: UVE, V, H>(
        &self,
        spinney: InternalSubGraph,
        model: &Model,
        settings: &UVgenerationSettings,
        lmb: &LoopMomentumBasis,
    ) -> Result<Option<Spinney>>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let dod = self.compute_dod(&spinney.filter);
        if dod < 0 {
            return Ok(None);
        }

        let renormalization_scheme =
            self.approximation_scheme(&spinney.filter, model, settings, dod);

        if renormalization_scheme != ApproximationType::Unsubtracted {
            Spinney::with_scheme(spinney, self, lmb, renormalization_scheme, dod)
        } else {
            Ok(None)
        }
    }

    fn classified_spinneys<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
        settings: &UVgenerationSettings,
        lmb: &LoopMomentumBasis,
    ) -> Result<Vec<Spinney>>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        if !settings.subtract_uv {
            return Ok(vec![Spinney::empty(self)]);
        }

        let graph = self.as_ref();
        let (connected, disconnected): (Vec<_>, Vec<_>) = self
            .spinneys(subgraph)
            .into_iter()
            .partition(|spinney| graph.connected_components(spinney).len() <= 1);

        let mut classified: Vec<_> = connected
            .into_iter()
            .filter_map(|spinney| {
                self.classify_spinney(spinney, model, settings, lmb)
                    .transpose()
            })
            .collect::<Result<_>>()?;
        let retained_factors: AHashSet<_> = classified
            .iter()
            .map(|spinney| spinney.filter().clone())
            .collect();

        for spinney in disconnected {
            let components = graph.connected_components(&spinney);
            if !components.into_iter().all(|component| {
                let factor = InternalSubGraph::cleaned_filter_optimist(component, graph);
                retained_factors.contains(&factor.filter)
            }) {
                continue;
            }

            let dod = self.compute_dod(&spinney.filter);
            if let Some(spinney) =
                Spinney::with_scheme(spinney, self, lmb, ApproximationType::MUV, dod)?
            {
                classified.push(spinney);
            }
        }
        Ok(classified)
    }

    fn remove_full_observable_spinney<E, V, H>(
        &self,
        spinneys: &mut Vec<Spinney>,
        medium: &MediumSettings,
    ) where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        if !medium.removes_vacuum() {
            return;
        }

        // The selected observable annihilates vacuum weights. An operation covering
        // all loops leaves no medium dependence, even when tree edges survive.
        // Omit it before either 4D or 3D computation; spinneys contain no bridges.
        let graph = self.as_ref();
        let full_observable =
            InternalSubGraph::cleaned_filter_pessimist(graph.non_bridges(), graph);
        spinneys
            .retain(|spinney| spinney.subgraph.is_empty() || spinney.subgraph != full_observable);
    }

    fn all_cycle_unions<E, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
    ) -> AHashSet<InternalSubGraph>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let ref_graph = self.as_ref();
        let _init_node = ref_graph.iter_nodes_of(subgraph).next().unwrap().0;
        let all_subcycles: Vec<_> =
            Cycle::all_sum_powerset_filter_map(&ref_graph.cycle_basis_of(subgraph).0, &Some)
                .map(|a| a.into_iter().map(|c| c.internal_graph(ref_graph)).collect())
                .unwrap();

        // println!("{}", self.base_dot());
        let spinneys: AHashSet<_> = InternalSubGraph::all_unions_iterative(&all_subcycles);

        spinneys
    }
    fn all_limits<E, V, H, S: SubGraphLike>(
        &self,
        model: &crate::model::Model,
        subgraph: &S,
        expr: &Atom,
        expansion: Symbol,
        lmb: &LoopMomentumBasis,
    ) -> Vec<(SubSet<LoopIndex>, Series<AtomField>)>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let mom_reps = self.normal_emr_replacement(subgraph, lmb, &[W_.x___], |_s| true);

        let ose_reps = self.get_ose_replacements(model);
        // for x in &mom_reps {
        //     println!("LMB replacement: {x}");
        // }

        // for r in &ose_reps {
        //     println!("ose{r}");
        // }

        // This separate analytic copy uses native square-root Laurent series:
        // after UV rescaling an energy invariant can have a pole, beyond the
        // compact function's ordinary Taylor derivative domain. Lower energies
        // after OSE substitution without distributing any numerator factors.
        let expr = expr
            .replace_multiple(&ose_reps)
            .replace_multiple(&mom_reps)
            .replace(function!(GS.broadcasting_sqrt, W_.a_))
            .with(Atom::var(W_.a_).sqrt())
            .replace(function!(GS.on_shell_energy, W_.a_, W_.prop_))
            .with(Atom::var(W_.prop_).sqrt());
        // .replace_multiple(&q3_reps);
        let mut loops = PowersetIterator::<LoopIndex>::new(lmb.loop_edges.len() as u8);

        let mut limits = Vec::new();

        loops.next();

        for ls in loops {
            let mut expr = expr.clone();
            for l in ls.included_iter() {
                let e = usize::from(lmb.loop_edges[l]) as i64;
                expr = expr
                    .replace(function!(GS.emr_mom, e, W_.x___))
                    .with(function!(GS.emr_mom, e, W_.x___) / expansion);

                expr /= Atom::var(expansion).pow(3);
            }

            let series = expr.series(expansion, Atom::Zero, 0).unwrap();

            // expr = series.to_atom().expand();

            limits.push((ls, series));
        }
        limits
    }

    fn wood<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
    ) -> Result<Wood>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        self.wood_with_settings(
            subgraph,
            model,
            &UVgenerationSettings::default(),
            &self.as_ref().lmb_of(&self.as_ref().full_filter()),
        )
    }

    fn wood_with_settings<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
        settings: &UVgenerationSettings,
        lmb: &LoopMomentumBasis,
    ) -> Result<Wood>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        Ok(Wood::from_spinneys(
            self.classified_spinneys(subgraph, model, settings, lmb)?,
            self,
        ))
    }

    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32;

    /// Degree of divergence of the simultaneous loop-energy integrations.
    ///
    /// The existing UV DOD already contains the numerator and denominator
    /// scaling. Replacing the four-dimensional measure by one energy measure
    /// per loop therefore amounts to subtracting three powers per loop.
    fn compute_energy_dod<E, V, H, S>(&self, subgraph: &S) -> i32
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
        S: SubGraphLike<Base = SuBitGraph> + SubSetOps,
    {
        self.compute_dod(subgraph) - 3 * self.n_loops(subgraph) as i32
    }

    fn local_dod<S: SubGraphLike>(&self, subgraph: &S) -> i32;

    fn spinneys<E, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
    ) -> AHashSet<InternalSubGraph>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let ref_graph: &HedgeGraph<E, V, H> = self.as_ref();
        debug!(subgraph=%ref_graph.dot(subgraph),"Spinneys of subgraph");
        let _b: SuBitGraph = ref_graph.empty_subgraph();

        if subgraph.is_empty() {
            let mut spinneys = AHashSet::new();
            spinneys.insert(ref_graph.empty_subgraph());
            return spinneys;
        }

        let cycles = ref_graph.cycle_basis_of(subgraph).0;

        let _init_node = ref_graph.iter_nodes_of(subgraph).next().unwrap().0;
        let all_subcycles: Vec<_> = Cycle::all_sum_powerset_filter_map(&cycles, &Some)
            .map(|a| a.into_iter().map(|c| c.internal_graph(ref_graph)).collect())
            .unwrap();

        let dod_cache = RefCell::new(AHashMap::new());

        let mut spinneys: AHashSet<_> = InternalSubGraph::all_ops_iterative_filter_map(
            &all_subcycles,
            &|a, b| a.union(b),
            &|union| {
                // println!("{}", self.as_ref().dot(&union));
                let cached_dod = dod_cache.borrow().get(&union).copied();
                let keep = match cached_dod {
                    Some(keep) => keep,
                    None => {
                        let keep = self.local_dod(&union) >= 0;
                        dod_cache.borrow_mut().insert(union.clone(), keep);
                        keep
                    }
                };
                if keep { Some(union) } else { None }
            },
        );

        spinneys.insert(ref_graph.empty_subgraph());

        spinneys
    }
}

impl AsRef<HedgeGraph<Edge, Vertex, HedgeData>> for Graph {
    fn as_ref(&self) -> &HedgeGraph<Edge, Vertex, HedgeData> {
        &self.underlying
    }
}

impl Graph {
    /// Reject source integrals whose loop-energy contours do not vanish at
    /// infinity. Check the existing unpruned cycle-union inventory so this
    /// source-level contract does not depend on UV-spinney pruning.
    pub(crate) fn ensure_energy_convergent_cycles<S>(&self, domain: &S) -> Result<()>
    where
        S: SubGraphLike<Base = SuBitGraph>,
    {
        let numerator = crate::numerator::AppliedFeynmanRule::from_tensor(
            self.production_numerator_tensor_for_full_3d_expression()
                .undo_shorthands()
                .expect(
                    "UV power-counting shorthand materialization must preserve tensor interfaces",
                ),
        )
        .get_single_atom()
        .expect("Graph numerator should be available");
        if numerator.is_zero() {
            return Ok(());
        }
        let mut failures = self
            .all_cycle_unions(domain)
            .into_iter()
            .filter(|cycle| !cycle.is_empty())
            .filter_map(|cycle| {
                let loop_count = self.n_loops(&cycle.filter);
                // `compute_dod` deliberately covers only the edge and vertex
                // rules used by UV classification. Source convergence instead
                // sees the complete factorized production numerator, including
                // graph-global factors and momentum dependence stored outside
                // this cycle. The production helper excludes initial-cut
                // factors without changing UV DOD semantics or expanding the
                // numerator.
                let lmb = self.lmb_of(&cycle.filter);
                let integrand = &numerator / self.denominator(&cycle.filter, &self.model, |_| 1);
                let four_d_dod = self
                    .uv_rescaled(cycle.filter.included(), loop_count, &lmb, &lmb, &integrand)
                    .trailing_exponent(GS.rescale)
                    .expect("UV momentum power counting failed");
                // The rescaled source already contains the four-dimensional
                // loop measure; retain one energy measure per loop instead.
                let energy_dod = four_d_dod - 3 * loop_count as i32;
                (energy_dod >= 0)
                    .then(|| (cycle.string_label(), loop_count, four_d_dod, energy_dod))
            })
            .collect::<Vec<_>>();
        failures.sort();

        if failures.is_empty() {
            return Ok(());
        }

        let details = failures
            .into_iter()
            .map(|(cycle, loop_count, four_d_dod, energy_dod)| {
                format!("cycle {cycle}: L={loop_count}, DOD_4D={four_d_dod}, DOD_E={energy_dod}")
            })
            .collect::<Vec<_>>()
            .join("; ");
        Err(eyre!(
            "graph `{}` contains a loop-energy nonconvergent integral ({details}); expected DOD_E < 0 for every cycle union",
            self.name,
        ))
    }
}

impl UltravioletGraph for Graph {
    fn dummy_less_full_crown<S: SubGraphLike>(&self, subgraph: &S) -> S::Base
    where
        S::Base: ModifySubSet<Hedge>,
    {
        let a = self.full_crown(subgraph);
        let mut ac = a.clone();

        a.included_iter().for_each(|a| {
            if self[self[&a]].is_dummy {
                ac.sub(a);
            }
        });

        ac
    }

    // fn concretize_spinney<S: SubGraphLike<Base = SuBitGraph>>(&self, s: &S) -> Graph {
    //     let mut underlying = self.underlying.clone();
    //     let dod = self.dod(s);
    //     let cc = underlying.connected_components(s);

    //     for c in cc{

    //     let v = Vertex {

    //     }
    //     underlying.identify_nodes_without_self_edges(s, node_data_merge);
    //     };
    //     }

    //     self.clone()
    // }

    fn denominator<S: SubGraphLike, T: Fn(&Edge) -> isize>(
        &self,
        subgraph: &S,
        model: &Model,
        edge_powers: T,
    ) -> Atom {
        let symbols = feynkit_graph::expressions::PropagatorSymbols {
            momentum: GS.emr_mom,
            denominator: GS.den,
        };
        let result = feynkit_graph::expressions::GraphExpressions::denominator_of(
            &self.underlying,
            subgraph,
            |edge_id, edge| {
                Ok::<_, std::convert::Infallible>(symbols.denominator(
                    edge_id,
                    &edge.mass_atom(model).pow(2),
                    GS.dim,
                ))
            },
            |_, edge| edge_powers(edge),
        );
        match result {
            Ok(denominator) => denominator,
            Err(never) => match never {},
        }
    }

    fn numerator<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
    ) -> Result<Numerator<AppliedFeynmanRule>> {
        let num = Numerator::default();

        num.fill_in_reduced(self, subgraph, without)
    }

    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32 {
        let lmb = self.lmb_of(subgraph);
        let empty = self.underlying.empty_subgraph();
        // Mass terms do not affect the leading UV degree. Building the power-
        // counting denominator with zero masses keeps this structural query
        // independent of model resolution while the physical denominator
        // remains explicitly model-aware.
        let mut denominator = Atom::one();
        for (pair, edge_id, _) in self.underlying.iter_edges_of(subgraph) {
            if pair.is_paired() {
                denominator *= feynkit_graph::expressions::PropagatorSymbols {
                    momentum: GS.emr_mom,
                    denominator: GS.den,
                }
                .denominator(edge_id, &Atom::Zero, GS.dim);
            }
        }
        let mut numerator = self
            .numerator(subgraph, &empty)
            .expect("graph numerator must have a valid tensor interface");
        numerator.state.expr =
            numerator.state.expr.undo_shorthands().expect(
                "UV power-counting shorthand materialization must preserve tensor interfaces",
            );
        let integrand = numerator
            .to_d_dim(GS.dim)
            .expect("UV power-counting dimension conversion must preserve tensor interfaces")
            .get_single_atom()
            .unwrap()
            / denominator;
        let nloops: usize = self.n_loops(subgraph);
        self.uv_rescaled(subgraph.included(), nloops, &lmb, &lmb, &integrand)
            .trailing_exponent(GS.rescale)
            .expect("UV momentum power counting failed")
    }

    fn local_dod<S: SubGraphLike>(&self, subgraph: &S) -> i32 {
        let mut dod: i32 = 4 * self.n_loops(subgraph) as i32;
        for (p, _, e) in self.underlying.iter_edges_of(subgraph) {
            if p.is_paired() {
                dod += e.data.dod.deref();
            }
        }

        for (_, _, n) in self.underlying.iter_nodes_of(subgraph) {
            dod += n.dod.deref();
        }

        dod
    }
}

pub trait UVE {
    fn mass_atom(&self, model: &crate::model::Model) -> Atom;
    fn particle_pdg_code(&self, model: &crate::model::Model) -> Option<isize>;
    fn is_massive(&self, model: &crate::model::Model) -> bool;
    fn is_fermion(&self, model: &Model) -> bool;
    fn chemical_potential_atom(&self, model: &Model) -> Option<Atom>;
}

#[cfg(test)]
mod shared_expression_tests {
    use super::*;
    use crate::uv::spenso_lor_atom;
    use idenso::tensor::{ContractSettings, SymbolicTensor};
    use linnet::half_edge::involution::EdgeIndex;

    #[test]
    fn shared_propagator_matches_runtime_tensor_contraction() {
        crate::initialisation::test_initialise().unwrap();
        let edge = EdgeIndex(7);
        let mass_squared = symbolica::symbol!("shared_propagator_test::m").pow(2);
        let momentum_square =
            SymbolicTensor::infer_indexed(spenso_lor_atom(edge.0 as i32, edge.0, GS.dim).pow(2))
                .unwrap()
                .contract(ContractSettings {
                    collect_chains: false,
                    collect_traces: false,
                    ..Default::default()
                })
                .unwrap()
                .to_dots()
                .unwrap();
        let previous = GS.den(
            edge.0,
            GS.emr_mom.call(edge.0),
            &mass_squared,
            momentum_square.expression() - &mass_squared,
        );
        let shared = feynkit_graph::expressions::PropagatorSymbols {
            momentum: GS.emr_mom,
            denominator: GS.den,
        }
        .denominator(edge, &mass_squared, GS.dim);
        assert_eq!(shared, previous);
    }
}
