use feynkit_graph::DOD;
use feynkit_graph::expressions::{GraphExpressions, PropagatorSymbols};
use std::convert::Infallible;
use std::{cell::RefCell, collections::BTreeSet, ops::Deref};

use ahash::{AHashMap, AHashSet};
use color_eyre::Result;
use eyre::eyre;
use linnet::half_edge::{
    HedgeGraph, PowersetIterator,
    involution::{EdgeIndex, Hedge},
    subgraph::{
        Cycle, Inclusion, InternalSubGraph, ModifySubSet, PairwiseSubSetOps, SuBitGraph,
        SubGraphLike, SubGraphOps, SubSetLike, SubSetOps, subset::SubSet,
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::atom::AtomField,
    function,
    poly::series::Series,
};
use symbolica_utils::AtomPrintExt;
use tracing::debug;

use crate::debug_tags;
use crate::uv::settings::CTIdentifier;
use crate::uv::{ApproximationType, SchemeResolver, SpinneyClass, UVgenerationSettings};
use crate::{
    graph::{Edge, FeynmanGraph, Graph, HedgeData, LMBext, LoopMomentumBasis, Vertex},
    integrands::process::param_builder::ParamBuilderGraph,
    model::Model,
    momentum::sample::LoopIndex,
    numerator::{AppliedFeynmanRule, GetSingleAtom, Numerator},
    settings::global::MediumSettings,
    utils::{GS, W_},
};

use super::Spinney;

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

    /// Canonical identity of a component: the codes of its boundary legs with
    /// every particle incoming, its internal particles and its topology. An
    /// outgoing particle enters as its antiparticle, so a self-conjugate one has
    /// the same code whatever the edge direction. Dummy edges are not legs.
    fn ct_identifier(&self, component: &SuBitGraph, model: &Model) -> CTIdentifier;

    /// Classify a connected component with apparent degree `dod`.
    fn spinney_class(&self, component: &SuBitGraph, model: &Model, dod: i32) -> SpinneyClass;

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
        let boundary = self.dummy_less_full_crown(subgraph);
        boundary.included_iter().any(|hedge| {
            let edge_id = graph[&hedge];
            graph[edge_id].is_massive(model)
        })
    }

    fn classify_spinney<E, V, H>(
        &self,
        spinney: InternalSubGraph,
        model: &Model,
        resolver: &SchemeResolver<'_>,
        lmb: &LoopMomentumBasis,
    ) -> Result<Option<Spinney>>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        // The empty spinney is the root of every forest, not a vacuum
        // component: no prescription may remove it.
        if spinney.is_empty() {
            return Ok(Some(Spinney::empty(self)));
        }
        let dod = self.compute_dod(&spinney.filter);
        if dod < 0 {
            return Ok(None);
        }

        let class = self.spinney_class(&spinney.filter, model, dod);
        let resolution = resolver.resolve(&class);
        debug_tags!(#uv, #inspect;
            stage = "classify_spinney",
            component = %spinney.string_label(),
            scheme = %class.label(resolution.scheme),
            source = %resolution.source,
            file.class = ?class,
            "Resolved the renormalization scheme of a UV component"
        );
        if resolution.scheme == ApproximationType::Unsubtracted {
            return Ok(None);
        }
        let spinney = Spinney::with_scheme(spinney, self, lmb, resolution.scheme, dod)?;
        Ok(spinney.map(|spinney| spinney.with_class(class)))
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

        let resolver = settings.renormalization_prescription.bind(model)?;
        let graph = self.as_ref();
        let (connected, disconnected): (Vec<_>, Vec<_>) = self
            .spinneys(subgraph)
            .into_iter()
            .partition(|spinney| graph.connected_components(spinney).len() <= 1);

        let mut classified: Vec<_> = connected
            .into_iter()
            .filter_map(|spinney| {
                self.classify_spinney(spinney, model, &resolver, lmb)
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
        Self: AsRef<HedgeGraph<E, V, H>> + FeynmanGraph,
    {
        if !medium.removes_vacuum() {
            return;
        }

        // The selected observable annihilates vacuum weights. An operation covering
        // all loops leaves no medium dependence, even when tree edges survive.
        // Omit it before either 4D or 3D computation; spinneys contain no bridges
        // and no dummy lines.
        let graph = self.as_ref();
        let loops = graph.non_bridges_of(&self.no_dummy());
        let full_observable = InternalSubGraph::cleaned_filter_pessimist(loops, graph);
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
        i32::try_from(self.n_loops(subgraph))
            .ok()
            .and_then(|loops| loops.checked_mul(3))
            .and_then(|shift| self.compute_dod(subgraph).checked_sub(shift))
            .expect("loop-energy degree of divergence overflowed i32")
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
        let mut failures = Vec::new();
        for cycle in self.all_cycle_unions(domain) {
            if cycle.is_empty() {
                continue;
            }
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
            let label = cycle.string_label();
            let four_d_dod = self
                .uv_rescaled(cycle.filter.included(), loop_count, &lmb, &lmb, &integrand)
                .trailing_exponent(GS.rescale)
                .map_err(|error| {
                    eyre!(
                        "graph `{}`: UV momentum power counting of cycle {label} failed: {error}",
                        self.name,
                    )
                })?;
            // The rescaled source already contains the four-dimensional
            // loop measure; retain one energy measure per loop instead.
            let energy_dod = i32::try_from(loop_count)
                .ok()
                .and_then(|loops| loops.checked_mul(3))
                .and_then(|energy_shift| four_d_dod.checked_sub(energy_shift))
                .ok_or_else(|| {
                    eyre!(
                        "graph `{}`: loop-energy degree of cycle {label} overflowed i32 \
                         (DOD_4D={four_d_dod}, L={loop_count})",
                        self.name,
                    )
                })?;
            if energy_dod >= 0 {
                failures.push((label, loop_count, four_d_dod, energy_dod));
            }
        }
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

    /// The numerator of a region on which an operation of the UV forest acts. A vertex that no line
    /// of the region touches, only dummy lines or none, counts once, with the rest of the graph.
    pub(crate) fn region_numerator<S: SubGraphLike + SubSetOps>(
        &self,
        region: &S,
        without: &S,
    ) -> Result<Numerator<AppliedFeynmanRule>> {
        Numerator::default().fill_in_reduced(self, region, without, false)
    }

    /// The numerators of the dummy lines and of the vertices that no other line touches. They are
    /// factors of the graph, outside every operation of the UV forest.
    pub(crate) fn loose_numerator(&self) -> Result<Numerator<AppliedFeynmanRule>> {
        self.numerator(&self.full_filter(), &self.no_dummy())
    }

    /// Refuse the momentum or the energy of a line of `loops`, the loops that are left after the
    /// cuts, in [`Self::loose_numerator`]: the degree of a region would not count it, and no
    /// counterterm would contain it. A line or a loop momentum that the graph does not have is
    /// refused too; the import checks only the lines of `Q` and `Q3`.
    pub(crate) fn ensure_loop_momenta_inside_regions(&self, loops: &SuBitGraph) -> Result<()> {
        let n_edges = self.underlying.n_edges();
        let basis = &self.loop_momentum_basis.loop_edges.raw;
        let mut found = None;
        let loose = self.loose_numerator()?.state.expr;
        loose.expression().visitor(&mut |view| {
            if let AtomView::Fun(momentum) = view {
                let symbol = momentum.get_symbol();
                let index = momentum.iter().next().and_then(|i| usize::try_from(i).ok());
                let edge = if symbol == GS.loop_mom {
                    index.and_then(|i| basis.get(i).copied())
                } else if [GS.emr_mom, GS.emr_vec, GS.ose, GS.energy].contains(&symbol) {
                    index.filter(|&i| i < n_edges).map(EdgeIndex)
                } else {
                    return true;
                };
                if edge.is_none_or(|edge| loops.intersects(&self[&edge].1)) {
                    found = Some((view.to_owned(), edge.is_some()));
                }
            }
            found.is_none()
        });
        match found {
            None => Ok(()),
            Some((momentum, false)) => Err(eyre!(
                "graph '{}': {} in the numerator of a dummy line, or of a vertex that no propagator touches, names a line or a loop momentum that the graph does not have",
                self.name,
                momentum.to_bare_ordered_string()
            )),
            Some((momentum, true)) => Err(eyre!(
                "graph '{}': the loop momentum or energy {} is in the numerator of a dummy line, or of a vertex that no propagator touches. UV subtraction supports it only in the numerators of the loop",
                self.name,
                momentum.to_bare_ordered_string()
            )),
        }
    }

    /// The loop-momentum basis, loop count and scalar `d`-dimensional
    /// numerator from which the UV degree of `subgraph` is counted.
    fn power_counting_numerator<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
    ) -> (LoopMomentumBasis, usize, Atom) {
        let lmb = self.lmb_of(subgraph);
        let empty = self.underlying.empty_subgraph();
        let mut numerator = self
            .region_numerator(subgraph, &empty)
            .expect("graph numerator must have a valid tensor interface");
        numerator.state.expr =
            numerator.state.expr.undo_shorthands().expect(
                "UV power-counting shorthand materialization must preserve tensor interfaces",
            );
        let numerator = numerator
            .to_d_dim(GS.dim)
            .expect("UV power-counting dimension conversion must preserve tensor interfaces")
            .get_single_atom()
            .expect("UV power-counting numerator must reduce to a single scalar atom");
        (lmb, self.n_loops(subgraph), numerator)
    }

    /// Both UV power-counting routes of `subgraph`: the numerator-only degree,
    /// if it applies, and the degree with the explicit denominator.
    #[cfg(test)]
    fn compute_dod_routes<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
    ) -> (Option<i32>, i32) {
        let (lmb, n_loops, numerator) = self.power_counting_numerator(subgraph);
        (
            self.numerator_only_dod(subgraph, n_loops, &lmb, &numerator),
            self.explicit_denominator_dod(subgraph, n_loops, &lmb, numerator),
        )
    }

    /// UV degree of `subgraph` counted on its numerator alone, without
    /// building the power-counting denominator.
    ///
    /// [`Self::uv_rescaled`] is a local substitution, so the rescaled
    /// integrand factorizes into the rescaled numerator times one rescaled
    /// factor per paired edge. Each zero-mass power-counting denominator
    /// `den(e, Q, 0, Q^2)` becomes `den'/t^2` with `den'` regular and nonzero
    /// at `t = 0` (its propagator argument has the constant `Q_hard^2 -
    /// mUV^2` or `-mUV^2`), so each paired edge lowers the degree by exactly
    /// 2, whether or not the edge carries loop momentum. A numerator that
    /// vanishes identically has degree 0, like `0 / denominator`.
    ///
    /// Returns `None` if the numerator contains `GS.den` itself, which may
    /// cancel against the power-counting denominator, if power counting the
    /// rescaled numerator fails, or if the degree overflows;
    /// [`Self::explicit_denominator_dod`] then decides. In particular, the
    /// numerator degree may exceed `i32::MAX` while the full degree, lowered
    /// by the denominator, still fits.
    fn numerator_only_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        n_loops: usize,
        lmb: &LoopMomentumBasis,
        numerator: &Atom,
    ) -> Option<i32> {
        if numerator.contains_symbol(GS.den) {
            return None;
        }
        if numerator.is_zero() {
            return Some(0);
        }
        let Some(numerator_dod) = self
            .uv_rescaled(subgraph.included(), n_loops, lmb, lmb, numerator)
            .leading_scaling(GS.rescale)
            .ok()?
        else {
            return Some(0);
        };
        let paired_edges = self
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .count();
        let denominator_dod = i32::try_from(paired_edges).ok()?.checked_mul(2)?;
        numerator_dod.checked_sub(denominator_dod)
    }

    /// One zero-mass propagator denominator per paired edge of `subgraph`.
    ///
    /// Mass terms do not affect the leading UV degree. Building the power-
    /// counting denominator with zero masses keeps this structural query
    /// independent of model resolution while the physical denominator
    /// remains explicitly model-aware.
    fn power_counting_denominator<S: SubGraphLike>(&self, subgraph: &S) -> Atom {
        let symbols = PropagatorSymbols {
            momentum: GS.emr_mom,
            denominator: GS.den,
        };
        let mut denominator = Atom::one();
        for (pair, edge_id, _) in self.underlying.iter_edges_of(subgraph) {
            if pair.is_paired() {
                denominator *= symbols.denominator(edge_id, &Atom::Zero, GS.dim);
            }
        }
        denominator
    }

    /// UV degree from the series of the complete rescaled integrand, with the
    /// explicit [`Graph::power_counting_denominator`].
    fn explicit_denominator_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        n_loops: usize,
        lmb: &LoopMomentumBasis,
        numerator: Atom,
    ) -> i32 {
        let integrand = numerator / self.power_counting_denominator(subgraph);
        self.uv_rescaled(subgraph.included(), n_loops, lmb, lmb, &integrand)
            .trailing_exponent(GS.rescale)
            .expect("UV momentum power counting failed")
    }
}

impl UltravioletGraph for Graph {
    fn ct_identifier(&self, component: &SuBitGraph, model: &Model) -> CTIdentifier {
        self.component_identifier(component, model)
    }

    fn spinney_class(&self, component: &SuBitGraph, model: &Model, dod: i32) -> SpinneyClass {
        self.component_class(component, model, dod)
    }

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
        let symbols = PropagatorSymbols {
            momentum: GS.emr_mom,
            denominator: GS.den,
        };
        let result = GraphExpressions::denominator_of(
            &self.underlying,
            subgraph,
            |edge_id, edge| {
                Ok::<_, Infallible>(symbols.denominator(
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

        num.fill_in_reduced(self, subgraph, without, true)
    }

    /// Counts the degree on the numerator alone
    /// (`Graph::numerator_only_dod`) and builds the explicit denominator
    /// (`Graph::explicit_denominator_dod`) only when that does not apply.
    /// Test builds compute both degrees whenever the numerator-only degree
    /// applies, and assert that they agree.
    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32 {
        let (lmb, n_loops, numerator) = self.power_counting_numerator(subgraph);
        let numerator_only = self.numerator_only_dod(subgraph, n_loops, &lmb, &numerator);
        #[cfg(test)]
        if let Some(numerator_only) = numerator_only {
            let explicit = self.explicit_denominator_dod(subgraph, n_loops, &lmb, numerator);
            assert_eq!(
                numerator_only, explicit,
                "numerator-only and explicit-denominator UV power counting disagree"
            );
            return numerator_only;
        }
        numerator_only
            .unwrap_or_else(|| self.explicit_denominator_dod(subgraph, n_loops, &lmb, numerator))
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
mod power_counting_tests {
    use super::*;
    use crate::graph::parse::IntoGraph;
    use crate::initialisation;
    use crate::utils;
    use idenso::tensor::SymbolicTensor;
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::network::tags::SPENSO_TAG;

    const DOD2_BUBBLE: &str =
        include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot");
    const DOD2_BUBBLE_EDGE_3: &str = "(Q(0,spenso::mink(4,edge(3,1)))+Q(3,spenso::mink(4,edge(3,1))))*-1𝑖*Q(0,spenso::mink(4,edge(3,1)))";
    const RQFT_GHOST_3L: &str =
        include_str!("../../../../tests/resources/graphs/uv_tests/rqft_ghG_3l.dot");
    const DOD2_BUBBLE_EDGE_2: &str =
        "1𝑖*Q(0,spenso::mink(4,edge(2,1)))*Q(2,spenso::mink(4,edge(2,1)))";
    const Q2: &str = "Q(2,spenso::cind(0))";
    const Q3: &str = "Q(3,spenso::cind(0))";

    /// The dod2 bubble with the numerators of edges 2 and 3 replaced by
    /// `edge_2` and `edge_3`.
    fn bubble_with_numerators(edge_2: &str, edge_3: &str) -> Graph {
        assert!(DOD2_BUBBLE.contains(DOD2_BUBBLE_EDGE_2));
        assert!(DOD2_BUBBLE.contains(DOD2_BUBBLE_EDGE_3));
        DOD2_BUBBLE
            .replacen(DOD2_BUBBLE_EDGE_2, edge_2, 1)
            .replacen(DOD2_BUBBLE_EDGE_3, edge_3, 1)
            .into_graph(&utils::load_generic_model("scalars"))
            .unwrap()
    }

    /// The dod2 bubble with the numerator of edge 2 replaced by `numerator`.
    fn bubble_with_edge_2(numerator: &str) -> Graph {
        bubble_with_numerators(numerator, DOD2_BUBBLE_EDGE_3)
    }

    /// The dod2 bubble with the numerator of edge 3 replaced by `numerator`.
    fn bubble_with_edge_3(numerator: &str) -> Graph {
        bubble_with_numerators(DOD2_BUBBLE_EDGE_2, numerator)
    }

    /// The dod2 bubble with the numerator of edge 3 multiplied by `factor`.
    fn bubble_with_edge_3_factor(factor: &str) -> Graph {
        bubble_with_edge_3(&format!("({DOD2_BUBBLE_EDGE_3})*({factor})"))
    }

    fn loop_cycle(graph: &Graph) -> SuBitGraph {
        graph
            .spinneys(&graph.no_dummy())
            .into_iter()
            .find(|cycle| !cycle.is_empty())
            .expect("the scalar bubble has one loop-active cycle union")
            .filter
    }

    /// The explicit-denominator degree read off a series truncated at the
    /// absolute order `t^1`, as counted before [`DOD::leading_scaling`].
    ///
    /// A convergent integrand truncates to an empty series whose trailing
    /// exponent still records its leading order. A vanishing integrand also
    /// truncates to an empty series, but its trailing exponent is then a
    /// truncation artifact rather than a degree.
    fn explicit_absolute_series_dod(graph: &Graph, subgraph: &SuBitGraph) -> i32 {
        let (lmb, n_loops, numerator) = graph.power_counting_numerator(subgraph);
        let integrand = numerator / graph.power_counting_denominator(subgraph);
        let mut rescaled = graph.uv_rescaled(subgraph.included(), n_loops, &lmb, &lmb, &integrand);
        if rescaled.contains_symbol(SPENSO_TAG.bracket) {
            rescaled = SymbolicTensor::infer(rescaled)
                .unwrap()
                .expose_scale_from_brackets(GS.rescale)
                .unwrap()
                .into_expression();
        }
        let degree = rescaled
            .series(GS.rescale, Atom::Zero, 1)
            .unwrap()
            .get_trailing_exponent();
        assert!(degree.is_integer(), "{degree}");
        i32::try_from(-degree.numerator().to_i64().unwrap()).unwrap()
    }

    /// Check that every power-counting route of `subgraph` yields `expected`,
    /// and that the numerator-only route applies exactly when `numerator_only`.
    fn assert_power_counting(
        graph: &Graph,
        subgraph: &SuBitGraph,
        expected: i32,
        numerator_only: bool,
        label: &str,
    ) {
        let routes = graph.compute_dod_routes(subgraph);
        assert_eq!(
            routes,
            (numerator_only.then_some(expected), expected),
            "{label}"
        );
        assert_eq!(
            explicit_absolute_series_dod(graph, subgraph),
            expected,
            "{label}: absolute series"
        );
        assert_eq!(graph.compute_dod(subgraph), expected, "{label}");
    }

    #[test]
    fn numerator_only_power_counting_matches_the_explicit_denominator() {
        initialisation::test_initialise().unwrap();
        let marginal = bubble_with_edge_2(&format!("({DOD2_BUBBLE_EDGE_2})*{Q2}"));
        let hidden_zero = "(sin(MU)^2+cos(MU)^2-1)";
        let propagator = PropagatorSymbols {
            momentum: GS.emr_mom,
            denominator: GS.den,
        }
        .denominator(EdgeIndex(3), &Atom::Zero, GS.dim)
        .to_canonical_string();
        let cases = [
            ("bubble", bubble_with_edge_3(DOD2_BUBBLE_EDGE_3), 2, true),
            ("marginal", marginal, 3, true),
            // The leading powers of edge 3 cancel when its rule is unexpanded.
            (
                "cancelling",
                bubble_with_edge_3(&format!("({Q3}+1)^2-{Q3}^2")),
                2,
                true,
            ),
            // The rescaled `Q3 = Q_hard/t - Q0` has a soft shift. The series
            // does not expand its coefficients, so it misses that the `1/t`
            // coefficient `2*Q_hard*(1-Q0) + 2*Q_hard*Q0 - 2*Q_hard` of this
            // vanishing numerator vanishes, and every route reports the
            // unexpanded degree. That degree is harmless, as the counterterm
            // of a vanishing numerator vanishes too.
            (
                "cancelling to zero with a soft shift",
                bubble_with_edge_3(&format!("({Q3}+1)^2-{Q3}^2-2*{Q3}-1")),
                2,
                true,
            ),
            // The squared coefficient of `Q^2` vanishes identically, so the
            // inverse scales like `1/Q` rather than `1/Q^2`.
            (
                "hidden zero power",
                bubble_with_edge_3_factor(&format!("1/({Q3}+((MU+1)^2-MU^2-2*MU-1)^2*{Q3}^2)")),
                1,
                true,
            ),
            // The coefficient of `Q` cancels only over a common denominator.
            (
                "rational cancellation",
                bubble_with_edge_3_factor(&format!("1/(1+(MU/(MU+1)+1/(MU+1)-1)*{Q3})")),
                2,
                true,
            ),
            (
                "built-in hidden zero",
                bubble_with_edge_3_factor(&format!("1/({hidden_zero}+{Q3})")),
                1,
                true,
            ),
            (
                "built-in hidden zero coefficient",
                bubble_with_edge_3_factor(&format!("1/(1+{hidden_zero}*{Q3})")),
                2,
                true,
            ),
            // The rescaling parameter must be exposed from bracket payloads. A
            // hard loop momentum scales like `1/t` ...
            (
                "bracket",
                bubble_with_edge_3_factor(&format!("1/spenso::bracket({Q3})")),
                1,
                true,
            ),
            // ... while rescaling the integrated loop scale by `t` leaves the
            // payload of order zero.
            (
                "bracket with loop scale",
                bubble_with_edge_3_factor(&format!(
                    "1/spenso::bracket({Q3}*uvIntegratedLoopScale)"
                )),
                2,
                true,
            ),
            (
                "convergent",
                bubble_with_edge_3_factor(&format!("1/{Q3}^5")),
                -3,
                true,
            ),
            // A propagator in the numerator may cancel against the explicit
            // denominator, so only the explicit route applies.
            (
                "propagator in numerator",
                bubble_with_edge_3_factor(&propagator),
                4,
                false,
            ),
        ];
        for (label, graph, expected, numerator_only) in cases {
            let cycle = loop_cycle(&graph);
            assert_power_counting(&graph, &cycle, expected, numerator_only, label);
            // The empty subgraph has no loops and no paired edges.
            let empty: SuBitGraph = graph.empty_subgraph();
            assert_power_counting(&graph, &empty, 0, true, &format!("{label}: empty subgraph"));
        }
    }

    /// A vanishing numerator has degree 0 on both routes, like `0 /
    /// denominator`. The absolute series is not compared: it truncates the
    /// vanishing integrand to an empty series whose trailing exponent is not
    /// a degree.
    #[test]
    fn vanishing_numerators_count_as_degree_zero() {
        initialisation::test_initialise().unwrap();
        for (label, graph) in [
            // The loop momentum of edge 2 rescales without a soft shift, so
            // the cancellation survives the rescaling.
            (
                "cancelling to zero",
                bubble_with_numerators(&format!("({Q2}+1)^2-{Q2}^2-2*{Q2}-1"), "1"),
            ),
            ("zero numerator", bubble_with_numerators("1", "0")),
        ] {
            let cycle = loop_cycle(&graph);
            let (lmb, n_loops, numerator) = graph.power_counting_numerator(&cycle);
            let rescaled = graph.uv_rescaled(cycle.included(), n_loops, &lmb, &lmb, &numerator);
            assert_eq!(
                rescaled.leading_scaling(GS.rescale).unwrap(),
                None,
                "{label}"
            );
            assert_eq!(graph.compute_dod_routes(&cycle), (Some(0), 0), "{label}");
            assert_eq!(graph.compute_dod(&cycle), 0, "{label}");
        }
    }

    /// The numerator and loop measure of this bubble scale like `t^-2^31`,
    /// beyond `i32`, while its two propagators bring the full degree back into
    /// `i32`. The numerator-only route then defers to the explicit denominator
    /// instead of failing.
    #[test]
    fn numerator_degree_overflow_falls_back_to_the_explicit_denominator() {
        initialisation::test_initialise().unwrap();
        let graph = bubble_with_numerators(&format!("{Q2}^2147483644"), "1");
        let cycle = loop_cycle(&graph);
        assert_eq!(graph.compute_dod_routes(&cycle), (None, 2147483644));
        assert_eq!(graph.compute_dod(&cycle), 2147483644);
    }

    /// The edge numerator `Q2^-2^31` has the edge degree `i32::MIN`, so
    /// subtracting the two powers of its propagator must fail rather than
    /// wrap.
    #[test]
    fn generated_dod_rejects_an_edge_degree_underflow() {
        initialisation::test_initialise().unwrap();
        let numerator = symbolica::parse!(&format!("{Q2}^-2147483648"));
        assert_eq!(numerator.edge_dod(GS.emr_mom, 2).unwrap(), i32::MIN);
        let numerator = SymbolicTensor::infer_indexed(numerator).unwrap();
        let error = Edge::generated_dod(EdgeIndex(2), &numerator)
            .unwrap_err()
            .to_string();
        assert!(error.contains("underflowed i32"), "{error}");
    }

    /// The relative expansion of the edge-2 numerator gives up before its
    /// lowest power `t^4096`. The source convergence check reports that
    /// unresolved power counting as an error instead of panicking.
    #[test]
    fn energy_convergence_rejects_an_unresolved_empty_series() {
        initialisation::test_initialise().unwrap();
        let graph = bubble_with_numerators(&format!("1/(1+{Q2}^-4096)-1"), "1");
        let error = graph
            .ensure_energy_convergent_cycles(&graph.no_dummy())
            .unwrap_err()
            .to_string();
        assert!(error.contains("UV momentum power counting"), "{error}");
        assert!(error.contains("not proven to vanish"), "{error}");
    }

    #[test]
    fn numerator_only_power_counting_matches_three_loop_ghost_cycle_unions() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("sm");
        let graphs = Graph::from_dot(RQFT_GHOST_3L, &model).unwrap();
        assert_eq!(graphs.len(), 78);
        let mut degrees = BTreeSet::new();
        for graph in &graphs {
            for cycle in graph.all_cycle_unions(&graph.no_dummy()) {
                if cycle.is_empty() {
                    continue;
                }
                let label = format!("{}: cycle union {}", graph.name, cycle.string_label());
                let (numerator_only, explicit) = graph.compute_dod_routes(&cycle.filter);
                assert_eq!(numerator_only, Some(explicit), "{label}");
                assert_eq!(
                    explicit_absolute_series_dod(graph, &cycle.filter),
                    explicit,
                    "{label}"
                );
                degrees.insert(explicit);
            }
        }
        // Nested and overlapping QCD cycle unions cover every degree from
        // convergent ones at -5 to divergent ones at 4.
        assert_eq!(degrees, (-5..=4).collect::<BTreeSet<_>>());
    }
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
