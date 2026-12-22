use feynkit_graph::DOD;
use feynkit_graph::expressions::{GraphExpressions, PropagatorSymbols};
use std::convert::Infallible;
use std::{cell::RefCell, collections::BTreeSet, ops::Deref};

use ahash::{AHashMap, AHashSet};
use color_eyre::Result;
use eyre::eyre;
use linnet::half_edge::{
    HedgeGraph, PowersetIterator,
    involution::Hedge,
    subgraph::{
        Cycle, InternalSubGraph, ModifySubSet, PairwiseSubSetOps, SuBitGraph, SubGraphLike,
        SubGraphOps, SubSetLike, SubSetOps, subset::SubSet,
    },
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::atom::AtomField,
    function,
    poly::series::Series,
};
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
        graph.full_crown(subgraph).included_iter().any(|hedge| {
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

    /// The loop-momentum basis, loop count and scalar `d`-dimensional
    /// numerator from which the UV degree of `subgraph` is counted.
    fn power_counting_numerator<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
    ) -> (LoopMomentumBasis, usize, Atom) {
        let lmb = self.lmb_of(subgraph);
        let empty = self.underlying.empty_subgraph();
        let mut numerator = self
            .numerator(subgraph, &empty)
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

    /// Both UV power-counting routes of `subgraph`, so tests can compare the
    /// structural degree, if it is decided, with the series degree.
    #[cfg(test)]
    fn compute_dod_routes<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
    ) -> (Option<i32>, i32) {
        let (lmb, n_loops, numerator) = self.power_counting_numerator(subgraph);
        let structural = self.structural_dod(subgraph, n_loops, &lmb, &numerator);
        (
            structural,
            self.series_dod(subgraph, n_loops, &lmb, numerator),
        )
    }

    /// Exact UV degree from the leading rescaling power of the numerator.
    ///
    /// [`Self::uv_rescaled`] is a local substitution, so the rescaled
    /// integrand factorizes into the rescaled numerator times one rescaled
    /// factor per paired edge. Each zero-mass power-counting denominator
    /// `den(e, Q, 0, Q^2)` becomes `den'/t^2` with `den'` regular and nonzero
    /// at `t = 0` (its propagator argument has the constant `Q_hard^2 -
    /// mUV^2` or `-mUV^2`), so each paired edge contributes exactly `+2` to
    /// the leading exponent, whether or not the edge carries loop momentum.
    /// Only the numerator, which already holds the `t^(-4L)` measure after
    /// rescaling, needs inspection, and that is done structurally by
    /// [`leading_rescale_order`] without building the denominator or a series.
    fn structural_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        n_loops: usize,
        lmb: &LoopMomentumBasis,
        numerator: &Atom,
    ) -> Option<i32> {
        if numerator.is_zero()
            || numerator.contains_symbol(GS.rescale)
            || numerator.contains_symbol(GS.den)
        {
            return None;
        }
        let rescaled = self.uv_rescaled(subgraph.included(), n_loops, lmb, lmb, numerator);
        let (numerator_order, _) = leading_rescale_order(rescaled.as_view(), GS.rescale)?;
        let paired_edges = self
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .count();
        let leading =
            numerator_order.checked_add(i64::try_from(paired_edges).ok()?.checked_mul(2)?)?;
        i32::try_from(leading.checked_neg()?).ok()
    }

    /// UV degree from the Laurent series of the complete rescaled integrand.
    fn series_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        n_loops: usize,
        lmb: &LoopMomentumBasis,
        numerator: Atom,
    ) -> i32 {
        // Mass terms do not affect the leading UV degree. Building the power-
        // counting denominator with zero masses keeps this structural query
        // independent of model resolution while the physical denominator
        // remains explicitly model-aware.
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
        let integrand = numerator / denominator;
        // `trailing_exponent` first exposes the rescaling parameter from
        // `spenso::bracket` payloads, which a plain series would treat as
        // opaque functions of it.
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

        num.fill_in_reduced(self, subgraph, without)
    }

    /// The structural route ([`Graph::structural_dod`]) reads the leading
    /// power of the rescaling parameter directly off the factorized numerator
    /// in one pass. It declines whenever it cannot decide the degree exactly,
    /// and only then does the series route ([`Graph::series_dod`]) run. Test
    /// builds also run the series route whenever the structural route decides,
    /// and assert that both degrees agree.
    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32 {
        let (lmb, n_loops, numerator) = self.power_counting_numerator(subgraph);
        let structural = self.structural_dod(subgraph, n_loops, &lmb, &numerator);
        #[cfg(test)]
        if let Some(structural) = structural {
            let series = self.series_dod(subgraph, n_loops, &lmb, numerator);
            assert_eq!(
                structural, series,
                "structural and series UV power counting disagree"
            );
            return structural;
        }
        structural.unwrap_or_else(|| self.series_dod(subgraph, n_loops, &lmb, numerator))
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

/// Most terms that the expansion of all tied leading coefficients of a sum in
/// [`leading_rescale_order`] may produce together, as bounded by
/// [`polynomial_expansion_bound`], before the structural route declines to
/// expand.
const MAX_TIED_EXPANSION_TERMS: usize = 4096;

/// Leading power of `t` near `t = 0`, and its `t`-free coefficient, read off
/// the structure of `view` in a single pass.
///
/// Products add exponents and sums keep their lowest order. Every factor and
/// every lone leading term is proven nonzero by the same recursion, including
/// the bases of `t`-free powers. When several terms of a sum share the lowest
/// order, their coefficients are added and expanded, so an exact cancellation
/// is detected rather than assumed away; this requires coefficients whose
/// expansion is a canonical polynomial of bounded size.
///
/// Returns `None` whenever the order cannot be decided this way: `t` inside a
/// function argument or an exponent, `t` in the base of a non-integer power,
/// a call of a Symbolica built-in function such as `sin` or `sqrt`, whose
/// identities expansion does not apply, a zero factor, a cancelling leading
/// order, tied coefficients that [`polynomial_expansion_bound`] cannot
/// expand canonically, or tied coefficients whose expansions could together
/// exceed [`MAX_TIED_EXPANSION_TERMS`] terms. Callers then fall back to the
/// exact series expansion.
fn leading_rescale_order(view: AtomView<'_>, t: Symbol) -> Option<(i64, Atom)> {
    match view {
        AtomView::Num(number) => (!number.is_zero()).then(|| (0, view.to_owned())),
        AtomView::Var(variable) => Some(if variable.get_symbol() == t {
            (1, Atom::one())
        } else {
            (0, view.to_owned())
        }),
        // Built-in functions obey identities such as `sin(x)^2 + cos(x)^2 =
        // 1` or `exp(log(x)) = x` that neither normalization nor
        // expansion applies, so a call can hide a zero.
        AtomView::Fun(function) => (!function.get_symbol().is_builtin()
            && !view.contains_symbol(t))
        .then(|| (0, view.to_owned())),
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            if exponent.contains_symbol(t) {
                return None;
            }
            // Recurse even into a `t`-free base, so that a base which
            // vanishes identically is not mistaken for a nonzero constant.
            let (base_order, base_coefficient) = leading_rescale_order(base, t)?;
            if !base.contains_symbol(t) {
                // A proven nonzero `t`-free base raised to a `t`-free
                // exponent is its own nonzero leading coefficient.
                return Some((0, view.to_owned()));
            }
            let exponent = i64::try_from(exponent).ok()?;
            Some((
                base_order.checked_mul(exponent)?,
                base_coefficient.pow(Atom::num(exponent)),
            ))
        }
        AtomView::Mul(product) => {
            let mut order = 0i64;
            let mut coefficients = Vec::with_capacity(product.get_nargs());
            for factor in product.iter() {
                let (factor_order, coefficient) = leading_rescale_order(factor, t)?;
                order = order.checked_add(factor_order)?;
                coefficients.push(coefficient);
            }
            Some((order, Atom::product(&coefficients)))
        }
        AtomView::Add(sum) => {
            let mut lowest: Option<i64> = None;
            let mut tied = Vec::new();
            for term in sum.iter() {
                let (order, coefficient) = leading_rescale_order(term, t)?;
                match lowest {
                    Some(current) if order > current => {}
                    Some(current) if order == current => tied.push(coefficient),
                    _ => {
                        lowest = Some(order);
                        tied.clear();
                        tied.push(coefficient);
                    }
                }
            }
            let lowest = lowest?;
            let coefficient = if tied.len() == 1 {
                tied.pop()?
            } else {
                // The budget covers the expansion of the whole tied sum.
                let mut total_terms = 0usize;
                for coefficient in &tied {
                    let terms = polynomial_expansion_bound(
                        coefficient.as_view(),
                        MAX_TIED_EXPANSION_TERMS,
                    )?;
                    total_terms = total_terms
                        .checked_add(terms)
                        .filter(|&total| total <= MAX_TIED_EXPANSION_TERMS)?;
                }
                Atom::sum(&tied).expand()
            };
            (!coefficient.is_zero()).then_some((lowest, coefficient))
        }
    }
}

/// An upper bound on the number of terms of the full expansion of `view`,
/// or `None` once that bound exceeds `cap` or when expansion cannot decide
/// whether a sum containing `view` vanishes.
///
/// Expansion multiplies out positive integer powers only, so it decides
/// whether a polynomial vanishes but leaves rational and radical expressions
/// uncombined: `x/(x+y) + y/(x+y) - 1` expands to a nonzero atom. Every power
/// must therefore have a positive integer exponent that fits a `u32`, which
/// also bounds the expansion of `b^n` by `bound(b)^n`. Sums add the bounds of
/// their terms and products multiply those of their factors.
///
/// Expansion keeps function calls as opaque atoms and leaves their arguments
/// untouched, so a call counts as one term only if it is not a Symbolica
/// built-in and its arguments are in the canonical form checked by
/// [`is_canonical_argument`]. Symbolica built-in constants kept as symbols,
/// such as `𝑖`, satisfy identities that expansion does not apply and are
/// declined as well.
fn polynomial_expansion_bound(view: AtomView<'_>, cap: usize) -> Option<usize> {
    let bound = match view {
        AtomView::Num(_) => 1,
        AtomView::Var(variable) => {
            if variable.get_symbol().is_builtin() {
                return None;
            }
            1
        }
        AtomView::Fun(function) => {
            if function.get_symbol().is_builtin() || !function.iter().all(is_canonical_argument) {
                return None;
            }
            1
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            let exponent = positive_u32_exponent(exponent)?;
            polynomial_expansion_bound(base, cap)?.checked_pow(exponent)?
        }
        AtomView::Mul(product) => {
            let mut bound = 1usize;
            for factor in product.iter() {
                bound = bound.checked_mul(polynomial_expansion_bound(factor, cap)?)?;
                if bound > cap {
                    return None;
                }
            }
            bound
        }
        AtomView::Add(sum) => {
            let mut bound = 0usize;
            for term in sum.iter() {
                bound = bound.checked_add(polynomial_expansion_bound(term, cap)?)?;
                if bound > cap {
                    return None;
                }
            }
            bound
        }
    };
    (bound <= cap).then_some(bound)
}

/// Whether the function argument `view` is a normalized, fully expanded
/// polynomial in symbols and calls of the same kind, whose syntax is then
/// canonical: two such arguments are equal exactly when they are identical.
fn is_canonical_argument(view: AtomView<'_>) -> bool {
    match view {
        AtomView::Num(_) => true,
        AtomView::Var(variable) => !variable.get_symbol().is_builtin(),
        AtomView::Fun(function) => {
            !function.get_symbol().is_builtin() && function.iter().all(is_canonical_argument)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            positive_u32_exponent(exponent).is_some()
                && matches!(base, AtomView::Var(_) | AtomView::Fun(_))
                && is_canonical_argument(base)
        }
        AtomView::Mul(product) => product
            .iter()
            .all(|factor| !matches!(factor, AtomView::Add(_)) && is_canonical_argument(factor)),
        AtomView::Add(sum) => sum.iter().all(is_canonical_argument),
    }
}

/// The exponent `view` as a positive integer that fits a `u32`, if it is one.
fn positive_u32_exponent(view: AtomView<'_>) -> Option<u32> {
    i64::try_from(view)
        .ok()
        .and_then(|exponent| u32::try_from(exponent).ok())
        .filter(|&exponent| exponent > 0)
}

#[cfg(test)]
mod power_counting_tests {
    use super::*;
    use crate::graph::parse::IntoGraph;
    use crate::initialisation;
    use crate::utils;
    use idenso::color::CS;
    use idenso::dirac::AGS;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::abstract_index::AIND_SYMBOLS;
    use symbolica::{parse, symbol};

    const DOD2_BUBBLE: &str =
        include_str!("../../../../tests/resources/graphs/scalar/dod2_bubble.dot");
    const DOD2_BUBBLE_EDGE_3: &str = "(Q(0,spenso::mink(4,edge(3,1)))+Q(3,spenso::mink(4,edge(3,1))))*-1𝑖*Q(0,spenso::mink(4,edge(3,1)))";
    const RQFT_GHOST_3L: &str =
        include_str!("../../../../tests/resources/graphs/uv_tests/rqft_ghG_3l.dot");

    fn leading(expression: &str) -> Option<(i64, Atom)> {
        let t = symbol!("power_counting_tests::t");
        let expression = parse!(expression.replace('t', "power_counting_tests::t"));
        leading_rescale_order(expression.as_view(), t)
    }

    fn term_bound(expression: &str) -> Option<usize> {
        polynomial_expansion_bound(parse!(expression).as_view(), MAX_TIED_EXPANSION_TERMS)
    }

    /// The dod2 bubble with the numerator of edge 3 multiplied by `factor`.
    fn bubble_with_edge_3_factor(factor: &str) -> Graph {
        assert!(DOD2_BUBBLE.contains(DOD2_BUBBLE_EDGE_3));
        let source = DOD2_BUBBLE.replacen(
            DOD2_BUBBLE_EDGE_3,
            &format!("({DOD2_BUBBLE_EDGE_3})*({factor})"),
            1,
        );
        source
            .into_graph(&utils::load_generic_model("scalars"))
            .unwrap()
    }

    fn loop_cycle(graph: &Graph) -> SuBitGraph {
        graph
            .spinneys(&graph.no_dummy())
            .into_iter()
            .find(|cycle| !cycle.is_empty())
            .expect("the scalar bubble has one loop-active cycle union")
            .filter
    }

    #[test]
    fn leading_rescale_order_reads_products_sums_and_powers() {
        initialisation::test_initialise().unwrap();
        let (order, coefficient) = leading("x^2/t^3*(y+t)").unwrap();
        assert_eq!(order, -3);
        assert_eq!(coefficient, parse!("x^2*y"));

        let (order, coefficient) = leading("(x/t+y)^2 + z/t^2").unwrap();
        assert_eq!(order, -2);
        assert_eq!(coefficient, parse!("x^2+z"));

        let (order, coefficient) = leading("f(x)^(1/2)*t^4").unwrap();
        assert_eq!(order, 4);
        assert_eq!(coefficient, parse!("f(x)^(1/2)"));

        // A lone leading term may keep rational and radical `t`-free factors.
        let (order, coefficient) = leading("(x+1)^(1/2)/(x^2-1)/t^2 + y/t").unwrap();
        assert_eq!(order, -2);
        assert_eq!(coefficient, parse!("(x+1)^(1/2)/(x^2-1)"));
    }

    #[test]
    fn leading_rescale_order_declines_undecidable_orders() {
        initialisation::test_initialise().unwrap();
        // A cancelling leading order needs the next order of every term.
        assert_eq!(leading("(x/t+y)^2 - x^2/t^2"), None);
        // `t` inside a function, an exponent or a non-integer power is not
        // polynomial.
        assert_eq!(leading("f(x*t)"), None);
        assert_eq!(leading("x^t"), None);
        assert_eq!(leading("(x+t)^(1/2)"), None);
        assert_eq!(leading("0"), None);
    }

    #[test]
    fn leading_rescale_order_proves_t_free_power_bases_nonzero() {
        initialisation::test_initialise().unwrap();
        let hidden_zero = "((x+1)^2-x^2-2*x-1)";
        assert_eq!(leading(&format!("{hidden_zero}^2")), None);
        assert_eq!(leading(&format!("{hidden_zero}^(1/2)")), None);
        // A vanishing factor declines even beyond the leading order.
        assert_eq!(leading(&format!("y/t + {hidden_zero}^2/t^2")), None);
    }

    #[test]
    fn leading_rescale_order_declines_rational_cancellations() {
        initialisation::test_initialise().unwrap();
        // Expansion does not bring rational terms to a common denominator.
        assert_eq!(leading("(1/(x^2-1) - 1/((x-1)*(x+1)))/t^2 + y/t"), None);
        assert_eq!(leading("x/(x+y)/t + y/(x+y)/t - 1/t"), None);
        assert_eq!(leading("(x^(1/2)*y^(1/2) - (x*y)^(1/2))/t^2 + y/t"), None);
        // Positive integer powers alone stay decidable.
        let (order, coefficient) = leading("(x+1)^2/t - x^2/t - 2*x/t + y").unwrap();
        assert_eq!(order, -1);
        assert_eq!(coefficient, parse!("1"));
    }

    #[test]
    fn leading_rescale_order_bounds_tied_expansions() {
        initialisation::test_initialise().unwrap();
        assert_eq!(term_bound("(a+b)*(c+d+e) + f"), Some(7));
        assert_eq!(term_bound("(x+1)^12"), Some(MAX_TIED_EXPANSION_TERMS));
        assert_eq!(term_bound("(x+1)^13"), None);

        let (order, _) = leading("(x+1)^11/t + y/t").unwrap();
        assert_eq!(order, -1);
        assert_eq!(leading("(x+1)^13/t + y/t"), None);
        // The budget covers the whole tied sum, not each term on its own:
        // `4096 + 1` terms exceed it.
        assert_eq!(leading("(x+1)^12/t + y/t"), None);
        let binomial_powers = (1..=5)
            .map(|index| format!("(x{index}+y{index})^10"))
            .collect::<Vec<_>>();
        assert!(
            binomial_powers
                .iter()
                .all(|power| term_bound(power) == Some(1024))
        );
        let (order, _) = leading(&format!("{}/t + z/t", binomial_powers[0])).unwrap();
        assert_eq!(order, -1);
        assert_eq!(
            leading(&format!("{} + t", binomial_powers.join(" + "))),
            None
        );

        let binomials = (1..=14)
            .map(|index| format!("(x{index}+y{index})"))
            .collect::<Vec<_>>()
            .join("*");
        assert_eq!(term_bound(&binomials), None);
        assert_eq!(leading(&format!("{binomials} + z")), None);
        // A lone leading term is never expanded, whatever its size.
        assert_eq!(leading(&format!("{binomials}/t + z")).unwrap().0, -1);
    }

    #[test]
    fn leading_rescale_order_expands_only_positive_u32_powers() {
        initialisation::test_initialise().unwrap();
        assert_eq!(term_bound("x^4294967295"), Some(1));
        for power in [
            "(x+1)^-13",
            "x^-1",
            "x^(1/2)",
            "x^y",
            "x^4294967296",
            "(x+y)^4294967296",
        ] {
            assert_eq!(term_bound(power), None, "{power}");
        }
        // Equal to `t`, but no expansion can multiply out these powers.
        assert_eq!(
            leading("(x+y)^4294967297 - x*(x+y)^4294967296 - y*(x+y)^4294967296 + t"),
            None
        );
    }

    #[test]
    fn leading_rescale_order_declines_builtin_functions() {
        initialisation::test_initialise().unwrap();
        // Equal to `1/t`, but no expansion applies `sin^2 + cos^2 = 1`.
        assert_eq!(leading("1/(sin(x)^2 + cos(x)^2 - 1 + t)"), None);
        assert_eq!(leading("log(x)/t"), None);
        assert_eq!(leading("log(x)^2/t + y/t"), None);
        // Expansion leaves function arguments untouched, so a tied call must
        // have canonical arguments.
        assert_eq!(leading("f(sin(x)^2 + cos(x)^2) - f(1) + t"), None);
        assert_eq!(leading("f((x+1)^2) - f(x^2+2*x+1) + t"), None);
        assert_eq!(leading("f(x/(x+y) + y/(x+y)) - f(1) + t"), None);
        let (order, coefficient) = leading("f(x, g(y)^2, 2*z+w) + h(x) + t").unwrap();
        assert_eq!(order, 0);
        assert_eq!(coefficient, parse!("f(x, g(y)^2, 2*z+w) + h(x)"));

        // Tensor, color and momentum symbols are not Symbolica built-ins.
        for symbol in [
            GS.emr_mom,
            GS.rescale,
            GS.uv_momentum_provenance,
            ETS.delta,
            ETS.metric,
            AGS.gamma,
            CS.f,
            CS.t,
            AIND_SYMBOLS.cind,
            symbol!("spenso::mink"),
            symbol!("spenso::bis"),
            symbol!("spenso::coad"),
        ] {
            assert!(!symbol.is_builtin(), "{symbol}");
        }
        assert!(Symbol::SIN.is_builtin() && Symbol::SQRT.is_builtin());
    }

    #[test]
    fn structural_power_counting_declines_builtin_functions() {
        initialisation::test_initialise().unwrap();
        let q3 = "Q(3,spenso::cind(0))";
        let hidden_zero = "(sin(MU)^2 + cos(MU)^2 - 1)";
        // The hidden zero leaves `1/Q` in the first factor and `1` in the second.
        for (label, factor, expected) in [
            ("builtin sum", format!("1/({hidden_zero} + {q3})"), 1),
            (
                "builtin coefficient",
                format!("1/(1 + {hidden_zero}*{q3})"),
                2,
            ),
        ] {
            let graph = bubble_with_edge_3_factor(&factor);
            let cycle = loop_cycle(&graph);
            let (structural, series) = graph.compute_dod_routes(&cycle);
            assert_eq!(structural, None, "{label}: structural degree");
            assert_eq!(series, expected, "{label}: series degree");
            assert_eq!(graph.compute_dod(&cycle), expected, "{label}");
        }
    }

    #[test]
    fn structural_power_counting_agrees_with_the_series() {
        initialisation::test_initialise().unwrap();
        let model = utils::load_generic_model("scalars");
        let marginal = DOD2_BUBBLE.replacen(
            "Q(2,spenso::mink(4,edge(2,1)))",
            "Q(2,spenso::cind(0))*Q(2,spenso::mink(4,edge(2,1)))",
            1,
        );
        // Same degree, but the leading powers of edge 3 cancel when its rule
        // is kept unexpanded: `(Q+1)^2 - Q^2`.
        let cancelling = DOD2_BUBBLE.replacen(
            DOD2_BUBBLE_EDGE_3,
            "(Q(3,spenso::cind(0))+1)^2-Q(3,spenso::cind(0))^2",
            1,
        );

        for (label, source, expected, must_be_structural) in [
            ("bubble", DOD2_BUBBLE.to_string(), 2, true),
            ("marginal", marginal, 3, true),
            ("cancelling", cancelling, 2, false),
        ] {
            let graph: Graph = source.into_graph(&model).unwrap();
            let cycle = loop_cycle(&graph);
            let (structural, series) = graph.compute_dod_routes(&cycle);
            assert_eq!(series, expected, "{label}: series degree");
            if must_be_structural {
                assert_eq!(structural, Some(expected), "{label}: structural degree");
            } else if let Some(structural) = structural {
                assert_eq!(structural, expected, "{label}: structural degree");
            }
            assert_eq!(graph.compute_dod(&cycle), expected, "{label}");

            // The empty subgraph has no loops and no paired edges.
            let empty: SuBitGraph = graph.empty_subgraph();
            let (structural, series) = graph.compute_dod_routes(&empty);
            assert_eq!(structural, Some(series), "{label}: empty subgraph");
        }
    }

    #[test]
    fn structural_power_counting_declines_hidden_zeros_and_brackets() {
        initialisation::test_initialise().unwrap();
        let q3 = "Q(3,spenso::cind(0))";
        for (label, factor, expected) in [
            // The squared coefficient of `Q^2` vanishes identically, so the
            // inverse scales like `1/Q` rather than `1/Q^2`.
            (
                "hidden zero power",
                format!("1/({q3} + ((MU+1)^2-MU^2-2*MU-1)^2*{q3}^2)"),
                1,
            ),
            // The coefficient of `Q` cancels only over a common denominator.
            (
                "rational cancellation",
                format!("1/(1 + (MU/(MU+1) + 1/(MU+1) - 1)*{q3})"),
                2,
            ),
            // The rescaling parameter must be exposed from bracket payloads.
            // A hard loop momentum scales like `1/t` ...
            ("bracket", format!("1/spenso::bracket({q3})"), 1),
            // ... while rescaling the integrated loop scale by `t` leaves the
            // payload of order zero.
            (
                "bracket with loop scale",
                format!("1/spenso::bracket({q3}*uvIntegratedLoopScale)"),
                2,
            ),
        ] {
            let graph = bubble_with_edge_3_factor(&factor);
            let cycle = loop_cycle(&graph);
            let (structural, series) = graph.compute_dod_routes(&cycle);
            assert_eq!(structural, None, "{label}: structural degree");
            assert_eq!(series, expected, "{label}: series degree");
            assert_eq!(graph.compute_dod(&cycle), expected, "{label}");
        }
    }

    #[test]
    fn structural_power_counting_matches_three_loop_ghost_cycle_unions() {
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
                let (structural, series) = graph.compute_dod_routes(&cycle.filter);
                assert_eq!(
                    structural,
                    Some(series),
                    "{}: cycle union {}",
                    graph.name,
                    cycle.string_label()
                );
                degrees.insert(series);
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
