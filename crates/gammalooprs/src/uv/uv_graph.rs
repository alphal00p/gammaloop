use std::{cell::RefCell, collections::BTreeSet, ops::Deref};

use ahash::{AHashMap, AHashSet};
use linnet::half_edge::{
    HedgeGraph, PowersetIterator,
    involution::{Flow, Hedge, HedgePair},
    subgraph::{
        Cycle, InternalSubGraph, ModifySubSet, PairwiseSubSetOps, SuBitGraph, SubGraphLike,
        SubGraphOps, SubSetLike, SubSetOps, subset::SubSet,
    },
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    domains::atom::AtomField,
    function,
    poly::series::Series,
};
use tracing::debug;
use vakint::stage_timing::StageSpan;

use crate::{
    graph::{Edge, FeynmanGraph, Graph, HedgeData, LMBext, LoopMomentumBasis, Vertex},
    integrands::process::param_builder::ParamBuilderGraph,
    model::Model,
    momentum::sample::LoopIndex,
    numerator::{AppliedFeynmanRule, Numerator},
    utils::{GS, W_, symbolica_ext::DOD},
    uv::{ApproximationType, UVgenerationSettings, lorentz::LorentzCtx, settings::CTIdentifier},
};

use super::{DivergentWithoutBasis, Spinney, Wood};

/// The classifier's verdict on one spinney of a forest's root
/// ([`UltravioletGraph::classify_spinney_in`]).
///
/// ```
/// use gammalooprs::uv::uv_graph::SpinneyClass;
///
/// // Only a subtracted spinney enters the wood.
/// assert!(SpinneyClass::Convergent.subtracted().is_none());
/// assert!(SpinneyClass::Unsubtracted.subtracted().is_none());
/// ```
#[derive(Clone, Debug)]
pub enum SpinneyClass {
    /// Its degree of divergence, or that of one of its connected components,
    /// is negative: it is never subtracted.
    Convergent,
    /// Divergent, and a prescription rule sets `Unsubtracted` for it (a rule on
    /// the roles of its vertices): it has no counterterm, the spinneys nested
    /// in it keep theirs.
    Unsubtracted,
    /// Divergent and subtracted: the spinney with its prescription and degree.
    Subtracted(Spinney),
}

impl SpinneyClass {
    /// The spinney when it is subtracted (it then enters the wood).
    ///
    /// ```
    /// use gammalooprs::uv::uv_graph::SpinneyClass;
    ///
    /// assert!(SpinneyClass::Convergent.subtracted().is_none());
    /// ```
    pub fn subtracted(self) -> Option<Spinney> {
        match self {
            Self::Subtracted(spinney) => Some(spinney),
            Self::Convergent | Self::Unsubtracted => None,
        }
    }
}

pub trait UltravioletGraph: LMBext + FeynmanGraph + ParamBuilderGraph {
    fn n_loops<S: SubGraphLike, E, V, H>(&self, subgraph: &S) -> usize
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        self.as_ref().cyclotomatic_number(subgraph)
    }

    // fn concretize_spinney<S: SubGraphLike<Base = SuBitGraph>>(&self, subgraph: &S) -> Graph;

    /// The graph's name, for the refusals.
    fn graph_name(&self) -> &str;

    fn dummy_less_full_crown<S: SubGraphLike>(&self, subgraph: &S) -> S::Base
    where
        S::Base: ModifySubSet<Hedge> + SubGraphOps;

    ///Get the numerator of the graph.
    /// If multiply_prefactor is true, the numerator is multiplied by the global  prefactor. (just num not projector)
    fn numerator<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
    ) -> Numerator<AppliedFeynmanRule>;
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
    ) -> Result<Option<Spinney>, DivergentWithoutBasis>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let root = self.as_ref().full_filter();
        self.classify_spinney_in(spinney, &root, model, settings, lmb)
            .map(SpinneyClass::subtracted)
    }

    /// The classifier's verdict on a spinney of `root` (the subgraph whose
    /// forest is built; [`Self::classify_spinney`] is its subtracted case for
    /// the whole graph): the degree is counted on the numerator mapped by the
    /// Lorentz scheme (barred and hatted slots kept under BMHV), and a role
    /// rule of the prescription overrides applies only when the spinney is a
    /// proper subgraph of `root`.
    ///
    /// # Errors
    ///
    /// The spinney is divergent and has no loop-momentum basis: the graph
    /// cannot be renormalised, and the caller refuses it.
    ///
    /// ```
    /// use gammalooprs::{
    ///     graph::Graph,
    ///     model::Model,
    ///     uv::{
    ///         DivergentWithoutBasis, UVgenerationSettings, UltravioletGraph,
    ///         uv_graph::SpinneyClass,
    ///     },
    /// };
    ///
    /// // The number of spinneys of a graph that a prescription rule skips.
    /// fn skipped(
    ///     graph: &Graph,
    ///     model: &Model,
    ///     settings: &UVgenerationSettings,
    /// ) -> Result<usize, DivergentWithoutBasis> {
    ///     let root = graph.underlying.full_filter();
    ///     let mut skipped = 0;
    ///     for spinney in graph.spinneys(&root) {
    ///         let class = graph.classify_spinney_in(
    ///             spinney,
    ///             &root,
    ///             model,
    ///             settings,
    ///             &graph.loop_momentum_basis,
    ///         )?;
    ///         skipped += usize::from(matches!(class, SpinneyClass::Unsubtracted));
    ///     }
    ///     Ok(skipped)
    /// }
    /// # let _ = skipped;
    /// ```
    fn classify_spinney_in<E: UVE, V, H, R: SubGraphLike>(
        &self,
        spinney: InternalSubGraph,
        root: &R,
        model: &Model,
        settings: &UVgenerationSettings,
        lmb: &LoopMomentumBasis,
    ) -> Result<SpinneyClass, DivergentWithoutBasis>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        let lorentz = LorentzCtx::new(settings, model)
            .ok()
            .filter(LorentzCtx::is_bmhv);
        let dod = match &lorentz {
            Some(lorentz) => self.compute_dod_with(&spinney.filter, &|numerator| {
                lorentz.numerator_dimensions(numerator)
            }),
            None => self.compute_dod(&spinney.filter),
        };
        // The connected components decide: `dod` is the sum of their degrees, so
        // a negative one has a negative component, and one that is not negative
        // is checked component by component in `with_scheme_and_degree`.
        if dod < 0 {
            return Ok(SpinneyClass::Convergent);
        }

        let graph = self.as_ref();
        let in_spinney = graph
            .iter_edges_of(&spinney.filter)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| edge)
            .collect::<AHashSet<_>>();
        let proper = graph
            .iter_edges_of(root)
            .any(|(pair, edge, _)| pair.is_paired() && !in_spinney.contains(&edge));
        let renormalization_scheme = settings
            .renormalization_prescription
            .approximation_scheme_for_support(
                &self.ct_identifier(&spinney.filter, model),
                &self.support_roles(&spinney.filter, model),
                proper,
                dod,
                self.has_massive_boundary_external(&spinney.filter, model),
            );

        if renormalization_scheme == ApproximationType::Unsubtracted {
            return Ok(SpinneyClass::Unsubtracted);
        }
        // The direct method's colour, read on the ORIGINAL graph: a support
        // that holds a vertex of an insertion role (the source) is a coloured
        // element (proper supports and the top alike). The admission refuses
        // every configured prescription but the pole part in this scheme.
        let renormalization_scheme = match &lorentz {
            Some(lorentz)
                if lorentz.is_direct()
                    && renormalization_scheme == ApproximationType::PolePart
                    && !self
                        .support_roles(&spinney.filter, model)
                        .is_disjoint(&lorentz.insertion_roles()) =>
            {
                ApproximationType::ColouredPolePart
            }
            _ => renormalization_scheme,
        };
        let classified = match &lorentz {
            Some(lorentz) => Spinney::with_scheme_and_degree(
                spinney,
                self,
                lmb,
                renormalization_scheme,
                dod,
                &|component| {
                    self.compute_dod_with(component, &|numerator| {
                        lorentz.numerator_dimensions(numerator)
                    })
                },
            ),
            None => Spinney::with_scheme(spinney, self, lmb, renormalization_scheme, dod),
        }?;
        // `None`: a connected component with a negative degree.
        Ok(classified.map_or(SpinneyClass::Convergent, SpinneyClass::Subtracted))
    }

    /// The subtracted spinneys of `subgraph`.
    ///
    /// # Errors
    ///
    /// As [`Self::classify_spinney_in`], for the first such spinney.
    fn classified_spinneys<E: UVE, V, H, S: SubGraphLike<Base = SuBitGraph>>(
        &self,
        subgraph: &S,
        model: &Model,
        settings: &UVgenerationSettings,
        lmb: &LoopMomentumBasis,
    ) -> Result<Vec<Spinney>, DivergentWithoutBasis>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        if !settings.subtract_uv {
            return Ok(vec![Spinney::empty(self)]);
        }

        self.spinneys(subgraph)
            .into_iter()
            .filter_map(|spinney| {
                self.classify_spinney_in(spinney, subgraph, model, settings, lmb)
                    .map(SpinneyClass::subtracted)
                    .transpose()
            })
            .collect()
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

        let expr = expr
            .replace(function!(GS.broadcasting_sqrt, W_.a_))
            .with(Atom::var(W_.a_).sqrt())
            .replace_multiple(&ose_reps)
            .replace_multiple(&mom_reps);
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
    ) -> Result<Wood, DivergentWithoutBasis>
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
    ) -> Result<Wood, DivergentWithoutBasis>
    where
        Self: AsRef<HedgeGraph<E, V, H>>,
    {
        Ok(Wood::from_spinneys(
            self.classified_spinneys(subgraph, model, settings, lmb)?,
            self,
        ))
    }

    /// The degree of divergence of `subgraph`: the sum of the degrees of its
    /// connected components, each counted on its own loop-momentum basis.
    ///
    /// The lines between two components belong to neither, so the components
    /// share no loop momentum and no index: the leading power of the product is
    /// the sum of theirs. Nothing is read off a basis of the whole union, where
    /// a line between two components is an external line of both.
    ///
    /// The degree is that of the Feynman rules with the momenta routed, before
    /// any contraction: a leading power that cancels in a vertex does not
    /// count. A subgraph whose rules vanish is convergent.
    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32;
    /// [`Self::compute_dod`] with the numerator's Lorentz slots mapped by
    /// `dimensions` instead of every slot cast to `d` (the BMHV scheme keeps
    /// barred and hatted slots, so `kbar^2 - khat^2` does not cancel).
    ///
    /// ```
    /// use gammalooprs::{graph::Graph, uv::UltravioletGraph};
    ///
    /// // The degree of the whole graph with the numerator's slots as written.
    /// fn degree_as_written(graph: &Graph) -> i32 {
    ///     graph.compute_dod_with(&graph.underlying.full_filter(), &|numerator| numerator)
    /// }
    /// # let _ = degree_as_written;
    /// ```
    fn compute_dod_with<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        dimensions: &dyn Fn(Atom) -> Atom,
    ) -> i32;
    fn local_dod<S: SubGraphLike>(&self, subgraph: &S) -> i32;
    /// The roles (the model's role names, e.g. `breaking`) of the vertices of
    /// `subgraph` that have a vertex rule.
    ///
    /// ```
    /// use gammalooprs::{graph::Graph, model::Model, uv::UltravioletGraph};
    ///
    /// // Whether the graph holds a breaking insertion.
    /// fn has_breaking_vertex(graph: &Graph, model: &Model) -> bool {
    ///     graph
    ///         .support_roles(&graph.underlying.full_filter(), model)
    ///         .contains("breaking")
    /// }
    /// # let _ = has_breaking_vertex;
    /// ```
    fn support_roles<S: SubGraphLike>(&self, subgraph: &S, model: &Model) -> BTreeSet<String>;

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

impl UltravioletGraph for Graph {
    fn graph_name(&self) -> &str {
        &self.name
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
        let _stage = StageSpan::new("gamma.feynman.denominator");
        let mut den = Atom::num(1);

        for (pair, eid, d) in self.underlying.iter_edges_of(subgraph) {
            if matches!(pair, HedgePair::Paired { .. }) {
                let m2 = d.data.mass_atom(model).pow(2);
                let edge_power = edge_powers(d.data);
                let is_power_negative = edge_power < 0;
                let prop_den = GS.den(
                    usize::from(eid),
                    function!(GS.emr_mom, usize::from(eid)),
                    &m2,
                    function!(
                        SPENSO_TAG.dot,
                        function!(
                            GS.emr_mom,
                            usize::from(eid),
                            Minkowski {}.new_rep(GS.dim).to_symbolic([])
                        ),
                        function!(
                            GS.emr_mom,
                            usize::from(eid),
                            Minkowski {}.new_rep(GS.dim).to_symbolic([])
                        )
                    ) - &m2,
                );
                for _i in 0..edge_power.abs() {
                    if is_power_negative {
                        den /= prop_den.clone();
                    } else {
                        den *= prop_den.clone();
                    }
                }
            }
        }

        den
    }
    fn numerator<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
    ) -> Numerator<AppliedFeynmanRule> {
        let _stage = StageSpan::new("gamma.feynman.numerator");
        let num = Numerator::default();

        num.fill_in_reduced(self, subgraph, without)
    }

    fn compute_dod<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(&self, subgraph: &S) -> i32 {
        if let Some(sum) = degree_of_parts(self, subgraph, &|part| self.compute_dod(part)) {
            return sum;
        }
        let _stage = StageSpan::new("gamma.classification.power_counting");
        let empty = self.underlying.empty_subgraph();
        let raw_num = self.numerator(subgraph, &empty);
        let casted_num = raw_num.to_d_dim(GS.dim).get_single_atom().unwrap();
        degree_of_connected(self, subgraph, &casted_num)
    }

    fn compute_dod_with<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
        &self,
        subgraph: &S,
        dimensions: &dyn Fn(Atom) -> Atom,
    ) -> i32 {
        if let Some(sum) = degree_of_parts(self, subgraph, &|part| {
            self.compute_dod_with(part, dimensions)
        }) {
            return sum;
        }
        let _stage = StageSpan::new("gamma.classification.power_counting");
        let empty = self.underlying.empty_subgraph();
        let num_atom = self.numerator(subgraph, &empty).get_single_atom().unwrap();
        degree_of_connected(self, subgraph, &dimensions(num_atom))
    }

    fn support_roles<S: SubGraphLike>(&self, subgraph: &S, model: &Model) -> BTreeSet<String> {
        self.underlying
            .iter_nodes_of(subgraph)
            .filter_map(|(_, _, vertex)| vertex.vertex_rule)
            .filter_map(|id| model.vertex_rule_by_id(id).ok())
            .filter_map(|rule| match serde_json::to_value(rule.role) {
                Ok(serde_json::Value::String(role)) => Some(role),
                _ => None,
            })
            .collect()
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
}

/// The degree of a subgraph whose Feynman rules vanish identically once the
/// momenta are routed: below every degree a graph can have, so it is convergent.
pub(crate) const DEGREE_OF_ZERO: i32 = i32::MIN / 2;

/// The sum of `degree` over the connected components of `subgraph`, or `None`
/// when it has at most one (its degree is then counted on the subgraph itself).
fn degree_of_parts<S: SubGraphLike>(
    graph: &Graph,
    subgraph: &S,
    degree: &dyn Fn(&SuBitGraph) -> i32,
) -> Option<i32> {
    let parts = graph.underlying.connected_components(subgraph);
    (parts.len() > 1).then(|| parts.iter().map(degree).fold(0, i32::saturating_add))
}

/// Refuses a numerator with a factor in which one index name stands for two
/// sums. The count multiplies every factor out by itself. Two sums with one
/// name are the same there, so unequal terms cancel, the degree comes out too
/// low, and the subgraph loses its subtraction. A named panic, like the other
/// refusals of the count ([`crate::utils::symbolica_ext::exact_dod`]).
///
/// Different factors may share a name: the product of leading coefficients that
/// are not zero is not zero, so nothing cancels between factors. The degree of a
/// power is its exponent times the degree of its base, so nothing cancels
/// between the copies, and the base is asked alone.
fn refuse_one_name_for_two_sums<S: SubGraphLike>(graph: &Graph, subgraph: &S, numerator: &Atom) {
    use symbolica::atom::AtomView;
    let ask = |factor: AtomView<'_>| {
        let base = match factor {
            AtomView::Pow(power) => power.get_base_exp().0,
            _ => factor,
        };
        crate::uv::index_guards::multiplied_out("degree of divergence", base)
    };
    let asked = match numerator.as_view() {
        AtomView::Mul(factors) => factors.iter().try_for_each(ask),
        single => ask(single),
    };
    if let Err(refusal) = asked {
        let lines: Vec<usize> = graph
            .underlying
            .iter_edges_of(subgraph)
            .filter(|(pair, _, _)| pair.is_paired())
            .map(|(_, edge, _)| usize::from(edge))
            .collect();
        panic!(
            "REFUSED [OneNameForTwoSums] graph {}: the degree of the subgraph of the lines {lines:?} cannot be counted: {refusal:#}",
            graph.name
        );
    }
}

/// The degree of a connected subgraph with this numerator, counted on the
/// factors of the numerator ([`fast_dod_from_numerator`]).
///
/// The series of the rescaled integrand is taken only when that count has no
/// answer, or to check it (`GAMMALOOP_CHECK_FAST_DOD`).
fn degree_of_connected<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
    graph: &Graph,
    subgraph: &S,
    numerator: &Atom,
) -> i32 {
    refuse_one_name_for_two_sums(graph, subgraph, numerator);
    let lmb = graph.lmb_of(subgraph);
    let nloops: usize = graph.n_loops(subgraph);
    let counted = fast_dod_from_numerator(graph, subgraph, &lmb, nloops, numerator);
    let check = check_fast_dod_enabled();
    if let Some(dod) = counted
        && !check
    {
        return dod;
    }
    // Mass terms do not affect the leading UV degree. Building the power-
    // counting denominator with zero masses keeps this structural query
    // independent of model resolution while the physical denominator
    // remains explicitly model-aware.
    let denominator_stage = StageSpan::new("gamma.feynman.denominator");
    let mut denominator = Atom::one();
    for (pair, edge_id, _) in graph.underlying.iter_edges_of(subgraph) {
        if pair.is_paired() {
            denominator *= GS.den(
                usize::from(edge_id),
                function!(GS.emr_mom, usize::from(edge_id)),
                &Atom::Zero,
                function!(
                    SPENSO_TAG.dot,
                    function!(
                        GS.emr_mom,
                        usize::from(edge_id),
                        Minkowski {}.new_rep(GS.dim).to_symbolic([])
                    ),
                    function!(
                        GS.emr_mom,
                        usize::from(edge_id),
                        Minkowski {}.new_rep(GS.dim).to_symbolic([])
                    )
                ),
            );
        }
    }
    drop(denominator_stage);
    // A series keeps its coefficients as they are written: a leading one that
    // vanishes is seen as zero only when it is expanded.
    let rescaled = expand_numerator_factors(&graph.uv_rescaled(
        subgraph.included(),
        nloops,
        &lmb,
        &(numerator / &denominator),
    ));
    if rescaled.is_zero() {
        assert!(
            counted.is_none_or(|dod| dod == DEGREE_OF_ZERO),
            "GAMMALOOP_CHECK_FAST_DOD mismatch: degree {counted:?} of a vanishing numerator"
        );
        return DEGREE_OF_ZERO;
    }
    // A count is checked at its own power, which the series has to reach.
    let order = match counted {
        Some(dod) if dod != DEGREE_OF_ZERO => -dod,
        _ => (-graph.local_dod(subgraph)).min(1),
    };
    let series = match rescaled.series(GS.rescale, Atom::Zero, order) {
        Ok(series) if !series.is_zero() => {
            let dod = series.get_trailing_exponent();
            if dod.is_integer() {
                crate::utils::symbolica_ext::exact_dod(&dod)
                    .unwrap_or_else(|e| panic!("{e} for {rescaled}"))
            } else {
                panic!("{dod} for {rescaled}")
            }
        }
        // Exact down to degree -2, which also stands for every lower one.
        _ => rescaled.trailing_exponent(),
    };
    if let Some(dod) = counted {
        FAST_DOD_CHECKS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        assert_eq!(dod, series, "GAMMALOOP_CHECK_FAST_DOD mismatch");
    }
    series
}

/// `product` with every factor expanded on its own, except those that hold a
/// propagator denominator.
///
/// An expanded factor is a sum of different monomials, so its leading
/// coefficient is not zero, and neither is the product of these coefficients.
fn expand_numerator_factors(product: &Atom) -> Atom {
    use symbolica::atom::AtomView;
    let expand = |factor: AtomView<'_>| {
        if factor.contains_symbol(GS.den) {
            factor.to_owned()
        } else {
            factor.expand()
        }
    };
    match product.as_view() {
        AtomView::Mul(factors) => Atom::mul_many(factors.iter().map(expand).collect::<Vec<_>>()),
        single => expand(single),
    }
}

static FAST_DOD_CHECKS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub(crate) fn fast_dod_checks_count() -> u64 {
    FAST_DOD_CHECKS.load(std::sync::atomic::Ordering::Relaxed)
}

pub(crate) fn check_fast_dod_raw() -> bool {
    static CHECK: std::sync::LazyLock<bool> = std::sync::LazyLock::new(|| {
        crate::uv::approx::parse_bool_env("GAMMALOOP_CHECK_FAST_DOD", false)
    });
    *CHECK
}

fn check_fast_dod_enabled() -> bool {
    crate::uv::approx::log_fast_path_switches_once();
    check_fast_dod_raw()
}

/// Exact O(|atom|) leading `GS.rescale` (`t`) exponent and leading coefficient
/// of a factorized expression. Returns `None` if `t` appears inside a function
/// argument, a non-integer power, or leading terms cancel to zero (the caller
/// then expands the factors and counts again).
fn leading_t_exponent(view: symbolica::atom::AtomView<'_>, t: Symbol) -> Option<(i64, Atom)> {
    use symbolica::atom::AtomView;
    match view {
        AtomView::Num(n) => {
            if n.is_zero() {
                None
            } else {
                Some((0, view.to_owned()))
            }
        }
        AtomView::Var(v) => {
            if v.get_symbol() == t {
                Some((1, Atom::one()))
            } else {
                Some((0, view.to_owned()))
            }
        }
        AtomView::Fun(_) => {
            if view.contains_symbol(t) {
                None
            } else {
                Some((0, view.to_owned()))
            }
        }
        AtomView::Pow(p) => {
            let (base, exp) = p.get_base_exp();
            let k = i64::try_from(exp).ok()?;
            let (e, c) = leading_t_exponent(base, t)?;
            Some((e.checked_mul(k)?, c.pow(Atom::num(k))))
        }
        AtomView::Mul(m) => {
            let mut total_e: i64 = 0;
            let mut coeffs = Vec::with_capacity(m.get_nargs());
            for f in m.iter() {
                let (e, c) = leading_t_exponent(f, t)?;
                total_e = total_e.checked_add(e)?;
                coeffs.push(c);
            }
            Some((total_e, Atom::mul_many(coeffs)))
        }
        AtomView::Add(a) => {
            let mut min_e: Option<i64> = None;
            let mut tied: Vec<Atom> = Vec::new();
            for term in a.iter() {
                let (e, c) = leading_t_exponent(term, t)?;
                match min_e {
                    None => {
                        min_e = Some(e);
                        tied.push(c);
                    }
                    Some(m) if e < m => {
                        min_e = Some(e);
                        tied.clear();
                        tied.push(c);
                    }
                    Some(m) if e == m => {
                        tied.push(c);
                    }
                    _ => {}
                }
            }
            let min_e = min_e?;
            if tied.len() == 1 {
                Some((min_e, tied.pop().unwrap()))
            } else {
                let sum = Atom::add_many(tied).expand();
                if sum.is_zero() {
                    None
                } else {
                    Some((min_e, sum))
                }
            }
        }
    }
}

/// Fast exact UV degree of divergence directly from the unexpanded numerator:
/// avoids constructing the zero-mass denominator, mapping Lorentz dimensions,
/// deforming `GS.den`, and computing a full symbolic Laurent series. Only when
/// the leading power of `GS.rescale` cancels are the factors of the numerator
/// expanded, each on its own, and counted again. `None` when the numerator is
/// no polynomial in the momenta that this count can read.
fn fast_dod_from_numerator<S: SubGraphLike<Base = SuBitGraph> + SubSetOps>(
    graph: &Graph,
    subgraph: &S,
    lmb: &LoopMomentumBasis,
    nloops: usize,
    num_atom: &Atom,
) -> Option<i32> {
    use symbolica::atom::AtomView;
    if num_atom.is_zero() {
        return Some(DEGREE_OF_ZERO);
    }
    if num_atom.contains_symbol(GS.den)
        || num_atom.contains_symbol(GS.m_uv_vacuum)
        || num_atom.contains_symbol(GS.integrated_loop_scale)
        || num_atom.contains_symbol(GS.rescale)
    {
        return None;
    }
    let mut n_paired_edges: i64 = 0;
    for (pair, _, _) in graph.underlying.iter_edges_of(subgraph) {
        if pair.is_paired() {
            n_paired_edges += 1;
        }
    }
    let rescaled_num = if num_atom.contains_symbol(GS.emr_mom) {
        let mom_reps = graph.uv_wrapped_replacement(subgraph.included(), lmb, &[W_.x___]);
        let mut r = num_atom.replace_multiple(&mom_reps);
        if !lmb.loop_edges.is_empty() && r.contains_symbol(GS.emr_mom) {
            let loop_edges: Vec<Atom> = lmb
                .loop_edges
                .iter()
                .map(|e| Atom::num(usize::from(*e)))
                .collect();
            let loop_views: std::collections::HashSet<AtomView<'_>> =
                loop_edges.iter().map(|a| a.as_view()).collect();
            fn rescale_q(
                view: AtomView<'_>,
                loop_views: &std::collections::HashSet<AtomView<'_>>,
            ) -> Atom {
                view.replace_map(|part, _, out| {
                    if let AtomView::Fun(momentum) = part
                        && momentum.get_symbol() == GS.emr_mom
                        && momentum.get_nargs() > 0
                        && loop_views.contains(&momentum.get(0))
                    {
                        let matched = momentum.get(0);
                        let mut b = symbolica::atom::FunctionBuilder::new(GS.emr_mom);
                        b = b.add_arg(matched);
                        for arg in momentum.iter().skip(1) {
                            if arg.contains_symbol(GS.emr_mom) {
                                // Match `local_4d::uv_rescaled`: exclude the
                                // already-matched edge from recursive descent.
                                let mut remaining = loop_views.clone();
                                remaining.remove(&matched);
                                if remaining.is_empty() {
                                    b = b.add_arg(arg);
                                } else {
                                    b = b.add_arg(rescale_q(arg, &remaining));
                                }
                            } else {
                                b = b.add_arg(arg);
                            }
                        }
                        **out = b.finish() / GS.rescale;
                    }
                })
            }
            r = rescale_q(r.as_view(), &loop_views);
        }
        r
    } else {
        num_atom.clone()
    };
    let num_exp = match leading_t_exponent(rescaled_num.as_view(), GS.rescale) {
        Some((exponent, _)) => exponent,
        None => {
            let expanded = expand_numerator_factors(&rescaled_num);
            if expanded.is_zero() {
                return Some(DEGREE_OF_ZERO);
            }
            leading_t_exponent(expanded.as_view(), GS.rescale)?.0
        }
    };
    let nloops_i64 = i64::try_from(nloops).ok()?;
    let two_e = n_paired_edges.checked_mul(2)?;
    let four_l = nloops_i64.checked_mul(4)?;
    let trailing = num_exp.checked_add(two_e)?.checked_sub(four_l)?;
    let neg_trailing = trailing.checked_neg()?;
    i32::try_from(neg_trailing).ok()
}
