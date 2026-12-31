//! Symbolic graph traversal shared with runtime graph consumers.
//!
//! A selected paired edge contributes its local numerator and the numerators of
//! both incident vertices. Remaining vertices contribute only when their whole
//! crown is selected, allowing dummy half-edges to be absent. An excluded region
//! removes its edges and all vertices incident to that region.

use crate::{DiagramError, FeynmanDiagram};
use feynkit_kinematics::symbols as kinematics_symbols;
use idenso::tensor::SymbolicTensor;
use linnet::half_edge::involution::{EdgeIndex, HedgePair};
use linnet::half_edge::subgraph::subset::SubSet;
use linnet::half_edge::subgraph::{ModifySubSet, SubGraphLike, SubSetLike, SubSetOps};
use linnet::half_edge::{HedgeGraph, NodeIndex};
use spenso::structure::dimension::Dimension;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{Minkowski, RepName};
use spenso::symbolica_init::SymbolicaInitLazy;
use std::convert::Infallible;
use std::sync::LazyLock;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::id::Pattern;
use symbolica::{function, symbol};

/// The ordered bookkeeping-head rewrites applied by [`evaluate_overall_factor`],
/// built once instead of resolving their symbols on every call.
static OVERALL_FACTOR_REWRITES_RAW: LazyLock<Vec<(Pattern, Pattern)>> = LazyLock::new(|| {
    let mut rewrites = Vec::new();
    for head in [
        "AutG",
        "CouplingsMultiplicity",
        "InternalFermionLoopSign",
        "ExternalFermionOrderingSign",
        "AntiFermionSpinSumSign",
        "NumeratorIndependentSymmetryGrouping",
    ] {
        for symbol in [
            symbol!(&format!("gammalooprs::{head}")),
            symbol!(&format!("feynkit_generator_factor::{head}")),
        ] {
            rewrites.push((
                function!(symbol, Atom::var(symbol!("x_"))).to_pattern(),
                Atom::var(symbol!("x_")).to_pattern(),
            ));
        }
    }
    for head in [
        symbol!("gammalooprs::NumeratorDependentGrouping"),
        symbol!("feynkit_generator::NumeratorDependentGrouping"),
        symbol!("feynkit_generator_factor::NumeratorDependentGrouping"),
    ] {
        rewrites.push((
            function!(
                head,
                Atom::var(symbol!("GraphId_")),
                Atom::var(symbol!("ratio_")),
                Atom::var(symbol!("GraphSymmetryFactor_"))
            )
            .to_pattern(),
            (Atom::var(symbol!("ratio_")) * Atom::var(symbol!("GraphSymmetryFactor_")))
                .to_pattern(),
        ));
    }
    rewrites
});

static OVERALL_FACTOR_REWRITES: SymbolicaInitLazy<Vec<(Pattern, Pattern)>> =
    SymbolicaInitLazy::new(&OVERALL_FACTOR_REWRITES_RAW);

/// Evaluate bookkeeping heads without distributing the scalar payload.
pub fn evaluate_overall_factor(factor: AtomView<'_>) -> Atom {
    let mut result = factor.to_owned();
    for (pattern, rhs) in OVERALL_FACTOR_REWRITES.iter() {
        result = result.replace(pattern).with(rhs);
    }
    result
}

/// Application data access is supplied by callers; the selection rules are shared.
pub trait GraphExpressions<E, V> {
    /// The product of the selected fragments as an [`Atom`]; see
    /// [`Self::try_fold_numerator`] for the selection rules and an example.
    fn numerator_of<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
        vertex_numerator: impl Fn(NodeIndex, &V) -> Atom,
        edge_numerator: impl Fn(EdgeIndex, &E) -> Atom,
        is_dummy: impl Fn(&E) -> bool,
    ) -> Atom {
        match self.try_fold_numerator(
            subgraph,
            without,
            Atom::one(),
            |node, vertex| Ok(vertex_numerator(node, vertex)),
            |edge_id, edge| Ok(edge_numerator(edge_id, edge)),
            is_dummy,
            |left, right| Ok::<_, Infallible>(left * right),
        ) {
            Ok(numerator) => numerator,
            Err(never) => match never {},
        }
    }

    /// Compose selected local fragments without erasing their owning value type.
    /// Selection and dummy-edge rules are identical for source atoms and retained tensors.
    /// Each fragment is produced from its graph element and identifier, so a caller
    /// can keep the private contractions of separately written fragments apart.
    ///
    /// # Errors
    ///
    /// Returns the first error of a fragment callback or of `product`.
    ///
    /// ```
    /// use feynkit_graph::expressions::GraphExpressions;
    /// use linnet::half_edge::HedgeGraph;
    /// use linnet::half_edge::builder::HedgeGraphBuilder;
    /// use linnet::half_edge::involution::Orientation;
    /// use linnet::half_edge::subgraph::SuBitGraph;
    ///
    /// let mut builder = HedgeGraphBuilder::new();
    /// let [a, b] = [2, 3].map(|factor| builder.add_node(factor));
    /// builder.add_edge(a, b, 5, Orientation::Default);
    /// let graph: HedgeGraph<i64, i64> = builder.build();
    /// let full: SuBitGraph = graph.full_filter();
    /// // Every fragment keeps its owner, here as a labelled list entry.
    /// let fragments = graph.try_fold_numerator(
    ///     &full,
    ///     &graph.empty_subgraph(),
    ///     Vec::new(),
    ///     |node, factor| Ok::<_, String>(vec![("vertex", node.0, *factor)]),
    ///     |edge, factor| Ok(vec![("edge", edge.0, *factor)]),
    ///     |_| false,
    ///     |mut left, right| {
    ///         left.extend(right);
    ///         Ok(left)
    ///     },
    /// )?;
    /// assert_eq!(
    ///     fragments,
    ///     [("vertex", a.0, 2), ("vertex", b.0, 3), ("edge", 0, 5)]
    /// );
    /// # Ok::<(), String>(())
    /// ```
    #[allow(clippy::too_many_arguments)]
    fn try_fold_numerator<S: SubGraphLike + SubSetOps, N, Error, Acc>(
        &self,
        subgraph: &S,
        without: &S,
        unit: Acc,
        vertex_numerator: impl Fn(NodeIndex, &V) -> Result<N, Error>,
        edge_numerator: impl Fn(EdgeIndex, &E) -> Result<N, Error>,
        is_dummy: impl Fn(&E) -> bool,
        product: impl FnMut(Acc, N) -> Result<Acc, Error>,
    ) -> Result<Acc, Error>;

    /// Collect selected local fragments in graph composition order; see
    /// [`Self::try_fold_numerator`] for the selection rules and an example.
    ///
    /// # Errors
    ///
    /// Returns the first error of `vertex_numerator` or `edge_numerator`.
    fn collect_numerator_fragments<S: SubGraphLike + SubSetOps, N, Error>(
        &self,
        subgraph: &S,
        without: &S,
        vertex_numerator: impl Fn(NodeIndex, &V) -> Result<N, Error>,
        edge_numerator: impl Fn(EdgeIndex, &E) -> Result<N, Error>,
        is_dummy: impl Fn(&E) -> bool,
    ) -> Result<Vec<N>, Error> {
        self.try_fold_numerator(
            subgraph,
            without,
            Vec::new(),
            vertex_numerator,
            edge_numerator,
            is_dummy,
            |mut fragments, fragment| {
                fragments.push(fragment);
                Ok(fragments)
            },
        )
    }

    /// Only edges paired inside the selection contribute a propagator. Powers
    /// may be negative or zero, and the factor callback is not run for zero powers.
    fn denominator_of<S: SubGraphLike, Error>(
        &self,
        subgraph: &S,
        propagator: impl Fn(EdgeIndex, &E) -> Result<Atom, Error>,
        edge_power: impl Fn(EdgeIndex, &E) -> isize,
    ) -> Result<Atom, Error>;
}

impl<E, V, H> GraphExpressions<E, V> for HedgeGraph<E, V, H> {
    #[allow(clippy::too_many_arguments)]
    fn try_fold_numerator<S: SubGraphLike + SubSetOps, N, Error, Acc>(
        &self,
        subgraph: &S,
        without: &S,
        unit: Acc,
        vertex_numerator: impl Fn(NodeIndex, &V) -> Result<N, Error>,
        edge_numerator: impl Fn(EdgeIndex, &E) -> Result<N, Error>,
        is_dummy: impl Fn(&E) -> bool,
        mut product: impl FnMut(Acc, N) -> Result<Acc, Error>,
    ) -> Result<Acc, Error> {
        let mut numerator = unit;
        let mut seen: SubSet<NodeIndex> = SubSet::empty(self.node_bound());
        for (node, _, _) in self.iter_nodes_of(without) {
            seen.add(node);
        }
        let selected = subgraph.subtract(without);
        for (pair, edge_id, edge) in self.iter_edges_of(&selected) {
            if let HedgePair::Paired { source, sink } = pair {
                for node in [self.node_id(source), self.node_id(sink)] {
                    if !seen[node] {
                        seen.add(node);
                        numerator = product(numerator, vertex_numerator(node, &self[node])?)?;
                    }
                }
                numerator = product(numerator, edge_numerator(edge_id, edge.data)?)?;
            }
        }
        let unseen = !seen;
        // From all the nodes not yet covered by paired edges, include those
        // included in the subgraph, ignoring dummies.
        for node in unseen.included_iter() {
            if self
                .iter_crown(node)
                .all(|hedge| subgraph.includes(&hedge) || is_dummy(&self[self[&hedge]]))
            {
                numerator = product(numerator, vertex_numerator(node, &self[node])?)?;
            }
        }
        Ok(numerator)
    }

    fn denominator_of<S: SubGraphLike, Error>(
        &self,
        subgraph: &S,
        propagator: impl Fn(EdgeIndex, &E) -> Result<Atom, Error>,
        edge_power: impl Fn(EdgeIndex, &E) -> isize,
    ) -> Result<Atom, Error> {
        let mut denominator = Atom::one();
        for (pair, edge_id, edge) in self.iter_edges_of(subgraph) {
            if pair.is_paired() {
                let power = edge_power(edge_id, edge.data);
                if power != 0 {
                    denominator *= propagator(edge_id, edge.data)?.pow(power as i64);
                }
            }
        }
        Ok(denominator)
    }
}

/// Symbol families used by the canonical tagged quadratic propagator.
#[derive(Clone, Copy)]
pub struct PropagatorSymbols {
    pub momentum: Symbol,
    pub denominator: Symbol,
}

impl PropagatorSymbols {
    /// The scalar energy component of a physical edge before momentum routing.
    pub fn energy(&self, edge: EdgeIndex) -> Atom {
        use spenso::structure::abstract_index::AIND_SYMBOLS;
        function!(self.momentum, edge.0, function!(AIND_SYMBOLS.cind, 0))
    }

    /// The uncontracted Minkowski vector carried by an edge.
    pub fn momentum(&self, edge: EdgeIndex, dimension: Dimension) -> Atom {
        let representation = Minkowski {}.new_rep(dimension).to_symbolic([]);
        self.momentum.call_args([Atom::num(edge.0), representation])
    }

    /// Keep the identity, uncontracted momentum and mass alongside the explicit
    /// quadratic expression so UV derivatives can act on the fourth argument.
    pub fn denominator(
        &self,
        edge: EdgeIndex,
        mass_squared: &Atom,
        dimension: impl Into<Dimension>,
    ) -> Atom {
        let momentum = self.momentum.call(edge.0);
        let quadratic = Minkowski {}
            .new_rep(dimension)
            .inner_product(&momentum, &momentum)
            - mass_squared;
        self.denominator
            .call_args([Atom::num(edge.0), momentum, mass_squared.clone(), quadratic])
    }
}

impl FeynmanDiagram {
    /// Construct the selected local numerator using the same boundary and
    /// exclusion rules as GammaLoop. Each fragment owns the contractions it
    /// closes, as in [`Self::numerator`]. Diagram-wide factors remain separate.
    pub fn numerator_of<S: SubGraphLike + SubSetOps>(
        &self,
        subgraph: &S,
        without: &S,
    ) -> Result<SymbolicTensor<PartialStructure>, DiagramError> {
        let fragments = self.graph.collect_numerator_fragments(
            subgraph,
            without,
            |node, vertex| vertex.scoped_numerator(node),
            |edge_id, edge| edge.scoped_numerator(edge_id),
            |edge| edge.is_dummy,
        )?;
        Ok(SymbolicTensor::try_mul_many(&fragments)?)
    }

    pub fn denominator_of<S: SubGraphLike>(
        &self,
        subgraph: &S,
        edge_powers: &std::collections::BTreeMap<crate::EdgeId, isize>,
    ) -> Result<Atom, crate::DiagramError> {
        self.denominator_of_in_dimension(subgraph, edge_powers, crate::symbols::dimension().into())
    }

    /// Symbolic dimension and signed propagator powers follow the runtime UV
    /// representation, retaining its four-argument `denom` wrapper.
    pub fn denominator_of_in_dimension<S: SubGraphLike>(
        &self,
        subgraph: &S,
        edge_powers: &std::collections::BTreeMap<crate::EdgeId, isize>,
        dimension: Dimension,
    ) -> Result<Atom, crate::DiagramError> {
        let symbols = PropagatorSymbols {
            momentum: kinematics_symbols::momentum(),
            denominator: crate::symbols::denominator(),
        };
        self.graph.denominator_of(
            subgraph,
            |edge_id, edge| {
                let mass = edge.effective_mass(&self.model)?;
                Ok(symbols.denominator(edge_id, &mass.pow(2), dimension))
            },
            |edge_id, _| {
                edge_powers
                    .get(&crate::EdgeId(edge_id.0))
                    .copied()
                    .unwrap_or(1)
            },
        )
    }

    /// Local superficial degree for a half-edge selection, including its
    /// boundary vertices and excluding physical external momentum carriers.
    /// A line with another denominator in the model file is counted with minus two as well.
    pub fn superficial_degree_of_divergence_of(
        &self,
        subgraph: &linnet::half_edge::subgraph::SuBitGraph,
        dimension: i32,
    ) -> Result<i32, crate::DiagramError> {
        use crate::DOD;
        let loops = self.momentum_basis_of(subgraph)?.loop_edges.len();
        let mut degree = i64::from(dimension) * loops as i64;
        for (_, _, vertex) in self.graph.iter_nodes_of(subgraph) {
            degree += i64::from(
                vertex
                    .numerator
                    .expression()
                    .all_dod(kinematics_symbols::momentum())?,
            );
        }
        for (pair, edge_id, edge) in self.graph.iter_edges_of(subgraph) {
            if pair.is_paired() && edge.data.external.is_none() && !edge.data.is_dummy {
                degree += i64::from(
                    edge.data
                        .numerator
                        .expression()
                        .edge_dod(kinematics_symbols::momentum(), edge_id.0)?,
                ) - 2;
            }
        }
        i32::try_from(degree).map_err(|_| {
            crate::DiagramError::UvPowerCounting("degree exceeds the integer range".into())
        })
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn evaluates_factor_annotations_without_erasing_unknown_heads() {
        for namespace in ["gammalooprs", "feynkit_generator_factor"] {
            let factor = Atom::parse(
                "InternalFermionLoopSign(-1)*CouplingsMultiplicity(2)*NumeratorIndependentSymmetryGrouping(3)/AutG(4) + NumeratorDependentGrouping(7,2,3) + unknown(5)",
                namespace,
                symbolica::parser::ParseSettings::default(),
            ).unwrap();
            let expected = Atom::parse(
                "9/2+unknown(5)",
                namespace,
                symbolica::parser::ParseSettings::default(),
            )
            .unwrap();
            let evaluated = super::evaluate_overall_factor(factor.as_view());
            assert_eq!(evaluated, expected);
            assert_eq!(
                super::evaluate_overall_factor(evaluated.as_view()),
                evaluated
            );
        }
    }

    #[test]
    fn evaluating_factor_annotations_preserves_powered_payloads() {
        let factor = Atom::parse(
            "NumeratorDependentGrouping(7,(x+y)^11,InternalFermionLoopSign(-1))",
            "feynkit_generator_factor",
            Default::default(),
        )
        .unwrap();
        let expected =
            Atom::parse("-(x+y)^11", "feynkit_generator_factor", Default::default()).unwrap();
        assert_eq!(super::evaluate_overall_factor(factor.as_view()), expected);
    }

    use super::*;
    use linnet::half_edge::builder::HedgeGraphBuilder;
    use linnet::half_edge::involution::{Flow, Hedge, Orientation};
    use linnet::half_edge::subgraph::SuBitGraph;

    fn graph() -> HedgeGraph<(i32, bool), i32> {
        let mut builder = HedgeGraphBuilder::new();
        let a = builder.add_node(2);
        let b = builder.add_node(3);
        let c = builder.add_node(5);
        builder.add_edge(a, b, (7, false), Orientation::Default);
        builder.add_edge(b, c, (11, false), Orientation::Default);
        builder.add_external_edge(a, (13, false), Orientation::Default, Flow::Sink);
        builder.add_external_edge(c, (17, true), Orientation::Default, Flow::Source);
        builder.build()
    }

    fn numerator(
        graph: &HedgeGraph<(i32, bool), i32>,
        selected: &SuBitGraph,
        without: &SuBitGraph,
    ) -> Atom {
        graph.numerator_of(
            selected,
            without,
            |_, n| Atom::num(*n),
            |_, e| Atom::num(e.0),
            |e| e.1,
        )
    }

    #[test]
    fn fragment_callbacks_receive_their_element_identifiers() {
        let graph = graph();
        let owner = |kind: &str, id: usize| Atom::var(symbol!(&format!("fragment_{kind}_{id}")));
        let mut first: SuBitGraph = graph.empty_subgraph();
        first.add(graph[&EdgeIndex(1)].1);
        let numerator = graph.numerator_of(
            &first,
            &graph.empty_subgraph(),
            |node, _| owner("vertex", node.0),
            |edge, _| owner("edge", edge.0),
            |e| e.1,
        );
        let nodes = [Hedge(2), Hedge(3)].map(|hedge| graph.node_id(hedge).0);
        assert_eq!(
            numerator,
            owner("vertex", nodes[0]) * owner("vertex", nodes[1]) * owner("edge", 1)
        );
        // The fallible fold stops at the first failing fragment.
        assert_eq!(
            graph.try_fold_numerator(
                &graph.full_filter(),
                &graph.empty_subgraph(),
                Atom::one(),
                |_, n| Ok(Atom::num(*n)),
                |edge, _| Err(edge),
                |e| e.1,
                |left, right| Ok(left * right),
            ),
            Err(EdgeIndex(0))
        );
    }

    #[test]
    fn numerator_preserves_paired_boundary_and_exclusion_rules() {
        let graph = graph();
        let empty = graph.empty_subgraph();
        let full = graph.full_filter();
        assert_eq!(
            numerator(&graph, &full, &empty),
            Atom::num(2 * 3 * 5 * 7 * 11)
        );
        assert_eq!(numerator(&graph, &empty, &empty), Atom::one());
        assert_eq!(numerator(&graph, &full, &full), Atom::one());

        let mut first: SuBitGraph = graph.empty_subgraph();
        first.add(graph[&EdgeIndex(0)].1);
        assert_eq!(numerator(&graph, &first, &empty), Atom::num(2 * 3 * 7));
        assert_eq!(numerator(&graph, &full, &first), Atom::num(5 * 11));

        // Both selected boundary half-edges together cover the middle vertex.
        let mut middle: SuBitGraph = graph.empty_subgraph();
        middle.add(Hedge(1));
        middle.add(Hedge(2));
        assert_eq!(numerator(&graph, &middle, &empty), Atom::num(3));

        // A missing dummy does not prevent the remaining crown from contributing.
        let mut last: SuBitGraph = graph.empty_subgraph();
        last.add(Hedge(3));
        assert_eq!(numerator(&graph, &last, &empty), Atom::num(5));
    }

    #[test]
    fn indexed_vertex_callback_selects_isolated_factors_without_division() {
        let mut builder = HedgeGraphBuilder::new();
        let left = builder.add_node(2);
        let right = builder.add_node(3);
        let isolated = builder.add_node(5);
        let zero = builder.add_node(0);
        builder.add_edge(left, right, (7, false), Orientation::Default);
        let graph: HedgeGraph<(i32, bool), i32> = builder.build();
        let empty: SuBitGraph = graph.empty_subgraph();
        let evaluate = |selected: &SuBitGraph, isolated_nodes: &[NodeIndex]| {
            graph.numerator_of(
                selected,
                &empty,
                |id, numerator| {
                    if graph.iter_crown(id).next().is_some() || isolated_nodes.contains(&id) {
                        Atom::num(*numerator)
                    } else {
                        Atom::one()
                    }
                },
                |_, edge| Atom::num(edge.0),
                |edge| edge.1,
            )
        };
        assert_eq!(evaluate(&graph.full_filter(), &[]), Atom::num(2 * 3 * 7));
        assert_eq!(
            evaluate(&graph.full_filter(), &[isolated]),
            Atom::num(2 * 3 * 5 * 7)
        );
        assert_eq!(evaluate(&empty, &[isolated]), Atom::num(5));
        assert_eq!(evaluate(&empty, &[isolated, zero]), Atom::Zero);
        assert_eq!(evaluate(&empty, &[]), Atom::one());
    }

    #[test]
    fn denominator_preserves_signed_powers_and_ignores_boundaries() {
        let graph = graph();
        let factor = |_: EdgeIndex, edge: &(i32, bool)| Ok::<_, ()>(Atom::num(edge.0));
        let denominator = graph
            .denominator_of(&graph.full_filter(), factor, |edge, _| {
                if edge == EdgeIndex(0) { -2 } else { 3 }
            })
            .unwrap();
        assert_eq!(denominator, Atom::num(11).pow(3) / Atom::num(7).pow(2));
        let mut split: SuBitGraph = graph.empty_subgraph();
        split.add(Hedge(0));
        assert_eq!(
            graph.denominator_of(&split, factor, |_, _| 1).unwrap(),
            Atom::one()
        );
        assert_eq!(
            graph.denominator_of(&graph.full_filter(), |_, _| Err::<Atom, _>(()), |_, _| 0),
            Ok(Atom::one())
        );
    }
}
