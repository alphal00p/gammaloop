//! Import DOT graphs through FeynKit, then apply GammaLoop's own DOT attributes.

use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::iter;
use std::path::Path;
use std::sync::Arc;

use color_eyre::Result;
use eyre::{Context, eyre};
use feynkit_amplitude::ColorRepresentation;
use feynkit_generator::FeynmanDiagramRulesExt;
use feynkit_graph::{
    DiagramEndpoint, DiagramError, DiagramHalfEdge, DotDiagram, DotKeys, FeynmanDiagram, symbols,
};
use linnet::half_edge::NodeIndex;
use linnet::half_edge::involution::EdgeIndex;
use linnet::parser::DotGraph;
use linnet::parser::set::DotGraphSet;
use symbolica::atom::{Atom, AtomCore};
use symbolica::symbol;

use crate::graph::attribute_warnings::warn_about_unknown_attributes;
use crate::graph::autogen::Autogen;
use crate::graph::dot_keys::RuntimeDotKeys;
use crate::graph::threshold_counterterms::ThresholdCountertermSpec;
use crate::graph::{Graph, GroupId};
use crate::model::Model;
use crate::processes::AmplitudeGraph;

use super::compact_slots::{declared_param_locals, normalize_compact_slots};
use super::string_utils;
use super::{ParseGraph, StripParse};

impl Graph {
    /// Import every graph of a DOT document.
    ///
    /// FeynKit reads compact physics DOT and its own annotated DOT, matches the
    /// model's particles and interactions, and fills in every numerator fragment
    /// and projector the input omits from the model's Feynman rules. GammaLoop then
    /// applies the attributes FeynKit does not interpret: `group_id`,
    /// `is_group_master`, `params` and `threshold_counterterms` on the graph, `dod` on
    /// vertices, and `name`, `dod`, `momtrop_edge_power` and `vakint_edge_power` on
    /// edges. An edge's `mass` overrides the particle's mass in both the propagator
    /// denominator and any model-generated propagator numerator (and is refused if the
    /// substituted model numerator becomes singular or if a nonzero mass is given to a
    /// massless fermion without an explicit `num`). The marker `dod_autogen` of a full
    /// export keeps the `dod` beside it flagged as generated, and that `dod` must equal
    /// the generated value. It warns about every attribute that neither reads.
    ///
    /// The product of all numerator fragments, the projector and the factors must
    /// contract every tensor index but the colour indices of external legs, which the
    /// model's projector leaves open as in generated amplitudes. Explicit `num` and
    /// `projector` attributes therefore name the indices of the model's Feynman rules:
    /// the k-th index of half-edge h is `hedge(h,k)`, counted from one. A compact graph
    /// written only with one-argument slots `hedge(h)`, as earlier GammaLoop compact
    /// files are, names slot one with each; a compact graph mixing the two spellings is
    /// refused. See [`CompactSlotSpelling`](crate::numerator::aind::CompactSlotSpelling).
    pub fn from_dot(input: &str, model: &Model) -> Result<Vec<Self>> {
        Self::from_dot_with(input, &Arc::new(model.clone()))
    }

    /// Import the graphs of a DOT file, or of every `.dot` file in a directory in
    /// file-name order.
    pub fn from_dot_path(path: impl AsRef<Path>, model: &Model) -> Result<Vec<Self>> {
        let path = path.as_ref();
        // All graphs share one model, whose fingerprint is then computed once.
        let model = Arc::new(model.clone());
        if !path.is_dir() {
            return Self::from_dot_file(path, &model);
        }
        let mut files = fs::read_dir(path)
            .with_context(|| format!("Could not read graph directory '{}'.", path.display()))?
            .map(|entry| entry.map(|entry| entry.path()))
            .collect::<std::io::Result<Vec<_>>>()?;
        files.retain(|file| file.is_file() && file.extension().is_some_and(|ext| ext == "dot"));
        files.sort();
        if files.is_empty() {
            return Err(eyre!(
                "No .dot files found in directory: {}",
                path.display()
            ));
        }
        files.iter().try_fold(Vec::new(), |mut graphs, file| {
            graphs.extend(Self::from_dot_file(file, &model)?);
            Ok(graphs)
        })
    }

    fn from_dot_file(path: &Path, model: &Arc<Model>) -> Result<Vec<Self>> {
        let input = fs::read_to_string(path)
            .with_context(|| format!("Could not read graph file '{}'.", path.display()))?;
        Self::from_dot_with(&input, model)
            .with_context(|| format!("Could not import graphs from '{}'.", path.display()))
    }

    pub(crate) fn parse_dot_diagrams(input: &str, model: &Arc<Model>) -> Result<Vec<DotDiagram>> {
        let diagnose = |error: DiagramError| {
            Self::diagnose_source_momenta(input, model)
                .err()
                .unwrap_or_else(|| error.into())
        };
        let set = DotGraphSet::from_string(input)
            .map_err(|error| diagnose(DiagramError::DotParse(error.to_string())))?;
        set.set
            .into_iter()
            .zip(set.global_data)
            .map(|(graph, global_data)| {
                let mut parsed = DotGraph { graph, global_data };
                RuntimeDotKeys::refuse_retired(&parsed)?;
                normalize_compact_slots(&mut parsed, model)?;
                DotDiagram::from_dot_graph(Arc::clone(model), parsed).map_err(&diagnose)
            })
            .collect()
    }

    fn from_dot_with(input: &str, model: &Arc<Model>) -> Result<Vec<Self>> {
        Self::parse_dot_diagrams(input, model)?
            .iter()
            .map(Self::from_dot_diagram)
            .collect()
    }

    /// Check GammaLoop's momentum conventions on the source expressions of a DOT
    /// document whose import failed. Tensor admission would otherwise report a
    /// malformed `Q` or `Q3` only through the tensor port it lacks.
    fn diagnose_source_momenta(input: &str, model: &Model) -> Result<()> {
        let set = DotGraphSet::from_string(input).map_err(|error| eyre!("{error}"))?;
        for (graph, global) in set.set.iter().zip(&set.global_data) {
            let mut expressions = Vec::new();
            for statements in iter::once(&global.statements)
                .chain(graph.iter_nodes().map(|(_, _, vertex)| &vertex.statements))
            {
                for key in [DotKeys::NUM, DotKeys::PROJECTOR, DotKeys::OVERALL_FACTOR] {
                    if let Some(atom) = statements.get(key).and_then(|value| {
                        string_utils::parse_expression_in_scope(value, model, &[]).ok()
                    }) {
                        expressions.push(atom);
                    }
                }
            }
            for (_, _, edge) in graph.iter_edges() {
                for key in [DotKeys::NUM, DotKeys::NUMERATOR] {
                    if let Some(atom) = edge.data.statements.get(key).and_then(|value| {
                        string_utils::parse_expression_in_scope(
                            value,
                            model,
                            &["eid", "source", "sink"],
                        )
                        .ok()
                    }) {
                        // Local `eid` is valid shorthand on edge numerators; substitute a
                        // valid edge index so it does not mask another parse error.
                        let resolved = atom.replace(symbol!("gammalooprs::eid")).with(Atom::Zero);
                        expressions.push(resolved);
                    }
                }
            }
            Self::validate_spatial_momentum_expressions(
                &expressions.iter().collect::<Vec<_>>(),
                graph.n_edges(),
                &global.name,
            )?;
        }
        Ok(())
    }

    pub(crate) fn from_dot_diagram(dot: &DotDiagram) -> Result<Self> {
        warn_about_unknown_attributes(dot);
        let diagram = dot.apply_feynman_rules()?;
        // Check retained interfaces before aggregate composition. Explicit indices
        // may contract across fragments; anonymous ports cannot define a runtime
        // graph interface, including on a ranked zero.
        for fragment in iter::once(diagram.numerator_prefactor())
            .chain(iter::once(diagram.projector()))
            .chain(
                diagram
                    .underlying()
                    .iter_nodes()
                    .map(|(_, _, vertex)| vertex.numerator.as_ref()),
            )
            .chain(
                diagram
                    .underlying()
                    .iter_edges()
                    .map(|(_, _, edge)| edge.data.numerator.as_ref()),
            )
        {
            Self::require_contracted_indices(fragment, |_| true).with_context(|| {
                format!(
                    "Invalid runtime tensor interface in graph '{}'",
                    diagram.name().unwrap_or("<unnamed>")
                )
            })?;
        }
        // Uncontracted indices leave no scalar to evaluate; integrand generation would
        // only find out after expanding the whole network.
        let prefactor = diagram
            .numerator_prefactor()
            .claim_private_indices(feynkit_graph::symbols::numerator_prefactor_scope())?;
        let projector = diagram
            .projector()
            .claim_private_indices(feynkit_graph::symbols::projector_scope())?;
        let full_numerator = diagram
            .numerator()?
            .try_mul(&prefactor)?
            .try_mul(&projector)?;
        let external_colour_indices = Self::external_colour_indices(&diagram)?;
        Self::require_contracted_indices(&full_numerator, |slot| {
            external_colour_indices.contains(slot)
        })
        .with_context(|| {
            format!(
                "Graph '{}' does not contract every tensor index, so it has no scalar value. \
                 Explicit `num` and `projector` attributes must name the indices of the \
                 model's Feynman rules, hedge(h,k) for the k-th index of half-edge h, \
                 counted from one",
                diagram.name().unwrap_or("<unnamed>")
            )
        })?;
        let mut parsed = ParseGraph::from_feynkit_diagram(&diagram)?;
        parsed.apply_dot_attributes(dot).with_context(|| {
            format!(
                "Invalid GammaLoop attribute in graph '{}'",
                diagram.name().unwrap_or("<unnamed>")
            )
        })?;
        let graph = Self::from_feynkit_parse_graph(&diagram, parsed)?;
        graph.check_display_keys(&dot.attributes).with_context(|| {
            format!(
                "Invalid display attribute in graph '{}'",
                diagram.name().unwrap_or("<unnamed>")
            )
        })?;
        Ok(graph)
    }

    /// The colour indices of the external legs of `diagram`, in either orientation.
    fn external_colour_indices(diagram: &FeynmanDiagram) -> Result<HashSet<Atom>> {
        let mut indices = HashSet::new();
        for (edge, _, data) in diagram
            .edges()
            .filter(|(_, _, data)| data.external.is_some())
        {
            let particle = diagram.model().particle_by_id(data.particle)?;
            let Some(colour) = ColorRepresentation::from_ufo(particle.color) else {
                continue;
            };
            for endpoint in [DiagramEndpoint::Source, DiagramEndpoint::Target] {
                let Some(hedge) = diagram.half_edge_id(DiagramHalfEdge { edge, endpoint }) else {
                    continue;
                };
                let index = symbols::hedge_index().call((hedge.0, 1));
                for representation in [colour, colour.dual()] {
                    indices.insert(representation.representation().to_symbolic([index.clone()]));
                }
            }
        }
        Ok(indices)
    }
}

impl ParseGraph {
    /// Apply GammaLoop's own DOT attributes to the graph converted from FeynKit.
    fn apply_dot_attributes(&mut self, dot: &DotDiagram) -> Result<()> {
        let attributes = &dot.attributes;
        let global = &mut self.global_data;
        if let Some(group_id) = attributes.graph.get(RuntimeDotKeys::GROUP_ID) {
            global.group_id = Some(GroupId(
                group_id.strip_parse().context(RuntimeDotKeys::GROUP_ID)?,
            ));
        }
        if let Some(master) = attributes.graph.get(RuntimeDotKeys::IS_GROUP_MASTER) {
            global.is_group_master = master
                .strip_parse()
                .context(RuntimeDotKeys::IS_GROUP_MASTER)?;
        }
        let model = dot.diagram.model();
        let params = attributes.graph.get(RuntimeDotKeys::PARAMS);
        let local_names = declared_param_locals(params);
        let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
        if let Some(params) = params {
            global.parameters = params
                .split(';')
                .map(str::trim)
                .filter(|param| !param.is_empty())
                .map(|param| {
                    string_utils::parse_expression_in_scope(param, model, &local_scalars)
                        .with_context(|| format!("params entry {param}"))
                })
                .collect::<Result<_>>()?;
        }
        if let Some(thresholds) = attributes.graph.get(RuntimeDotKeys::THRESHOLD_COUNTERTERMS) {
            // Linnet decodes the quoted-string layer. Unknown Graphviz escapes remain
            // literal, preserving meaningful TOML backslashes for its own parser.
            let mut thresholds = ThresholdCountertermSpec::parse_toml(thresholds)
                .context("threshold_counterterms graph attribute")?;
            // The directives name the input's edges; the graph uses the finalized ones.
            thresholds.remap_edges(
                &dot.source_map
                    .edges()
                    .iter()
                    .map(|edge| edge.0)
                    .collect::<Vec<_>>(),
            )?;
            global.threshold_counterterms = Some(thresholds);
        }
        // A full export marks the values it generated; the value beside a marker is
        // read as written but keeps its generated flag.
        let marked =
            |attributes: &BTreeMap<String, String>, marker: &'static str| -> Result<bool> {
                attributes
                    .get(marker)
                    .map_or(Ok(false), |value| value.strip_parse().context(marker))
            };
        let dod = |attributes: &BTreeMap<String, String>| -> Result<Option<Autogen<i32>>> {
            let Some(dod) = attributes.get(RuntimeDotKeys::DOD) else {
                return Ok(None);
            };
            Ok(Some(Autogen {
                value: dod.strip_parse().context(RuntimeDotKeys::DOD)?,
                autogenerated: marked(attributes, RuntimeDotKeys::DOD_AUTOGEN)?,
            }))
        };
        for (vertex, attributes) in attributes.vertices.iter().enumerate() {
            let data = &mut self.graph[NodeIndex(vertex)];
            data.dod = dod(attributes).context("vertex")?;
        }
        for (edge, attributes) in attributes.edges.iter().enumerate() {
            let data = &mut self.graph[EdgeIndex(edge)];
            if let Some(name) = attributes.get(DotKeys::NAME) {
                data.name.clone_from(name);
            }
            data.dod = dod(attributes).context("edge")?;
            if let Some(power) = attributes.get(RuntimeDotKeys::MOMTROP_EDGE_POWER) {
                data.momtrop_edge_power = Some(
                    string_utils::parse_expression_in_scope(power, model, &local_scalars)
                        .context(RuntimeDotKeys::MOMTROP_EDGE_POWER)?,
                );
            }
            if let Some(power) = attributes.get(RuntimeDotKeys::VAKINT_EDGE_POWER) {
                data.vakint_edge_power = Some(
                    power
                        .parse()
                        .map_err(|_| eyre!("invalid vakint_edge_power '{power}'"))?,
                );
            }
        }
        Ok(())
    }
}

/// Build GammaLoop graphs from DOT text, as in tests and inline fixtures.
pub trait IntoGraph<T> {
    fn into_graph(self, model: &Model) -> Result<T>;
}

impl IntoGraph<Vec<Graph>> for &str {
    fn into_graph(self, model: &Model) -> Result<Vec<Graph>> {
        Graph::from_dot(self, model)
    }
}

/// The single graph of a DOT document, whose full numerator must contract every index.
impl IntoGraph<Graph> for &str {
    fn into_graph(self, model: &Model) -> Result<Graph> {
        let [graph] = <[Graph; 1]>::try_from(Graph::from_dot(self, model)?)
            .map_err(|graphs| eyre!("expected one DOT graph, found {}", graphs.len()))?;
        graph
            .validate_full_numerator_tensor_network()
            .with_context(|| {
                format!(
                    "Failed to validate full numerator tensor network for graph {}",
                    graph.name
                )
            })?;
        Ok(graph)
    }
}

impl IntoGraph<AmplitudeGraph> for &str {
    fn into_graph(self, model: &Model) -> Result<AmplitudeGraph> {
        IntoGraph::<Graph>::into_graph(self, model).map(AmplitudeGraph::new)
    }
}

impl<T> IntoGraph<T> for String
where
    for<'a> &'a str: IntoGraph<T>,
{
    fn into_graph(self, model: &Model) -> Result<T> {
        self.as_str().into_graph(model)
    }
}

/// Build GammaLoop graphs from DOT tokens, against the Standard Model unless a
/// model name or reference follows: `dot!(digraph g { ... }, "scalars")`.
#[macro_export]
macro_rules! dot {
    // ------------------ Internal Rules (Do not call directly) ------------------

    (@internal [$($code:tt)*], $model:literal) => {

        $crate::graph::parse::IntoGraph::into_graph(stringify!($($code)*), &$crate::utils::load_generic_model($model))
    };

    // Internal rule: End of parsing, with an optional argument.
    // This is matched when the accumulator has collected the code block and we hit a comma.
    (@internal [$($code:tt)*], $model:expr) => {
       $crate::graph::parse::IntoGraph::into_graph(stringify!($($code)*), $model)
    };

    // Internal rule: End of parsing, no optional argument.
    // This is matched when the accumulator has run out of tokens to process.
    (@internal [$($code:tt)*]) => {
        $crate::graph::parse::IntoGraph::into_graph(stringify!($($code)*), &$crate::utils::load_generic_model("sm"))
    };

    // Internal rule: The "accumulator".
    // It takes the next token ($next), adds it to the $code accumulator,
    // and recursively calls the macro with the rest of the tokens ($($rest)*).
    (@internal [$($code:tt)*] $next:tt $($rest:tt)*) => {
        $crate::dot!(@internal [$($code)* $next] $($rest)*)
    };

    // ------------------ Public Entry Point ------------------

    // This is the only rule users should call. It kicks off the process by
    // invoking the internal rules with an empty accumulator `[]`.
    ($($all_tokens:tt)+) => {
        $crate::dot!(@internal [] $($all_tokens)+)
    };
}

#[cfg(test)]
mod tests {
    use linnet::half_edge::involution::EdgeIndex;
    use symbolica::atom::AtomCore;

    use super::IntoGraph;
    use crate::graph::Graph;
    use crate::graph::parse::NumeratorInterface;
    use crate::initialisation::test_initialise;
    use crate::momentum::sample::ExternalIndex;
    use crate::utils::load_generic_model;

    const EE_MUMU: &str = r#"digraph ee_mumu {
        ext [style=invis];
        ext -> a [id=0, particle="e-"];
        ext -> a [id=1, particle="e+"];
        a -> b [id=2, particle="a"];
        b -> ext [id=3, particle="mu-"];
        b -> ext [id=4, particle="mu+"];
    }"#;

    #[test]
    fn plain_dot_takes_numerators_and_projector_from_the_model() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        // The single-graph conversion also requires a fully contracted numerator.
        let graph: Graph = EE_MUMU.into_graph(&model).unwrap();
        for (_, _, vertex) in graph.underlying.iter_nodes() {
            assert!(vertex.vertex_rule.is_some());
            assert!(!vertex.num.autogenerated && !vertex.num.value.expression().is_one());
        }
        let photon = &graph.underlying[EdgeIndex(2)];
        assert!(!photon.num.value.expression().is_one());
        let source = |tensor| NumeratorInterface::export(tensor).0;
        let projector = source(&graph.global_prefactor.projector).to_canonical_string();
        for spinor in ["::u(", "::vbar(", "::ubar(", "::v("] {
            assert!(projector.contains(spinor), "{projector}");
        }

        // Explicit factors override the model's, in the index identities of its rules.
        let (_, _, vertex) = graph.underlying.iter_nodes().next().unwrap();
        let explicit = |statements: &str| {
            Graph::from_dot(
                &EE_MUMU.replace(
                    "ext [style=invis];",
                    &format!("{statements} ext [style=invis];"),
                ),
                &model,
            )
        };
        let overridden = explicit(&format!(
            r#"projector="{projector}"; a [num="3*{}"];"#,
            source(&vertex.num.value).to_canonical_string()
        ))
        .unwrap()
        .remove(0);
        assert!(
            overridden
                .global_prefactor
                .projector
                .same_value(&graph.global_prefactor.projector)
        );
        let (_, _, overridden_vertex) = overridden.underlying.iter_nodes().next().unwrap();
        assert_eq!(
            source(&overridden_vertex.num.value),
            source(&vertex.num.value) * 3
        );
        // A projector written only with one-argument slots names slot one with each.
        let compact = projector.replace(",1)", ")");
        let renamed = explicit(&format!(r#"projector="{compact}";"#))
            .unwrap()
            .remove(0);
        assert!(
            renamed
                .global_prefactor
                .projector
                .same_value(&graph.global_prefactor.projector)
        );
        // Mixing the spellings is ambiguous and refused.
        let Err(error) = explicit(&format!(
            r#"projector="{}";"#,
            projector.replacen(",1)", ")", 1)
        )) else {
            panic!("a projector mixing slot spellings must not import");
        };
        let error = format!("{error:?}");
        assert!(error.contains("Graph 'ee_mumu' mixes"), "{error}");
        assert!(error.contains("hedge(h, k)"), "{error}");
    }

    #[test]
    fn one_argument_benchmark_fixtures_import_as_their_model_slot_spelling() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        for fixture in [
            include_str!("../../../../../benchmarks/performance/gg-hhh-gl15.dot"),
            include_str!("../../../../../benchmarks/performance/gluon-self-energy-gl1.dot"),
        ] {
            assert!(
                !fixture.contains(",1)"),
                "the fixture keeps one-argument slots"
            );
            let explicit = fixture
                .replace("hedge(0)", "hedge(0,1)")
                .replace("hedge(1)", "hedge(1,1)");
            let compact = Graph::from_dot(fixture, &model).unwrap();
            let explicit = Graph::from_dot(&explicit, &model).unwrap();
            let [compact] = compact.as_slice() else {
                panic!("each fixture holds one graph");
            };
            let [explicit] = explicit.as_slice() else {
                panic!("each fixture holds one graph");
            };
            assert!(
                compact
                    .global_prefactor
                    .projector
                    .same_value(&explicit.global_prefactor.projector)
            );
            let dot = compact.debug_dot();
            assert!(dot.contains("projector"), "{dot}");
            assert_eq!(dot, explicit.debug_dot());
        }
    }

    #[test]
    fn dod_marker_keeps_a_generated_value_and_refuses_an_edited_one() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let import = |vertex: &str, photon: &str| {
            Graph::from_dot(
                &EE_MUMU
                    .replace(
                        "ext [style=invis];",
                        &format!("a [{vertex}]; b [dod=0]; ext [style=invis];"),
                    )
                    .replace(
                        r#"a -> b [id=2, particle="a"]"#,
                        &format!(r#"a -> b [id=2, particle="a", name=photon, {photon}]"#),
                    ),
                &model,
            )
        };
        let graph = import(
            "dod=0, dod_autogen=true, name_autogen=true",
            "name_autogen=true, dod=-2, dod_autogen=true",
        )
        .unwrap()
        .remove(0);
        let [a, b] = ["a", "b"].map(|name| {
            let (_, _, vertex) = graph
                .underlying
                .iter_nodes()
                .find(|(_, _, vertex)| vertex.name.value == name)
                .unwrap();
            vertex
        });
        assert!(a.dod.autogenerated && a.dod.value == 0);
        assert!(!b.dod.autogenerated);
        // The retired name marker leaves the name as written.
        assert!(!a.name.autogenerated);
        let photon = &graph.underlying[EdgeIndex(2)];
        assert_eq!(photon.name.value, "photon");
        assert!(!photon.name.autogenerated);
        assert!(photon.dod.autogenerated && photon.dod.value == -2);

        // An edited value under the marker would be dropped by a later short export.
        for (vertex, photon) in [
            ("dod=5, dod_autogen=true", ""),
            ("", "dod=7, dod_autogen=true"),
        ] {
            let Err(error) = import(vertex, photon) else {
                panic!("an edited dod marked as generated must not import");
            };
            assert!(format!("{error:?}").contains("`dod`"), "{error:?}");
        }
    }

    #[test]
    fn annotated_vertex_numerators_are_honoured_in_compact_dot() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let with = |attributes: &str| {
            Graph::from_dot(
                &EE_MUMU.replace(
                    "ext [style=invis];",
                    &format!("a [{attributes}]; ext [style=invis];"),
                ),
                &model,
            )
        };
        let numerator = |graph: &Graph| {
            let (_, _, vertex) = graph.underlying.iter_nodes().next().unwrap();
            vertex.num.value.clone()
        };
        // Three times the model's vertex factor, in the index identities of its rule.
        let rule = numerator(&with("").unwrap().remove(0));
        let tripled = format!(
            "3*{}",
            NumeratorInterface::export(&rule).0.to_canonical_string()
        );
        // A vertex `numerator` is FeynKit's annotated spelling of `num`.
        let spelled = with(&format!(r#"numerator="{tripled}""#))
            .unwrap()
            .remove(0);
        let compact = with(&format!(r#"num="{tripled}""#)).unwrap().remove(0);
        assert!(numerator(&spelled).same_value(&numerator(&compact)));
        assert!(!numerator(&spelled).same_value(&rule));
        // A value contradicting `num` is refused with the key it gives.
        let Err(error) = with(&format!(r#"num="{tripled}", numerator="2""#)) else {
            panic!("contradicting vertex numerators must not import");
        };
        assert!(format!("{error:?}").contains("'numerator'"), "{error:?}");
    }

    #[test]
    fn amplitudes_may_leave_only_external_colour_open() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let ddx_aa = |statements: &str| {
            format!(
                r#"digraph ddx_aa {{
                    {statements}
                    ext [style=invis];
                    ext -> a:0 [particle="d"];
                    ext -> b:1 [particle="d~"];
                    a -> b [particle="d"];
                    a:2 -> ext [particle="a"];
                    b:3 -> ext [particle="a"];
                }}"#
            )
        };
        // As in a generated amplitude, the quark colours stay open.
        Graph::from_dot(&ddx_aa(""), &model).unwrap();
        let average = |slot: &str| {
            format!(
                r#"num="spenso::g(spenso::dind(spenso::cof(3,hedge(0{slot}))),spenso::cof(3,hedge(1{slot})))/3";"#
            )
        };
        let explicit = Graph::from_dot(&ddx_aa(&average(",1")), &model).unwrap();
        // One-argument slots `hedge(h)` name the same indices.
        let compact = Graph::from_dot(&ddx_aa(&average("")), &model).unwrap();
        assert_eq!(compact[0].debug_dot(), explicit[0].debug_dot());
        // A colour average over native local zero leaves the colours uncontracted.
        let Err(error) = Graph::from_dot(&ddx_aa(&average(",0")), &model) else {
            panic!("a colour average over local-zero indices must not import");
        };
        assert!(format!("{error:?}").contains("hedge(h,k)"), "{error:?}");
    }

    /// The rules of the model are plain here: only the numerator in the file is split.
    #[test]
    fn numerators_with_split_indices_are_refused() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let slot = "spenso::mink(spenso::slice(gammalooprs::dim,4,gammalooprs::dim_hat),1)";
        let split = format!("gammalooprs::Q(0,{slot})*gammalooprs::Q(1,{slot})");
        let plain: Graph = EE_MUMU.into_graph(&model).unwrap();
        let (_, _, vertex) = plain.underlying.iter_nodes().next().unwrap();
        let rule = NumeratorInterface::export(&vertex.num.value).0;
        let rule = rule.to_canonical_string();
        for (statement, place) in [
            (format!(r#"num="{split}";"#), "the numerator prefactor"),
            (
                format!(r#"overall_factor="{split}";"#),
                "the overall factor",
            ),
            (
                format!(r#"a [num="{split}*({rule})"];"#),
                "the numerator of vertex 'a'",
            ),
        ] {
            let dot = EE_MUMU.replace(
                "ext [style=invis];",
                &format!("{statement} ext [style=invis];"),
            );
            let Err(error) = Graph::from_dot(&dot, &model) else {
                panic!("a numerator with hatted indices must not import");
            };
            let error = format!("{error:?}");
            assert!(error.contains("a GammaLoop graph has no value"), "{error}");
            assert!(error.contains(place), "{error}");
        }
    }

    #[test]
    fn amplitude_external_momenta_follow_the_dangling_half_edges() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let graph: Graph = r#"digraph amplitude_order {
                    ext [style=invis];
                    ext -> v:3 [id=0, particle="H"];
                    v:2 -> ext [id=1, particle="H"];
                    v:1 -> ext [id=2, particle="H"];
                    ext -> v:0 [id=3, particle="H"];
                    v [num="1"];
                }"#
        .into_graph(&model)
        .unwrap();
        let order = (0..4)
            .map(|index| graph.loop_momentum_basis.ext_edges[ExternalIndex(index)].0)
            .collect::<Vec<_>>();
        assert_eq!(order, [3, 2, 1, 0]);
    }

    #[test]
    fn cross_section_external_momenta_follow_the_cut_tags() {
        test_initialise().unwrap();
        let model = load_generic_model("scalars");
        let graph: Graph = r#"digraph forward {
                    node [num=1];
                    ext [style=invis];
                    ext -> a [particle="scalar_2", is_cut=5];
                    ext -> a [particle="scalar_0", is_cut=2];
                    a -> b [particle="scalar_1"];
                    a -> b [particle="scalar_1"];
                    b -> ext [particle="scalar_2", is_cut=5];
                    b -> ext [particle="scalar_0", is_cut=2];
                }"#
        .into_graph(&model)
        .unwrap();
        let particles = (0..2)
            .map(|index| {
                let edge = graph.loop_momentum_basis.ext_edges[ExternalIndex(index)];
                model
                    .particle_by_id(graph.underlying[edge].particle())
                    .unwrap()
                    .name
                    .clone()
            })
            .collect::<Vec<_>>();
        assert_eq!(particles, ["scalar_0", "scalar_2"]);
        assert!(!graph.finalized_cuts.is_empty());
    }
}
