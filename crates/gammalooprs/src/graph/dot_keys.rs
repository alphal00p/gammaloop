//! The DOT keys GammaLoop owns beside FeynKit's registry.

use color_eyre::Result;
use eyre::bail;
use feynkit_graph::{DotEntity, DotKey, DotKeys};
use linnet::parser::DotGraph;

/// GammaLoop's runtime DOT keys: the values FeynKit does not model, which GammaLoop
/// reads after FeynKit has read its own keys, and the display keys it writes for
/// drawings; import checks them, apart from the full numerator.
///
/// FeynKit owns every other key; see [`DotDialect::keys`](feynkit_graph::DotDialect::keys).
/// The two registries share only the compact edge key [`DotKeys::NAME`], which names an
/// external leg for FeynKit and any edge for GammaLoop, and [`DotKeys::MASS`], whose
/// presence FeynKit checks to explain an edge without a particle.
pub(crate) struct RuntimeDotKeys;

impl RuntimeDotKeys {
    /// Graph: the group of graphs this graph belongs to.
    pub(crate) const GROUP_ID: &'static str = "group_id";
    /// Graph: whether this graph is the master of its group.
    pub(crate) const IS_GROUP_MASTER: &'static str = "is_group_master";
    /// Graph: additional model parameters, separated by `;`.
    pub(crate) const PARAMS: &'static str = "params";
    /// Graph: threshold-counterterm directives, as TOML naming the input's edges.
    pub(crate) const THRESHOLD_COUNTERTERMS: &'static str = "threshold_counterterms";
    /// Vertex, edge: the superficial degree of divergence.
    pub(crate) const DOD: &'static str = "dod";
    /// Edge: the propagator power used by momtrop.
    pub(crate) const MOMTROP_EDGE_POWER: &'static str = "momtrop_edge_power";
    /// Edge: the propagator power used by vakint.
    pub(crate) const VAKINT_EDGE_POWER: &'static str = "vakint_edge_power";
    /// Vertex, edge marker: the [`Self::DOD`] beside it was generated, not given. Import
    /// checks that it still equals the generated value.
    pub(crate) const DOD_AUTOGEN: &'static str = "dod_autogen";
    /// Graph display key: the full numerator, written on request.
    pub(crate) const FULL_NUM: &'static str = "full_num";
    /// Graph display key: the numerical value of the overall factor.
    pub(crate) const OVERALL_FACTOR_EVALUATED: &'static str = "overall_factor_evaluated";
    /// Edge display key: the momentum label of the edge in drawings.
    pub(crate) const LMB_REP: &'static str = "lmb_rep";

    /// The keys GammaLoop reads on import. Their [`DotKeyInference`] says when a short
    /// export writes them, as for FeynKit's keys:
    ///
    /// | Entity | Key | Inference | Import without it |
    /// |---|---|---|---|
    /// | graph | `group_id`, `is_group_master`, `params` | required | no group, no parameters |
    /// | graph | `threshold_counterterms` | conditional | the default directives |
    /// | vertex, edge | `dod` | conditional | generated from the numerator |
    /// | vertex, edge | `dod_autogen` | inferred | the `dod` beside it is explicit |
    /// | edge | `name` | conditional | the edge label `e{id}` |
    /// | edge | `mass` | required | the particle's mass |
    /// | edge | `momtrop_edge_power`, `vakint_edge_power` | required | no power |
    ///
    /// [`DotKeyInference`]: feynkit_graph::DotKeyInference
    pub(crate) const OWNED: DotKeys = DotKeys {
        graph: &[
            DotKey::required(Self::GROUP_ID),
            DotKey::required(Self::IS_GROUP_MASTER),
            DotKey::required(Self::PARAMS),
            DotKey::conditional(Self::THRESHOLD_COUNTERTERMS),
        ],
        vertex: &[
            DotKey::conditional(Self::DOD),
            DotKey::inferred(Self::DOD_AUTOGEN),
        ],
        edge: &[
            DotKey::conditional(DotKeys::NAME),
            DotKey::required(DotKeys::MASS),
            DotKey::conditional(Self::DOD),
            DotKey::required(Self::MOMTROP_EDGE_POWER),
            DotKey::required(Self::VAKINT_EDGE_POWER),
            DotKey::inferred(Self::DOD_AUTOGEN),
        ],
    };

    /// Graph keys of earlier exports that marked a runtime DOT dialect, which no longer
    /// exists. Import refuses them rather than reinterpret the file.
    pub(crate) const RETIRED_GRAPH: [&'static str; 2] =
        ["gammaloop_runtime", "canonical_cuts_required"];
    /// The half-edge key of earlier exports that stated a UFO slot in a `source` or `sink`
    /// statement. FeynKit now owns slots, so import refuses it.
    pub(crate) const RETIRED_HALF_EDGE: &'static str = "ufo_order";

    /// Refuse the retired keys of earlier exports in `parsed`, naming the key.
    ///
    /// # Errors
    /// Fails when the graph states a key of [`Self::RETIRED_GRAPH`] or a half-edge
    /// statement names [`Self::RETIRED_HALF_EDGE`].
    pub(crate) fn refuse_retired(parsed: &DotGraph) -> Result<()> {
        let graph = &parsed.global_data.name;
        if let Some(key) = Self::RETIRED_GRAPH
            .iter()
            .find(|key| parsed.global_data.statements.contains_key(**key))
        {
            bail!(
                "retired DOT attribute '{key}' on graph '{graph}': earlier GammaLoop exports \
                 are not supported"
            );
        }
        if let Some((hedge, _)) = parsed.graph.iter_hedges().find(|(_, data)| {
            data.statement
                .as_deref()
                .is_some_and(|statement| statement.contains(Self::RETIRED_HALF_EDGE))
        }) {
            bail!(
                "retired DOT attribute '{}' on half-edge {} of graph '{graph}': FeynKit assigns \
                 UFO slots from the interaction",
                Self::RETIRED_HALF_EDGE,
                hedge.0
            );
        }
        Ok(())
    }

    /// The display keys of `entity`, which GammaLoop writes for drawings at both levels.
    /// Import checks [`Self::OVERALL_FACTOR_EVALUATED`] and [`Self::LMB_REP`] against the
    /// values it computes and ignores [`Self::FULL_NUM`], whose recomputation is expensive.
    pub(crate) const fn display(entity: DotEntity) -> &'static [&'static str] {
        match entity {
            DotEntity::Graph => &[Self::FULL_NUM, Self::OVERALL_FACTOR_EVALUATED],
            DotEntity::Vertex => &[],
            DotEntity::Edge => &[Self::LMB_REP],
        }
    }
}

#[cfg(test)]
mod tests {
    use feynkit_graph::{DotDialect, DotEntity};

    use super::RuntimeDotKeys;
    use crate::graph::Graph;
    use crate::initialisation::test_initialise;
    use crate::utils::load_generic_model;

    #[test]
    fn retired_runtime_markers_and_half_edge_slots_are_refused_by_name() {
        test_initialise().unwrap();
        let model = load_generic_model("scalars");
        let bubble = |graph: &str, sink: &str| {
            format!(
                "digraph bubble {{ {graph} ext [style=invis]; edge [particle=scalar_1];
                 ext -> a{sink}; a -> b [lmb_id=0]; a -> b; b -> ext; }}"
            )
        };
        assert!(Graph::from_dot(&bubble("", ""), &model).is_ok());
        for (input, key) in [
            (bubble("gammaloop_runtime=true;", ""), "gammaloop_runtime"),
            (
                bubble("canonical_cuts_required=true;", ""),
                "canonical_cuts_required",
            ),
            (bubble("", r#" [sink="{ufo_order:0}"]"#), "ufo_order"),
        ] {
            let Err(error) = Graph::from_dot(&input, &model) else {
                panic!("{key} must be refused");
            };
            assert!(
                format!("{error:#}").contains(&format!("retired DOT attribute '{key}'")),
                "{error:#}"
            );
        }
    }

    #[test]
    fn runtime_keys_share_only_the_declared_edge_keys_with_feynkit() {
        for dialect in [DotDialect::Annotated, DotDialect::Compact] {
            for entity in [DotEntity::Graph, DotEntity::Vertex, DotEntity::Edge] {
                let runtime = RuntimeDotKeys::OWNED
                    .for_entity(entity)
                    .iter()
                    .map(|key| key.name)
                    .chain(RuntimeDotKeys::display(entity).iter().copied());
                let shared = runtime
                    .filter(|key| dialect.keys().get(entity, key).is_some())
                    .collect::<Vec<_>>();
                let expected: &[&str] = match (dialect, entity) {
                    (DotDialect::Compact, DotEntity::Edge) => &["name"],
                    _ => &[],
                };
                assert_eq!(shared, expected, "{dialect:?} {entity:?}");
            }
        }
    }
}
