//! The DOT keys GammaLoop owns beside FeynKit's registry.

use feynkit_graph::{DotEntity, DotKey, DotKeys};

/// GammaLoop's runtime DOT keys: the values FeynKit does not model, which GammaLoop
/// reads after FeynKit has read its own keys, and the display keys it writes for
/// drawings and never reads on import.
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
    /// Graph marker of runtime DOT, whose expressions already use native half-edge slots.
    /// Read only: no current exporter writes it.
    pub(crate) const GAMMALOOP_RUNTIME: &'static str = "gammaloop_runtime";
    /// Graph marker of runtime DOT, like [`Self::GAMMALOOP_RUNTIME`].
    pub(crate) const CANONICAL_CUTS_REQUIRED: &'static str = "canonical_cuts_required";
    /// Vertex, edge: the superficial degree of divergence.
    pub(crate) const DOD: &'static str = "dod";
    /// Edge: the propagator power used by momtrop.
    pub(crate) const MOMTROP_EDGE_POWER: &'static str = "momtrop_edge_power";
    /// Edge: the propagator power used by vakint.
    pub(crate) const VAKINT_EDGE_POWER: &'static str = "vakint_edge_power";
    /// Vertex, edge marker: the name beside it was generated, not given.
    pub(crate) const NAME_AUTOGEN: &'static str = "name_autogen";
    /// Vertex, edge marker: the [`Self::DOD`] beside it was generated, not given.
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
    /// | graph | `gammaloop_runtime`, `canonical_cuts_required` | inferred | runtime DOT detected from its numerators |
    /// | vertex, edge | `dod` | conditional | generated from the numerator |
    /// | vertex, edge | `name_autogen`, `dod_autogen` | inferred | the value beside it is explicit |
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
            DotKey::inferred(Self::GAMMALOOP_RUNTIME),
            DotKey::inferred(Self::CANONICAL_CUTS_REQUIRED),
        ],
        vertex: &[
            DotKey::conditional(Self::DOD),
            DotKey::inferred(Self::NAME_AUTOGEN),
            DotKey::inferred(Self::DOD_AUTOGEN),
        ],
        edge: &[
            DotKey::conditional(DotKeys::NAME),
            DotKey::required(DotKeys::MASS),
            DotKey::conditional(Self::DOD),
            DotKey::required(Self::MOMTROP_EDGE_POWER),
            DotKey::required(Self::VAKINT_EDGE_POWER),
            DotKey::inferred(Self::NAME_AUTOGEN),
            DotKey::inferred(Self::DOD_AUTOGEN),
        ],
    };

    /// The display keys of `entity`, which GammaLoop writes for drawings at both levels
    /// and never reads on import.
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
