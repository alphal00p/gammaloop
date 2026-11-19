use color_eyre::Result;
use eyre::Context;
use feynkit_graph::{NumeratorInterface, expressions::evaluate_overall_factor};
use feynkit_model::Model;
use linnet::parser::GlobalData;
use symbolica::atom::{Atom, AtomView};

use crate::graph::{GroupId, threshold_counterterms::ThresholdCountertermSpec};

use super::parse::string_utils;
use super::{
    Graph,
    parse::{ParseGraph, StripParse, ToQuoted},
};

#[derive(Clone, Debug)]
pub struct ParseData {
    pub name: String,
    pub overall_factor: Atom,
    pub projectors: Option<Atom>,
    pub num: Atom,
    pub(crate) num_interface: Option<NumeratorInterface>,
    pub(crate) projector_interface: Option<NumeratorInterface>,
    pub parameters: Vec<Atom>,
    pub group_id: Option<GroupId>,
    pub is_group_master: bool,
    pub threshold_counterterms: Option<ThresholdCountertermSpec>,
}

impl Default for ParseData {
    fn default() -> Self {
        ParseData {
            name: String::new(),
            overall_factor: Atom::one(),
            projectors: None,
            parameters: Vec::new(),
            num: Atom::one(),
            num_interface: None,
            projector_interface: None,
            group_id: None,
            is_group_master: false,
            threshold_counterterms: None,
        }
    }
}

impl ParseData {
    pub(crate) fn with_overall_factor(mut self, overall_factor: Atom) -> Self {
        self.overall_factor = overall_factor;
        self
    }

    pub(crate) fn with_projectors(mut self, polarizations: Atom) -> Self {
        self.projectors = Some(polarizations);
        self.projector_interface = None;
        self
    }

    pub(crate) fn with_num(mut self, num: Atom) -> Self {
        self.num = num;
        self.num_interface = None;
        self
    }

    pub(crate) fn parse_parameters(
        value: &GlobalData,
        model: &Model,
    ) -> Result<(Vec<Atom>, Vec<String>)> {
        let Some(params) = value.statements.get("params") else {
            return Ok((Vec::new(), Vec::new()));
        };
        let params: String = params.strip_parse().context("params")?;
        let entries = params
            .split(';')
            .map(str::trim)
            .filter(|param| !param.is_empty())
            .collect::<Vec<_>>();
        let local_names = entries
            .iter()
            .filter_map(|entry| string_utils::declared_local_scalar_name(entry))
            .collect::<Vec<_>>();
        let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
        let parameters = entries
            .into_iter()
            .map(|param| {
                string_utils::parse_expression_in_scope(param, model, &local_scalars)
                    .with_context(|| format!("params entry {param}"))
            })
            .collect::<Result<Vec<_>>>()?;
        Ok((parameters, local_names))
    }

    pub(crate) fn scalar_names_for(parameters: &[Atom]) -> Vec<String> {
        parameters
            .iter()
            .filter_map(|param| match param.as_view() {
                AtomView::Var(var) => {
                    let symbol = var.get_symbol();
                    (symbol.get_namespace() == "gammalooprs")
                        .then(|| symbol.get_stripped_name().to_owned())
                }
                _ => None,
            })
            .collect()
    }

    pub(crate) fn local_scalar_names(&self) -> Vec<String> {
        Self::scalar_names_for(&self.parameters)
    }

    pub(crate) fn parse(value: GlobalData, model: &Model) -> Result<Self> {
        let (parameters, local_names) = Self::parse_parameters(&value, model)?;
        let local_scalars = local_names.iter().map(String::as_str).collect::<Vec<_>>();
        let mut parse_data = ParseData {
            name: value.name,
            parameters,
            ..Default::default()
        };

        if let Some(factor) = value.statements.get("overall_factor") {
            parse_data = parse_data.with_overall_factor(
                string_utils::parse_expression_in_scope(factor, model, &local_scalars)
                    .context("overall_factor")?,
            );
        }

        if let Some(polarizations) = value.statements.get("projector") {
            parse_data = parse_data.with_projectors(
                string_utils::parse_expression_in_scope(polarizations, model, &local_scalars)
                    .context("projector")?,
            );
        }

        if let Some(factor) = value.statements.get("num") {
            parse_data = parse_data.with_num(
                string_utils::parse_expression_in_scope(factor, model, &local_scalars)
                    .context("num")?,
            );
        }
        if let Some(interface) = value.statements.get("numerator_prefactor_interface") {
            parse_data.num_interface = Some(NumeratorInterface::parse_in_scope(
                interface,
                "gammalooprs",
                Some(model),
                &local_scalars,
            )?);
        }
        if let Some(interface) = value.statements.get("projector_interface") {
            parse_data.projector_interface = Some(NumeratorInterface::parse_in_scope(
                interface,
                "gammalooprs",
                Some(model),
                &local_scalars,
            )?);
        }

        if let Some(is_group_master) = value.statements.get("is_group_master") {
            parse_data.is_group_master = is_group_master
                .strip_parse()
                .context("is_group_master")
                .unwrap();
        }

        if let Some(group_id) = value.statements.get("group_id") {
            parse_data.group_id =
                Some(GroupId(group_id.strip_parse().context("group_id").unwrap()));
        }

        if let Some(threshold_counterterms) = value.statements.get("threshold_counterterms") {
            // Linnet decodes the quoted-string layer. Unknown Graphviz escapes remain
            // literal, preserving meaningful TOML backslashes for its own parser.
            parse_data.threshold_counterterms = Some(
                ThresholdCountertermSpec::parse_toml(threshold_counterterms)
                    .context("threshold_counterterms graph attribute")?,
            );
        }

        Ok(parse_data)
    }
}

impl Graph {
    pub(crate) fn global_data(&self, include_autogenerated_fields: bool) -> GlobalData {
        let mut g = GlobalData::from(());

        // println!("Name: {}", self.name);
        g.add_name(self.name.clone());
        g.statements
            .insert("gammaloop_runtime".to_owned(), "1".to_owned());

        let (num, num_interface) = NumeratorInterface::export(&self.global_prefactor.num);
        let (projector, projector_interface) =
            NumeratorInterface::export(&self.global_prefactor.projector);
        g.statements.insert("num".to_string(), num.to_quoted());
        if let Some(interface) = num_interface {
            g.statements.insert(
                "numerator_prefactor_interface".to_owned(),
                interface.to_json(),
            );
        }
        if let Some(interface) = projector_interface {
            g.statements
                .insert("projector_interface".to_owned(), interface.to_json());
        }

        g.statements
            .insert("projector".to_string(), projector.to_quoted());
        // g.statements.insert(
        //     "overall_factor".to_string(),
        //     self.global_prefactor.color.to_canonical_string(),
        // );
        g.statements.insert(
            "overall_factor".to_string(),
            self.overall_factor.to_quoted(),
        );

        g.statements.insert(
            "overall_factor_evaluated".to_string(),
            evaluate_overall_factor(self.overall_factor.as_view()).to_quoted(),
        );

        if !self.finalized_cuts.is_empty()
            || !self.finalized_topology_threshold_candidates.is_empty()
            || !self.finalized_spectator_cuts.is_empty()
        {
            // Runtime DOT intentionally does not serialize canonical physical
            // cuts or topology-threshold candidates. Cross-section artifacts
            // must round-trip through FeynmanDiagram DOT, which owns both
            // typed partition inventories.
            g.statements.insert(
                "canonical_cuts_required".to_owned(),
                "feynkit_diagram_dot".to_owned(),
            );
        }

        if !self.param_builder.pairs.additional_params.params.is_empty() {
            let params = self
                .param_builder
                .pairs
                .additional_params
                .params
                .iter()
                .map(ToQuoted::to_quoted)
                .collect::<Vec<_>>()
                .join(";");
            g.statements.insert("params".to_string(), params);
        }

        // Preserve native implicit defaults on group members; serializing them as explicit
        // master-topology directives would change their meaning on reimport.
        if !self.threshold_counterterms.autogenerated
            || (include_autogenerated_fields && (self.group_id.is_none() || self.is_group_master))
        {
            let threshold_counterterms = self
                .threshold_counterterms
                .to_toml()
                .expect("validated threshold_counterterms should serialize to TOML");
            g.statements.insert(
                "threshold_counterterms".to_string(),
                // Keep line breaks literal for readable embedded text; Linnet supplies
                // the outer quotes and escapes the semantic statement value.
                format!("\n{threshold_counterterms}"),
            );
        }

        g
    }
}

impl ParseGraph {
    pub(crate) fn global_data(&self) -> GlobalData {
        let mut g = GlobalData::from(());

        // println!("Name: {}", self.name);
        g.add_name(self.global_data.name.clone());

        g.statements
            .insert("num".to_string(), self.global_data.num.to_quoted());
        if let Some(interface) = &self.global_data.num_interface {
            g.statements.insert(
                "numerator_prefactor_interface".to_owned(),
                interface.to_json(),
            );
        }
        if let Some(interface) = &self.global_data.projector_interface {
            g.statements
                .insert("projector_interface".to_owned(), interface.to_json());
        }
        if let Some(proj) = &self.global_data.projectors {
            g.statements
                .insert("projector".to_string(), proj.to_quoted());
        }

        // g.statements.insert(
        //     "overall_factor".to_string(),
        //     self.global_prefactor.color.to_canonical_string(),
        // );
        g.statements.insert(
            "overall_factor".to_string(),
            self.global_data.overall_factor.to_quoted(),
        );

        if !self.global_data.parameters.is_empty() {
            let params = self
                .global_data
                .parameters
                .iter()
                .map(ToQuoted::to_quoted)
                .collect::<Vec<_>>()
                .join(";");
            g.statements.insert("params".to_string(), params);
        }

        if let Some(threshold_counterterms) = &self.global_data.threshold_counterterms {
            let threshold_counterterms = threshold_counterterms
                .to_toml()
                .expect("validated threshold_counterterms should serialize to TOML");
            g.statements.insert(
                "threshold_counterterms".to_string(),
                format!("\n{threshold_counterterms}"),
            );
        }

        g
    }
}

#[cfg(test)]
mod tests {
    use linnet::{
        half_edge::nodestore::NodeStorageVec,
        parser::{DotGraph, DotVertexData},
    };
    use symbolica::{atom::Atom, parser::ParseSettings};

    use super::evaluate_overall_factor;

    use crate::{
        finalized_runtime_dot, graph::Graph, initialisation::test_initialise,
        processes::DotExportSettings,
    };

    #[test]
    fn evaluates_canonical_feynkit_factor_namespace() {
        test_initialise().unwrap();
        let factor = Atom::parse(
            "InternalFermionLoopSign(-1)*CouplingsMultiplicity(2)/AutG(4)\
             +NumeratorDependentGrouping(7,2,3)",
            "feynkit_generator_factor",
            ParseSettings::default(),
        )
        .unwrap();
        assert_eq!(
            evaluate_overall_factor(factor.as_view()),
            Atom::parse("11/2", "factor_expected", ParseSettings::default()).unwrap()
        );
    }

    #[test]
    fn params_roundtrip_in_global_data() {
        test_initialise().unwrap();
        let graph: Graph = finalized_runtime_dot!(digraph params_roundtrip {
            graph [
                overall_factor = 1;
                multiplicity_factor = 1;
                params = "a;b;c";
                projector = 1;
            ]
            edge [pdg=1000 num=1]
            node [num=1]
            ext [style=invis]
            ext -> v4 [sink="{ufo_order:0}"]
            ext -> v5 [sink="{ufo_order:0}"]
            v6 -> ext [source="{ufo_order:0}"]
            v5 -> v4 [lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            v6 -> v5 [source="{ufo_order:1}" sink="{ufo_order:2}"];
            v4 -> v6 [source="{ufo_order:2}" sink="{ufo_order:2}"];
        },"scalars")
        .unwrap();
        let serialized = graph.dot_serialize(&DotExportSettings::default());
        let parsed: DotGraph<NodeStorageVec<DotVertexData>> =
            DotGraph::from_string(serialized).unwrap();
        assert_eq!(
            parsed.global_data.statements["params"],
            "gammalooprs::a;gammalooprs::b;gammalooprs::c"
        );
    }
}
