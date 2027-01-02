use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use clap::Args;
use gammalooprs::graph::{FeynmanGraph, Graph};
use gammalooprs::processes::{AmplitudeGraph, AnalyticalEvaluationConfig};
use gammalooprs::uv::UltravioletGraph;

use gammalooprs::processes::{Amplitude, ProcessCollection};

use gammalooprs::utils::vakint;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use color_eyre::Result;
use colored::Colorize;
use gammalooprs::settings::RuntimeSettings;
use gammalooprs::utils::GS;
use idenso::dirac::GammaSimplifySettings;
use idenso::tensor::{AlgebraSettings, SymbolicTensor};
use idenso::{CookMode, CookSettings};
use linnet::half_edge::subgraph::SubSetLike;
use spenso::structure::abstract_index::AIND_SYMBOLS;
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use spenso::structure::IndexedStructure;
use symbolica::atom::{Atom, AtomCore, Symbol};
use tracing::{info, warn};

use crate::completion::CompletionArgExt;
use crate::state::{ProcessRef, State};
use crate::CLISettings;

#[cfg_attr(
    feature = "python",
    pyo3::pyclass(from_py_object, unsendable, name = "EvaluationSettings")
)]
#[derive(Debug, Args, Serialize, Deserialize, Clone, JsonSchema, PartialEq)]
pub struct Evaluate {
    /// Process reference: `#<id>`, `name:<name>`, or `<id>/<name>`
    #[arg(
        short = 'p',
        long = "process",
        value_name = "PROCESS",
        completion_process_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub process: Option<ProcessRef>,

    /// The integrand name to evaluate
    #[arg(
        short = 'i',
        long = "integrand-name",
        value_name = "NAME",
        completion_integrand_selector(crate::completion::SelectorKind::Amplitude)
    )]
    pub graphs_group_name: Option<String>,

    /// Write the canonical symbolic evaluation result to this TOML file
    #[arg(short = 'o', long, value_hint = clap::ValueHint::FilePath)]
    pub result_path: Option<PathBuf>,

    /// Whether to evaluate numerically or not the resulting analytical expression
    #[arg(short = 'm', long = "numerical")]
    pub numerical: bool,

    /// The number of terms in the epsilon expansion to compute
    /// Defaults is automatically inferred from input graph to get to the order O(epsilon^0)
    #[arg(short = 'e', long = "n-epsilon-terms")]
    pub number_of_terms_in_epsilon_expansion: Option<usize>,
}

impl Evaluate {
    pub fn run(
        &self,
        state: &mut State,
        global_cli_settings: &CLISettings,
        default_runtime_settings: &RuntimeSettings,
    ) -> Result<Atom> {
        if let Some(path) = &self.result_path {
            global_cli_settings
                .ensure_write_target_outside_active_state(path, "write evaluation result")?;
        }

        let (process_id, integrand_name) =
            state.find_integrand_ref(self.process.as_ref(), self.graphs_group_name.as_ref())?;

        let amplitude: &Amplitude = match &state.process_list.processes[process_id].collection {
            ProcessCollection::Amplitudes(amplitudes) => amplitudes.get(&integrand_name).unwrap(),
            ProcessCollection::CrossSections(_) => {
                return Err(color_eyre::eyre::eyre!(
                    "Evaluate command does not support cross-section graphs"
                ));
            }
        };
        // Always resolve the model through the targeted integrand. `state.model` only carries the
        // shared structural/default model and would ignore any per-integrand parameter overlay.
        let model = state.resolve_model_for_integrand(process_id, &integrand_name)?;

        let mut true_settings = global_cli_settings
            .global
            .generation
            .uv
            .vakint
            .true_settings();
        let vakint = vakint()?;

        if let Some(n_terms) = self.number_of_terms_in_epsilon_expansion {
            true_settings.number_of_terms_in_epsilon_expansion = n_terms as i64;
        }

        let mut full_evaluation: Option<SymbolicTensor<IndexedStructure>> = None;

        for source in amplitude.graphs.iter() {
            refuse_fixed_slots(&source.graph)?;
            // The projector and the overall factor are integrated with the rest of the numerator. Only if
            // their product is a scalar without any momentum of a line or a loop, it is simplified in its
            // own dimensions first.
            let mut graph_term = source.clone();
            let num = &source.graph.global_prefactor.num;
            graph_term.graph.global_prefactor.num = SymbolicTensor::infer_indexed(Atom::one())?;
            let mut factors = graph_term.graph.global_numerator()?;
            let momenta = [GS.emr_mom, GS.emr_vec, GS.loop_mom];
            let depends = |&head: &Symbol| factors.expression().contains_symbol(head);
            if factors.is_scalar() && !momenta.iter().any(depends) {
                factors = factors.simplify_algebra(&AlgebraSettings {
                    gamma: Some(GammaSimplifySettings::default()),
                    epsilon: true,
                    ..Default::default()
                })?;
            }
            graph_term.graph.global_prefactor.num = num.try_mul(&factors)?;
            let g = &graph_term.graph;
            // A dummy line carries no momentum: it is no propagator and connects nothing.
            let lines = g.no_dummy();
            if self.number_of_terms_in_epsilon_expansion.is_none() {
                true_settings.number_of_terms_in_epsilon_expansion = g.n_loops(&lines) as i64 + 1;
            }
            let mut complete_evaluation_for_this_graph =
                SymbolicTensor::infer_indexed(Atom::one())?;
            if !g.internal_crown(&lines).is_empty() {
                return Err(color_eyre::eyre::eyre!(
                    "Graph named: {} has external legs. Analytical evaluation in gammaloop only supports vacuum graphs.",
                    graph_term.graph.name
                ));
            }
            let connected_components = g.connected_components(&lines);
            if connected_components.is_empty() {
                return Err(color_eyre::eyre::eyre!(
                    "Graph named: {} has no line to integrate over.",
                    graph_term.graph.name
                ));
            }
            if connected_components.len() > 1 && !num.expression().is_one() {
                warn!(
                    "Graph named: {} has more than one ({}) connected components and its expression contains a global numerator ({}), which will only be applied to the first connected component. Make sure this is intended.",
                    graph_term.graph.name,
                    connected_components.len(),
                    feynkit_graph::NumeratorInterface::export(num).0
                );
            }
            for (i_gc, gc) in connected_components.iter().enumerate() {
                info!(
                    "Evaluating connected component #{} of graph named: {}",
                    i_gc + 1,
                    graph_term.graph.name.blue()
                );
                let component = graph_term.analytical_evaluation(
                    gc,
                    AnalyticalEvaluationConfig {
                        model: &model,
                        evaluate_numerically: self.numerical,
                        vakint,
                        true_settings: &true_settings,
                        settings: &global_cli_settings.global.generation.uv.vakint,
                        run_time_settings: default_runtime_settings,
                        // Only include the overall global numerator on the first connected component.
                        include_global_numerator: i_gc == 0,
                    },
                )?;
                complete_evaluation_for_this_graph =
                    complete_evaluation_for_this_graph.try_mul(&component)?;
            }
            full_evaluation = Some(match full_evaluation {
                Some(sum) => sum.try_add(&complete_evaluation_for_this_graph)?,
                None => complete_evaluation_for_this_graph,
            });
        }

        // The command returns and optionally writes a source expression. Tensor
        // interfaces remain attached until this explicit presentation boundary.
        let full_evaluation = full_evaluation
            .map(|tensor| feynkit_graph::NumeratorInterface::export(&tensor).0)
            .unwrap_or(Atom::Zero);

        if let Some(p) = self.result_path.clone() {
            info!(
                "Saving evaluation result for process {} to path: {}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                p.display()
            );
            fs::write(
                p,
                toml::to_string_pretty(&BTreeMap::from([(
                    "expression",
                    full_evaluation.to_canonical_string(),
                )]))?,
            )?;
        } else if self.numerical {
            let numerical_evaluation_result =
                AmplitudeGraph::to_numerical(full_evaluation.as_view(), &true_settings)?;
            info!(
                "Numerical evaluation of the analytical result for process {}:\n{}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                numerical_evaluation_result
            );
        } else {
            info!(
                "Analytical result for process {}:\n{}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                full_evaluation
            );
        }

        Ok(full_evaluation)
    }
}

/// A product sums over a fixed slot such as `mink(4, cind(0))` as if it was an index. So this looks at
/// each numerator of `graph` by itself.
fn refuse_fixed_slots(graph: &Graph) -> Result<()> {
    let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    let mut slots = SlotMatcher::default();
    let heads = [AIND_SYMBOLS.cind, AIND_SYMBOLS.find];
    let global = &graph.global_prefactor;
    let (num, projector) = (global.num.expression(), global.projector.expression());
    let edges = (graph.iter_edges()).map(|(_, _, line)| line.data.num.expression());
    let vertices = (graph.iter_nodes()).map(|(_, _, vertex)| vertex.num.expression());
    let factors = [num, projector, &graph.overall_factor];
    for numerator in edges.chain(vertices).chain(factors) {
        let numerator = cooking.uncook(numerator.as_view());
        let mut fixed = false;
        numerator.visitor(&mut |part| {
            if let SlotMatch::Explicit(slot) = slots.classify(part) {
                fixed |= heads.iter().any(|&head| slot.index().contains_symbol(head));
            }
            !fixed
        });
        if fixed {
            return Err(color_eyre::eyre::eyre!(
                "Graph named: {}: the numerator {numerator} contains a fixed slot such as `mink(4, cind(0))`, which a product would sum over. A component is written as `Q(0, cind(0))`; one of a loop momentum is not supported in this form either.",
                graph.name
            ));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::Evaluate;
    use crate::commands::generate::Generate;
    use crate::commands::import::model::ImportModel;
    use crate::commands::import::Import;
    use crate::state::State;
    use crate::CLISettings;
    use gammalooprs::initialisation::test_initialise;
    use gammalooprs::settings::global::MediumMode;
    use gammalooprs::settings::RuntimeSettings;
    use gammalooprs::utils::GS;
    use std::path::PathBuf;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::{parse, symbol};

    #[test]
    fn evaluate_vacuum_tensor_restores_numeric_ports_before_global_projection(
    ) -> color_eyre::Result<()> {
        use feynkit_graph::NumeratorInterface;
        use gammalooprs::processes::{AnalyticalEvaluationConfig, ProcessCollection};
        use gammalooprs::utils::vakint;
        use idenso::tensor::ContractSettings;
        use spenso::structure::representation::{Minkowski, RepName};
        use spenso::structure::slot::IsAbstractSlot;

        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        cli_settings.state.folder = temp.path().join("state");
        ImportModel {
            path: "scalars-default.json".into(),
            simplify_model: true,
        }
        .run(&mut state)?;
        // Both sources have the same scalar vacuum integral. The first keeps
        // its two explicit numeric D-dimensional ports until its projector.
        for (name, numerator, projector) in [
            (
                "tensor",
                "spenso::g(spenso::mink(gammalooprs::dim,0),spenso::mink(gammalooprs::dim,1))",
                "spenso::g(spenso::mink(gammalooprs::dim,0),spenso::mink(gammalooprs::dim,1))/gammalooprs::dim",
            ),
            ("scalar", "1", "1"),
        ] {
            Import::Graphs {
                source: None,
                inline_dot: Some(format!(
                    r#"digraph {name} {{
                        num="{numerator}"; projector="{projector}";
                        overall_factor=1; overall_factor_evaluated=1;
                        node [num=1];
                        a:0 -> a:1 [particle="scalar_1" num=1 id=0 lmb_id=0,
                            lmb_rep="K(0,a___)"];
                    }}"#
                )),
                process_spec: None,
                process: Some(crate::state::ProcessRef::Name("vacuum_tensor".into())),
                integrand_name: Some(name.into()),
                overwrite: false,
                append: false,
            }
            .run(&mut state, &cli_settings)?;
        }
        let runtime = RuntimeSettings::default();
        let model = state.resolve_model_for_integrand(0, "tensor")?;
        let ProcessCollection::Amplitudes(amplitudes) = &state.process_list.processes[0].collection
        else {
            unreachable!("vacuum fixtures are amplitudes")
        };
        let graph = &amplitudes["tensor"].graphs[0];
        let settings = &cli_settings.global.generation.uv.vakint;
        let true_settings = settings.true_settings();
        let evaluate = |graph: &gammalooprs::processes::AmplitudeGraph| {
            graph.analytical_evaluation(
                &graph.graph.full_filter(),
                AnalyticalEvaluationConfig {
                    model: &model,
                    evaluate_numerically: false,
                    vakint: vakint()?,
                    true_settings: &true_settings,
                    settings,
                    run_time_settings: &runtime,
                    include_global_numerator: true,
                },
            )
        };
        let component = evaluate(graph)?;
        let source = &graph.graph.global_prefactor.num;
        assert_eq!(component.rank(), 2);
        assert_eq!(
            component.structure().logical_slots(),
            source.structure().logical_slots()
        );
        for slot in component.structure().logical_slots() {
            assert_eq!(slot.rep(), Minkowski {}.new_rep(GS.dim).to_lib());
        }
        assert!(!component.is_zero());
        let closed = component.try_mul(&graph.graph.global_prefactor.scoped_projector()?)?;
        assert!(
            closed.is_scalar(),
            "the declared projector must close both ports"
        );
        let mut zero_graph = graph.clone();
        zero_graph.graph.global_prefactor.num = source.with_checked_expression(Atom::Zero)?;
        let zero = evaluate(&zero_graph)?;
        assert!(zero.is_zero());
        assert_eq!(
            zero.structure().logical_slots(),
            source.structure().logical_slots()
        );

        let mut results = Vec::new();
        for name in ["tensor", "scalar"] {
            let output = Evaluate {
                process: Some(crate::state::ProcessRef::Id(0)),
                graphs_group_name: Some(name.into()),
                result_path: Some(temp.path().join(format!("{name}.toml"))),
                numerical: false,
                number_of_terms_in_epsilon_expansion: Some(2),
            }
            .run(&mut state, &cli_settings, &runtime)?;
            let saved: std::collections::BTreeMap<String, String> = toml::from_str(
                &std::fs::read_to_string(temp.path().join(format!("{name}.toml")))?,
            )?;
            assert_eq!(
                saved,
                std::collections::BTreeMap::from([(
                    "expression".to_owned(),
                    output.to_canonical_string(),
                )]),
            );
            let output =
                NumeratorInterface::admit(output, None)?.contract(ContractSettings::default())?;
            assert!(output.is_scalar());
            results.push(output.into_expression());
        }
        assert!(!results[1].is_zero());
        assert!((&results[0] - &results[1]).together().is_zero());
        // Exact contraction happens in D, with no physical-dimension shortcut.
        let source_metric = NumeratorInterface::admit(
            parse!("spenso::g(spenso::mink(gammalooprs::dim,0),spenso::mink(gammalooprs::dim,1))"),
            None,
        )?;
        assert_eq!(
            source_metric
                .try_mul(&source_metric)?
                .contract(ContractSettings::default())?
                .expression(),
            &Atom::var(GS.dim)
        );
        Ok(())
    }

    /// The symbolic value of one vacuum graph of `scalar_1` with unit line and vertex factors where none
    /// are given, at the masses 1 and 2 of `scalar_1` and `scalar_2` and mu_r^2 = 1/2.
    fn vacuum_value(body: &str) -> color_eyre::Result<Atom> {
        vacuum_result(body, false)
    }

    /// The same, as a number if `numerical` is set.
    fn vacuum_result(body: &str, numerical: bool) -> color_eyre::Result<Atom> {
        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        cli_settings.state.folder = temp.path().join("state");
        ImportModel {
            path: "scalars-default.json".into(),
            simplify_model: true,
        }
        .run(&mut state)?;
        Import::Graphs {
            source: None,
            inline_dot: Some(format!(
                "digraph vacuum {{ projector=1; overall_factor=1; \
                 node [num=1]; edge [particle=scalar_1 num=1]; {body} }}"
            )),
            process_spec: None,
            process: None,
            integrand_name: Some("vacuum".to_string()),
            overwrite: false,
            append: false,
        }
        .run(&mut state, &cli_settings)?;
        let value = Evaluate {
            process: None,
            graphs_group_name: None,
            result_path: None,
            numerical,
            number_of_terms_in_epsilon_expansion: None,
        }
        .run(&mut state, &cli_settings, &RuntimeSettings::default())?;
        Ok(value
            .replace(symbol!("UFO::mass_scalar_1"))
            .with(Atom::one())
            .replace(symbol!("UFO::mass_scalar_2"))
            .with(Atom::num(2))
            .replace(GS.mu_r_sq)
            .with(Atom::num((1, 2))))
    }

    /// The square of the momentum `head(n, ...)`.
    fn squared_momentum(head: &str, n: usize) -> String {
        format!(
            "spenso::g(spenso::mink(4,11),spenso::mink(4,12))\
             *{head}({n},spenso::mink(4,11))*{head}({n},spenso::mink(4,12))"
        )
    }

    /// `expression` with `eps` for the dimensional regulator.
    fn series(expression: &str) -> Atom {
        parse!(expression)
            .replace(parse!("eps"))
            .with(GS.dim_epsilon)
    }

    /// `K(k, ...)` is the momentum of the line with `lmb_id=k`. With the logarithm l of m^2/mu_r^2 and
    /// F = exp(eps gamma) Gamma(eps) exp(-eps l), the integral of 1/(q^2-m^2) is i m^2 F/(16 pi^2 (1-eps)),
    /// and that of 1/(q^2-m^2)^2 is i F/(16 pi^2). A factor q^2 is m^2 plus an inverse propagator.
    #[test]
    fn evaluate_takes_the_loop_momentum_from_lmb_id() -> color_eyre::Result<()> {
        // A loop of two lines and one of a single line at the same vertex.
        let two_loops = |ring: usize, tadpole: usize, k: usize| {
            format!(
                "a -> b [id=0 lmb_id={ring} num=\"{}\"]; b -> a [id=1]; a -> a [id=2 lmb_id={tadpole}];",
                squared_momentum("K", k)
            )
        };
        let f = "(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12))";
        let on_ring = series(&format!("-1/(16*pi^2)^2*{f}^2*(2-eps)*(1+2*eps+3*eps^2)"));
        let on_tadpole = series(&format!("-1/(16*pi^2)^2*{f}^2*(1+eps+eps^2)"));
        for (ring, tadpole, k, expected) in [
            (0, 1, 0, &on_ring),
            (0, 1, 1, &on_tadpole),
            (1, 0, 0, &on_tadpole),
            (1, 0, 1, &on_ring),
        ] {
            let found = vacuum_value(&two_loops(ring, tadpole, k))?;
            // The terms 1/eps^2 to eps^0.
            let mut difference = ((found - expected) * Atom::var(GS.dim_epsilon).pow(2)).expand();
            for _ in 0..3 {
                assert!(
                    (difference.replace(GS.dim_epsilon).with(Atom::Zero))
                        .expand()
                        .is_zero(),
                    "lmb_id {ring} and {tadpole}, K({k}): {difference}"
                );
                difference = difference.derivative(GS.dim_epsilon);
            }
        }

        let error = vacuum_value(&format!(
            "a -> b [id=0 lmb_id=0 num=\"{}\"]; b -> a [id=1];",
            squared_momentum("K", 1)
        ))
        .unwrap_err();
        assert!(
            error.to_string().contains("a loop momentum `K` other than"),
            "{error:#}"
        );
        Ok(())
    }

    const RING: &str = "a -> b [id=0 lmb_id=0]; b -> a [id=1];";
    const RINGS: &str =
        "a -> b [id=0 lmb_id=0]; b -> a [id=1]; c -> d [id=2 lmb_id=1]; d -> c [id=3];";

    /// `RINGS` with `num` on the line 0 or 2.
    fn rings_with(num: &str, line: usize) -> String {
        RINGS.replacen(
            &format!("[id={line} "),
            &format!("[id={line} num=\"{num}\" "),
            1,
        )
    }

    #[test]
    fn evaluate_does_not_integrate_over_dummy_lines() -> color_eyre::Result<()> {
        // One line twice around a loop gives, in MSbar and with the logarithm l of m^2/mu_r^2,
        // i/(16 pi^2) exp(eps gamma) Gamma(eps) exp(-eps l), here to the order that the number of
        // loops asks for. The momentum squared of the line in the numerator adds the factor
        // m^2 (2-eps)/(1-eps), by integration by parts.
        let one = series("1i/(16*pi^2)*(1/eps-log(2))");
        let ring = "1i/(16*pi^2)*(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12))";
        let two = series(&format!("({ring})^2"));
        let squared = series("1i/(16*pi^2)*(2/eps-2*log(2)+1)");
        let two_squared = series(&format!(
            "{ring}*1i/(16*pi^2)*(2/eps-2*log(2)+1+eps*(log(2)^2-log(2)+1+pi^2/6))"
        ));
        // The same with the mass 2 in the ring c-d, whose momentum is squared.
        let two_masses = series(&format!(
            "{ring}*4i/(16*pi^2)*(2/eps-2*log(8)+1+eps*(log(8)^2-log(8)+1+pi^2/6))"
        ));

        let q = |line| squared_momentum("Q", line);
        let on_line = |line: usize, momentum: usize| {
            RING.replacen(
                &format!("[id={line}"),
                &format!("[id={line} num=\"{}\"", q(momentum)),
                1,
            )
        };
        let masses = |head| {
            rings_with(&squared_momentum(head, if head == "K" { 1 } else { 2 }), 2)
                .replace("[id=2 ", "[id=2 particle=scalar_2 ")
                .replace("[id=3]", "[id=3 particle=scalar_2]")
        };
        for (graph, factor, value) in [
            (RING.to_owned(), 1, &one),
            (RINGS.to_owned(), 1, &two),
            // A line between two vertices of the loop, one that begins and ends at the same vertex,
            // and one with a numerator of its own, which counts.
            (format!("{RING} a -> b [id=2 is_dummy=true];"), 1, &one),
            (format!("{RING} a -> a [id=2 is_dummy=true];"), 1, &one),
            (format!("{RING} a -> b [id=2 is_dummy=true num=3];"), 3, &one),
            (
                format!("{RING} c [num=5]; a -> c [id=2 is_dummy=true num=3];"),
                15,
                &one,
            ),
            // Several that close cycles among themselves.
            (
                format!("{RING} a -> a [id=2 is_dummy=true]; a -> a [id=3 is_dummy=true]; a -> b [id=4 is_dummy=true]; b -> a [id=5 is_dummy=true];"),
                1,
                &one,
            ),
            // One without a second vertex, which is no external leg.
            (
                format!("{RING} ext [style=invis]; ext -> a [id=2 is_dummy=true];"),
                1,
                &one,
            ),
            (
                format!("{RINGS} e [num=5]; ext [style=invis]; ext -> e [id=4 is_dummy=true];"),
                5,
                &two,
            ),
            // Its momentum is zero too.
            (
                format!("{RING} a [num=\"{}\"]; ext [style=invis]; ext -> a [id=2 is_dummy=true];", q(2)),
                0,
                &one,
            ),
            (
                format!("{RING} a [num=\"1+{}\"]; ext [style=invis]; ext -> a [id=2 is_dummy=true];", q(2)),
                1,
                &one,
            ),
            (
                "a -> b [id=0 lmb_id=0]; b -> a [id=1 num=\"Q(1,spenso::mink(4,11))\"]; a -> b [id=2 is_dummy=true num=\"Q(0,spenso::mink(4,11))\"];".to_owned(),
                1,
                &squared,
            ),
            // The momentum of each line is the loop momentum alone, without one of the dummy line,
            // whose own momentum is zero.
            (
                format!("{} a -> b [id=2 is_dummy=true];", on_line(0, 0)),
                1,
                &squared,
            ),
            (
                format!("{} a -> b [id=2 is_dummy=true];", on_line(1, 1)),
                1,
                &squared,
            ),
            (
                format!("{RING} a -> b [id=2 is_dummy=true num=\"{}\"];", q(2)),
                0,
                &one,
            ),
            (
                format!("{RINGS} a -> c [id=4 is_dummy=true num=\"{}\"];", q(4)),
                0,
                &two,
            ),
            // Two loops joined by a dummy line only are two components. Each factor counts once, also
            // that of a vertex which only the dummy line joins to another component, or to none.
            (format!("{RINGS} a -> c [id=4 is_dummy=true];"), 1, &two),
            (
                format!("{RINGS} c [num=5]; a -> c [id=4 is_dummy=true num=3];"),
                15,
                &two,
            ),
            (format!("{RINGS} c -> d [id=4 is_dummy=true num=3];"), 3, &two),
            (
                format!("{RINGS} e [num=5]; e -> e [id=4 is_dummy=true num=3];"),
                15,
                &two,
            ),
            (
                format!("{RINGS} num=7; c -> d [id=4 is_dummy=true num=3];"),
                21,
                &two,
            ),
            // A momentum in a numerator of its own component. The graph and its dummy lines are
            // evaluated with the first one.
            (rings_with(&q(2), 2), 1, &two_squared),
            (
                format!("{} a -> c [id=4 is_dummy=true];", rings_with(&q(2), 2)),
                1,
                &two_squared,
            ),
            (masses("Q"), 1, &two_masses),
            (masses("K"), 1, &two_masses),
            (
                format!("{RINGS} c -> d [id=4 is_dummy=true num=\"{}\"];", q(0)),
                1,
                &two_squared,
            ),
            (format!("{RINGS} num=\"{}\";", q(0)), 1, &two_squared),
            // A vertex without any line, whose factor belongs to the graph.
            (format!("{RING} e [num=5];"), 5, &one),
            (format!("{RINGS} e;"), 1, &two),
            (format!("{RINGS} num=5; e;"), 5, &two),
        ] {
            let found = vacuum_value(&graph)?;
            assert!(
                (&found - value * Atom::num(factor)).expand().is_zero(),
                "{graph}: {found}, not {factor} times {value}"
            );
        }
        Ok(())
    }

    #[test]
    fn evaluate_refuses_factors_without_a_component() {
        let q = |line| squared_momentum("Q", line);
        let spatial = |line, other| {
            format!("spenso::dot(Q3({line},spenso::mink(4)),Q({other},spenso::mink(4)))")
        };
        let line_2 = "contains the momentum of line 2, which belongs to another one";
        for (graph, message) in [
            (
                "a -> b [id=0 is_dummy=true]; b -> a [id=1 is_dummy=true];".to_owned(),
                "has no line to integrate over",
            ),
            (
                format!("{RING} ext [style=invis]; ext -> a [id=2];"),
                "has external legs",
            ),
            // The momentum of the second loop in a factor that is evaluated with the first one.
            (rings_with(&q(2), 0), line_2),
            (
                format!("{} a -> c [id=4 is_dummy=true];", rings_with(&q(2), 0)),
                line_2,
            ),
            (rings_with(&squared_momentum("K", 1), 0), line_2),
            (
                rings_with(&spatial(2, 0), 0).replace("[id=2 ", &format!("[id=2 num=\"{}\" ", spatial(0, 2))),
                line_2,
            ),
            (format!("{RINGS} a [num=\"{}\"];", q(2)), line_2),
            (format!("{RINGS} num=\"{}\";", q(2)), line_2),
            (
                format!("{RINGS} num=\"{}+{}\";", q(0), q(2)),
                line_2,
            ),
            (
                format!("{RINGS} c -> d [id=4 is_dummy=true num=\"Q(2,spenso::mink(4,1))*Q(3,spenso::mink(4,1))\"];"),
                line_2,
            ),
            (
                rings_with(&squared_momentum("K", 0), 2),
                "contains the momentum of line 0, which belongs to another one",
            ),
            (
                format!("{RINGS} e [num=5];"),
                "a vertex without any line has a numerator",
            ),
            (
                format!("{RINGS} e [num=5]; a -> c [id=4 is_dummy=true];"),
                "a vertex without any line has a numerator",
            ),
        ] {
            let error = match vacuum_value(&graph) {
                Ok(value) => panic!("{graph}: {value} instead of a refusal"),
                Err(error) => format!("{error:#}"),
            };
            assert!(error.contains(message), "{graph}: {error}");
        }
    }

    /// `projector` and `overall_factor` are integrated with the `num` of the graph.
    #[test]
    fn evaluate_integrates_the_momenta_of_the_projector_and_the_overall_factor(
    ) -> color_eyre::Result<()> {
        // With m = 1 and x = q^2-1, (q^2)^n/x^2 = 1/x^2 + n/x + ..., and the integral of 1/x is that of
        // 1/x^2 divided by 1-eps: the factor q^2 to the power n multiplies the ring by 1 + n/(1-eps).
        let ring = |n: usize| series(&format!("1i/(16*pi^2)*(({n}+1)*(1/eps-log(2))+{n})"));
        let two_squared = series(
            "1i/(16*pi^2)*(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12))\
             *1i/(16*pi^2)*(2/eps-2*log(2)+1+eps*(log(2)^2-log(2)+1+pi^2/6))",
        );
        let one_squared = series("(1i/(16*pi^2)*(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12)))^2");
        let pole = series("1i/(16*pi^2)*(1/eps^2-log(2)/eps+log(2)^2/2+pi^2/12)");
        let (q, k) = (squared_momentum("Q", 0), squared_momentum("K", 0));
        let vector = "Q(0,spenso::mink(4,11))";
        let vectors = format!("{vector}*Q(0,spenso::mink(4,12))");
        let metric = "spenso::g(spenso::mink(4,11),spenso::mink(4,12))";
        let gamma = |a, b, index| {
            format!("spenso::gamma(spenso::bis(4,{a}),spenso::bis(4,{b}),spenso::mink(4,{index}))")
        };
        let trace = |index| format!("{}*{}", gamma(1, 2, 11), gamma(2, 1, index));
        let wrap = format!(
            "{}*{}*{}",
            gamma(1, 2, 13),
            gamma(2, 3, 11),
            gamma(3, 4, 13)
        );
        let close = format!("{}*{vectors}", gamma(4, 1, 12));
        let wrapped = ring(1) * (Atom::num(2) - Atom::var(GS.dim));
        let gamma0 = |a, b| format!("spenso::gamma0(spenso::bis(4,{a}),spenso::bis(4,{b}))");
        for (graph, factor, value) in [
            (
                format!("{RING} projector=3; overall_factor=5;"),
                15,
                &ring(0),
            ),
            (format!("{RING} num=\"{q}\";"), 1, &ring(1)),
            (
                format!("{RING} projector=\"{q}\"; overall_factor=5;"),
                5,
                &ring(1),
            ),
            (format!("{RING} projector=\"{k}\";"), 1, &ring(1)),
            (
                format!("{RING} projector=3; overall_factor=\"{q}\";"),
                3,
                &ring(1),
            ),
            (format!("{RING} overall_factor=\"{k}\";"), 1, &ring(1)),
            (
                format!("{RING} num=\"{vector}\"; projector=\"{vector}\";"),
                1,
                &ring(1),
            ),
            // The summed indices of each factor are its own.
            (
                format!("{RING} num=\"{q}\"; projector=\"{q}\"; overall_factor=\"{q}\";"),
                1,
                &ring(3),
            ),
            // An index shared with the `num` is in d dimensions, one summed inside a constant factor in
            // four.
            (
                format!("{RING} num=\"{vectors}\"; projector=\"{metric}\";"),
                1,
                &ring(1),
            ),
            (
                format!("{RING} num=\"{vectors}\"; projector=\"{}\";", trace(12)),
                4,
                &ring(1),
            ),
            (
                format!("{RING} projector=\"{metric}*{metric}\";"),
                4,
                &ring(0),
            ),
            (format!("{RING} projector=\"{}\";", trace(11)), 16, &ring(0)),
            (
                format!("{RING} overall_factor=\"{}\";", trace(11)),
                16,
                &ring(0),
            ),
            // A sum around a loop momentum is in d dimensions in each of the factors.
            (format!("{RING} num=\"{wrap}*{close}\";"), 4, &wrapped),
            (format!("{RING} projector=\"{wrap}*{close}\";"), 4, &wrapped),
            (
                format!("{RING} overall_factor=\"{wrap}*{close}\";"),
                4,
                &wrapped,
            ),
            (
                format!("{RING} num=\"{close}\"; projector=\"{wrap}\";"),
                4,
                &wrapped,
            ),
            // The factors of a generation.
            (
                format!("{RING} overall_factor=\"gammalooprs::AutG(2)\";"),
                2,
                &ring(0),
            ),
            (
                format!(
                    "{RING} overall_factor=\"gammalooprs::NumeratorDependentGrouping(1,{q},2)\";"
                ),
                2,
                &ring(1),
            ),
            // The order that a pole takes away is computed too.
            (format!("{RING} projector=\"1/gammalooprs::ε\";"), 1, &pole),
            (
                format!("{RING} overall_factor=\"1/gammalooprs::ε\";"),
                1,
                &pole,
            ),
            // They are evaluated with the first component, as the `num` of the graph.
            (format!("{RINGS} projector=\"{q}\";"), 1, &two_squared),
            (
                format!("{RINGS} projector=3; overall_factor=5;"),
                15,
                &one_squared,
            ),
            // Two `gamma0` are one.
            (
                format!("{RING} num=\"{q}*{}*{}\";", gamma0(1, 2), gamma0(2, 1)),
                4,
                &ring(1),
            ),
            // A component of a momentum that is zero, or that cancels.
            (
                format!("{RING} a -> b [id=2 is_dummy=true num=\"1+Q(2,spenso::cind(0))^2\"];"),
                1,
                &ring(0),
            ),
            (
                format!("{RING} num=\"1+Q(0,spenso::cind(0))-Q(1,spenso::cind(0))\";"),
                1,
                &ring(0),
            ),
        ] {
            let found = vacuum_value(&graph)?;
            assert!(
                (&found - value * Atom::num(factor)).expand().is_zero(),
                "{graph}: {found}, not {factor} times {value}"
            );
        }
        Ok(())
    }

    /// These are not integrated. Before, the result was zero or kept a part of the numerator, or the
    /// reduction failed.
    #[test]
    fn evaluate_refuses_spatial_momenta_and_single_components() {
        let dot = |a: &str, b: &str| {
            format!("spenso::dot({a}(0,spenso::mink(4)),{b}(0,spenso::mink(4)))")
        };
        let on_line = |num: &str| RING.replacen("[id=0 ", &format!("[id=0 num=\"{num}\" "), 1);
        let spatial = "a spatial momentum `Q3` or a fixed component of a loop momentum";
        let time = |index| format!("spenso::δ(spenso::cind(0),spenso::mink(4{index}))");
        // The square of the trace of `matrix` and a loop momentum.
        let traces = |matrix: &str| {
            let trace = |[a, b, mu, nu]: [usize; 4]| {
                let (a, b) = (format!("spenso::bis(4,{a})"), format!("spenso::bis(4,{b})"));
                let (mu, nu) = (
                    format!("spenso::mink(4,{mu})"),
                    format!("spenso::mink(4,{nu})"),
                );
                let matrix = matrix.replace("bb", &format!("{b},{a}")).replace("nu", &nu);
                format!("spenso::gamma({a},{b},{mu})*Q(0,{mu})*{matrix}")
            };
            format!("{}*{}", trace([1, 2, 11, 12]), trace([3, 4, 13, 14]))
        };
        let space = "spenso::gamma(bb,nu)*spenso::δ(spenso::cind(1),nu)";
        for (graph, message) in [
            (on_line(&dot("Q3", "Q3")), spatial),
            (on_line(&dot("Q3", "Q")), spatial),
            (on_line("Q(0,spenso::cind(0))^2"), spatial),
            (on_line("K(0,spenso::cind(3))^2"), spatial),
            (on_line("Q3(0,spenso::cind(1))^2"), spatial),
            (on_line("Q(0,spenso::find(0))^2"), spatial),
            (
                format!("{RING} projector=\"K(0,spenso::find(3))^2\";"),
                spatial,
            ),
            (
                on_line(&format!("spenso::dot({},Q(0,spenso::mink(4)))^2", time(""))),
                spatial,
            ),
            (
                on_line(&format!(
                    "{}*Q(0,spenso::mink(4,11))*{}*Q(0,spenso::mink(4,12))",
                    time(",11"),
                    time(",12")
                )),
                spatial,
            ),
            (on_line(&traces("spenso::gamma0(bb)")), spatial),
            (on_line(&traces(space)), spatial),
            (format!("{RING} num=\"{}\";", dot("Q3", "Q")), spatial),
            (
                format!("{RING} projector=\"{}\";", dot("Q3", "Q3")),
                spatial,
            ),
            (
                format!("{RING} overall_factor=\"{}\";", dot("Q3", "Q")),
                spatial,
            ),
            (
                format!("{RINGS} projector=\"{}\";", squared_momentum("Q", 2)),
                "contains the momentum of line 2, which belongs to another one",
            ),
        ] {
            let error = match vacuum_value(&graph) {
                Ok(value) => panic!("{graph}: {value} instead of a refusal"),
                Err(error) => format!("{error:#}"),
            };
            assert!(error.contains(message), "{graph}: {error}");
        }
    }

    /// A product sums over such a slot, and the value was that of the full scalar product.
    #[test]
    fn evaluate_refuses_fixed_slots_in_each_numerator() {
        let on_lines = |a: &str, b: &str| {
            RING.replacen("[id=0 ", &format!("[id=0 num=\"{a}\" "), 1)
                .replacen("[id=1]", &format!("[id=1 num=\"{b}\"]"), 1)
        };
        for slot in [
            "Q(0,spenso::mink(4,spenso::cind(0)))",
            "Q(0,spenso::mink(4,spenso::find(0)))",
            "K(0,spenso::mink(4,spenso::cind(3)))",
            "Q(0,spenso::mink(4,spenso::aind(spenso::cind(0))))",
            "Q(0,spenso::mink(4,spenso::dind(spenso::find(0))))",
        ] {
            let square = format!("{slot}^2");
            for graph in [
                on_lines(&square, "1"),
                on_lines(slot, slot),
                format!("{} a [num=\"{slot}\"];", on_lines("1", slot)),
                format!("{RING} a [num=\"{slot}\"]; b [num=\"{slot}\"];"),
                format!("{} projector=\"{slot}\";", on_lines(slot, "1")),
                format!("{RING} num=\"{slot}\"; projector=\"{slot}\";"),
                format!("{RING} num=\"{square}\";"),
                format!("{RING} projector=\"{square}\";"),
                format!("{RING} overall_factor=\"{square}\";"),
            ] {
                let error = match vacuum_value(&graph) {
                    Ok(value) => panic!("{graph}: {value} instead of a refusal"),
                    Err(error) => format!("{error:#}"),
                };
                assert!(error.contains("contains a fixed slot"), "{graph}: {error}");
            }
        }
    }

    /// The energy of a line depends on the spatial loop momentum, and stayed in the result.
    #[test]
    fn evaluate_refuses_the_energies_of_the_loop() -> color_eyre::Result<()> {
        for head in ["OSE(#)", "E(#)"] {
            let energy =
                |line: usize| format!("gammalooprs::{head}^2").replace('#', &line.to_string());
            for (graph, line) in [
                (
                    RING.replacen("[id=0 ", &format!("[id=0 num=\"{}\" ", energy(0)), 1),
                    0,
                ),
                (format!("{RING} num=\"{}\";", energy(1)), 1),
                (format!("{RING} projector=\"{}\";", energy(0)), 0),
                (format!("{RING} overall_factor=\"{}\";", energy(1)), 1),
                (rings_with(&energy(2), 2), 2),
                (format!("{RINGS} projector=\"{}\";", energy(3)), 3),
            ] {
                let error = match vacuum_value(&graph) {
                    Ok(value) => panic!("{graph}: {value} instead of a refusal"),
                    Err(error) => format!("{error:#}"),
                };
                let message = format!("contains the energy of line {line}");
                assert!(error.contains(&message), "{graph}: {error}");
            }
            // A dummy line has no loop momentum.
            let graph = format!("{RING} a -> b [id=2 is_dummy=true num=\"{}\"];", energy(2));
            let found = vacuum_value(&graph)?;
            let value = vacuum_value(RING)? * parse!(energy(2));
            assert!((&found - &value).expand().is_zero(), "{graph}: {found}");
        }
        Ok(())
    }

    /// `OnShellEnergy(owner, invariant)` is no energy of a line: its invariant decides.
    #[test]
    fn evaluate_keeps_an_on_shell_energy_only_if_its_invariant_is_constant(
    ) -> color_eyre::Result<()> {
        let ring = vacuum_value(RING)?;
        let spatial = "spenso::dot(Q3(0,spenso::mink(4)),Q3(0,spenso::mink(4)))";
        let momenta = [
            squared_momentum("Q", 0),
            squared_momentum("K", 0),
            spatial.to_owned(),
            "Q(0,spenso::cind(0))".to_owned(),
        ];
        for place in ["num", "projector", "overall_factor"] {
            for power in [1, 2] {
                let energy =
                    |invariant: &str| format!("gammalooprs::OnShellEnergy(0,{invariant})^{power}");
                let constant = energy("gammalooprs::x");
                let found = vacuum_value(&format!("{RING} {place}=\"{constant}\";"))?;
                let value = &ring * parse!(constant);
                assert!((&found - &value).expand().is_zero(), "{place}: {found}");
                for momentum in &momenta {
                    let graph = format!("{RING} {place}=\"{}\";", energy(momentum));
                    if let Ok(value) = vacuum_value(&graph) {
                        panic!("{graph}: {value} instead of a refusal");
                    }
                }
            }
        }
        Ok(())
    }

    /// The dimension has no number: an error, and no panic.
    #[test]
    fn evaluate_gives_an_error_for_a_symbol_without_a_number() {
        for place in ["num", "projector", "overall_factor"] {
            let graph = format!("{RING} {place}=\"gammalooprs::dim\";");
            let error = format!("{:#}", vacuum_result(&graph, true).unwrap_err());
            assert!(error.contains("variable dim is not"), "{graph}: {error}");
        }
    }

    #[test]
    fn evaluate_rejects_generated_thermal_graphs_after_defaults_change() -> color_eyre::Result<()> {
        test_initialise()?;
        let temp = tempfile::tempdir()?;
        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            let mut state = State::new_test();
            let mut cli_settings = CLISettings::default();
            cli_settings.state.folder = temp.path().join("state");
            let generation = &mut cli_settings.global.generation;
            generation.medium.mode = mode;
            generation.evaluator.compile = false;
            generation.evaluator.summed = false;
            generation.evaluator.iterative_orientation_optimization = false;
            generation.uv.subtract_uv = false;
            generation.uv.generate_integrated = false;
            generation.threshold_subtraction.enable_thresholds = false;
            generation
                .tropical_subgraph_table
                .disable_tropical_generation = true;
            ImportModel {
                path: "scalars-default.json".into(),
                simplify_model: true,
            }
            .run(&mut state)?;
            Import::Graphs {
                source: None,
                inline_dot: Some(
                    r#"digraph thermal_tadpole {
                        num=1; overall_factor=1; overall_factor_evaluated=1; projector=1;
                        node [num=1];
                        a:0 -> a:1 [particle="scalar_1" num=1 id=0 lmb_id=0,
                            lmb_rep="K(0,a___)"];
                    }"#
                    .to_string(),
                ),
                process_spec: None,
                process: None,
                integrand_name: Some("tadpole".to_string()),
                overwrite: false,
                append: false,
            }
            .run(&mut state, &cli_settings)?;
            let runtime = RuntimeSettings::default();
            Generate {
                keep_sources: false,
                mode: None,
            }
            .run(
                &mut state,
                temp.path(),
                false,
                &cli_settings.global,
                &runtime,
            )?;

            // Evaluation must use the generated graph's mode, even if subsequent
            // commands select vacuum defaults for future generation.
            cli_settings.global.generation.medium.mode = MediumMode::Vacuum;
            let result_path = temp.path().join("result.toml");
            for numerical in [false, true] {
                let err = Evaluate {
                    process: None,
                    graphs_group_name: Some("tadpole".to_string()),
                    result_path: Some(result_path.clone()),
                    numerical,
                    number_of_terms_in_epsilon_expansion: None,
                }
                .run(&mut state, &cli_settings, &runtime)
                .unwrap_err();
                assert!(
                    err.to_string().contains("does not support thermal modes"),
                    "{mode:?}, numerical={numerical}: {err:?}"
                );
                assert!(!result_path.exists());
            }
        }
        Ok(())
    }

    #[test]
    fn evaluate_rejects_result_path_inside_read_only_state() {
        let mut cli_settings = CLISettings::default();
        cli_settings.state.folder = PathBuf::from("/tmp/read_only_state");
        cli_settings.session.read_only_state = true;

        let err = Evaluate {
            process: None,
            graphs_group_name: None,
            result_path: Some(PathBuf::from("/tmp/read_only_state/result.toml")),
            numerical: false,
            number_of_terms_in_epsilon_expansion: None,
        }
        .run(
            &mut State::new_test(),
            &cli_settings,
            &RuntimeSettings::default(),
        )
        .unwrap_err();

        assert!(format!("{err:?}").contains("--read-only-state"));
    }
}
