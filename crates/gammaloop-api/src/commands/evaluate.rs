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

        let vakint_settings = &global_cli_settings.global.generation.uv.vakint;
        // The symbol of a master integral hides its poles from the series below.
        for (method, expanded) in [
            ("matad", vakint_settings.matad.expand_masters),
            ("fmft", vakint_settings.fmft.expand_masters),
        ] {
            let methods = &vakint_settings.evaluation_methods;
            if !expanded && methods.iter().any(|used| used == method) {
                return Err(color_eyre::eyre::eyre!(
                    "The orders in epsilon of an unexpanded master integral are unknown: set `global.generation.uv.vakint.{method}.expand_masters` to true."
                ));
            }
        }
        let mut true_settings = vakint_settings.true_settings();
        let vakint = vakint()?;

        // With `n` terms, a graph with `l` loops is complete through the power `n - l - 1` of epsilon,
        // and a sum of graphs through the lowest of these powers.
        let loops = |graph: &AmplitudeGraph| graph.graph.n_loops(&graph.graph.no_dummy()) as i64;
        let last_order = self.number_of_terms_in_epsilon_expansion.map_or(0, |n| {
            n as i64 - 1 - amplitude.graphs.iter().map(loops).max().unwrap_or(0)
        });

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
            let mut evaluate = |i_gc: usize, terms: i64| {
                info!(
                    "Evaluating connected component #{} of graph named: {}",
                    i_gc + 1,
                    graph_term.graph.name.blue()
                );
                true_settings.number_of_terms_in_epsilon_expansion = terms;
                graph_term.analytical_evaluation(
                    &connected_components[i_gc],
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
                )
            };
            // With `n` terms, a component with `l` loops is complete through the power `n - l - 1`. So `terms`
            // are enough for the product if each value starts at the power `-l` or later. Every further pole
            // of a value takes a term from the others. A value without a term so far starts later.
            let terms = (last_order + g.n_loops(&lines) as i64 + 1).max(1);
            let mut components = Vec::new();
            for (i_gc, gc) in connected_components.iter().enumerate() {
                let component = evaluate(i_gc, terms)?;
                let loops = g.n_loops(gc) as i64;
                let complete = terms - loops - 1;
                let series = (component.expression()).series(GS.dim_epsilon, 0, complete)?;
                let lowest = (series.terms().next())
                    .and_then(|(power, _)| power.numerator().to_i64())
                    .unwrap_or(complete + 1);
                components.push((component, -lowest - loops));
            }
            let poles: i64 = components.iter().map(|(_, poles)| poles).sum();
            for (i_gc, (mut component, own_poles)) in components.into_iter().enumerate() {
                if poles > own_poles {
                    component = evaluate(i_gc, terms + poles - own_poles)?;
                }
                complete_evaluation_for_this_graph =
                    complete_evaluation_for_this_graph.try_mul(&component)?;
            }
            // Beyond its last complete order, the product of the series lacks terms.
            let product = complete_evaluation_for_this_graph;
            let series = (product.expression()).series(GS.dim_epsilon, 0, last_order)?;
            let complete = product.with_checked_expression(series.to_atom())?;
            full_evaluation = Some(match full_evaluation {
                Some(sum) => sum.try_add(&complete)?,
                None => complete,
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
                "Numerical evaluation of the analytical result for process {} through order {last_order} in epsilon:\n{}",
                state.process_list.processes[process_id]
                    .definition
                    .folder_name
                    .green(),
                numerical_evaluation_result
            );
        } else {
            info!(
                "Analytical result for process {} through order {last_order} in epsilon:\n{}",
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
    use gammalooprs::uv::settings::VakintSettings;
    use std::collections::HashMap;
    use std::path::PathBuf;
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::domains::float::Complex;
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
        // A scalar dimension is expanded with the integral, that of the ports stays as it is.
        let mut scaled_graph = graph.clone();
        scaled_graph.graph.global_prefactor.num =
            source.with_checked_expression(source.expression() * Atom::var(GS.dim))?;
        let scaled = evaluate(&scaled_graph)?;
        assert_eq!(
            scaled.structure().logical_slots(),
            source.structure().logical_slots()
        );
        assert!(only_in_indices(scaled.expression()), "{scaled}");
        let factor = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        let expected = through_finite(component.expression() * factor);
        let found = through_finite(scaled.expression().clone());
        assert!(
            (&found - &expected).expand().is_zero(),
            "{found}, not {expected}"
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
        vacuum_sum(&[body], None, false)
    }

    /// The same for the sum of several graphs, with this number of terms in the expansion, and as a number
    /// if `numerical` is set.
    fn vacuum_sum(
        bodies: &[&str],
        terms: Option<usize>,
        numerical: bool,
    ) -> color_eyre::Result<Atom> {
        vacuum_with(bodies, terms, numerical, |_| ())
    }

    /// The same after a change of the settings of vakint.
    fn vacuum_with(
        bodies: &[&str],
        terms: Option<usize>,
        numerical: bool,
        change: impl FnOnce(&mut VakintSettings),
    ) -> color_eyre::Result<Atom> {
        test_initialise()?;
        let temp = tempfile::tempdir()?;
        let mut state = State::new_test();
        let mut cli_settings = CLISettings::default();
        cli_settings.state.folder = temp.path().join("state");
        change(&mut cli_settings.global.generation.uv.vakint);
        ImportModel {
            path: "scalars-default.json".into(),
            simplify_model: true,
        }
        .run(&mut state)?;
        Import::Graphs {
            source: None,
            inline_dot: Some(
                (bodies.iter().enumerate())
                    .map(|(i, body)| {
                        format!(
                            "digraph vacuum_{i} {{ projector=1; overall_factor=1; \
                             node [num=1]; edge [particle=scalar_1 num=1]; {body} }}\n"
                        )
                    })
                    .collect(),
            ),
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
            number_of_terms_in_epsilon_expansion: terms,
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

    /// The terms of `expression` through epsilon^0.
    fn through_finite(expression: Atom) -> Atom {
        let series = expression.series(GS.dim_epsilon, 0, 0).unwrap();
        series.to_atom()
    }

    /// Whether the dimension occurs in `expression`, but only as that of an index.
    fn only_in_indices(expression: &Atom) -> bool {
        let index = parse!("spenso::mink(gammalooprs::dim,x___)").to_pattern();
        let rest = expression.replace(index).with(Atom::one());
        expression.contains_symbol(GS.dim) && !rest.contains_symbol(GS.dim)
    }

    /// Whether `difference` is zero in each order of epsilon. The zeta values are decimal numbers in the
    /// result, so this is decided with numbers, after the exact parts have cancelled.
    fn vanishes(difference: Atom) -> bool {
        let value = |value| Complex::new(value, 0.);
        let values = HashMap::from([
            (parse!("z3"), value(1.2020569031595943)),
            (parse!("z5"), value(1.03692775514337)),
        ]);
        let orders = (difference.expand()).coefficient_list::<i16>(&[Atom::var(GS.dim_epsilon)]);
        let zero = |rest: Atom| rest.evaluate(&values).unwrap().norm_squared() < 1e-30;
        orders.into_iter().all(|(_, rest)| zero(rest))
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

    const SUNRISE: &str = "a -> b [id=0 lmb_id=0]; a -> b [id=1 lmb_id=1]; b -> a [id=2];";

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
        let two = through_finite(series(&format!("({ring})^2")));
        let squared = series("1i/(16*pi^2)*(2/eps-2*log(2)+1)");
        let two_squared = through_finite(series(&format!(
            "{ring}*1i/(16*pi^2)*(2/eps-2*log(2)+1+eps*(log(2)^2-log(2)+1+pi^2/6))"
        )));
        // The same with the mass 2 in the ring c-d, whose momentum is squared.
        let two_masses = through_finite(series(&format!(
            "{ring}*4i/(16*pi^2)*(2/eps-2*log(8)+1+eps*(log(8)^2-log(8)+1+pi^2/6))"
        )));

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
        let two_squared = through_finite(series(
            "1i/(16*pi^2)*(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12))\
             *1i/(16*pi^2)*(2/eps-2*log(2)+1+eps*(log(2)^2-log(2)+1+pi^2/6))",
        ));
        let one_squared = through_finite(series(
            "(1i/(16*pi^2)*(1/eps-log(2)+eps*(log(2)^2/2+pi^2/12)))^2",
        ));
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
        // The sum gives the factor 2-d = -2+2*eps.
        let wrapped = series("1i/(16*pi^2)*(-4/eps+4*log(2)+2)");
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

    /// With the logarithm l of m^2/mu_r^2 and the zeta values z3 and z5, the ring is i/(16 pi^2 eps) times
    /// exp(-l eps + pi^2/12 eps^2 - z3/3 eps^3 + pi^4/360 eps^4 - z5/5 eps^5 + ...). The coefficients
    /// below follow by hand.
    #[test]
    fn evaluate_gives_all_orders_of_epsilon_that_are_asked_for_and_no_other(
    ) -> color_eyre::Result<()> {
        let ring = [
            "1",
            "-log(2)",
            "log(2)^2/2+pi^2/12",
            "-log(2)^3/6-log(2)*pi^2/12-z3/3",
        ];
        let rings = [
            "1",
            "-2*log(2)",
            "2*log(2)^2+pi^2/6",
            "-4*log(2)^3/3-log(2)*pi^2/3-2*z3/3",
            "2*log(2)^4/3+log(2)^2*pi^2/3+4*log(2)*z3/3+7*pi^4/360",
            "-4*log(2)^5/15-2*log(2)^3*pi^2/9-7*log(2)*pi^4/180-4*log(2)^2*z3/3-pi^2*z3/9-2*z5/5",
        ];
        let metric =
            "spenso::g(spenso::mink(gammalooprs::dim,11),spenso::mink(gammalooprs::dim,12))";
        let gamma = "spenso::gamma(spenso::in,spenso::out,spenso::mink(4,11))";
        let sum = |factor: &str, lowest: i64, coefficients: &[&str]| {
            let powers = (lowest..).map(|power| Atom::var(GS.dim_epsilon).pow(Atom::num(power)));
            let terms = coefficients.iter().zip(powers);
            let terms = terms.map(|(term, power)| series(term) * power);
            series(factor) * terms.fold(Atom::Zero, |sum, term| sum + term)
        };
        let one = |lowest, coefficients: &[&str]| sum("1i/(16*pi^2)", lowest, coefficients);
        let two = |lowest, coefficients: &[&str]| sum("-1/(16*pi^2)^2", lowest, coefficients);
        let with = |body: &str, attributes: &str| {
            format!("{body} {}", attributes.replace("eps", "gammalooprs::ε"))
        };
        let on_line = |num: &str, line| rings_with(&num.replace("eps", "gammalooprs::ε"), line);
        let on_both = |first: &str, second: &str| {
            on_line(second, 2).replacen("[id=0 ", &format!("[id=0 num=\"{first}\" "), 1)
        };
        // `rings` divided by 1+eps.
        let divided = (0..6).rev().fold(Atom::Zero, |sum, k| {
            two(k as i64 - 2, &rings[..6 - k]) - sum
        });
        for (graph, terms, expected) in [
            (RING.to_owned(), None, one(-1, &ring[..2])),
            (RING.to_owned(), Some(3), one(-1, &ring[..3])),
            (RINGS.to_owned(), None, two(-2, &rings[..3])),
            (RINGS.to_owned(), Some(2), two(-2, &rings[..2])),
            (RINGS.to_owned(), Some(4), two(-2, &rings[..4])),
            // A pole that multiplies the value.
            (
                with(RING, "overall_factor=\"1/eps\";"),
                None,
                one(-2, &ring[..3]),
            ),
            (
                with(RING, "projector=\"1/eps\";"),
                None,
                one(-2, &ring[..3]),
            ),
            (
                with(RING, "projector=\"1/eps\"; overall_factor=\"1/eps\";"),
                None,
                one(-3, &ring),
            ),
            (
                with(RING, "overall_factor=\"1/eps\";"),
                Some(1),
                one(-2, &ring[..2]),
            ),
            (
                with(RINGS, "overall_factor=\"1/eps\";"),
                None,
                two(-3, &rings[..4]),
            ),
            (
                with(RINGS, "projector=\"1/eps\";"),
                Some(5),
                two(-3, &rings),
            ),
            // One that only the expansion of the factor shows, or that cancels in it.
            (
                with(RING, "overall_factor=\"1/(eps*(1-eps))\";"),
                None,
                one(-2, &["1", "1-log(2)", "1-log(2)+log(2)^2/2+pi^2/12"]),
            ),
            (
                with(RING, "projector=\"1/(gammalooprs::dim-4)\";"),
                None,
                one(-2, &ring[..3]) / Atom::num(-2),
            ),
            (
                with(RING, "num=\"1/(gammalooprs::dim-4)\";"),
                None,
                one(-2, &ring[..3]) / Atom::num(-2),
            ),
            // The dimension of an index stays as it is.
            (
                with(
                    RING,
                    "num=\"spenso::dot(Q(0,spenso::mink(gammalooprs::dim)),\
                     Q(0,spenso::mink(gammalooprs::dim)))/(gammalooprs::dim-4)\";",
                ),
                None,
                one(-2, &["2", "1-2*log(2)", "log(2)^2-log(2)+1+pi^2/6"]) / Atom::num(-2),
            ),
            (
                with(RING, "overall_factor=\"1/eps-1/(eps*(1+eps))\";"),
                None,
                one(-1, &["1", "-log(2)-1"]),
            ),
            (
                with(RING, "overall_factor=\"1-eps\";"),
                None,
                one(-1, &["1", "-log(2)-1"]),
            ),
            // One in the numerator of a component, which multiplies the other one.
            (with(RINGS, "num=\"1/eps\";"), None, two(-3, &rings[..4])),
            (with(RINGS, "num=\"1/eps^2\";"), None, two(-4, &rings[..5])),
            (on_line("1/eps", 2), None, two(-3, &rings[..4])),
            (
                on_line("1/(gammalooprs::dim-4)", 2),
                None,
                two(-3, &rings[..4]) / Atom::num(-2),
            ),
            // One that only the contraction shows.
            (
                with(RINGS, &format!("num=\"1/({metric}^2-4)\";")),
                None,
                two(-3, &rings[..4]) / Atom::num(-2),
            ),
            // The value of the first component starts only after the orders that are computed at first.
            (
                on_both("gammalooprs::ε^3", "1/eps^3"),
                None,
                two(-2, &rings[..3]),
            ),
            // That of the first component is zero, here also after the integration only.
            (on_both("0", "1/eps"), Some(5), Atom::Zero),
            (
                on_both("Q(0,spenso::mink(4,11))*P(0,spenso::mink(4,11))", "1/eps"),
                Some(5),
                Atom::Zero,
            ),
            // The pole cancels. Vakint has no seventh term for the other component.
            (on_line("1/eps-1/(eps*(1+eps))", 2), Some(6), divided),
            // A regulator inside a tensor function.
            (
                with(RING, "num=\"spenso::bracket(1/eps)\";"),
                None,
                one(-2, &ring[..3]),
            ),
            (
                with(
                    RING,
                    &format!(
                        "num=\"spenso::trace(spenso::bis(4),spenso::cyclic(eps*{gamma},{gamma}))\";"
                    ),
                ),
                None,
                one(0, &["16"]),
            ),
            (
                on_both("gammalooprs::ε", "1/eps"),
                None,
                two(-2, &rings[..3]),
            ),
        ] {
            let found = vacuum_sum(&[&graph], terms, false)?;
            assert!(
                vanishes(&found - &expected),
                "{graph}, {terms:?} terms: {found} instead of {expected}"
            );
        }

        // A sum has the orders that all its graphs have. With three terms, one ring alone has the
        // next one too, which the product of two rings has not.
        for (terms, last) in [(None, 3), (Some(3), 3), (Some(2), 2), (Some(1), 1)] {
            let expected = one(-1, &ring[..last - 1]) + two(-2, &rings[..last]);
            for graphs in [[RING, RINGS], [RINGS, RING]] {
                let found = vacuum_sum(&graphs, terms, false)?;
                assert!(
                    vanishes(&found - &expected),
                    "{graphs:?}, {terms:?} terms: {found} instead of {expected}"
                );
            }
        }

        // The normalization of each loop can have a pole too.
        let normalized = |graph: &str, factor: &str| {
            vacuum_with(&[graph], None, false, |vakint| {
                vakint.additional_normalization = factor.to_owned();
            })
        };
        let found = normalized(RINGS, "1/gammalooprs::ε")?;
        let expected = two(-4, &rings[..5]);
        assert!(
            vanishes(&found - &expected),
            "{found} instead of {expected}"
        );
        let found = normalized(RING, "gammalooprs::dim-3")?;
        let expected = one(-1, &["1", "-log(2)-2"]);
        assert!(
            vanishes(&found - &expected),
            "{found} instead of {expected}"
        );

        // A component of two loops beside one of one loop: the product of their values.
        let pole = "num=\"1/gammalooprs::ε\";";
        let both = format!("{SUNRISE} c -> d [id=3 lmb_id=2]; d -> c [id=4]; {pole}");
        let product = vacuum_sum(&[SUNRISE], Some(5), false)?
            * vacuum_sum(&[&format!("{RING} {pole}")], Some(4), false)?;
        let found = vacuum_value(&both)?;
        let expected = through_finite(product);
        assert!(
            vanishes(&found - &expected),
            "{found} instead of {expected}"
        );

        for factor in [
            "log(eps)",
            "eps^(1/2)",
            "unknown(eps)",
            "log(gammalooprs::dim-4)",
        ] {
            let graph = with(RING, &format!("overall_factor=\"{factor}\";"));
            let error = match vacuum_value(&graph) {
                Ok(value) => panic!("{factor}: {value} instead of a refusal"),
                Err(error) => format!("{error:#}"),
            };
            assert!(error.contains("Laurent"), "{factor}: {error}");
        }
        Ok(())
    }

    /// The sunrise was zero with one term, although it starts with 1/eps^2: its master stayed a symbol.
    #[test]
    fn evaluate_refuses_unexpanded_masters() -> color_eyre::Result<()> {
        let with = |graph: &str, terms, methods: &[&str]| {
            vacuum_with(&[graph], terms, false, |vakint| {
                vakint.evaluation_methods = methods.iter().map(ToString::to_string).collect();
                vakint.matad.expand_masters = false;
                vakint.fmft.expand_masters = false;
            })
        };
        for (graph, terms, methods, method) in [
            (SUNRISE, Some(1), &["matad"][..], "matad"),
            (RINGS, None, &["alphaloop", "matad"], "matad"),
            (RING, None, &["alphaloop", "fmft"], "fmft"),
        ] {
            let error = match with(graph, terms, methods) {
                Ok(value) => panic!("{graph}, {methods:?}: {value} instead of a refusal"),
                Err(error) => error.to_string(),
            };
            let setting = format!("vakint.{method}.expand_masters");
            assert!(
                error.contains("epsilon") && error.contains(&setting),
                "{error}"
            );
        }
        // A method that is not in use does not matter.
        let found = with(RINGS, None, &["alphaloop"])?;
        assert!(vanishes(&found - vacuum_value(RINGS)?), "{found}");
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

    /// An error, and no panic.
    #[test]
    fn evaluate_gives_an_error_for_a_symbol_without_a_number() {
        for place in ["num", "projector", "overall_factor"] {
            let graph = format!("{RING} {place}=\"gammalooprs::x\";");
            let error = format!("{:#}", vacuum_sum(&[&graph], None, true).unwrap_err());
            assert!(error.contains("variable x is not"), "{graph}: {error}");
        }
    }

    /// The dimension d = 4 - 2 eps is expanded with the integral, wherever it is written or comes from a
    /// trace: the ring times d is i/(16 pi^2) (4/eps - 4 l - 2 + ...) with the logarithm l of m^2/mu_r^2.
    #[test]
    fn evaluate_expands_the_dimension() -> color_eyre::Result<()> {
        let dim = "gammalooprs::dim";
        let metric = format!("spenso::g(spenso::mink({dim},11),spenso::mink({dim},12))");
        let times_dim = series("1i/(16*pi^2)*(4/eps-4*log(2)-2)");
        let on_line = RING.replacen("[id=0 ", &format!("[id=0 num=\"{dim}\" "), 1);
        for (graph, expected) in [
            (format!("{RING} num=\"{dim}\";"), times_dim.clone()),
            (format!("{RING} projector=\"{dim}\";"), times_dim.clone()),
            (
                format!("{RING} overall_factor=\"{dim}\";"),
                times_dim.clone(),
            ),
            (on_line, times_dim.clone()),
            (format!("{RING} a [num=\"{dim}\"];"), times_dim.clone()),
            (format!("{RING} num=\"{metric}^2\";"), times_dim.clone()),
            // Without a pole, the value has one term.
            (format!("{RING} num=\"{dim}-4\";"), series("-2i/(16*pi^2)")),
        ] {
            let found = vacuum_value(&graph)?;
            assert!(
                (&found - &expected).expand().is_zero(),
                "{graph}: {found} instead of {expected}"
            );
        }
        let found = vacuum_sum(&[&format!("{RING} num=\"{dim}\";")], Some(3), false)?;
        let next = series("1i/(16*pi^2)*eps*(2*log(2)^2+pi^2/3+2*log(2))");
        assert!((&found - &times_dim - &next).expand().is_zero(), "{found}");
        // The dimension of the vectors stays as it is.
        let square = format!("spenso::dot(P(0,spenso::mink({dim})),P(0,spenso::mink({dim})))");
        let alone = vacuum_value(&format!("{RING} num=\"{square}\";"))?;
        let found = vacuum_value(&format!("{RING} num=\"{dim}*{square}\";"))?;
        let factor = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        assert!(
            (&found - through_finite(alone * factor)).expand().is_zero(),
            "{found}"
        );
        assert!(only_in_indices(&found), "{found}");
        // With numbers, m = 1 and mu_r = 1000: l = -6 log(10).
        let found = vacuum_sum(&[&format!("{RING} num=\"{dim}\";")], None, true)?;
        let expected = series("1i/(16*pi^2)*(4/eps+24*log(10)-2)");
        assert!(
            vanishes(&found - &expected),
            "{found} instead of {expected}"
        );
        Ok(())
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
