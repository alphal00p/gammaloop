use std::{collections::BTreeMap, fs, path::Path};

use color_eyre::Result;
use eyre::{Context, eyre};
use linnet::half_edge::involution::Orientation;
use symbolica::atom::Atom;
use symbolica::state::State;

use super::{
    CrossSectionIntegrand,
    load::{
        STANDALONE_EVALUATORS_VERSION, StandaloneCountertermArchive,
        StandaloneCountertermIntegrandsArchive, StandaloneCrossSectionArchive,
        StandaloneCrossSectionGraphTermArchive, StandaloneCutCFFIndex,
        StandaloneEvaluatorStackArchive, StandaloneGenericEvaluatorArchive,
        StandaloneIndexedEvaluatorStackArchive, StandaloneIndexedGenericEvaluatorArchive,
        StandaloneIteratedCollectionArchive, StandaloneThresholdCountertermMetadataRegistry,
        StandaloneThresholdMultiplierCollectionArchive, StandaloneThresholdMultiplierEsurface,
        StandaloneThresholdMultiplierInput, StandaloneThresholdMultiplierLayoutArchive,
        StandaloneThresholdMultiplierPoint, StandaloneThresholdMultiplierVariantReference,
    },
};
use crate::{
    cff::CutCFFIndex,
    integrands::process::{
        GenericEvaluator,
        amplitude::export::ExportAtomTo,
        threshold_multiplier::{
            ThresholdMultiplierEvaluatorCollection, ThresholdMultiplierInput,
            ThresholdMultiplierPoint,
        },
    },
    processes::{
        IteratedCtCollection, StandaloneDataFormat, StandaloneExportMode, StandaloneExportSettings,
        StandaloneNumericTarget, ThresholdCountertermMetadataRegistry,
        cross_section::{CrossSectionGraph, params_for_derivative_order},
    },
    subtraction::lu_counterterm::LUCounterTermEvaluators,
};

const STANDALONE_DATA_FILE: &str = "standalone_cross_section";
const STANDALONE_RUST_SCRIPT_FILE: &str = "standalone_cross_section_rust.rs";

#[cfg(unix)]
fn make_script_executable(path: &Path) -> Result<()> {
    use std::os::unix::fs::PermissionsExt;

    let mut permissions = fs::metadata(path)?.permissions();
    permissions.set_mode(0o755);
    fs::set_permissions(path, permissions)?;
    Ok(())
}

#[cfg(not(unix))]
fn make_script_executable(_: &Path) -> Result<()> {
    Ok(())
}

fn export_generic_evaluator<T: ExportAtomTo>(
    evaluator: &GenericEvaluator,
    parameter_override: Option<&[Atom]>,
) -> Result<StandaloneGenericEvaluatorArchive<T>> {
    let exprs = evaluator
        .exprs
        .as_ref()
        .ok_or_else(|| {
            eyre!("Standalone export requires stored evaluator atoms (`store_atom=true`)")
        })?
        .iter()
        .map(T::export_atom_to)
        .collect::<Result<Vec<_>>>()?;

    let additional_fn_map_entries = evaluator
        .fn_map_entries
        .iter()
        .map(|entry| entry.archive())
        .collect::<Result<Vec<_>>>()?;

    Ok(StandaloneGenericEvaluatorArchive {
        exprs,
        parameter_override: parameter_override
            .map(|params| {
                params
                    .iter()
                    .map(T::export_atom_to)
                    .collect::<Result<Vec<_>>>()
            })
            .transpose()?,
        additional_fn_map_entries,
        dual_shape: evaluator.dual_shape.clone(),
    })
}

pub(in crate::integrands::process) fn export_evaluator_stack<T: ExportAtomTo>(
    stack: &crate::integrands::process::evaluators::EvaluatorStack,
    orientation_start: usize,
    residue_map_id_start: usize,
) -> Result<StandaloneEvaluatorStackArchive<T>> {
    Ok(StandaloneEvaluatorStackArchive {
        explicit_orientation_sum_only: stack.explicit_orientation_sum_only,
        production_orientation_ids: stack
            .production_orientation_ids()
            .iter()
            .map(|id| id.0)
            .collect(),
        single_parametric: export_generic_evaluator(&stack.single_parametric, None)?,
        iterative: stack
            .iterative
            .as_ref()
            .map(|(eval, _)| export_generic_evaluator(eval, None))
            .transpose()?,
        summed_function_map: stack
            .summed_function_map
            .as_ref()
            .map(|eval| export_generic_evaluator(eval, None))
            .transpose()?,
        summed: stack
            .summed
            .as_ref()
            .map(|eval| export_generic_evaluator(eval, None))
            .transpose()?,
        representative_input: Vec::new(),
        start: orientation_start,
        residue_map_id_start,
        mult_offset: stack
            .single_parametric
            .dual_shape
            .as_ref()
            .map_or(1, Vec::len),
    })
}

fn export_cut_cff_index(index: &CutCFFIndex) -> StandaloneCutCFFIndex {
    StandaloneCutCFFIndex {
        left_threshold_order: index.left_threshold_order,
        right_threshold_order: index.right_threshold_order,
        lu_cut_order: index.lu_cut_order,
    }
}

fn export_evaluator_map<T: ExportAtomTo>(
    stacks: &BTreeMap<CutCFFIndex, crate::integrands::process::evaluators::EvaluatorStack>,
    orientation_start: usize,
    residue_map_id_start: usize,
) -> Result<Vec<StandaloneIndexedEvaluatorStackArchive<T>>> {
    stacks
        .iter()
        .map(|(cut_cff_index, stack)| {
            Ok(StandaloneIndexedEvaluatorStackArchive {
                cut_cff_index: export_cut_cff_index(cut_cff_index),
                evaluator_stack: export_evaluator_stack(
                    stack,
                    orientation_start,
                    residue_map_id_start,
                )?,
            })
        })
        .collect()
}

/// The parameters of the LU threshold helper `evaluator`, given those of the current layout.
///
/// A helper saved before the raised-pole inputs existed reads the same parameters without the
/// trailing raised-pole inputs, see [`CrossSectionGraph::raised_pole_damper_symbols`].
///
/// # Errors
///
/// Returns an error when `evaluator` reads neither layout.
fn threshold_helper_parameters(
    evaluator: &GenericEvaluator,
    mut parameters: Vec<Atom>,
) -> Result<Vec<Atom>> {
    let count = evaluator.parameter_count();
    let raised_pole_inputs = [false, true]
        .into_iter()
        .flat_map(CrossSectionGraph::raised_pole_damper_symbols)
        .map(Atom::var)
        .collect::<Vec<_>>();
    if count > parameters.len()
        || !parameters[count..]
            .iter()
            .all(|parameter| raised_pole_inputs.contains(parameter))
    {
        return Err(eyre!(
            "the helper reads {count} parameters, but its layout has {}",
            parameters.len()
        ));
    }
    parameters.truncate(count);
    Ok(parameters)
}

fn export_generic_evaluator_map<T: ExportAtomTo>(
    evaluators: &BTreeMap<CutCFFIndex, GenericEvaluator>,
    parameter_override: impl Fn(&CutCFFIndex) -> Result<Vec<Atom>>,
) -> Result<Vec<StandaloneIndexedGenericEvaluatorArchive<T>>> {
    evaluators
        .iter()
        .map(|(cut_cff_index, evaluator)| {
            let params = threshold_helper_parameters(evaluator, parameter_override(cut_cff_index)?)
                .with_context(|| format!("LU threshold helper {cut_cff_index:?}"))?;
            Ok(StandaloneIndexedGenericEvaluatorArchive {
                cut_cff_index: export_cut_cff_index(cut_cff_index),
                evaluator: export_generic_evaluator(evaluator, Some(&params))?,
            })
        })
        .collect()
}

fn export_iterated_collection<U, V, F>(
    collection: &IteratedCtCollection<U>,
    export_item: F,
) -> Result<StandaloneIteratedCollectionArchive<V>>
where
    F: Fn(&U) -> Result<V>,
{
    Ok(StandaloneIteratedCollectionArchive {
        data: collection
            .iter()
            .map(export_item)
            .collect::<Result<Vec<_>>>()?,
        num_right_thresholds: collection.num_right_thresholds(),
    })
}

fn export_threshold_multiplier_point(
    point: ThresholdMultiplierPoint,
) -> StandaloneThresholdMultiplierPoint {
    match point {
        ThresholdMultiplierPoint::Effective => StandaloneThresholdMultiplierPoint::Effective,
        ThresholdMultiplierPoint::Star => StandaloneThresholdMultiplierPoint::Star,
    }
}

fn export_threshold_multiplier_input(
    input: &ThresholdMultiplierInput,
) -> StandaloneThresholdMultiplierInput {
    match *input {
        ThresholdMultiplierInput::ModelParameter { index } => {
            StandaloneThresholdMultiplierInput::ModelParameter { index }
        }
        ThresholdMultiplierInput::AdditionalParameter { index } => {
            StandaloneThresholdMultiplierInput::AdditionalParameter { index }
        }
        ThresholdMultiplierInput::ExternalMomentum {
            position,
            component,
        } => StandaloneThresholdMultiplierInput::ExternalMomentum {
            position,
            component,
        },
        ThresholdMultiplierInput::EdgeMomentum {
            point,
            edge,
            component,
        } => StandaloneThresholdMultiplierInput::EdgeMomentum {
            point: export_threshold_multiplier_point(point),
            edge,
            component,
        },
        ThresholdMultiplierInput::EdgeEnergy { point, edge } => {
            StandaloneThresholdMultiplierInput::EdgeEnergy {
                point: export_threshold_multiplier_point(point),
                edge,
            }
        }
        ThresholdMultiplierInput::Esurface { point, esurface } => {
            StandaloneThresholdMultiplierInput::Esurface {
                point: export_threshold_multiplier_point(point),
                esurface,
            }
        }
    }
}

pub(crate) fn export_threshold_multiplier_collection<T: ExportAtomTo>(
    collection: &ThresholdMultiplierEvaluatorCollection,
) -> Result<StandaloneThresholdMultiplierCollectionArchive<T>> {
    collection.validate(
        collection.left_variants().len(),
        collection.right_variants().len(),
    )?;
    let layout = collection.layout();
    Ok(StandaloneThresholdMultiplierCollectionArchive {
        layout: StandaloneThresholdMultiplierLayoutArchive {
            model_parameter_count: layout.model_parameters().len(),
            additional_parameters: layout
                .additional_parameters()
                .iter()
                .map(T::export_atom_to)
                .collect::<Result<Vec<_>>>()?,
            external_count: layout.external_count(),
            edges: layout.edges().to_vec(),
            esurfaces: layout
                .esurfaces()
                .iter()
                .map(|esurface| StandaloneThresholdMultiplierEsurface {
                    edges: esurface.edges.clone(),
                    external_shift: esurface.external_shift.clone(),
                })
                .collect(),
            inputs: layout
                .inputs()
                .iter()
                .map(export_threshold_multiplier_input)
                .collect(),
            parameters: layout
                .parameters()
                .iter()
                .map(T::export_atom_to)
                .collect::<Result<Vec<_>>>()?,
        },
        evaluators: collection
            .evaluators()
            .iter()
            .map(|evaluator| {
                Ok(StandaloneGenericEvaluatorArchive {
                    exprs: vec![T::export_atom_to(evaluator.expression())?],
                    parameter_override: None,
                    additional_fn_map_entries: evaluator
                        .generic_evaluator()
                        .fn_map_entries
                        .iter()
                        .map(|entry| entry.archive())
                        .collect::<Result<Vec<_>>>()?,
                    dual_shape: None,
                })
            })
            .collect::<Result<Vec<_>>>()?,
        left_variants: collection
            .left_variants()
            .iter()
            .map(|reference| StandaloneThresholdMultiplierVariantReference {
                variant_id: reference.variant_id.0,
                evaluator_id: reference.evaluator_id.map(|id| id.0),
            })
            .collect(),
        right_variants: collection
            .right_variants()
            .iter()
            .map(|reference| StandaloneThresholdMultiplierVariantReference {
                variant_id: reference.variant_id.0,
                evaluator_id: reference.evaluator_id.map(|id| id.0),
            })
            .collect(),
    })
}

fn export_counterterm<T: ExportAtomTo>(
    evaluators: &LUCounterTermEvaluators,
    orientation_start: usize,
    residue_map_id_start: usize,
) -> Result<StandaloneCountertermArchive<T>> {
    if let Some(multipliers) = &evaluators.threshold_multipliers {
        multipliers.validate(
            evaluators.threshold_helpers.left_thresholds.len(),
            evaluators.threshold_helpers.right_thresholds.len(),
        )?;
    }
    Ok(StandaloneCountertermArchive {
        integrands: evaluators
            .integrands
            .iter()
            .map(|(representation, payload)| {
                Ok((
                    representation.to_string(),
                    StandaloneCountertermIntegrandsArchive {
                        left_thresholds_evaluator: payload
                            .left_thresholds_evaluator
                            .iter()
                            .map(|stacks| {
                                export_evaluator_map(
                                    stacks,
                                    orientation_start,
                                    residue_map_id_start,
                                )
                            })
                            .collect::<Result<Vec<_>>>()?,
                        right_thresholds_evaluator: payload
                            .right_thresholds_evaluator
                            .iter()
                            .map(|stacks| {
                                export_evaluator_map(
                                    stacks,
                                    orientation_start,
                                    residue_map_id_start,
                                )
                            })
                            .collect::<Result<Vec<_>>>()?,
                        iterated_evaluator: export_iterated_collection(
                            &payload.iterated_evaluator,
                            |stacks| {
                                export_evaluator_map(
                                    stacks,
                                    orientation_start,
                                    residue_map_id_start,
                                )
                            },
                        )?,
                    },
                ))
            })
            .collect::<Result<BTreeMap<_, _>>>()?,
        left_threshold_helpers: evaluators
            .threshold_helpers
            .left_thresholds
            .iter()
            .map(|helpers| {
                export_generic_evaluator_map(helpers, |index| {
                    let order = index.left_threshold_order.ok_or_else(|| {
                        eyre!("Left threshold helper is missing its threshold order")
                    })?;
                    Ok(CrossSectionGraph::single_th_prefactor_helper_params(
                        order as u8,
                        false,
                    ))
                })
            })
            .collect::<Result<Vec<_>>>()?,
        right_threshold_helpers: evaluators
            .threshold_helpers
            .right_thresholds
            .iter()
            .map(|helpers| {
                export_generic_evaluator_map(helpers, |index| {
                    let order = index.right_threshold_order.ok_or_else(|| {
                        eyre!("Right threshold helper is missing its threshold order")
                    })?;
                    Ok(CrossSectionGraph::single_th_prefactor_helper_params(
                        order as u8,
                        true,
                    ))
                })
            })
            .collect::<Result<Vec<_>>>()?,
        iterated_helpers: export_iterated_collection(
            &evaluators.threshold_helpers.iterated,
            |helpers| {
                export_generic_evaluator_map(helpers, |index| {
                    let left_order = index.left_threshold_order.ok_or_else(|| {
                        eyre!("Iterated threshold helper is missing its left threshold order")
                    })?;
                    let right_order = index.right_threshold_order.ok_or_else(|| {
                        eyre!("Iterated threshold helper is missing its right threshold order")
                    })?;
                    Ok(CrossSectionGraph::iterated_th_prefactor_helper_params(
                        left_order as u8,
                        right_order as u8,
                    ))
                })
            },
        )?,
        threshold_multipliers: evaluators
            .threshold_multipliers
            .as_ref()
            .map(export_threshold_multiplier_collection)
            .transpose()?,
        pass_two_evaluator: evaluators
            .residue_from_e_surface_evaluators
            .iter()
            .enumerate()
            .map(|(order, evaluator)| {
                let params = params_for_derivative_order((order + 1) as u8);
                export_generic_evaluator(evaluator, Some(&params))
            })
            .collect::<Result<Vec<_>>>()?,
    })
}

fn export_threshold_counterterm_metadata(
    registry: &ThresholdCountertermMetadataRegistry,
) -> Result<StandaloneThresholdCountertermMetadataRegistry> {
    serde_json::from_value(serde_json::to_value(registry)?).with_context(|| {
        format!(
            "Failed to convert threshold-counterterm metadata for graph '{}' to the standalone schema",
            registry.graph_name,
        )
    })
}

fn standalone_rust_script() -> String {
    let mut script = include_str!("load.rs").replace(
        "use crate::integrands::process::standalone;",
        &format!(
            "mod standalone {{\n{}\n}}",
            include_str!("../standalone.rs"),
        ),
    );
    if let Some(rest) = script.strip_prefix("//#!/usr/bin/env -S rust-script\n") {
        script = format!("#!/usr/bin/env -S rust-script\n{rest}");
    }
    script
}

impl CrossSectionIntegrand {
    pub(crate) fn export_standalone(
        &self,
        path: impl AsRef<Path>,
        settings: &StandaloneExportSettings,
    ) -> Result<()> {
        if settings.precision != StandaloneNumericTarget::Double {
            return Err(eyre!(
                "Cross-section standalone export currently only supports double precision",
            ));
        }

        let mut symbolica_state = Vec::new();
        State::export(&mut symbolica_state)
            .with_context(|| "Failed to export Symbolica state for standalone cross section")?;

        match settings.format {
            StandaloneDataFormat::Binary => {
                let standalone: StandaloneCrossSectionArchive<Vec<u8>, Vec<u8>> =
                    self.create_archive(symbolica_state)?;
                let binary = bincode::encode_to_vec(&standalone, bincode::config::standard())?;
                let standalone_path = path.as_ref().join(format!("{STANDALONE_DATA_FILE}.bin"));
                fs::write(&standalone_path, binary).with_context(|| {
                    format!(
                        "Failed writing standalone cross section binary to {}",
                        standalone_path.display()
                    )
                })?;
            }
            StandaloneDataFormat::Json => {
                let standalone: StandaloneCrossSectionArchive<(), String> =
                    self.create_archive(())?;
                let json = serde_json::to_vec_pretty(&standalone)?;
                let standalone_path = path.as_ref().join(format!("{STANDALONE_DATA_FILE}.json"));
                fs::write(&standalone_path, json).with_context(|| {
                    format!(
                        "Failed writing standalone cross section JSON to {}",
                        standalone_path.display()
                    )
                })?;
            }
        }

        match settings.mode {
            StandaloneExportMode::Python => {
                return Err(eyre!("Python Export mode not implemented"));
            }
            StandaloneExportMode::Rust => {
                let script = standalone_rust_script();
                let script_path = path.as_ref().join(STANDALONE_RUST_SCRIPT_FILE);
                fs::write(&script_path, script).with_context(|| {
                    format!(
                        "Failed writing standalone cross section rust-script loader to {}",
                        script_path.display()
                    )
                })?;
                make_script_executable(&script_path)?;
            }
        }

        Ok(())
    }

    fn create_archive<T: ExportAtomTo, S>(
        &self,
        symbolica_state: S,
    ) -> Result<StandaloneCrossSectionArchive<S, T>> {
        let graph_terms = self
            .data
            .graph_terms
            .iter()
            .map(|term| {
                let orientation_start = term.param_builder.pairs.orientations.value_range.start;
                let residue_map_id_start =
                    term.param_builder.pairs.residue_map_id.value_range.start;
                let param_builder_params = (&term.param_builder.pairs)
                    .into_iter()
                    .flat_map(|pair| pair.params.iter())
                    .map(T::export_atom_to)
                    .collect::<Result<Vec<_>>>()?;

                let orientations = term
                    .orientations
                    .iter()
                    .map(|orientation| {
                        orientation
                            .iter()
                            .map(|(_, value)| match value {
                                Orientation::Default => 1i8,
                                Orientation::Reversed => -1i8,
                                Orientation::Undirected => 0,
                            })
                            .collect()
                    })
                    .collect();

                let fn_map_entries = term
                    .param_builder
                    .reps
                    .iter()
                    .map(|entry| entry.archive())
                    .collect::<Result<Vec<_>>>()?;

                let cut_group_integrands = term
                    .integrand
                    .iter()
                    .map(|(representation, cuts)| {
                        let cuts = cuts
                            .iter()
                            .map(|stacks| {
                                export_evaluator_map(
                                    stacks,
                                    orientation_start,
                                    residue_map_id_start,
                                )
                            })
                            .collect::<Result<Vec<_>>>()?;
                        Ok((representation.to_string(), cuts))
                    })
                    .collect::<Result<BTreeMap<_, _>>>()?;

                let counterterms = term
                    .counterterm
                    .evaluators
                    .iter()
                    .map(|evaluators| {
                        export_counterterm(evaluators, orientation_start, residue_map_id_start)
                    })
                    .collect::<Result<Vec<_>>>()?;
                let threshold_counterterm_metadata = term
                    .counterterm
                    .metadata_registry
                    .as_ref()
                    .map(export_threshold_counterterm_metadata)
                    .transpose()?;

                Ok(StandaloneCrossSectionGraphTermArchive {
                    graph_name: term.graph.name.clone(),
                    orientations,
                    param_builder_params,
                    fn_map_entries,
                    cut_group_integrands,
                    counterterms,
                    threshold_counterterm_metadata,
                })
            })
            .collect::<Result<Vec<_>>>()?;

        Ok(StandaloneCrossSectionArchive {
            version: STANDALONE_EVALUATORS_VERSION,
            three_d_representations: self
                .data
                .three_d_representations
                .iter()
                .map(ToString::to_string)
                .collect(),
            symbolica_state,
            graph_terms,
        })
    }
}

#[cfg(test)]
mod tests {
    use symbolica::atom::{Atom, AtomCore};
    use symbolica::evaluate::{FunctionMap, OptimizationSettings};

    use super::threshold_helper_parameters;
    use crate::initialisation::test_initialise;
    use crate::integrands::process::GenericEvaluator;
    use crate::processes::EvaluatorSettings;
    use crate::processes::cross_section::CrossSectionGraph;
    use crate::utils::hyperdual_utils::simple_n_deriv_shape;

    fn helper(
        expression: Atom,
        params: &[Atom],
        dual_shape: Option<Vec<Vec<usize>>>,
    ) -> GenericEvaluator {
        GenericEvaluator::new_from_raw_params(
            [expression],
            params,
            &FunctionMap::new(),
            vec![],
            OptimizationSettings::default(),
            dual_shape.map(|shape| (shape, Vec::new())),
            &EvaluatorSettings::default(),
        )
        .unwrap()
        .into_eager_only()
    }

    /// Standalone archives list the parameters each LU threshold helper reads: an order-two
    /// helper saved before the raised-pole inputs existed reads the layout without them.
    #[test]
    fn threshold_helper_parameters_follow_the_saved_helper_layout() {
        test_initialise().unwrap();
        let (pieces, _) = CrossSectionGraph::single_th_prefactor_helper_atoms(2, 1, false, false);
        let params = CrossSectionGraph::single_th_prefactor_helper_params(2, false);
        let raised = CrossSectionGraph::raised_pole_damper_symbols(false);
        let legacy_params = params[..params.len() - raised.len()].to_vec();
        let legacy_expression = raised
            .iter()
            .zip([1, 1, 0, 0])
            .fold(pieces.local.clone(), |expression, (symbol, value)| {
                expression.replace(*symbol).with(Atom::num(value))
            });

        for dual_shape in [None, Some(simple_n_deriv_shape(1))] {
            let current = helper(pieces.local.clone(), &params, dual_shape.clone());
            assert_eq!(current.parameter_count(), params.len());
            assert_eq!(
                threshold_helper_parameters(&current, params.clone()).unwrap(),
                params
            );
            let legacy = helper(
                legacy_expression.clone(),
                &legacy_params,
                dual_shape.clone(),
            );
            assert_eq!(legacy.parameter_count(), legacy_params.len());
            assert_eq!(
                threshold_helper_parameters(&legacy, params.clone()).unwrap(),
                legacy_params
            );
        }

        // Only trailing raised-pole inputs may be missing from a saved helper.
        let truncated = helper(params[0].clone(), &params[..3], None);
        assert!(threshold_helper_parameters(&truncated, params.clone()).is_err());
        let wider = helper(pieces.local, &params, None);
        assert!(threshold_helper_parameters(&wider, legacy_params).is_err());
    }
}
