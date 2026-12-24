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
        cross_section::{
            LUThresholdHelperKind, LUThresholdHelperLayout, params_for_derivative_order,
        },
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

/// Exports the LU threshold helpers of `kind`, each with exactly the parameters of `layout`.
///
/// # Errors
///
/// Returns an error when a helper reads other parameters, including a partial set of raised-pole
/// inputs, see [`LUThresholdHelperLayout::checked_helper_parameters`].
fn export_threshold_helpers<T: ExportAtomTo>(
    evaluators: &BTreeMap<CutCFFIndex, GenericEvaluator>,
    kind: LUThresholdHelperKind,
    layout: LUThresholdHelperLayout,
) -> Result<Vec<StandaloneIndexedGenericEvaluatorArchive<T>>> {
    evaluators
        .iter()
        .map(|(cut_cff_index, evaluator)| {
            let params = layout.checked_helper_parameters(kind, cut_cff_index, evaluator)?;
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
    layout: LUThresholdHelperLayout,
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
            .map(|helpers| export_threshold_helpers(helpers, LUThresholdHelperKind::Left, layout))
            .collect::<Result<Vec<_>>>()?,
        right_threshold_helpers: evaluators
            .threshold_helpers
            .right_thresholds
            .iter()
            .map(|helpers| export_threshold_helpers(helpers, LUThresholdHelperKind::Right, layout))
            .collect::<Result<Vec<_>>>()?,
        iterated_helpers: export_iterated_collection(
            &evaluators.threshold_helpers.iterated,
            |helpers| export_threshold_helpers(helpers, LUThresholdHelperKind::Iterated, layout),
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
                        export_counterterm(
                            evaluators,
                            self.lu_threshold_helper_layout,
                            orientation_start,
                            residue_map_id_start,
                        )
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
    use std::collections::BTreeMap;

    use symbolica::atom::Atom;
    use symbolica::evaluate::{FunctionMap, OptimizationSettings};
    use symbolica::symbol;
    use typed_index_collections::{TiVec, ti_vec};

    use super::export_threshold_helpers;
    use crate::cff::CutCFFIndex;
    use crate::initialisation::test_initialise;
    use crate::integrands::process::GenericEvaluator;
    use crate::processes::cross_section::{
        CrossSectionGraph, LUThresholdHelperKind, LUThresholdHelperLayout,
        lu_threshold_helper_dual_shape,
    };
    use crate::processes::{EvaluatorSettings, IteratedCtCollection};
    use crate::subtraction::lu_counterterm::LUThresholdHelperEvaluators;
    use crate::utils::GS;
    use crate::utils::hyperdual_utils::simple_n_deriv_shape;

    /// A helper which reads `params`; only its parameter count matters to the layout checks.
    fn helper(params: &[Atom], dual_shape: Option<Vec<Vec<usize>>>) -> GenericEvaluator {
        GenericEvaluator::new_from_raw_params(
            [params
                .iter()
                .fold(Atom::zero(), |sum, parameter| sum + parameter)],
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

    fn index(left: Option<usize>, right: Option<usize>) -> CutCFFIndex {
        CutCFFIndex {
            left_threshold_order: left,
            right_threshold_order: right,
            lu_cut_order: Some(1),
        }
    }

    /// The parameters of the intermediate development layout, which put the slopes of the
    /// simple-pole dampers before each side's h-function, on every side.
    fn intermediate_parameters(original: &[Atom]) -> Vec<Atom> {
        let slopes = [
            (
                GS.hfunction_left_th,
                "uv_damp_slope_plus_left",
                "uv_damp_slope_minus_left",
            ),
            (
                GS.hfunction_right_th,
                "uv_damp_slope_plus_right",
                "uv_damp_slope_minus_right",
            ),
        ];
        original
            .iter()
            .flat_map(|parameter| {
                let mut inserted = slopes
                    .iter()
                    .find(|(h_function, ..)| *parameter == Atom::var(*h_function))
                    .map(|(_, plus, minus)| {
                        vec![Atom::var(symbol!(*plus)), Atom::var(symbol!(*minus))]
                    })
                    .unwrap_or_default();
                inserted.push(parameter.clone());
                inserted
            })
            .collect()
    }

    /// Each layout reads exactly its parameters: the original one has no raised-pole inputs, and
    /// the divided-difference one follows them with the `2(p-1)` dampers of every side of order
    /// `p ≥ 2`. A helper reading any other number of parameters is rejected in both, including the
    /// intermediate layout and a partial set of raised-pole inputs. When every side has order two,
    /// the intermediate layout has as many inputs as the divided-difference one, so only the saved
    /// layout tag keeps such a helper from loading with misordered inputs: without it, the
    /// original layout applies and rejects it.
    #[test]
    fn threshold_helper_layouts_accept_exactly_their_complete_parameters() {
        test_initialise().unwrap();
        let cases = [
            (LUThresholdHelperKind::Left, index(Some(1), None)),
            (LUThresholdHelperKind::Left, index(Some(2), None)),
            (LUThresholdHelperKind::Right, index(None, Some(3))),
            (LUThresholdHelperKind::Iterated, index(Some(1), Some(1))),
            (LUThresholdHelperKind::Iterated, index(Some(2), Some(1))),
            (LUThresholdHelperKind::Iterated, index(Some(1), Some(2))),
            (LUThresholdHelperKind::Iterated, index(Some(2), Some(2))),
        ];
        let orders = |cut_cff_index: &CutCFFIndex| {
            [
                cut_cff_index.left_threshold_order,
                cut_cff_index.right_threshold_order,
            ]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
        };
        for (kind, cut_cff_index) in cases {
            let parameters = |layout: LUThresholdHelperLayout| {
                layout.helper_parameters(kind, &cut_cff_index).unwrap()
            };
            let original = parameters(LUThresholdHelperLayout::Original);
            let appended = parameters(LUThresholdHelperLayout::DividedDifferenceRaisedDampers);
            let raised = orders(&cut_cff_index)
                .into_iter()
                .map(|order| 2 * (order - 1))
                .sum::<usize>();
            assert_eq!(appended.len(), original.len() + raised, "{cut_cff_index:?}");
            assert_eq!(
                appended[..original.len()],
                original[..],
                "{cut_cff_index:?}"
            );
            let intermediate = intermediate_parameters(&original);
            let partial = &appended[..appended.len() - 1];

            for lu_cut_order in 1..=3 {
                let cut_cff_index = CutCFFIndex {
                    lu_cut_order: Some(lu_cut_order),
                    ..cut_cff_index
                };
                let dual_shape = lu_threshold_helper_dual_shape(lu_cut_order);
                let check = |layout: LUThresholdHelperLayout, params: &[Atom]| {
                    layout.checked_helper_parameters(
                        kind,
                        &cut_cff_index,
                        &helper(params, dual_shape.clone()),
                    )
                };
                for (layout, expected) in [
                    (LUThresholdHelperLayout::Original, &original),
                    (
                        LUThresholdHelperLayout::DividedDifferenceRaisedDampers,
                        &appended,
                    ),
                ] {
                    assert_eq!(&check(layout, expected).unwrap(), expected);
                }
                if raised > 0 {
                    assert!(check(LUThresholdHelperLayout::Original, &appended).is_err());
                    assert!(
                        check(
                            LUThresholdHelperLayout::DividedDifferenceRaisedDampers,
                            &original
                        )
                        .is_err()
                    );
                    for layout in [
                        LUThresholdHelperLayout::Original,
                        LUThresholdHelperLayout::DividedDifferenceRaisedDampers,
                    ] {
                        assert!(
                            check(layout, partial).is_err(),
                            "{cut_cff_index:?}: {layout:?}"
                        );
                    }
                }
                // Untagged states take the original layout, which rejects every intermediate
                // helper, as their slopes add inputs to every side.
                assert!(check(LUThresholdHelperLayout::Original, &intermediate).is_err());
                assert_eq!(
                    intermediate.len() == appended.len(),
                    orders(&cut_cff_index).iter().all(|&order| order == 2),
                    "{cut_cff_index:?}"
                );
            }
        }
    }

    /// Standalone export takes the parameters of the integrand's layout and rejects a helper with
    /// a partial set of raised-pole inputs instead of truncating its parameter list.
    #[test]
    fn standalone_export_rejects_partial_raised_pole_inputs() {
        test_initialise().unwrap();
        let cut_cff_index = index(Some(2), None);
        let appended = LUThresholdHelperLayout::DividedDifferenceRaisedDampers
            .helper_parameters(LUThresholdHelperKind::Left, &cut_cff_index)
            .unwrap();
        let raised = CrossSectionGraph::raised_pole_damper_params(2, false);
        let original_count = appended.len() - raised.len();
        for count in original_count + 1..appended.len() {
            let helpers = BTreeMap::from([(cut_cff_index, helper(&appended[..count], None))]);
            for layout in [
                LUThresholdHelperLayout::Original,
                LUThresholdHelperLayout::DividedDifferenceRaisedDampers,
            ] {
                let Err(error) = export_threshold_helpers::<String>(
                    &helpers,
                    LUThresholdHelperKind::Left,
                    layout,
                ) else {
                    panic!("{layout:?} exported a helper with {count} parameters");
                };
                assert!(
                    error
                        .to_string()
                        .contains(&format!("reads {count} parameters")),
                    "{error}"
                );
            }
        }
    }

    /// A helper is vectorized over the `t`-Taylor coefficients of its LU cut order. Loading a
    /// saved state and standalone export reject a helper of any other dual shape, including one
    /// whose input count divides into exactly the parameters of the layout, and a helper index
    /// without an LU cut order.
    #[test]
    fn threshold_helpers_need_the_dual_shape_of_their_lu_cut_order() {
        test_initialise().unwrap();
        let layout = LUThresholdHelperLayout::DividedDifferenceRaisedDampers;
        let kind = LUThresholdHelperKind::Left;
        let parameters = layout
            .helper_parameters(kind, &index(Some(2), None))
            .unwrap();
        let mismatches = [
            (Some(1), Some(simple_n_deriv_shape(1))),
            (Some(2), None),
            (Some(2), Some(simple_n_deriv_shape(2))),
            (Some(3), Some(simple_n_deriv_shape(1))),
            (None, None),
        ];
        for (lu_cut_order, dual_shape) in mismatches {
            let cut_cff_index = CutCFFIndex {
                lu_cut_order,
                ..index(Some(2), None)
            };
            let helpers = BTreeMap::from([(cut_cff_index, helper(&parameters, dual_shape))]);
            let expected = if lu_cut_order.is_some() {
                "dual shape"
            } else {
                "no LU cut order"
            };

            let saved = LUThresholdHelperEvaluators {
                left_thresholds: ti_vec![helpers.clone()],
                right_thresholds: TiVec::new(),
                iterated: IteratedCtCollection::new(Vec::new(), 1, 0),
            };
            let Err(error) = saved.validate_layout(layout) else {
                panic!("a saved {cut_cff_index:?} helper loaded with another dual shape");
            };
            assert!(error.to_string().contains(expected), "{error}");

            let Err(error) = export_threshold_helpers::<String>(&helpers, kind, layout) else {
                panic!("a {cut_cff_index:?} helper exported with another dual shape");
            };
            assert!(error.to_string().contains(expected), "{error}");
        }
    }
}
