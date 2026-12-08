use crate::graph::FeynmanGraph;
use crate::settings::runtime::kinematic::Externals;
use crate::settings::runtime::kinematic::improvement::ImprovementMode;
use std::{
    collections::BTreeMap,
    fs::{self},
    path::Path,
};

use color_eyre::Result;
use eyre::{Context, eyre};
use linnet::half_edge::involution::Orientation;
use rand::Rng;
use symbolica::{
    atom::{Atom, AtomCore},
    printer::PrintOptions,
    state::State,
};

use crate::{
    cff::CutCFFIndex,
    integrands::process::{
        GenericEvaluator, GenericEvaluatorFloat, ProcessIntegrandImpl,
        amplitude::{
            AmplitudeIntegrand,
            load::{
                STANDALONE_EVALUATORS_VERSION, StandaloneAmplitudeThresholdVariant,
                StandaloneComplexInput, StandaloneCutCFFIndex, StandaloneEvaluatorArchive,
                StandaloneEvaluatorStackArchive, StandaloneGenericEvaluatorArchive,
                StandaloneGraphTermArchive, StandaloneIndexedEvaluatorStackArchive,
            },
        },
        cross_section::export::export_threshold_multiplier_collection,
        validate_process_runtime_settings,
    },
    momentum::ThreeMomentum,
    momentum::sample::{LoopMomenta, MomentumSample},
    processes::{
        StandaloneDataFormat, StandaloneExportMode, StandaloneExportSettings,
        StandaloneNumericTarget, ThresholdCountertermOrigin,
    },
    utils::{ArbPrec, F, FloatLike, f128},
};

const STANDALONE_DATA_FILE: &str = "standalone_evaluators";
const STANDALONE_RUST_SCRIPT_FILE: &str = "standalone_evaluators_rust.rs";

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

fn atom_to_bytes(atom: &Atom) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    atom.as_view()
        .write(&mut out)
        .with_context(|| "Failed to write atom to standalone binary stream")?;
    Ok(out)
}

fn export_generic_evaluator<T: ExportAtomTo>(
    evaluator: &GenericEvaluator,
) -> Result<StandaloneGenericEvaluatorArchive<T>> {
    let exprs = evaluator
        .exprs
        .as_ref()
        .ok_or_else(|| {
            eyre!("Standalone export requires stored evaluator atoms (`store_atom=true`)")
        })?
        .iter()
        .map(|a| T::export_atom_to(a))
        .collect::<Result<Vec<_>>>()?;

    let additional_fn_map_entries = evaluator
        .fn_map_entries
        .iter()
        .map(|e| e.archive())
        .collect::<Result<_>>()?;

    Ok(StandaloneGenericEvaluatorArchive {
        exprs,
        additional_fn_map_entries,
        dual_shape: evaluator.dual_shape.clone(),
    })
}

pub(super) fn export_evaluator_stack<T: ExportAtomTo>(
    evaluator_stack: &crate::integrands::process::evaluators::EvaluatorStack,
    start: usize,
    residue_map_id_start: usize,
    scalar_input: Vec<StandaloneComplexInput>,
) -> Result<StandaloneEvaluatorStackArchive<T>> {
    let mult_offset = evaluator_stack
        .single_parametric
        .dual_shape
        .as_ref()
        .map_or(1, Vec::len);
    // The graph sample is scalar. Embed each exact serialized value as a constant
    // jet, as ParamBuilder::initialize_duals does, without rounding its precision.
    let representative_input = scalar_input
        .into_iter()
        .flat_map(|value| {
            std::iter::once(value).chain(std::iter::repeat_n(
                StandaloneComplexInput {
                    re: "0".to_owned(),
                    im: "0".to_owned(),
                },
                mult_offset - 1,
            ))
        })
        .collect();
    Ok(StandaloneEvaluatorStackArchive {
        explicit_orientation_sum_only: evaluator_stack.explicit_orientation_sum_only,
        production_orientation_ids: evaluator_stack
            .production_orientation_ids()
            .iter()
            .map(|id| id.0)
            .collect(),
        start,
        residue_map_id_start,
        mult_offset,
        representative_input,
        single_parametric: export_generic_evaluator(&evaluator_stack.single_parametric)?,
        iterative: evaluator_stack
            .iterative
            .as_ref()
            .map(|(eval, _)| export_generic_evaluator(eval))
            .transpose()?,
        summed_function_map: evaluator_stack
            .summed_function_map
            .as_ref()
            .map(export_generic_evaluator)
            .transpose()?,
        summed: evaluator_stack
            .summed
            .as_ref()
            .map(export_generic_evaluator)
            .transpose()?,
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
    evaluator_stacks: &BTreeMap<
        CutCFFIndex,
        crate::integrands::process::evaluators::EvaluatorStack,
    >,
    start: usize,
    residue_map_id_start: usize,
    representative_input: &[StandaloneComplexInput],
) -> Result<Vec<StandaloneIndexedEvaluatorStackArchive<T>>> {
    evaluator_stacks
        .iter()
        .map(|(cut_cff_index, evaluator_stack)| {
            Ok(StandaloneIndexedEvaluatorStackArchive {
                cut_cff_index: export_cut_cff_index(cut_cff_index),
                evaluator_stack: export_evaluator_stack(
                    evaluator_stack,
                    start,
                    residue_map_id_start,
                    representative_input.to_vec(),
                )?,
            })
        })
        .collect()
}

fn standalone_rust_script() -> String {
    include_str!("standalone_template.rs").replace(
        "use crate::integrands::process::standalone;",
        &format!(
            "mod standalone {{\n{}\n}}",
            include_str!("../standalone.rs"),
        ),
    )
}

pub trait ExportAtomTo: Sized {
    fn export_atom_to(atom: &Atom) -> Result<Self>;
}

impl ExportAtomTo for Vec<u8> {
    fn export_atom_to(atom: &Atom) -> Result<Self> {
        atom_to_bytes(atom)
    }
}

impl ExportAtomTo for String {
    fn export_atom_to(atom: &Atom) -> Result<Self> {
        Ok(atom.printer(PrintOptions::file()).to_string())
    }
}

fn serialize_representative_input<T: FloatLike>(
    values: &[spenso::algebra::complex::Complex<F<T>>],
) -> Vec<StandaloneComplexInput> {
    values
        .iter()
        .map(|value| StandaloneComplexInput {
            re: value.re.to_string(),
            im: value.im.to_string(),
        })
        .collect()
}

impl AmplitudeIntegrand {
    fn create_archive<T: ExportAtomTo, S>(
        &self,
        symbolica_state: S,
        numeric_target: StandaloneNumericTarget,
    ) -> Result<StandaloneEvaluatorArchive<S, T>> {
        if self
            .data
            .graph_terms
            .iter()
            .any(|term| !term.fermi_surfaces.is_empty())
        {
            return Err(color_eyre::eyre::eyre!(
                "Standalone evaluator export does not encode Fermi-surface localization; use the saved process state to retain its momentum maps and distribution derivatives"
            ));
        }
        let sample_inputs = match numeric_target {
            StandaloneNumericTarget::Double => self.representative_input_for::<f64>()?,
            StandaloneNumericTarget::Quad => self.representative_input_for::<f128>()?,
            StandaloneNumericTarget::Arb => self.representative_input_for::<ArbPrec>()?,
        };

        let graph_terms = self
            .data
            .graph_terms
            .iter()
            .zip(sample_inputs)
            .map(
                |(
                    term,
                    (representative_input, orientation_start, residue_map_id_start),
                )| {
                    let param_builder_params = (&term.param_builder.pairs)
                        .into_iter()
                        .flat_map(|pair| pair.params.iter())
                        .map(|a| T::export_atom_to(a))
                        .collect::<Result<Vec<_>>>()?;

                    let orientations: Vec<Vec<_>> = term
                        .orientations
                        .iter()
                        .map(|a| {
                            a.iter()
                                .map(|(_, o)| match o {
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

                    let original_integrand = term.original_integrand.iter().map(|(representation, evaluator)| {
                        Ok((representation.to_string(), export_evaluator_stack(
                            evaluator, orientation_start, residue_map_id_start,
                            representative_input.clone(),
                        )?))
                    }).collect::<Result<BTreeMap<_,_>>>()?;
                    let export_counterterm = |counterterm: &crate::subtraction::amplitude_counterterm::AmplitudeCountertermEvaluator| {
                        counterterm.evaluator_stacks.iter().map(|(representation, stacks)| {
                            Ok((representation.to_string(), export_evaluator_map(
                                stacks, orientation_start, residue_map_id_start,
                                &representative_input,
                            )?))
                        }).collect::<Result<BTreeMap<_,_>>>()
                    };
                    let threshold_counterterms = if term.threshold_counterterm.legacy_equivalent {
                        term.threshold_counterterm
                            .evaluators
                            .iter()
                            .map(export_counterterm)
                            .collect::<Result<Vec<_>>>()?
                    } else {
                        term.threshold_counterterm
                            .variant_evaluators
                            .iter()
                            .map(export_counterterm)
                            .collect::<Result<Vec<_>>>()?
                    };
                    let threshold_variants = term
                        .threshold_counterterm
                        .variant_metadata
                        .iter_enumerated()
                        .map(|(variant_id, variant)| {
                            let multiplier = variant.multiplier.as_ref();
                            StandaloneAmplitudeThresholdVariant {
                                variant_id: variant_id.0,
                                name: variant.name.clone(),
                                raised_esurface_id: term
                                    .threshold_counterterm
                                    .variant_raised_esurfaces[variant_id]
                                    .0,
                                generated: term.threshold_counterterm.variant_generated_mask
                                    [variant_id],
                                active: term.threshold_counterterm.variant_active_mask[variant_id],
                                requested_subspace: variant
                                    .requested_subspace
                                    .as_ref()
                                    .map(|edges| edges.iter().map(|edge| edge.0).collect()),
                                requested_parent_lmb: variant
                                    .requested_parent_lmb
                                    .as_ref()
                                    .map(|edges| edges.iter().map(|edge| edge.0).collect()),
                                resolved_parent_lmb: variant
                                    .resolved_parent_lmb
                                    .iter()
                                    .map(|edge| edge.0)
                                    .collect(),
                                resolved_subspace: variant
                                    .subspace
                                    .iter_basis_edges(&term.threshold_counterterm.lmbs)
                                    .map(|edge| edge.0)
                                    .collect(),
                                subspace_loop_count: variant.subspace_loop_count,
                                multiplier_expression: multiplier
                                    .map(|multiplier| multiplier.expression.clone()),
                                multiplier_symmetrize: multiplier
                                    .is_some_and(|multiplier| multiplier.symmetrize),
                                multiplier_opaque_derivatives: multiplier
                                    .is_none_or(|multiplier| multiplier.opaque_derivatives),
                                threshold_edge_sets: variant
                                    .associations
                                    .iter()
                                    .map(|association| {
                                        association
                                            .threshold_edges
                                            .iter()
                                            .map(|edge| edge.0)
                                            .collect()
                                    })
                                    .collect(),
                                explicit_associations: variant
                                    .associations
                                    .iter()
                                    .map(|association| {
                                        association.origin == ThresholdCountertermOrigin::Explicit
                                    })
                                    .collect(),
                            }
                        })
                        .collect();
                    let threshold_multipliers = term
                        .threshold_counterterm
                        .threshold_multipliers
                        .as_ref()
                        .map(export_threshold_multiplier_collection)
                        .transpose()?;

                    Ok(StandaloneGraphTermArchive {
                        graph_name: term.graph.name.clone(),
                        orientations,
                        param_builder_params,
                        fn_map_entries,
                        original_integrand,
                        threshold_counterterms,
                        threshold_counterterms_are_variants: !term
                            .threshold_counterterm
                            .legacy_equivalent,
                        threshold_variants,
                        threshold_multipliers,
                        metadata_registry: term.threshold_counterterm.metadata_registry.clone(),
                    })
                },
            )
            .collect::<Result<Vec<_>>>()?;
        Ok(StandaloneEvaluatorArchive {
            version: STANDALONE_EVALUATORS_VERSION,
            three_d_representations: self
                .data
                .three_d_representations
                .iter()
                .map(ToString::to_string)
                .collect(),
            numeric_target,
            symbolica_state,
            graph_terms,
        })
    }

    #[allow(clippy::type_complexity)]
    fn representative_input_for<T>(
        &self,
    ) -> Result<Vec<(Vec<StandaloneComplexInput>, usize, usize)>>
    where
        T: FloatLike + GenericEvaluatorFloat,
    {
        self.validate_threshold_settings()?;
        let mut externals = self.settings.kinematics.externals.clone();
        let constructor = self.get_dependent_momenta_constructor();
        let Externals::Constant {
            improvement_settings,
            ..
        } = &externals;
        if matches!(improvement_settings.mode, ImprovementMode::None) {
            externals.clear_momentum_caches();
        } else if let Some(term) = self.data.graph_terms.first() {
            let masses = term.graph.get_external_masses(&term.graph.model);
            externals.improve_and_cache(constructor, &masses, &F(self.settings.kinematics.e_cm))?;
        }

        let mut rng = rand::rng();
        let mut inputs = Vec::with_capacity(self.data.graph_terms.len());
        for t in &self.data.graph_terms {
            let imaginary =
                t.validated_imaginary_energies(&self.settings, &t.graph.get_external_signature())?;
            let loop_moms =
                LoopMomenta::from_iter(t.graph.loop_momentum_basis.loop_edges.iter().map(|_| {
                    ThreeMomentum::new(
                        F::<T>::from_f64(rng.random_range(-1.0..1.0)),
                        F::<T>::from_f64(rng.random_range(-1.0..1.0)),
                        F::<T>::from_f64(rng.random_range(-1.0..1.0)),
                    )
                }));
            let momentum_sample = MomentumSample::new(
                loop_moms,
                0,
                &externals,
                0,
                F::<T>::default().one(),
                constructor,
                None,
            )?;
            let mut p_build = t.param_builder.clone();
            p_build.bind_imaginary_energies(&imaginary);
            let input = T::get_parameters(
                &mut p_build,
                (false, false),
                &t.graph,
                &momentum_sample,
                externals.get_helicities(),
                &self.settings.additional_params(),
                None,
                None,
                None,
            );

            inputs.push((
                serialize_representative_input(input.as_slice()),
                input.orientations_start,
                input.residue_map_id_start,
            ));
        }

        Ok(inputs)
    }

    // pub(crate) fn create_archive<

    pub(crate) fn export_standalone(
        &self,
        path: impl AsRef<Path>,
        settings: &StandaloneExportSettings,
    ) -> Result<()> {
        validate_process_runtime_settings(
            &self.settings,
            self.data.explicit_orientation_sum_only,
            &self.data.three_d_representations,
            &self
                .data
                .graph_terms
                .iter()
                .filter_map(|term| term.fixed_on_shell_spatial_velocity.as_ref())
                .collect::<Vec<_>>(),
        )?;
        let mut symbolica_state = Vec::new();
        State::export(&mut symbolica_state)
            .with_context(|| "Failed to export Symbolica state for standalone evaluators")?;

        let mut standalone_path = path.as_ref().join(STANDALONE_DATA_FILE);

        match settings.format {
            StandaloneDataFormat::Binary => {
                let standalone: StandaloneEvaluatorArchive<Vec<u8>, Vec<u8>> =
                    self.create_archive(symbolica_state, settings.precision)?;
                let binary = bincode::encode_to_vec(&standalone, bincode::config::standard())?;
                standalone_path.add_extension("bin");
                fs::write(&standalone_path, binary).with_context(|| {
                    format!(
                        "Failed writing standalone evaluator binary to {}",
                        standalone_path.display()
                    )
                })?;
            }
            StandaloneDataFormat::Json => {
                let standalone: StandaloneEvaluatorArchive<(), String> =
                    self.create_archive((), settings.precision)?;
                let json = serde_json::to_vec_pretty(&standalone)?;
                standalone_path.add_extension("json");
                fs::write(&standalone_path, json).with_context(|| {
                    format!(
                        "Failed writing standalone evaluator JSON to {}",
                        standalone_path.display()
                    )
                })?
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
                        "Failed writing standalone rust-script loader to {}",
                        script_path.display()
                    )
                })?;
                make_script_executable(&script_path)?;
            }
        }

        Ok(())
    }
}

#[cfg(test)]
#[path = "standalone_template.rs"]
mod standalone_template_tests;

#[cfg(test)]
#[path = "export_tests.rs"]
mod tests;
