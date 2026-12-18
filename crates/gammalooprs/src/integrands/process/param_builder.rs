use std::borrow::Cow;
use std::collections::{BTreeSet, HashMap};
use std::fmt::Display;
use std::ops::Deref;

use bincode::de::Decoder;
use bincode::enc::Encoder;
use bincode::error::{DecodeError, EncodeError};
use bincode::{Decode, Encode};

use color_eyre::Result;
use color_eyre::eyre::{WrapErr, eyre};
use idenso::color::CS;
use idenso::{coad, cof, color_cas, color_idx};
use itertools::Itertools;
use linnet::half_edge::involution::EdgeIndex;
use spenso::algebra::algebraic_traits::{IsZero, RefZero};
use spenso::algebra::complex::Complex;
use spenso::iterators::IteratableTensor;
use spenso::network::ExecutionResult;
use spenso::network::parsing::ParseSettings;
use spenso::structure::concrete_index::ExpandedIndex;
use symbolica::evaluate::{FunctionRegistrationOptions, InliningPolicy};
use symbolica::prelude::{
    Atom, AtomCore, AtomOrView, AtomView, FunctionBuilder, FunctionMap, Indeterminate, Rational,
    ReplaceWith, Replacement, Symbol, parse_lit, symbol,
};
use tabled::Table;
use tabled::settings::Style;
use three_dimensional_reps::{MediumMode, ThermalDistributionCall};
use tracing::debug;
use tracing::warn;

use crate::GammaLoopContext;
use crate::graph::{Graph, LoopMomentumBasis};
use crate::integrands::process::amplitude::export::ExportAtomTo;
use crate::integrands::process::evaluators::axis_program::InputPhase;
use crate::integrands::process::evaluators::{InputParams, SliceMut};
use crate::model::{Model, ModelGammaLoopExt, ParameterType, UFOSymbol};
use crate::momentum::sample::ExternalIndex;
use crate::momentum::sample::{ExternalFourMomenta, MomentumSample};
use crate::momentum::{Helicity, PolType};
use crate::momentum::{PolDef, Polarization, RotationMethod, SignOrZero};
use crate::numerator::ParsingNet;
use crate::utils::hyperdual_utils::DualOrNot;
use crate::utils::symbolica_ext::LOGPRINTOPTS;
use crate::utils::tracing::StatusRenderable;
use crate::utils::{F, FloatLike, GS, PrecisionUpgradable, TENSORLIB, VarFloat, f128};

pub use super::param_value_pairs::ParamValuePairs;

pub trait SplitPolarizations {
    fn polarizations(&self) -> Vec<Atom>;
}

pub trait ParamBuilderGraph {
    fn get_external_energy_atoms(&self) -> Vec<Atom>;
    fn iter_edge_ids(&self) -> impl Iterator<Item = EdgeIndex> + '_;
    fn external_spatial_params(&self) -> Vec<Atom>;
    fn loop_mom_params(&self, lmb: &LoopMomentumBasis) -> Vec<Atom>;
    fn explicit_ose_atom(&self, edge: EdgeIndex, model: &Model) -> Atom;
    /// Expand the medium numerator weight at the requested temperature limit.
    /// Derivatives are with respect to positive on-shell energy, holding temperature,
    /// chemical potential, and orientation fixed; cyclic-chain signs belong to CFF reduction.
    /// Zero-temperature derivatives with a chemical potential require Fermi-surface
    /// localization and return an error rather than a pointwise body.
    fn explicit_thermal_distribution_atom(
        &self,
        model: &Model,
        edge: EdgeIndex,
        derivative_order: usize,
        thermal_sign: Atom,
        orientation_sign: Atom,
        limit: MediumMode,
    ) -> Result<Atom>;
    fn make_thermal_distributions_explicit(
        &self,
        model: &Model,
        atom: &Atom,
        limit: MediumMode,
        edges: impl IntoIterator<Item = EdgeIndex>,
    ) -> Result<Atom> {
        let edges = edges.into_iter().collect::<BTreeSet<_>>();
        let mut error = None;
        let explicit = atom.replace_map(|term, _, out| {
            if error.is_some() {
                return;
            }

            let AtomView::Fun(function) = term else {
                return;
            };
            if function.get_symbol() != GS.thermal_distribution {
                return;
            }
            let call = match ThermalDistributionCall::try_from(term) {
                Ok(call) => call,
                Err(parse_error) => {
                    error = Some(parse_error.into());
                    return;
                }
            };
            let ThermalDistributionCall {
                edge,
                derivative_order,
                thermal_sign,
                orientation_sign,
                ..
            } = call;
            if !edges.contains(&edge) {
                return;
            }
            match self.explicit_thermal_distribution_atom(
                model,
                edge,
                derivative_order,
                thermal_sign,
                orientation_sign,
                limit,
            ) {
                Ok(replacement) => **out = replacement,
                Err(distribution_error) => error = Some(distribution_error),
            }
        });

        match error {
            Some(error) => Err(error),
            None => Ok(explicit),
        }
    }
    fn get_ose_replacements(&self, model: &Model) -> Vec<Replacement>;
}

macro_rules! define_gamma_loop_pairs {
    ($($vis:vis $field:ident),+ $(,)?) => {
        #[derive(Clone, Default)]
        pub struct GammaLoopPairs {
            $($vis $field: ParamValuePairs,)+
            /// Axis of the complex plane which the model guarantees for each of
            /// the `model_parameters`: the declared type of a parameter, and for
            /// a coupling what its defining expression implies. Evaluators never
            /// restrict an input which the model allows to be complex, whatever
            /// value it held at generation, so a runtime update may change it
            /// freely.
            ///
            /// Derived from the model: the encoding omits it and decoding
            /// recomputes it from the context's model.
            model_parameter_phases: Vec<InputPhase>,
        }

        impl Encode for GammaLoopPairs {
            fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
                $(self.$field.encode(encoder)?;)+
                Ok(())
            }
        }

        impl<C: GammaLoopContext> Decode<C> for GammaLoopPairs {
            fn decode<D: Decoder<Context = C>>(decoder: &mut D) -> Result<Self, DecodeError> {
                let mut pairs = Self {
                    $($field: Decode::decode(decoder)?,)+
                    model_parameter_phases: Vec::new(),
                };
                pairs.refresh_model_parameter_phases(decoder.context().get_model());
                Ok(pairs)
            }
        }

        const GAMMA_LOOP_PAIR_COUNT: usize =
            <[()]>::len(&[$(define_gamma_loop_pairs!(@unit $field)),+]);

        impl IntoIterator for GammaLoopPairs {
            type Item = ParamValuePairs;
            type IntoIter = std::array::IntoIter<Self::Item, GAMMA_LOOP_PAIR_COUNT>;

            fn into_iter(self) -> Self::IntoIter {
                [$(self.$field),+].into_iter()
            }
        }

        impl<'a> IntoIterator for &'a GammaLoopPairs {
            type Item = &'a ParamValuePairs;
            type IntoIter = std::array::IntoIter<Self::Item, GAMMA_LOOP_PAIR_COUNT>;

            fn into_iter(self) -> Self::IntoIter {
                [$(&self.$field),+].into_iter()
            }
        }

        impl<'a> IntoIterator for &'a mut GammaLoopPairs {
            type Item = &'a mut ParamValuePairs;
            type IntoIter = std::array::IntoIter<Self::Item, GAMMA_LOOP_PAIR_COUNT>;

            fn into_iter(self) -> Self::IntoIter {
                [$(&mut self.$field),+].into_iter()
            }
        }
    };
    (@unit $field:ident) => {
        ()
    };
}

define_gamma_loop_pairs! {
    m_uv,
    renormalization_localization_scale,
    mu_r_sq,
    numerator_sampling_scale,
    pub(crate) residue_map_id,
    pub(crate) orientations,
    pub model_parameters,
    pub external_energies,
    external_spatial,
    pub polarizations,
    pub(crate) loop_moms_spatial,
    tstar,
    h_function_lu_cut,
    h_function_left_th,
    h_function_right_th,
    esurface_derivative_lu_cut,
    esurface_derivative_left_th,
    esurface_derivative_right_th,
    uv_damp_plus_left,
    uv_damp_minus_left,
    radius_left,
    radius_star_left,
    uv_damp_plus_right,
    uv_damp_minus_right,
    radius_right,
    radius_star_right,
    inverse_temperature,
    pub additional_params,
}

/// The external state of the polarization `pol` on leg `extid`, or `None` for scalars.
fn external_polarization<T: FloatLike>(
    pol: &PolDef,
    extid: ExternalIndex,
    ext: &ExternalFourMomenta<F<T>>,
    helicity: SignOrZero,
    rotations: &[RotationMethod],
) -> Result<Option<Polarization<Complex<F<T>>>>> {
    ext[extid]
        .external_polarization(pol.pol_type, helicity, rotations)
        .wrap_err_with(|| {
            format!(
                "invalid {} external state with helicity {} for external leg {} (edge {})",
                pol.pol_type,
                Helicity::Signed(helicity),
                extid.0,
                pol.eid.0
            )
        })
}

impl GammaLoopPairs {
    pub fn update_ranges(&mut self) -> usize {
        let mut start = 0;
        for pair in self {
            let len = pair.params.len();
            pair.value_range = start..start + len;
            start += len;
        }
        start
    }

    pub fn validate(&self) {
        debug!("Validating mu_r_sq");
        self.mu_r_sq.validate();
        debug!("Validating numerator_sampling_scale");
        self.numerator_sampling_scale.validate();
        debug!("Validating residue_map_id");
        self.residue_map_id.validate();
        debug!("Validating model_parameters");
        self.model_parameters.validate();
        debug!("Validating external_energies");
        self.external_energies.validate();
        debug!("Validating external_spatial");
        self.external_spatial.validate();
        debug!("Validating polarizations");
        self.polarizations.validate();
        debug!("Validating orientations");
        self.orientations.validate();
        debug!("Validating emr_spatial");
        self.loop_moms_spatial.validate();
        debug!("Validating tstar");
        self.tstar.validate();
        debug!("Validating h_function");
        self.h_function_lu_cut.validate();
        self.h_function_left_th.validate();
        self.h_function_right_th.validate();
        debug!("Validating derivative_at_tstar");
        self.esurface_derivative_lu_cut.validate();
        self.esurface_derivative_left_th.validate();
        self.esurface_derivative_right_th.validate();
        debug!("Validating uv_damp_plus");
        self.uv_damp_plus_left.validate();
        self.uv_damp_plus_right.validate();
        debug!("Validating uv_damp_minus");
        self.uv_damp_minus_left.validate();
        self.uv_damp_minus_right.validate();
        debug!("Validating radius");
        self.radius_left.validate();
        self.radius_right.validate();
        debug!("Validating radius_star");
        self.radius_star_left.validate();
        self.radius_star_right.validate();
        debug!("Validating inverse_temperature");
        self.inverse_temperature.validate();
    }

    pub(crate) fn new<
        'a,
        A: Into<AtomOrView<'a>>,
        G: ParamBuilderGraph + SplitPolarizations,
        T: IntoIterator<Item = A>,
    >(
        model: &Model,
        graph: &G,
        lmb: &LoopMomentumBasis,
        additional_params: T,
    ) -> (Self, usize) {
        let mut pairs = GammaLoopPairs {
            m_uv: [Atom::var(GS.m_uv_vacuum), Atom::var(GS.m_uv_expansion)]
                .into_iter()
                .collect(),
            renormalization_localization_scale: ParamValuePairs::default_from_symbol(
                GS.renormalization_localization_scale,
            ),
            mu_r_sq: ParamValuePairs::default_from_symbol(GS.mu_r_sq),
            numerator_sampling_scale: ParamValuePairs::default_from_symbol(
                GS.numerator_sampling_scale,
            ),
            residue_map_id: ParamValuePairs::default_from_symbol(GS.residue_map_id),
            tstar: ParamValuePairs::default_from_symbol(GS.rescale_star),
            radius_left: ParamValuePairs::default_from_symbol(GS.radius_left),
            radius_right: ParamValuePairs::default_from_symbol(GS.radius_right),
            radius_star_left: ParamValuePairs::default_from_symbol(GS.radius_star_left),
            radius_star_right: ParamValuePairs::default_from_symbol(GS.radius_star_right),
            h_function_lu_cut: ParamValuePairs::default_from_symbol(GS.hfunction_lu_cut),
            h_function_left_th: ParamValuePairs::default_from_symbol(GS.hfunction_left_th),
            h_function_right_th: ParamValuePairs::default_from_symbol(GS.hfunction_right_th),
            esurface_derivative_lu_cut: ParamValuePairs::default_from_symbol(GS.deta_lu_cut),
            esurface_derivative_left_th: ParamValuePairs::default_from_symbol(GS.deta_left_th),
            esurface_derivative_right_th: ParamValuePairs::default_from_symbol(GS.deta_right_th),
            uv_damp_plus_left: ParamValuePairs::default_from_symbol(GS.uv_damp_plus_left),
            uv_damp_plus_right: ParamValuePairs::default_from_symbol(GS.uv_damp_plus_right),
            uv_damp_minus_left: ParamValuePairs::default_from_symbol(GS.uv_damp_minus_left),
            uv_damp_minus_right: ParamValuePairs::default_from_symbol(GS.uv_damp_minus_right),
            inverse_temperature: ParamValuePairs::default_from_symbol(GS.inverse_temperature),
            additional_params: additional_params.into_iter().collect(),
            ..Default::default()
        };

        pairs.update_model(model);
        pairs.external_energies(graph);
        pairs.orientations(graph);
        pairs.polarizations(graph);
        pairs.external_spatial(graph);
        pairs.loop_moms_spatial(graph, lmb);

        let len = pairs.update_ranges();
        (pairs, len)
    }

    pub(crate) fn update_model(&mut self, model: &Model) {
        self.model_parameters = model.generate_params().into_iter().collect();
        self.refresh_model_parameter_phases(model);
    }

    /// Recompute which axes `model` guarantees for the current `model_parameters`.
    fn refresh_model_parameter_phases(&mut self, model: &Model) {
        let mut phases: HashMap<Atom, InputPhase> = model
            .parameters()
            .iter()
            .filter(|parameter| parameter.parameter_type == ParameterType::Real)
            .map(|parameter| (UFOSymbol::from(&parameter.name).into(), InputPhase::Real))
            .collect();
        let couplings = model
            .couplings()
            .iter()
            .map(|coupling| {
                (
                    UFOSymbol::from(&coupling.name).into(),
                    InputPhase::of_expression(coupling.expression.as_view(), &phases),
                )
            })
            .collect_vec();
        phases.extend(couplings);
        self.model_parameter_phases = self
            .model_parameters
            .params
            .iter()
            .map(|param| phases.get(param).copied().unwrap_or_default())
            .collect();
    }

    /// Axis to which evaluators built from these pairs confine the model
    /// parameter at `position` in `model_parameters`, holding `value`: the one
    /// which the model guarantees, provided that the value lies on it.
    fn model_input_phase<T: FloatLike>(
        &self,
        position: usize,
        value: &Complex<F<T>>,
    ) -> InputPhase {
        match self.model_parameter_phases.get(position) {
            None | Some(InputPhase::Real) if value.im.is_zero() => InputPhase::Real,
            Some(InputPhase::Imaginary) if value.re.is_zero() => InputPhase::Imaginary,
            _ => InputPhase::Complex,
        }
    }

    pub(crate) fn external_spatial<G: ParamBuilderGraph>(&mut self, graph: &G) {
        self.external_spatial.params = graph.external_spatial_params();
    }

    pub(crate) fn loop_moms_spatial<G: ParamBuilderGraph>(
        &mut self,
        graph: &G,
        lmb: &LoopMomentumBasis,
    ) {
        self.loop_moms_spatial.params = graph.loop_mom_params(lmb);
    }

    pub(crate) fn polarizations<G: ParamBuilderGraph + SplitPolarizations>(&mut self, graph: &G) {
        let mut params = Vec::new();

        for a in graph.polarizations() {
            match ParsingNet::try_from_view(
                a.as_view(),
                TENSORLIB.read().unwrap().deref(),
                &ParseSettings::default(),
            )
            .unwrap()
            .result_tensor(TENSORLIB.read().unwrap().deref())
            .unwrap()
            {
                ExecutionResult::One => {}
                ExecutionResult::Zero => {}
                ExecutionResult::Val(a) => {
                    for (_, value) in a.iter_flat() {
                        params.push(value.to_owned());
                    }
                }
            }
        }

        self.polarizations = params.into_iter().collect();
    }

    pub(crate) fn orientations<G: ParamBuilderGraph>(&mut self, graph: &G) {
        let mut params = Vec::new();

        for i in graph.iter_edge_ids() {
            params.push(GS.sign(i));
        }

        self.orientations.params = params;
    }

    pub(crate) fn external_energies<G: ParamBuilderGraph>(&mut self, graph: &G) {
        self.external_energies = graph.get_external_energy_atoms().into_iter().collect();
    }

    /// Return `(parameter_index, dual_component)` pairs for parameter groups
    /// that never carry non-zero hyperdual derivative components at runtime.
    pub(crate) fn constant_dual_zero_components(
        &self,
        dim: usize,
        param_count: usize,
    ) -> Vec<(usize, usize)> {
        if dim <= 1 {
            return Vec::new();
        }
        [
            &self.m_uv.value_range,
            &self.renormalization_localization_scale.value_range,
            &self.mu_r_sq.value_range,
            &self.numerator_sampling_scale.value_range,
            &self.residue_map_id.value_range,
            &self.orientations.value_range,
            &self.model_parameters.value_range,
            &self.external_energies.value_range,
            &self.external_spatial.value_range,
            &self.polarizations.value_range,
            &self.inverse_temperature.value_range,
        ]
        .into_iter()
        .flat_map(|range| range.clone())
        .filter(|&param| param < param_count)
        .flat_map(|param| (1..dim).map(move |component| (param, component)))
        .collect()
    }

    /// Return flat evaluator input indices (expanded by `dim` for dual evaluators)
    /// that are guaranteed to hold purely real values at runtime.
    ///
    /// Polarizations and `additional_params` are excluded so complex external states
    /// and arbitrary test inputs keep full complex arithmetic. A model parameter
    /// is included only when the model guarantees that it is real and its
    /// initialized value in `base_values` has zero imaginary part: complex-typed
    /// parameters such as CKM entries, and couplings which depend on them, may
    /// become complex at runtime. Derivative components of every model parameter are statically
    /// zero for `dim > 1`.
    pub(crate) fn real_param_indices(
        &self,
        dim: usize,
        param_count: usize,
        base_values: Option<&[Complex<F<f64>>]>,
    ) -> Vec<usize> {
        let mut indices = Vec::new();
        let always_real_ranges = [
            &self.m_uv.value_range,
            &self.renormalization_localization_scale.value_range,
            &self.mu_r_sq.value_range,
            &self.numerator_sampling_scale.value_range,
            &self.residue_map_id.value_range,
            &self.orientations.value_range,
            &self.external_energies.value_range,
            &self.external_spatial.value_range,
            &self.loop_moms_spatial.value_range,
            &self.tstar.value_range,
            &self.h_function_lu_cut.value_range,
            &self.h_function_left_th.value_range,
            &self.h_function_right_th.value_range,
            &self.esurface_derivative_lu_cut.value_range,
            &self.esurface_derivative_left_th.value_range,
            &self.esurface_derivative_right_th.value_range,
            &self.uv_damp_plus_left.value_range,
            &self.uv_damp_minus_left.value_range,
            &self.radius_left.value_range,
            &self.radius_star_left.value_range,
            &self.uv_damp_plus_right.value_range,
            &self.uv_damp_minus_right.value_range,
            &self.radius_right.value_range,
            &self.radius_star_right.value_range,
            &self.inverse_temperature.value_range,
        ];
        for range in always_real_ranges {
            for param in range.clone() {
                if param < param_count {
                    indices.extend(param * dim..(param + 1) * dim);
                }
            }
        }
        for (position, param) in self.model_parameters.value_range.clone().enumerate() {
            if param >= param_count {
                continue;
            }
            if base_values
                .and_then(|vals| vals.get(param))
                .is_some_and(|value| self.model_input_phase(position, value) == InputPhase::Real)
            {
                indices.extend(param * dim..(param + 1) * dim);
            } else if dim > 1 {
                indices.extend((param * dim + 1)..(param + 1) * dim);
            }
        }
        indices.sort_unstable();
        indices.dedup();
        indices
    }

    /// Axis of every parameter, in evaluator input order. Real inputs are those
    /// of [`Self::real_param_indices`]; a coupling proportional to `i` is confined
    /// to the imaginary axis under the same conditions.
    fn input_phases(
        &self,
        param_count: usize,
        base_values: Option<&[Complex<F<f64>>]>,
    ) -> Vec<InputPhase> {
        let mut phases = vec![InputPhase::Complex; param_count];
        for real in self.real_param_indices(1, param_count, base_values) {
            phases[real] = InputPhase::Real;
        }
        for square in self.mu_r_sq.value_range.clone() {
            if let Some(phase) = phases.get_mut(square) {
                *phase = InputPhase::NonNegative;
            }
        }
        for (position, param) in self.model_parameters.value_range.clone().enumerate() {
            if let Some(phase) = phases.get_mut(param)
                && let Some(value) = base_values.and_then(|values| values.get(param))
            {
                *phase = self.model_input_phase(position, value);
            }
        }
        phases
    }

    pub(crate) fn add_external_four_mom_impl<T: FloatLike>(
        &self,
        ext: &ExternalFourMomenta<F<T>>,
        values: &mut [Complex<F<T>>],
        multiplicative_offset: usize,
    ) {
        let mut e_start = self.external_energies.value_range.start * multiplicative_offset;
        let mut s_start = self.external_spatial.value_range.start * multiplicative_offset;

        for e in ext {
            values[e_start] = Complex::new_re(e.temporal.value.clone());
            e_start += multiplicative_offset;
            for c in &e.spatial {
                values[s_start] = Complex::new_re(c.clone());
                s_start += multiplicative_offset;
            }
        }

        debug_assert_eq!(
            e_start,
            self.external_energies.value_range.end * multiplicative_offset
        );
        debug_assert_eq!(
            s_start,
            self.external_spatial.value_range.end * multiplicative_offset
        );
    }

    pub(crate) fn add_additional_params<T: FloatLike>(
        &self,
        additional_params: &[F<T>],
        values: &mut [Complex<F<T>>],
        multiplicative_offset: usize,
    ) {
        let mut start = self.additional_params.value_range.start * multiplicative_offset;

        for p in additional_params {
            values[start] = Complex::new_re(p.clone());
            start += multiplicative_offset;
        }

        debug_assert_eq!(
            start,
            self.additional_params.value_range.end * multiplicative_offset,
            "Not filled up additional params"
        );
    }

    /// Evaluate the external polarizations, transported through the rotations
    /// applied to `ext`; an invalid external state is an error naming its leg.
    pub(crate) fn polarizations_values<T: FloatLike>(
        &self,
        graph: &Graph,
        ext: &ExternalFourMomenta<F<T>>,
        rotations: &[RotationMethod],
        helicities: &[Helicity],
        // values: &mut [Complex<F<T>>],
    ) -> Result<Vec<Complex<F<T>>>> {
        // let p_start = self.polarizations.value_range.start;
        // let mut p_shift = 0;
        let mut values = Vec::with_capacity(self.polarizations.value_range.len());

        for (p, _) in &graph.polarizations {
            let extid = graph.loop_momentum_basis.ext_from(p.eid).unwrap();
            let Helicity::Signed(hel) = helicities[extid.0] else {
                panic!("Polarization has invalid helicity type: {:?}", p.pol_type)
            };

            let Some(pol) = external_polarization(p, extid, ext, hel, rotations)? else {
                continue;
            };

            for val in pol.tensor.data.into_iter() {
                // info!("{}:{}", self.polarizations.params[p_shift], val);
                values.push(val);
            }
        }
        Ok(values)
    }

    /// Evaluate the external polarizations of a sample, in its rotated frame.
    fn sample_polarizations_values<T: FloatLike>(
        &self,
        graph: &Graph,
        sample: &MomentumSample<T>,
        helicities: &[Helicity],
    ) -> Vec<Complex<F<T>>> {
        self.polarizations_values(
            graph,
            sample.external_moms(),
            &sample.sample.external_rotations,
            helicities,
        )
        .expect("warm-up rejects invalid external states before sampling")
    }

    pub(crate) fn warn_zero_polarizations<T: FloatLike>(
        &self,
        graph: &Graph,
        ext: &ExternalFourMomenta<F<T>>,
        helicities: &[Helicity],
    ) -> Result<()> {
        for (p, atom) in &graph.polarizations {
            if p.pol_type == PolType::Scalar {
                continue;
            }
            let Some(extid) = graph.loop_momentum_basis.ext_from(p.eid) else {
                continue;
            };
            let Helicity::Signed(hel) = helicities[extid.0] else {
                continue;
            };
            let Some(pol) = external_polarization(p, extid, ext, hel, &[])? else {
                continue;
            };
            if pol.tensor.data.iter().all(|c| c.is_zero()) {
                warn!(
                    "Polarization {} for edge {} (external index {}, param: {}) \
                     evaluates to the zero vector/spinor at the warm-up kinematics. \
                     Check that the helicity and momentum configuration are physical.",
                    p.pol_type, p.eid.0, extid.0, atom
                );
            }
        }
        Ok(())
    }

    pub(crate) fn left_threshold_params<T: FloatLike>(
        &self,
        threshold_params: &ThresholdParams<T>,
        values: &mut [Complex<F<T>>],
    ) {
        self.write_dual_or_not_param(
            &threshold_params.radius,
            self.radius_left.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.radius_star,
            self.radius_star_left.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.esurface_derivative,
            self.esurface_derivative_left_th.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.uv_damp_plus,
            self.uv_damp_plus_left.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.uv_damp_minus,
            self.uv_damp_minus_left.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.h_function,
            self.h_function_left_th.value_range.start,
            values,
        );
    }

    pub(crate) fn right_threshold_params<T: FloatLike>(
        &self,
        threshold_params: &ThresholdParams<T>,
        values: &mut [Complex<F<T>>],
    ) {
        self.write_dual_or_not_param(
            &threshold_params.radius,
            self.radius_right.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.radius_star,
            self.radius_star_right.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.esurface_derivative,
            self.esurface_derivative_right_th.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.uv_damp_plus,
            self.uv_damp_plus_right.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.uv_damp_minus,
            self.uv_damp_minus_right.value_range.start,
            values,
        );
        self.write_dual_or_not_param(
            &threshold_params.h_function,
            self.h_function_right_th.value_range.start,
            values,
        );
    }

    fn write_dual_or_not_param<T: FloatLike>(
        &self,
        value: &DualOrNot<F<T>>,
        start: usize,
        values: &mut [Complex<F<T>>],
    ) {
        match value {
            DualOrNot::Dual(dual) => {
                let multiplicative_offset = dual.values.len();
                values[start * multiplicative_offset..]
                    .iter_mut()
                    .zip(dual.values.iter())
                    .for_each(|(slot, dual_value)| *slot = Complex::new_re(dual_value.clone()));
            }
            DualOrNot::NonDual(non_dual) => {
                values[start] = Complex::new_re(non_dual.clone());
            }
        }
    }

    pub(crate) fn lu_params<T: FloatLike>(
        &self,
        lu_params: &LUParams<T>,
        values: &mut [Complex<F<T>>],
    ) {
        match (&lu_params.tstar, &lu_params.h_function) {
            (DualOrNot::Dual(tstar), DualOrNot::Dual(h_function)) => {
                let multiplicative_offset = tstar.values.len();

                values[self.tstar.value_range.start * multiplicative_offset..]
                    .iter_mut()
                    .zip(tstar.values.iter())
                    .for_each(|(v, t)| *v = Complex::new_re(t.clone()));

                values[self.h_function_lu_cut.value_range.start * multiplicative_offset..]
                    .iter_mut()
                    .zip(h_function.values.iter())
                    .for_each(|(v, h)| *v = Complex::new_re(h.clone()));
            }
            (DualOrNot::NonDual(tstar), DualOrNot::NonDual(h_function)) => {
                values[self.tstar.value_range.start] = Complex::new_re(tstar.clone());
                values[self.h_function_lu_cut.value_range.start] =
                    Complex::new_re(h_function.clone());
            }
            _ => {
                unreachable!("LU params must both be dual or non-dual");
            }
        }
    }
}

#[derive(Clone)]
pub struct ParamCache<T: FloatLike> {
    cache: [Option<Vec<Complex<F<T>>>>; 64],
    len: usize,
}

impl<T: FloatLike> ParamCache<T> {
    /// Number of most recent keys kept.
    pub(crate) const CAPACITY: usize = 64;

    pub fn get(&self, key: usize) -> Option<&Vec<Complex<F<T>>>> {
        if key >= self.len || self.len - key > Self::CAPACITY {
            None
        } else {
            self.cache[key % Self::CAPACITY].as_ref()
        }
    }

    pub fn checked_push(&mut self, key: usize, value: Vec<Complex<F<T>>>) {
        debug_assert_eq!(self.len, key);
        self.cache[self.len % Self::CAPACITY] = Some(value);
        self.len += 1;
    }
}

impl<T: FloatLike> Default for ParamCache<T> {
    fn default() -> Self {
        Self {
            cache: [const { None }; 64],
            len: 0,
        }
    }
}

impl<T: FloatLike + Encode> Encode for ParamCache<T> {
    fn encode<E: bincode::enc::Encoder>(
        &self,
        _encoder: &mut E,
    ) -> Result<(), bincode::error::EncodeError> {
        Ok(())
    }
}

impl<C, T: FloatLike + Decode<C>> Decode<C> for ParamCache<T> {
    fn decode<D: bincode::de::Decoder>(
        _decoder: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        Ok(Self::default())
    }
}

#[derive(Clone)]
pub struct ParamBuilder<T: FloatLike = f64> {
    pub(crate) medium_mode: MediumMode,
    pub values: Vec<Vec<Complex<F<T>>>>,
    pub pairs: GammaLoopPairs,
    pub polarization_cache: ParamCache<T>,

    pub reps: Vec<FnMapEntry>,
    // pub eager_const_map: HashMap<Atom, Complex<F<T>>>,
    // pub eager_fn_map:
    /// Runtime registration cache rebuilt from `reps`; hash-map iteration order
    /// must not affect persisted data or the integrand resume fingerprint.
    pub fn_map: FunctionMap,
}

impl<T: FloatLike + Encode> Encode for ParamBuilder<T> {
    fn encode<E: Encoder>(&self, encoder: &mut E) -> Result<(), EncodeError> {
        (
            &self.medium_mode,
            &self.values,
            &self.pairs,
            &self.polarization_cache,
            &self.reps,
        )
            .encode(encoder)
    }
}

impl<C: GammaLoopContext, T: FloatLike + Decode<C>> Decode<C> for ParamBuilder<T> {
    fn decode<D: bincode::de::Decoder<Context = C>>(
        decoder: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        let medium_mode = Decode::decode(decoder)?;
        let values = Decode::decode(decoder)?;
        let pairs = Decode::decode(decoder)?;
        let polarization_cache = Decode::decode(decoder)?;
        let reps: Vec<FnMapEntry> = Decode::decode(decoder)?;
        // The authoritative entries recreate formal arguments in the imported
        // Symbolica state; a serialized FunctionMap could retain stale inline IDs.
        let mut fn_map = FunctionMap::new();
        for entry in &reps {
            entry
                .register(&mut fn_map)
                .map_err(bincode::error::DecodeError::OtherString)?;
        }
        Ok(Self {
            medium_mode,
            values,
            pairs,
            polarization_cache,
            reps,
            fn_map,
        })
    }
}

#[derive(Clone, bincode_trait_derive::Encode, Debug, PartialEq, Eq, Hash)]
pub struct FnMapEntry<E = Atom> {
    pub lhs: Atom,
    pub rhs: E,
    pub args: Vec<Indeterminate>,
    pub tags: Vec<Atom>,
    pub inlining: InliningPolicy,
    pub is_alias: bool,
}

impl<C: GammaLoopContext, E: Decode<C>> Decode<C> for FnMapEntry<E> {
    fn decode<D: bincode::de::Decoder<Context = C>>(
        decoder: &mut D,
    ) -> Result<Self, bincode::error::DecodeError> {
        let lhs = Decode::decode(decoder)?;
        let rhs = Decode::decode(decoder)?;
        let args: Vec<Indeterminate> = Decode::decode(decoder)?;
        // The Symbol/Atom is remapped on import; Indeterminate's inline symbol
        // cache is not. Recreate the formal from its remapped representation.
        let args = args
            .into_iter()
            .map(|arg| Indeterminate::try_from(Atom::from(arg)))
            .collect::<Result<Vec<_>, _>>()
            .map_err(bincode::error::DecodeError::OtherString)?;
        Ok(Self {
            lhs,
            rhs,
            args,
            tags: Decode::decode(decoder)?,
            inlining: Decode::decode(decoder)?,
            is_alias: Decode::decode(decoder)?,
        })
    }
}

pub type SerializedFnMapEntry<T> = (T, T, Vec<T>, Vec<T>, InliningPolicy, bool);

/// Retained numerator functions keep their tensor interface until component lowering.
pub type NumeratorDefinition =
    FnMapEntry<idenso::tensor::SymbolicTensor<spenso::structure::IndexedStructure>>;

impl<E> FnMapEntry<E> {
    pub fn with_rhs<T>(&self, rhs: T) -> FnMapEntry<T> {
        FnMapEntry {
            lhs: self.lhs.clone(),
            rhs,
            args: self.args.clone(),
            tags: self.tags.clone(),
            inlining: self.inlining,
            is_alias: self.is_alias,
        }
    }
}

impl NumeratorDefinition {
    /// Materialize a replacement only for consumers requesting an explicit expression.
    pub fn replacement(&self) -> Replacement {
        let cooking = idenso::CookSettings::indices()
            .with_mode(idenso::CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        self.with_rhs(cooking.uncook(self.rhs.expression().as_view()))
            .replacement()
    }
}

impl TryFrom<FnMapEntry> for NumeratorDefinition {
    type Error = eyre::Report;

    fn try_from(entry: FnMapEntry) -> Result<Self, Self::Error> {
        let cooking = idenso::CookSettings::indices()
            .with_mode(idenso::CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let tensor =
            idenso::tensor::SymbolicTensor::infer_indexed(cooking.try_cook(entry.rhs.as_view())?)?;
        Ok(entry.with_rhs(tensor))
    }
}

impl FnMapEntry {
    /// Keep registration policy and caller-scope aliases intact when rebuilding a map.
    pub fn register(&self, fn_map: &mut FunctionMap) -> Result<(), String> {
        if self.is_alias {
            if !self.args.is_empty() || self.inlining != InliningPolicy::Always {
                return Err(
                    "Caller-scope aliases require no formal arguments and Always inlining".into(),
                );
            }
            return fn_map
                .add_aliases([(self.lhs.clone(), self.rhs.clone())])
                .map_err(|error| error.to_string());
        }
        let name = match self.lhs.as_view() {
            AtomView::Fun(function) => function.get_symbol(),
            AtomView::Var(variable) if self.tags.is_empty() => variable.get_symbol(),
            _ => return Err("Function definitions require a symbol or function call".into()),
        };
        fn_map
            .add_tagged_function_with_options(
                name,
                self.tags.clone(),
                self.args.clone(),
                self.rhs.clone(),
                FunctionRegistrationOptions::new().inlining(self.inlining),
            )
            .map_err(|error| error.to_string())
    }

    pub fn replacement(&self) -> Replacement {
        let mut rhs = self.rhs.clone();
        let mut lhs = self.lhs.clone();

        for (i, a) in self.args.iter().enumerate() {
            let arg = Atom::from(a.clone()).to_pattern();
            lhs = lhs
                .replace(&arg)
                .allow_new_wildcards_on_rhs(true)
                .with(symbol!(&format!("arg{}_", i)));
            rhs = rhs
                .replace(&arg)
                .allow_new_wildcards_on_rhs(true)
                .with(symbol!(&format!("arg{}_", i)));
        }
        Replacement::new(lhs.to_pattern(), rhs)
    }

    pub fn archive<T: ExportAtomTo>(&self) -> Result<SerializedFnMapEntry<T>> {
        Ok((
            T::export_atom_to(&self.lhs)?,
            T::export_atom_to(&self.rhs)?,
            self.tags
                .iter()
                .map(|t| T::export_atom_to(t))
                .collect::<Result<Vec<_>>>()?,
            self.args
                .iter()
                .map(|t| T::export_atom_to(&Atom::from(t.clone())))
                .collect::<Result<Vec<_>>>()?,
            self.inlining,
            self.is_alias,
        ))
    }
}

impl<T: FloatLike> Default for ParamBuilder<T> {
    fn default() -> Self {
        Self::new_empty()
    }
}

#[derive(Clone)]
pub struct ThresholdParams<T: FloatLike> {
    pub radius: DualOrNot<F<T>>,
    pub radius_star: DualOrNot<F<T>>,
    pub esurface_derivative: DualOrNot<F<T>>,
    pub uv_damp_plus: DualOrNot<F<T>>,
    pub uv_damp_minus: DualOrNot<F<T>>,
    /// `Δ·∂_Δ` of `uv_damp_plus`, which localizes raised threshold poles.
    pub uv_damp_slope_plus: DualOrNot<F<T>>,
    /// `Δ·∂_Δ` of `uv_damp_minus`, which localizes raised threshold poles.
    pub uv_damp_slope_minus: DualOrNot<F<T>>,
    pub h_function: DualOrNot<F<T>>,
}

#[derive(Clone)]
pub struct LUParams<T: FloatLike> {
    pub tstar: DualOrNot<F<T>>,
    pub h_function: DualOrNot<F<T>>,
}

pub trait UpdateAndGetParams<T: FloatLike> {
    #[allow(clippy::too_many_arguments)]
    fn update_emr_and_get_params<'a>(
        &'a mut self,
        cache: (bool, bool),
        sample: &'a MomentumSample<T>,
        graph: &'a Graph,
        helicities: &[Helicity],
        additional_params: &[F<T>],
        left_threshold_params: Option<&ThresholdParams<T>>,
        right_threshold_params: Option<&ThresholdParams<T>>,
        lu_params: Option<&LUParams<T>>,
    ) -> InputParams<'a, T>;
}

impl ParamBuilder<f64> {
    /// Axis of the complex plane to which each parameter is confined, in the
    /// order in which evaluators built from this builder receive them.
    pub(crate) fn input_phases(&self) -> Vec<InputPhase> {
        let param_count = (&self.pairs)
            .into_iter()
            .map(|pair| pair.params.len())
            .sum();
        self.pairs
            .input_phases(param_count, self.values.first().map(Vec::as_slice))
    }
}

impl UpdateAndGetParams<f64> for ParamBuilder<f64> {
    #[allow(clippy::too_many_arguments)]
    fn update_emr_and_get_params<'a>(
        &'a mut self,
        cache: (bool, bool),
        sample: &'a MomentumSample<f64>,
        graph: &'a Graph,
        helicities: &[Helicity],
        additional_params: &[F<f64>],
        left_threshold_params: Option<&ThresholdParams<f64>>,
        right_threshold_params: Option<&ThresholdParams<f64>>,
        lu_params: Option<&LUParams<f64>>,
    ) -> InputParams<'a, f64> {
        let multiplicative_offset = if let Some(dual_loops) = &sample.sample.dual_loop_moms {
            dual_loops.first().unwrap().px.values.len()
        } else {
            1
        };

        let value_index = multiplicative_offset - 1;

        let loop_moms_start =
            self.pairs.loop_moms_spatial.value_range.start * multiplicative_offset;

        let flattened_loop_momenta = if let Some(dual_loop_moms) = &sample.sample.dual_loop_moms {
            dual_loop_moms
                .iter()
                .flat_map(|mom| {
                    vec![
                        mom.px.values.clone(),
                        mom.py.values.clone(),
                        mom.pz.values.clone(),
                    ]
                    .into_iter()
                    .flatten()
                })
                .collect_vec()
        } else {
            sample
                .loop_moms()
                .iter()
                .flat_map(|mom| vec![mom.px, mom.py, mom.pz].into_iter())
                .collect_vec()
        };

        self.values[value_index][loop_moms_start..]
            .iter_mut()
            .zip(flattened_loop_momenta)
            .for_each(|(value, loop_mom_component)| *value = Complex::new_re(loop_mom_component));

        self.pairs.add_additional_params(
            additional_params,
            &mut self.values[value_index],
            multiplicative_offset,
        );

        self.add_external_four_mom(sample.external_moms(), multiplicative_offset);

        // parse!("s").evaluator(fn_map, params, optimization_settings).unwrap().

        self.polarizations_values(cache, graph, sample, helicities, multiplicative_offset);

        if let Some(threshold_params) = left_threshold_params {
            self.pairs
                .left_threshold_params(threshold_params, &mut self.values[value_index]);
        }

        if let Some(threshold_params) = right_threshold_params {
            self.pairs
                .right_threshold_params(threshold_params, &mut self.values[value_index]);
        }

        if let Some(lu_params) = lu_params {
            self.pairs
                .lu_params(lu_params, &mut self.values[value_index]);
        }

        InputParams {
            values: SliceMut::Borrowed(&mut self.values[value_index]),
            multiplicative_offset,
            residue_map_id_start: self.pairs.residue_map_id.value_range.start,
            orientations_start: self.pairs.orientations.value_range.start,
        }
    }
}

impl UpdateAndGetParams<f128> for ParamBuilder<f64> {
    #[allow(clippy::too_many_arguments)]
    fn update_emr_and_get_params<'a>(
        &'a mut self,
        _cache: (bool, bool),
        sample: &MomentumSample<f128>,
        graph: &Graph,
        helicities: &[Helicity],
        additional_params: &[F<f128>],
        left_threshold_params: Option<&ThresholdParams<f128>>,
        right_threshold_params: Option<&ThresholdParams<f128>>,
        lu_params: Option<&LUParams<f128>>,
    ) -> InputParams<'a, f128> {
        let multiplicative_offset = if let Some(dual_loops) = &sample.sample.dual_loop_moms {
            dual_loops.first().unwrap().px.values.len()
        } else {
            1
        };

        let value_index = multiplicative_offset - 1;

        let loop_mom_start = self.pairs.loop_moms_spatial.value_range.start * multiplicative_offset;

        let mut values = self.higher(value_index);

        let flattened_loop_momenta = if let Some(dual_loop_moms) = &sample.sample.dual_loop_moms {
            dual_loop_moms
                .iter()
                .flat_map(|mom| {
                    vec![
                        mom.px.values.clone(),
                        mom.py.values.clone(),
                        mom.pz.values.clone(),
                    ]
                    .into_iter()
                    .flatten()
                })
                .collect_vec()
        } else {
            sample
                .loop_moms()
                .clone()
                .into_iter()
                .flat_map(|mom| vec![mom.px, mom.py, mom.pz])
                .collect_vec()
        };

        values[loop_mom_start..]
            .iter_mut()
            .zip(flattened_loop_momenta)
            .for_each(|(value, loop_mom_component)| *value = Complex::new_re(loop_mom_component));

        self.pairs
            .add_additional_params(additional_params, &mut values, multiplicative_offset);

        self.pairs.add_external_four_mom_impl(
            sample.external_moms(),
            &mut values,
            multiplicative_offset,
        );

        let polarization_values = self
            .pairs
            .sample_polarizations_values(graph, sample, helicities);

        let mut polarization_start =
            self.pairs.polarizations.value_range.start * multiplicative_offset;

        for val in polarization_values {
            values[polarization_start] = val;
            polarization_start += multiplicative_offset;
        }

        if let Some(threshold_params) = left_threshold_params {
            self.pairs
                .left_threshold_params(threshold_params, &mut values);
        }

        if let Some(threshold_params) = right_threshold_params {
            self.pairs
                .right_threshold_params(threshold_params, &mut values);
        }

        if let Some(lu_params) = lu_params {
            self.pairs.lu_params(lu_params, &mut values);
        }
        InputParams {
            values: SliceMut::Owned(values),
            multiplicative_offset,
            residue_map_id_start: self.pairs.residue_map_id.value_range.start,
            orientations_start: self.pairs.orientations.value_range.start,
        }
    }
}

impl<const N: u32> UpdateAndGetParams<VarFloat<N>> for ParamBuilder<f64>
where
    VarFloat<N>: FloatLike,
{
    #[allow(clippy::too_many_arguments)]
    fn update_emr_and_get_params<'a>(
        &'a mut self,
        _cache: (bool, bool),
        sample: &MomentumSample<VarFloat<N>>,
        graph: &Graph,
        helicities: &[Helicity],
        additional_params: &[F<VarFloat<N>>],
        left_threshold_params: Option<&ThresholdParams<VarFloat<N>>>,
        right_threshold_params: Option<&ThresholdParams<VarFloat<N>>>,
        lu_params: Option<&LUParams<VarFloat<N>>>,
    ) -> InputParams<'a, VarFloat<N>> {
        let multiplicative_offset = if let Some(dual_loops) = &sample.sample.dual_loop_moms {
            dual_loops.first().unwrap().px.values.len()
        } else {
            1
        };

        let value_index = multiplicative_offset - 1;

        let loop_mom_start = self.pairs.loop_moms_spatial.value_range.start * multiplicative_offset;

        let mut values: Vec<Complex<F<VarFloat<N>>>> = self.values[value_index]
            .iter()
            .map(|value| {
                Complex::new(
                    F::<VarFloat<N>>::from_ff64(value.re),
                    F::<VarFloat<N>>::from_ff64(value.im),
                )
            })
            .collect();

        let flattened_loop_momenta = if let Some(dual_loop_moms) = &sample.sample.dual_loop_moms {
            dual_loop_moms
                .iter()
                .flat_map(|mom| {
                    vec![
                        mom.px.values.clone(),
                        mom.py.values.clone(),
                        mom.pz.values.clone(),
                    ]
                    .into_iter()
                    .flatten()
                })
                .collect_vec()
        } else {
            sample
                .loop_moms()
                .clone()
                .into_iter()
                .flat_map(|mom| vec![mom.px, mom.py, mom.pz])
                .collect_vec()
        };

        values[loop_mom_start..]
            .iter_mut()
            .zip(flattened_loop_momenta)
            .for_each(|(value, loop_mom_component)| *value = Complex::new_re(loop_mom_component));

        self.pairs
            .add_additional_params(additional_params, &mut values, multiplicative_offset);

        self.pairs.add_external_four_mom_impl(
            sample.external_moms(),
            &mut values,
            multiplicative_offset,
        );

        let polarization_values = self
            .pairs
            .sample_polarizations_values(graph, sample, helicities);

        let mut polarization_start =
            self.pairs.polarizations.value_range.start * multiplicative_offset;

        for val in polarization_values {
            values[polarization_start] = val;
            polarization_start += multiplicative_offset;
        }

        if let Some(threshold_params) = left_threshold_params {
            self.pairs
                .left_threshold_params(threshold_params, &mut values);
        }

        if let Some(threshold_params) = right_threshold_params {
            self.pairs
                .right_threshold_params(threshold_params, &mut values);
        }

        if let Some(lu_params) = lu_params {
            self.pairs.lu_params(lu_params, &mut values);
        }
        InputParams {
            values: SliceMut::Owned(values),
            multiplicative_offset,
            residue_map_id_start: self.pairs.residue_map_id.value_range.start,
            orientations_start: self.pairs.orientations.value_range.start,
        }
    }
}

impl<T: FloatLike> ParamBuilder<T>
where
    T::Higher: FloatLike,
    T::Lower: FloatLike,
{
    fn higher(&self, value_index: usize) -> Vec<Complex<F<T::Higher>>> {
        self.values[value_index]
            .iter()
            .map(|v| v.higher())
            .collect()
    }
    // fn lower(&self) -> Vec<Complex<F<T::Lower>>> {
    //     self.values.iter().map(|v| v.lower()).collect()
    // }
}

impl<T: FloatLike> ParamBuilder<T> {
    pub fn model_values(&self) -> &[Complex<F<T>>] {
        let range = self.pairs.model_parameters.value_range.clone();
        &self.values[0][range]
    }
    pub fn validate(&self) {
        self.pairs.validate();
    }

    pub fn add_tagged_function<A: Into<Indeterminate> + Clone>(
        &mut self,
        name: Symbol,
        tags: Vec<Atom>,
        _rename: String,
        args: Vec<A>,
        body: Atom,
    ) -> Result<(), String> {
        let args = args.into_iter().map(|a| a.into()).collect_vec();
        let atom_args = args.iter().map(|a| Atom::from(a.clone())).collect_vec();
        self.add_function_entry(FnMapEntry {
            lhs: FunctionBuilder::new(name)
                .add_args(&tags)
                .add_args(&atom_args)
                .finish(),
            rhs: body,
            tags,
            args,
            inlining: InliningPolicy::Always,
            is_alias: false,
        })
    }

    pub fn add_function_entry(&mut self, entry: FnMapEntry) -> Result<(), String> {
        entry.register(&mut self.fn_map)?;
        self.reps.push(entry);
        Ok(())
    }

    pub fn add_function<A: Into<Indeterminate> + Clone>(
        &mut self,
        name: Symbol,
        args: Vec<A>,
        body: Atom,
    ) -> Result<(), String> {
        self.add_tagged_function(name, Vec::new(), String::new(), args, body)
    }

    pub fn initialize_duals(&mut self, max_dual_size: usize) {
        if max_dual_size <= self.values.len() {
            return;
        }

        let Some(base_values) = self.values.first().cloned() else {
            debug_assert_eq!(max_dual_size, 0);
            return;
        };

        let mut dual_values = ((self.values.len() + 1)..=max_dual_size)
            .map(|dual_size| {
                base_values
                    .clone()
                    .into_iter()
                    .flat_map(move |value| {
                        let mut constant_dual_values = vec![value.clone()];
                        for _ in 1..dual_size {
                            constant_dual_values.push(value.ref_zero());
                        }
                        constant_dual_values
                    })
                    .collect()
            })
            .collect();
        self.values.append(&mut dual_values);
        debug!("Initialized dual values up to size {}", self.values.len());

        for values in self.values.iter() {
            debug!("values at dual size: ");
            debug!("len: {}", values.len());
        }
    }

    pub fn add_constant(&mut self, key: Atom, value: symbolica::domains::float::Complex<Rational>) {
        self.add_function_entry(FnMapEntry {
            lhs: key,
            rhs: Atom::num(value),
            tags: vec![],
            args: vec![],
            inlining: InliningPolicy::Always,
            is_alias: true,
        })
        .expect("failed to add constant to function map");
    }

    pub(crate) fn new_empty() -> Self {
        Self {
            medium_mode: MediumMode::Vacuum,
            polarization_cache: ParamCache::default(),

            fn_map: FunctionMap::default(),
            pairs: GammaLoopPairs::default(),
            values: Vec::new(),
            reps: Vec::new(),
        }
    }

    pub(crate) fn new<
        'a,
        A: Into<AtomOrView<'a>>,
        P: IntoIterator<Item = A>,
        G: ParamBuilderGraph + SplitPolarizations,
    >(
        graph: &G,
        model: &Model,
        lmb: &LoopMomentumBasis,
        additional_params: P,
    ) -> Result<Self> {
        let (pairs, len) = GammaLoopPairs::new(model, graph, lmb, additional_params);

        let mut new = Self {
            pairs,
            ..Default::default()
        };

        let arg = symbol!("argument");
        for wrapper in [GS.tree_denom_wrapper, GS.thermal_weight_wrapper] {
            new.add_function(wrapper, vec![arg], Atom::var(arg))
                .unwrap();
        }
        // Compile the energy definition once at the evaluator boundary. The
        // integrand keeps a semantic function with visible momentum dependence.
        let invariant = symbol!("energy_invariant");
        new.add_function(
            GS.on_shell_energy,
            vec![symbol!("on_shell_energy_owner"), invariant],
            Atom::var(invariant).pow((1, 2)),
        )
        .unwrap();

        let lmb_ose_replacements = graph
            .iter_edge_ids()
            .filter(|edge_id| {
                lmb.edge_signatures[*edge_id]
                    .internal
                    .iter()
                    .any(|sign| sign.is_sign())
            })
            .map(|edge_id| {
                Replacement::new(
                    GS.ose(edge_id).to_pattern(),
                    graph.explicit_ose_atom(edge_id, model).to_pattern(),
                )
            });

        for replacement in graph
            .get_ose_replacements(model)
            .into_iter()
            .chain(lmb_ose_replacements)
            .unique_by(|replacement| replacement.pat.to_atom())
        {
            let lhs = replacement.pat.to_atom().unwrap();
            let rhs = match replacement.rhs {
                ReplaceWith::Pattern(pattern) => pattern.yield_owned().to_atom().unwrap(),
                ReplaceWith::Map(_) => unreachable!("OSE replacements should be symbolic"),
            };

            let AtomView::Fun(function) = lhs.as_view() else {
                unreachable!("OSE replacements should have function patterns")
            };
            new.add_tagged_function::<Symbol>(
                function.get_symbol(),
                function.iter().map(|arg| arg.to_owned()).collect(),
                lhs.to_string(),
                vec![],
                rhs,
            )
            .unwrap();
        }

        for (edge_id, signature) in lmb.edge_signatures.iter() {
            // if !lmb.loop_edges.contains(&edge_id) {
            let start = if signature.internal.iter().any(|sign| sign.is_sign()) {
                //has loop mom->is a non-tree edge -> energy is OSE-> no need for Q(0) rep
                1
            } else {
                0
            };
            for i in start..4 {
                new.add_tagged_function::<Symbol>(
                    GS.emr_mom,
                    vec![
                        Atom::num(edge_id.0 as i64),
                        Atom::from(ExpandedIndex::from_iter([i])),
                    ],
                    format!("Q({edge_id}, {i})"),
                    vec![],
                    lmb.loop_atom(
                        edge_id,
                        GS.emr_mom,
                        &[Atom::from(ExpandedIndex::from_iter([i]))],
                        true,
                    ) + lmb.ext_atom(
                        edge_id,
                        GS.emr_mom,
                        &[Atom::from(ExpandedIndex::from_iter([i]))],
                        true,
                    ),
                )
                .unwrap();
            }
        }

        new.add_function(
            GS.broadcasting_sqrt,
            vec![symbol!("x")],
            parse_lit!(sqrt(x)),
        )
        .unwrap();
        new.add_function(
            GS.localizing_integrand,
            vec![symbol!("x")],
            symbol!("x").to_atom(),
        )
        .unwrap();
        // For real x, theta(x) is exactly zero for x < 0 and one up to roundoff
        // for x > 0. At x = 0 it is undefined (NaN): no arbitrary boundary
        // value, such as 1/2, is assigned at the Fermi surface.
        new.add_function(
            GS.heaviside,
            vec![symbol!("x")],
            parse_lit!((abs(x) + x) / (2 * abs(x))),
        )
        .unwrap();

        // new.fn_map.add_conditional(GS.orientation_if);
        new.add_constant(color_cas!(2, cof!(3)), Rational::new(4, 3).into());
        new.add_constant(color_cas!(2, coad!(8)), Rational::new(3, 1).into());
        new.add_constant(CS.nc.into(), Rational::new(3, 1).into());
        new.add_constant(color_idx!(2, cof!(3)), Rational::new(1, 2).into());

        new.values = vec![vec![Complex::new_re(F(T::from_f64(0.))); len]];
        new.initialize_model_values(model)?;
        //panic!();
        Ok(new)
    }

    #[inline]
    pub(crate) fn m_uv_value(&mut self, m_uv: Complex<F<T>>) {
        debug_assert!(self.pairs.m_uv.value_range.len() == 2);

        for (index, values) in self.values.iter_mut().enumerate() {
            let multiplicative_offset = index + 1;
            let mut start = self.pairs.m_uv.value_range.start * multiplicative_offset;
            for _ in self.pairs.m_uv.value_range.clone() {
                values[start] = m_uv.clone();
                start += multiplicative_offset;
            }
            debug_assert_eq!(
                start,
                self.pairs.m_uv.value_range.end * multiplicative_offset,
                "Not filled up UV mass params"
            );
        }
    }
    #[inline]
    pub(crate) fn renormalization_localization_scale_value(&mut self, l: Complex<F<T>>) {
        debug_assert!(
            self.pairs
                .renormalization_localization_scale
                .value_range
                .len()
                == 1
        );

        for (index, values) in self.values.iter_mut().enumerate() {
            let multiplicative_offset = index + 1;
            values[self
                .pairs
                .renormalization_localization_scale
                .value_range
                .start
                * multiplicative_offset] = l.clone();
        }
    }

    pub(crate) fn mu_r_sq_value(&mut self, mu_r_sq: Complex<F<T>>) {
        debug_assert!(self.pairs.mu_r_sq.value_range.len() == 1);

        for (index, values) in self.values.iter_mut().enumerate() {
            let multiplicative_offset = index + 1;
            values[self.pairs.mu_r_sq.value_range.start * multiplicative_offset] = mu_r_sq.clone();
        }
    }

    pub(crate) fn numerator_sampling_scale_value(
        &mut self,
        numerator_sampling_scale: Complex<F<T>>,
    ) {
        debug_assert!(self.pairs.numerator_sampling_scale.value_range.len() == 1);

        for (index, values) in self.values.iter_mut().enumerate() {
            let multiplicative_offset = index + 1;
            values[self.pairs.numerator_sampling_scale.value_range.start * multiplicative_offset] =
                numerator_sampling_scale.clone();
        }
    }

    pub(crate) fn inverse_temperature_value(&mut self, inverse_temperature: Complex<F<T>>) {
        debug_assert!(self.pairs.inverse_temperature.value_range.len() == 1);
        for (index, values) in self.values.iter_mut().enumerate() {
            let multiplicative_offset = index + 1;
            values[self.pairs.inverse_temperature.value_range.start * multiplicative_offset] =
                inverse_temperature.clone();
        }
    }

    /// Check that `model` has a value for every model parameter this builder reads.
    pub fn ensure_model_values(&self, model: &Model) -> Result<()> {
        self.required_model_values(model).map(drop)
    }

    /// Refresh model-dependent parameter slots while preserving the builder's graph layout.
    ///
    /// Evaluators built from this builder treat a model parameter that the model
    /// guarantees to be real, and whose value has a zero imaginary part, as a
    /// real input. Likewise a coupling proportional to `i` is an imaginary input.
    /// Such a parameter therefore cannot leave its axis: the update fails without
    /// changing any slot, and the state must be regenerated with the complex
    /// value. Complex-typed parameters, and couplings which depend on them, may
    /// change freely.
    pub fn update_model_values(&mut self, model: &Model) -> Result<()> {
        let required_values = self.required_model_values(model)?;
        if let Some(current) = self.values.first() {
            let range = self.pairs.model_parameters.value_range.clone();
            for (position, ((param, old), new)) in self
                .pairs
                .model_parameters
                .params
                .iter()
                .zip_eq(&current[range])
                .zip_eq(&required_values)
                .enumerate()
            {
                let phase = self.pairs.model_input_phase(position, old);
                let (axis, leaves_axis) = match phase {
                    InputPhase::Real | InputPhase::NonNegative => ("real", !new.im.is_zero()),
                    InputPhase::Imaginary => ("imaginary", !new.re.is_zero()),
                    InputPhase::Complex => continue,
                };
                if leaves_axis {
                    return Err(eyre!(
                        "Model parameter {param} was {axis} when this builder's evaluators were \
                         generated, which treat it as a {axis} input; its new value {new} is \
                         complex. Regenerate the state with the complex value."
                    ));
                }
            }
        }
        self.overwrite_model_values(required_values);
        Ok(())
    }

    /// Fill the model-dependent parameter slots without the real-parameter guard
    /// of [`Self::update_model_values`].
    ///
    /// Use this only for a builder whose values feed no evaluator compiled with
    /// real model inputs: a fresh builder, a scratch copy, bare-graph
    /// validation, or mass evaluators that accept complex values. A builder
    /// that backs such compiled evaluators must use
    /// [`Self::update_model_values`], which rejects a real parameter turning
    /// complex.
    pub fn initialize_model_values(&mut self, model: &Model) -> Result<()> {
        let required_values = self.required_model_values(model)?;
        self.overwrite_model_values(required_values);
        Ok(())
    }

    fn overwrite_model_values(&mut self, required_values: Vec<Complex<F<T>>>) {
        for (value, position) in required_values
            .into_iter()
            .zip_eq(self.pairs.model_parameters.value_range.clone())
        {
            for (value_index, values) in self.values.iter_mut().enumerate() {
                values[position * (value_index + 1)] = value.clone();
            }
        }
    }

    /// The values of the model parameters this builder reads, in its order.
    fn required_model_values(&self, model: &Model) -> Result<Vec<Complex<F<T>>>> {
        // Importing symbols can change model iteration order. The evaluator
        // still expects the parameter order recorded in this builder.
        let model_values: HashMap<Atom, Complex<F<T>>> = model
            .couplings()
            .iter()
            .filter_map(|coupling| {
                coupling.value.map(|value| {
                    (
                        Atom::from(UFOSymbol::from(&coupling.name)),
                        Complex::new(
                            F::<T>::from_ff64(F::<f64>(value.re)),
                            F::<T>::from_ff64(F::<f64>(value.im)),
                        ),
                    )
                })
            })
            .chain(model.parameters().iter().filter_map(|parameter| {
                parameter.value.map(|value| {
                    (
                        Atom::from(UFOSymbol::from(&parameter.name)),
                        Complex::new(
                            F::<T>::from_ff64(F::<f64>(value.re)),
                            F::<T>::from_ff64(F::<f64>(value.im)),
                        ),
                    )
                })
            }))
            .collect();
        self.pairs
            .model_parameters
            .params
            .iter()
            .map(|param| {
                model_values.get(param).cloned().ok_or_else(|| {
                    color_eyre::eyre::eyre!(
                        "Model parameter {param} has no value in model {}",
                        model.name()
                    )
                })
            })
            .collect()
    }

    pub(crate) fn add_external_four_mom(
        &mut self,
        ext: &ExternalFourMomenta<F<T>>,
        multiplicative_offset: usize,
    ) {
        let value_index = multiplicative_offset - 1;
        self.pairs.add_external_four_mom_impl(
            ext,
            &mut self.values[value_index],
            multiplicative_offset,
        );
    }

    pub(crate) fn add_external_four_mom_all_derivatives(
        &mut self,
        ext: &ExternalFourMomenta<F<T>>,
    ) {
        for value_index in 0..self.values.len() {
            let multiplicative_offset = value_index + 1;
            self.pairs.add_external_four_mom_impl(
                ext,
                &mut self.values[value_index],
                multiplicative_offset,
            );
        }
    }

    pub(crate) fn polarizations_values(
        &mut self,
        (cache, debug_cache): (bool, bool),
        graph: &Graph,
        sample: &MomentumSample<T>,
        helicities: &[Helicity],
        multiplicative_offset: usize,
    ) {
        let cache_id = sample.sample.external_mom_cache_id;
        let base_cache_id = sample.sample.external_mom_base_cache_id;
        let value_index = multiplicative_offset - 1;

        // Validate cache consistency
        if cache_id < base_cache_id {
            warn!(
                "WARNING: Cache ID inconsistency detected! current={}, base={}",
                cache_id, base_cache_id
            );
        }

        // Compute expected polarizations for debug search
        let expected_pols = if debug_cache {
            Some(
                self.pairs
                    .sample_polarizations_values(graph, sample, helicities),
            )
        } else {
            None
        };

        // Try to get from cache first
        let pols = if let Some(v) = self.polarization_cache.get(cache_id) {
            debug!(
                "Cache HIT for external_cache_id={} (base={})",
                cache_id, base_cache_id
            );

            // Validate cached values in debug mode
            if let Some(ref expected) = expected_pols {
                debug_assert_eq!(
                    v, expected,
                    "Cached polarizations don't match computed values for cache_id={}",
                    cache_id
                );
            }

            if !cache {
                let mut polarization_start =
                    self.pairs.polarizations.value_range.start * multiplicative_offset;

                for pol_value in v {
                    self.values[value_index][polarization_start] = pol_value.clone();
                    polarization_start += multiplicative_offset;
                }
                return;
            }
            v
        } else {
            debug!(
                "Cache MISS for external_cache_id={} (base={})",
                cache_id, base_cache_id
            );

            // DEBUG: Search entire cache for matching polarizations to detect missed hits
            if debug_cache
                && cache
                && let Some(ref expected) = expected_pols
            {
                self.debug_search_cache_for_matching_polarizations(
                    expected,
                    cache_id,
                    base_cache_id,
                    sample.external_moms(),
                );
            }

            if !cache {
                let computed_pols = expected_pols.unwrap_or_else(|| {
                    self.pairs
                        .sample_polarizations_values(graph, sample, helicities)
                });

                let mut polarization_start =
                    self.pairs.polarizations.value_range.start * multiplicative_offset;

                for pol_value in &computed_pols {
                    // debug!(
                    //     "Setting polarization value at cache_id={}: {}, polarization_index={}, polarization_start={}",
                    //     cache_id, pol_value, value_index, polarization_start
                    // );
                    self.values[value_index][polarization_start] = pol_value.clone();
                    polarization_start += multiplicative_offset;
                }

                return;
            }

            // Compute and cache new polarizations
            let computed_pols = expected_pols.unwrap_or_else(|| {
                self.pairs
                    .sample_polarizations_values(graph, sample, helicities)
            });

            self.polarization_cache
                .checked_push(cache_id, computed_pols);
            debug!("Cached new polarizations for cache_id={}", cache_id);

            self.polarization_cache.get(cache_id).unwrap()
        };

        let mut polarization_start =
            self.pairs.polarizations.value_range.start * multiplicative_offset;

        for pol_value in pols {
            // debug!(
            //     "Setting polarization value at cache_id={}: {}, polarization_index={}, polarization_start={}",
            //     cache_id, pol_value, value_index, polarization_start
            // );
            self.values[value_index][polarization_start] = pol_value.clone();
            polarization_start += multiplicative_offset;
        }
    }

    /// Debug function to search cache for matching polarizations to detect missed cache hits
    fn debug_search_cache_for_matching_polarizations(
        &self,
        expected_pols: &[Complex<F<T>>],
        current_cache_id: usize,
        base_cache_id: usize,
        external_moms: &ExternalFourMomenta<F<T>>,
    ) {
        let tolerance = F::<T>::from_f64(1e-12);
        let mut found_matches = Vec::new();

        // Search through all possible cache IDs that could contain our polarizations
        let max_search_id = std::cmp::max(current_cache_id + 10, self.polarization_cache.len);

        for search_id in 0..max_search_id {
            if let Some(cached_pols) = self.polarization_cache.get(search_id)
                && cached_pols.len() == expected_pols.len()
            {
                let matches =
                    cached_pols
                        .iter()
                        .zip(expected_pols.iter())
                        .all(|(cached, expected)| {
                            (&cached.re - &expected.re).abs() < tolerance
                                && (&cached.im - &expected.im).abs() < tolerance
                        });

                if matches {
                    found_matches.push(search_id);
                }
            }
        }

        if !found_matches.is_empty() {
            warn!(
                "🔍 DEBUG CACHE SEARCH: Found {} matching polarization(s) in cache but using cache_id={}!",
                found_matches.len(),
                current_cache_id
            );
            warn!(
                "   ⚠️  MISSED CACHE HITS: Found identical polarizations at cache_id(s): {:?}",
                found_matches
            );
            warn!(
                "   📊 Current: cache_id={}, base_cache_id={}",
                current_cache_id, base_cache_id
            );

            // Provide actionable debugging information
            if found_matches.contains(&base_cache_id) {
                warn!(
                    "   💡 HINT: Base cache_id {} has matching polarizations. You should call revert_to_base_external_cache_id()!",
                    base_cache_id
                );
            }

            // Check if any found matches are close to base_cache_id (indicating related configurations)
            let related_ids: Vec<_> = found_matches
                .iter()
                .filter(|&&id| id >= base_cache_id && id <= base_cache_id + 20)
                .collect();

            if !related_ids.is_empty() {
                warn!(
                    "   🔗 RELATED IDs: Cache IDs {:?} are related to base_id {} and contain identical polarizations",
                    related_ids, base_cache_id
                );
            }

            // Log external momentum info for debugging
            debug!(
                "   🔍 External momenta: [{:.6}, {:.6}, {:.6}, {:.6}] (first external)",
                external_moms
                    .first()
                    .map_or(&F::from_f64(0.0), |m| &m.temporal.value),
                external_moms
                    .first()
                    .map_or(&F::from_f64(0.0), |m| &m.spatial.px),
                external_moms
                    .first()
                    .map_or(&F::from_f64(0.0), |m| &m.spatial.py),
                external_moms
                    .first()
                    .map_or(&F::from_f64(0.0), |m| &m.spatial.pz),
            );
        } else {
            // Only log this in very verbose debug mode
            if std::env::var("GAMMALOOP_DEBUG_CACHE_VERBOSE").is_ok() {
                debug!(
                    "🔍 DEBUG CACHE SEARCH: No matching polarizations found in cache (searched {} entries). This is a genuine cache miss.",
                    max_search_id
                );
            }
        }
    }

    /// Debug function that's available in release mode for critical cache analysis
    #[allow(dead_code)]
    fn analyze_cache_efficiency(&self, sample: &MomentumSample<T>) -> CacheAnalysisResult<T> {
        let mut analysis = CacheAnalysisResult::<T> {
            _phantom: std::marker::PhantomData,
            total_entries: self.polarization_cache.len,
            current_cache_id: sample.sample.external_mom_cache_id,
            base_cache_id: sample.sample.external_mom_base_cache_id,
            entries_since_base: sample
                .sample
                .external_mom_cache_id
                .saturating_sub(sample.sample.external_mom_base_cache_id),
            potential_reuses: 0,
            cache_span: 0,
        };

        // Calculate cache span (range of used cache IDs)
        if self.polarization_cache.len > 0 {
            analysis.cache_span = std::cmp::min(64, self.polarization_cache.len);
        }

        // Estimate potential reuses based on pattern
        if analysis.entries_since_base > 0 {
            // If we're far from base, there might be reuse opportunities
            analysis.potential_reuses = analysis.entries_since_base.saturating_sub(1);
        }

        analysis
    }

    pub fn table(&self) -> Table {
        let mut table = tabled::builder::Builder::new();

        for FnMapEntry { lhs, rhs, .. } in &self.reps {
            table.push_record(vec![
                lhs.printer(LOGPRINTOPTS.clone()).to_string(),
                rhs.printer(LOGPRINTOPTS.clone()).to_string(),
            ]);
        }

        for i in &self.pairs {
            for (p, v) in i.params.iter().zip(i.value_range.clone()) {
                table.push_record(vec![
                    p.printer(LOGPRINTOPTS.clone()).to_string().to_string(),
                    self.values[0][v].to_string(),
                    format!("{}", v),
                ]);
            }
        }

        table.build()
    }

    pub fn table_with_value_index(&self, value_index: usize) -> Table {
        let mut table = tabled::builder::Builder::new();

        let multiplicative_offset = value_index + 1;

        for FnMapEntry { lhs, rhs, .. } in &self.reps {
            table.push_record(vec![
                lhs.printer(LOGPRINTOPTS.clone()).to_string(),
                rhs.printer(LOGPRINTOPTS.clone()).to_string(),
            ]);
        }

        for i in &self.pairs {
            for (p, v) in i.params.iter().zip(i.value_range.clone()) {
                table.push_record(vec![
                    p.printer(LOGPRINTOPTS.clone()).to_string().to_string(),
                    format!(
                        "{:?}",
                        &self.values[value_index]
                            [v * multiplicative_offset..(v + 1) * multiplicative_offset]
                    ),
                    format!("{}", v),
                ]);
            }
        }

        table.build()
    }
}

impl<T: FloatLike> StatusRenderable for ParamBuilder<T> {
    fn status_json(&self) -> serde_json::Value {
        let mut map = serde_json::Map::new();

        for FnMapEntry { lhs, rhs, .. } in &self.reps {
            map.insert(lhs.to_canonical_string(), rhs.to_canonical_string().into());
        }

        for pairs in &self.pairs {
            for (param, value) in pairs.params.iter().zip(pairs.value_range.clone()) {
                map.insert(
                    param.to_canonical_string(),
                    serde_json::to_value(&self.values[value]).unwrap(),
                );
            }
        }

        serde_json::Value::Object(map)
    }
    fn status_pretty(&self) -> Cow<'_, str> {
        format!("\n{}", self).into()
    }
}

impl<T: FloatLike> Display for ParamBuilder<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.table().with(Style::rounded()).to_string().fmt(f)
    }
}

#[cfg(test)]
mod tests {
    use crate::GammaLoopContextContainer;
    use std::io::Cursor;
    use std::sync::Arc;

    use bincode::config;
    use symbolica::state::State;

    use super::*;
    use crate::dot;
    use crate::initialisation::test_initialise;
    use crate::model::InputParamCard;
    use crate::momentum::FourMomentum;
    use crate::momentum::sample::{BareMomentumSample, LoopMomenta};
    use crate::utils::{ArbPrec, SamplingFloat, load_generic_model};
    use crate::uv::uv_graph::UVE;

    #[test]
    fn polarization_cache_keeps_the_latest_64_absolute_keys() {
        let mut cache = ParamCache::<f64>::default();
        assert!(cache.get(0).is_none());
        assert!(cache.get(usize::MAX).is_none());

        for key in 0..130 {
            let value = vec![Complex::new(F(key as f64), F(0.0))];
            cache.checked_push(key, value.clone());
            assert_eq!(cache.get(key), Some(&value));
            assert_eq!(cache.len, key + 1);
            assert_eq!(cache.cache.iter().flatten().count(), (key + 1).min(64));

            let first_key = (key + 1).saturating_sub(64);
            for retained_key in first_key..=key {
                assert_eq!(
                    cache.get(retained_key),
                    Some(&vec![Complex::new(F(retained_key as f64), F(0.0))]),
                );
            }
            if first_key > 0 {
                assert!(cache.get(first_key - 1).is_none());
            }
            assert!(cache.get(key + 1).is_none());
            assert!(cache.get(usize::MAX).is_none());
        }
    }

    #[test]
    fn invalid_external_state_is_an_error_naming_its_leg() {
        let ext: ExternalFourMomenta<F<f64>> = vec![
            FourMomentum::from_args(F(4.0), F(0.0), F(0.0), F(0.0)),
            FourMomentum::from_args(F(1.0), F(0.0), F(0.0), F(2.0)),
        ]
        .into();
        let epsilon = |eid| PolDef {
            pol_type: PolType::Epsilon,
            eid: EdgeIndex(eid),
        };
        let rest =
            external_polarization(&epsilon(2), ExternalIndex(0), &ext, SignOrZero::Zero, &[])
                .unwrap()
                .unwrap();
        assert_eq!(
            rest.tensor.data,
            [0.0, 0.0, 0.0, 1.0].map(|x| Complex::new_re(F(x)))
        );
        // After a quarter turn about x the rest axis +z has become -y.
        let rotated = external_polarization(
            &epsilon(2),
            ExternalIndex(0),
            &ext,
            SignOrZero::Zero,
            &[RotationMethod::Pi2X],
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            rotated.tensor.data,
            [0.0, 0.0, -1.0, 0.0].map(|x| Complex::new_re(F(x)))
        );
        let error =
            external_polarization(&epsilon(3), ExternalIndex(1), &ext, SignOrZero::Zero, &[])
                .unwrap_err();
        assert!(
            format!("{error}").contains("external leg 1 (edge 3)"),
            "{error:?}"
        );
        let u = PolDef {
            pol_type: PolType::U,
            eid: EdgeIndex(3),
        };
        assert!(external_polarization(&u, ExternalIndex(0), &ext, SignOrZero::Zero, &[]).is_err());
    }

    #[test]
    fn polarization_cache_looks_up_absolute_keys_without_overflow() {
        let first_key = usize::MAX - 65;
        let mut cache = ParamCache::<f64> {
            len: first_key,
            ..Default::default()
        };
        for value in 0..64 {
            cache.checked_push(
                first_key + value,
                vec![Complex::new(F(value as f64), F(0.0))],
            );
        }
        for value in 0..64 {
            assert_eq!(
                cache.get(first_key + value),
                Some(&vec![Complex::new(F(value as f64), F(0.0))]),
            );
        }
        assert!(cache.get(first_key - 1).is_none());
        assert!(cache.get(usize::MAX - 1).is_none());
        assert!(cache.get(usize::MAX).is_none());

        let value = vec![Complex::new(F(64.0), F(0.0))];
        cache.checked_push(usize::MAX - 1, value.clone());
        assert!(cache.get(first_key).is_none());
        assert_eq!(cache.get(usize::MAX - 1), Some(&value));
        assert!(cache.get(usize::MAX).is_none());
        assert_eq!(cache.len, usize::MAX);
        assert_eq!(cache.cache.iter().flatten().count(), 64);
    }

    #[test]
    fn model_values_follow_saved_names_in_all_derivative_buffers() {
        test_initialise().unwrap();
        let mass = UFOSymbol::from("slot_order_mass");
        let coupling = UFOSymbol::from("slot_order_coupling");
        let zero = UFOSymbol::zero();
        let make_model = |mass_value: f64, coupling_value: Complex<f64>| {
            let definition = serde_json::json!({
                "name": "slot_order", "restriction": null, "orders": [],
                "particles": [], "propagators": [], "lorentz_structures": [],
                "vertex_rules": [],
                "parameters": [
                    {"name":"slot_order_mass", "nature":"external", "parameter_type":"real",
                     "lhablock":null, "lhacode":null, "expression":null, "value":[mass_value,0.0]},
                    {"name":"ZERO", "nature":"external", "parameter_type":"real",
                     "lhablock":null, "lhacode":null, "expression":null, "value":[0.0,0.0]}
                ],
                "couplings": [{"name":"slot_order_coupling", "expression":"1", "orders":[],
                    "value":[coupling_value.re,coupling_value.im]}]
            });
            Model::from_json(&definition.to_string()).unwrap()
        };
        let model = make_model(17.0, Complex::new(2.0, 3.0));

        let mut builder = ParamBuilder::<f64>::new_empty();
        builder.pairs.model_parameters = ParamValuePairs {
            value_range: 2..5,
            params: vec![mass.into(), zero.into(), coupling.into()],
        };
        assert_ne!(
            builder.pairs.model_parameters.params,
            model.generate_params()
        );
        let sentinel = Complex::new(F(-123.0), F(456.0));
        builder.values = vec![vec![sentinel; 7]];
        builder.initialize_duals(3);
        for values in &mut builder.values {
            values.fill(sentinel);
        }

        for (mass_value, coupling_value) in [
            (17.0, Complex::new(2.0, 3.0)),
            (29.0, Complex::new(5.0, -7.0)),
        ] {
            let model = make_model(mass_value, coupling_value);
            builder.update_model_values(&model).unwrap();
            for (buffer_index, values) in builder.values.iter().enumerate() {
                let stride = buffer_index + 1;
                for (position, value) in values.iter().enumerate() {
                    let expected = if position == 2 * stride {
                        Complex::new_re(F(mass_value))
                    } else if position == 3 * stride {
                        Complex::new_re(F(0.0))
                    } else if position == 4 * stride {
                        coupling_value.map(F)
                    } else {
                        sentinel
                    };
                    assert_eq!(*value, expected, "buffer {buffer_index}, slot {position}");
                }
            }
        }
    }

    #[test]
    fn function_entry_roundtrip_preserves_policy_and_alias_scope() {
        let x = Atom::var(symbol!("entry_roundtrip::x"));
        let global = Atom::var(symbol!("entry_roundtrip::global"));
        let alias = symbol!("entry_roundtrip::alias").call_args([Atom::num(0)]);
        let function = symbol!("entry_roundtrip::function");
        for inlining in [InliningPolicy::Always, InliningPolicy::Never] {
            let entries = vec![
                FnMapEntry {
                    lhs: alias.clone(),
                    rhs: x.pow(2),
                    args: vec![],
                    tags: vec![Atom::num(0)],
                    inlining: InliningPolicy::Always,
                    is_alias: true,
                },
                FnMapEntry {
                    lhs: function.call_args([Atom::num(7), x.clone()]),
                    rhs: &alias + &global,
                    args: vec![x.clone().try_into().unwrap()],
                    tags: vec![Atom::num(7)],
                    inlining,
                    is_alias: false,
                },
            ];
            let encoded = bincode::encode_to_vec(&entries, config::standard()).unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(state), None).unwrap();
            let model = load_generic_model("scalars");
            let (restored, consumed): (Vec<FnMapEntry>, _) =
                bincode::decode_from_slice_with_context(
                    &encoded,
                    config::standard(),
                    GammaLoopContextContainer {
                        state_map: &state_map,
                        model: &Arc::new(model.clone()),
                    },
                )
                .unwrap();
            assert_eq!(consumed, encoded.len());
            assert_eq!(restored, entries);
            let mut builder = ParamBuilder::<f64>::new_empty();
            for entry in restored {
                builder.add_function_entry(entry).unwrap();
            }
            assert_eq!(builder.reps, entries);
            assert!(builder.add_function_entry(entries[1].clone()).is_err());
            assert_eq!(builder.reps.len(), 2);
            let encoded_builder = bincode::encode_to_vec(&builder, config::standard()).unwrap();
            // Cache contents are not authoritative. Loading must reconstruct
            // every retained definition from its recorded entries.
            builder.fn_map = FunctionMap::new();
            assert_eq!(
                bincode::encode_to_vec(&builder, config::standard()).unwrap(),
                encoded_builder,
            );
            let (builder, consumed): (ParamBuilder<f64>, _) =
                bincode::decode_from_slice_with_context(
                    &encoded_builder,
                    config::standard(),
                    GammaLoopContextContainer {
                        state_map: &state_map,
                        model: &Arc::new(model.clone()),
                    },
                )
                .unwrap();
            assert_eq!(consumed, encoded_builder.len());
            assert_eq!(builder.reps, entries);
            assert_eq!(
                bincode::encode_to_vec(&builder, config::standard()).unwrap(),
                encoded_builder,
            );
            let root = function.call_args([Atom::num(7), Atom::num(2)])
                + function.call_args([Atom::num(7), Atom::num(3)]);
            let mut evaluator = root
                .evaluator(&[global.clone(), x.clone()])
                .function_map(builder.fn_map)
                .horner_iterations(1)
                .build()
                .unwrap()
                .map_coeff(&|c| {
                    symbolica::domains::float::Complex::new(c.re.to_f64(), c.im.to_f64())
                });
            assert_eq!(
                evaluator.export_instructions().sub_evaluators.len(),
                usize::from(inlining == InliningPolicy::Never)
            );
            assert_eq!(
                evaluator.evaluate_single(&[
                    symbolica::domains::float::Complex::new(10.0, 0.0),
                    symbolica::domains::float::Complex::new(11.0, 0.0),
                ]),
                symbolica::domains::float::Complex::new(33.0, 0.0)
            );
        }
    }

    #[test]
    fn initialize_duals_extends_value_buffers_by_requested_size() {
        let mut param_builder = ParamBuilder::<f64>::new_empty();
        param_builder.values = vec![vec![
            Complex::new_re(F(1.0_f64)),
            Complex::new_re(F(2.0_f64)),
        ]];

        param_builder.initialize_duals(4);

        assert_eq!(param_builder.values.len(), 4);
        assert_eq!(param_builder.values[0].len(), 2);
        assert_eq!(param_builder.values[1].len(), 4);
        assert_eq!(param_builder.values[2].len(), 6);
        assert_eq!(param_builder.values[3].len(), 8);
        assert_eq!(
            param_builder.values[3],
            vec![
                Complex::new_re(F(1.0_f64)),
                Complex::new_re(F(0.0_f64)),
                Complex::new_re(F(0.0_f64)),
                Complex::new_re(F(0.0_f64)),
                Complex::new_re(F(2.0_f64)),
                Complex::new_re(F(0.0_f64)),
                Complex::new_re(F(0.0_f64)),
                Complex::new_re(F(0.0_f64)),
            ]
        );

        param_builder.initialize_duals(4);
        assert_eq!(param_builder.values.len(), 4);
    }

    #[test]
    fn model_parameter_refresh_fails_without_changing_slots() {
        test_initialise().unwrap();
        let mut model = load_generic_model("sm");
        let mut builder = ParamBuilder::<f64>::new_empty();
        builder.pairs.model_parameters = ParamValuePairs {
            params: vec![
                Atom::from(UFOSymbol::from(model.get_parameter("MT").name.as_str())),
                Atom::from(UFOSymbol::from(model.get_parameter("aS").name.as_str())),
            ],
            value_range: 0..2,
        };
        builder.values = vec![
            vec![Complex::new_re(F(3.0)), Complex::new_re(F(5.0))],
            vec![
                Complex::new_re(F(3.0)),
                Complex::new_re(F(7.0)),
                Complex::new_re(F(5.0)),
                Complex::new_re(F(11.0)),
            ],
        ];
        let previous = builder.values.clone();
        let mut definition: serde_json::Value =
            serde_json::from_str(&model.to_json().unwrap()).unwrap();
        for parameter in definition["parameters"].as_array_mut().unwrap() {
            match parameter["name"].as_str() {
                Some("MT") => parameter["value"] = serde_json::json!([13.0, 0.0]),
                Some("aS") => {
                    // A validated external parameter always has a value. An
                    // unevaluated internal parameter exercises the same missing
                    // slot without constructing an invalid model.
                    parameter["nature"] = serde_json::json!("internal");
                    parameter["expression"] = serde_json::json!("17");
                    parameter["value"] = serde_json::Value::Null;
                }
                _ => {}
            }
        }
        model = Model::from_json(&definition.to_string()).unwrap();
        let error = builder.update_model_values(&model).unwrap_err().to_string();
        assert!(error.contains("aS"), "{error}");
        assert_eq!(builder.values, previous);
        for parameter in definition["parameters"].as_array_mut().unwrap() {
            if parameter["name"] == "aS" {
                parameter["value"] = serde_json::json!([17.0, 0.0]);
            }
        }
        model = Model::from_json(&definition.to_string()).unwrap();
        builder.update_model_values(&model).unwrap();
        assert_eq!(
            builder.values,
            vec![
                vec![Complex::new_re(F(13.0)), Complex::new_re(F(17.0))],
                vec![
                    Complex::new_re(F(13.0)),
                    Complex::new_re(F(7.0)),
                    Complex::new_re(F(17.0)),
                    Complex::new_re(F(11.0))
                ],
            ]
        );
    }

    #[test]
    fn model_parameter_refresh_keeps_real_parameters_real() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        let mut builder = ParamBuilder::<f64>::new_empty();
        builder.pairs.model_parameters = ParamValuePairs {
            params: vec![
                Atom::from(UFOSymbol::from(model.get_parameter("MT").name.as_str())),
                Atom::from(UFOSymbol::from(model.get_parameter("aS").name.as_str())),
            ],
            value_range: 0..2,
        };
        builder.values = vec![vec![Complex::new_re(F(3.0)), Complex::new(F(5.0), F(1.0))]];
        let definition: serde_json::Value =
            serde_json::from_str(&model.to_json().unwrap()).unwrap();
        let model_with = |mt: [f64; 2], a_s: [f64; 2]| {
            let mut definition = definition.clone();
            for parameter in definition["parameters"].as_array_mut().unwrap() {
                match parameter["name"].as_str() {
                    Some("MT") => parameter["value"] = serde_json::json!(mt),
                    Some("aS") => parameter["value"] = serde_json::json!(a_s),
                    _ => {}
                }
            }
            Model::from_json(&definition.to_string()).unwrap()
        };

        // A real parameter may change its real value; a complex one may become real.
        builder
            .update_model_values(&model_with([13.0, 0.0], [17.0, 0.0]))
            .unwrap();
        assert_eq!(
            builder.values,
            vec![vec![Complex::new_re(F(13.0)), Complex::new_re(F(17.0))]]
        );

        // Evaluators treat real slots as real inputs: a complex value is rejected.
        let previous = builder.values.clone();
        let error = builder
            .update_model_values(&model_with([13.0, 2.0], [17.0, 0.0]))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("MT") && error.contains("Regenerate"),
            "{error}"
        );
        assert_eq!(builder.values, previous);

        // A builder that backs no evaluator may still take complex values.
        builder
            .initialize_model_values(&model_with([13.0, 2.0], [17.0, 0.0]))
            .unwrap();
        assert_eq!(builder.values[0][0], Complex::new(F(13.0), F(2.0)));
    }

    fn param_card(card: &str) -> InputParamCard<F<f64>> {
        InputParamCard::from_str(card.into(), "toml").unwrap()
    }

    /// The SM with real CKM values and a builder holding its model parameters.
    fn real_ckm_model_and_builder() -> (Model, ParamBuilder<f64>) {
        test_initialise().unwrap();
        let mut model = load_generic_model("sm");
        model
            .apply_param_card(&param_card(
                "lamWS = [0.2253, 0.0]\nAWS = [0.808, 0.0]\nrhoWS = [0.132, 0.0]\netaWS = [0.0, 0.0]",
            ))
            .unwrap();
        let mut builder = ParamBuilder::<f64>::new_empty();
        builder.pairs.update_model(&model);
        let param_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); param_count]];
        builder.initialize_model_values(&model).unwrap();
        (model, builder)
    }

    fn model_parameter_slot(builder: &ParamBuilder<f64>, name: &str) -> usize {
        let atom = Atom::from(UFOSymbol::from(name));
        let parameters = &builder.pairs.model_parameters;
        parameters.value_range.start
            + parameters
                .params
                .iter()
                .position(|param| *param == atom)
                .unwrap()
    }

    /// Slots that evaluators built from `builder` treat as real inputs.
    fn real_inputs(builder: &ParamBuilder<f64>) -> Vec<usize> {
        builder
            .pairs
            .real_param_indices(1, builder.values[0].len(), Some(&builder.values[0]))
    }

    #[test]
    fn declared_complex_model_parameters_stay_complex_inputs() {
        let (mut model, mut builder) = real_ckm_model_and_builder();
        let [mt, ckm, gc] =
            ["MT", "CKM1x3", "GC_10"].map(|name| model_parameter_slot(&builder, name));
        assert!(!builder.values[0][ckm].re.is_zero() && builder.values[0][ckm].im.is_zero());
        assert!(builder.values[0][gc].im.is_zero());

        // Only parameters the model guarantees to be real are real inputs, even
        // when a complex-typed CKM entry happens to be real now. The strong
        // coupling GC_10 = -G is real for every value of its real parameters.
        let reals = real_inputs(&builder);
        assert!(reals.contains(&mt) && reals.contains(&gc));
        assert!(!reals.contains(&ckm));

        // A CP-violating CKM phase therefore updates the builder.
        model
            .apply_param_card(&param_card("etaWS = [0.341, 0.0]"))
            .unwrap();
        builder.update_model_values(&model).unwrap();
        assert!(!builder.values[0][ckm].im.is_zero());
    }

    #[test]
    fn couplings_keep_the_axis_of_their_definition() {
        let (mut model, mut builder) = real_ckm_model_and_builder();
        let ckm_coupling = model
            .couplings()
            .iter()
            .find(|coupling| coupling.expression.to_canonical_string().contains("CKM1x3"))
            .unwrap()
            .name
            .clone();
        let names = ["GC_1", "GC_2", "GC_10", "GC_11", "GC_12", &ckm_coupling];
        let expected = [
            InputPhase::Imaginary,
            InputPhase::Imaginary,
            InputPhase::Real,
            InputPhase::Imaginary,
            InputPhase::Imaginary,
            // With real CKM entries this coupling is imaginary now, but not by
            // definition.
            InputPhase::Complex,
        ];
        let axes = |builder: &ParamBuilder<f64>| {
            let phases = builder.input_phases();
            names.map(|name| phases[model_parameter_slot(builder, name)])
        };
        assert_eq!(axes(&builder), expected);
        let slot = model_parameter_slot(&builder, &ckm_coupling);
        assert!(builder.values[0][slot].re.is_zero());

        // Masses, widths and the CP-violating phase may all change at runtime.
        model
            .apply_param_card(&param_card(
                "aS = [0.2, 0.0]\nWT = [1.4, 0.0]\netaWS = [0.341, 0.0]",
            ))
            .unwrap();
        builder.update_model_values(&model).unwrap();
        assert!(!builder.values[0][slot].re.is_zero());
        assert_eq!(axes(&builder), expected);
    }

    #[test]
    fn coupling_overrides_off_their_axis_are_rejected_or_complex() {
        let (model, mut builder) = real_ckm_model_and_builder();
        let definition: serde_json::Value =
            serde_json::from_str(&model.to_json().unwrap()).unwrap();
        let with_coupling = |name: &str, value: [f64; 2]| {
            let mut definition = definition.clone();
            for coupling in definition["couplings"].as_array_mut().unwrap() {
                if coupling["name"] == name {
                    coupling["value"] = serde_json::json!(value);
                }
            }
            Model::from_json(&definition.to_string()).unwrap()
        };

        for (name, axis, allowed) in [
            ("GC_10", "real", [-0.5, 0.0]),
            ("GC_11", "imaginary", [0.0, 0.5]),
        ] {
            builder
                .update_model_values(&with_coupling(name, allowed))
                .unwrap();
            let previous = builder.values.clone();
            let error = builder
                .update_model_values(&with_coupling(name, [0.3, 0.4]))
                .unwrap_err()
                .to_string();
            assert!(
                error.contains(name) && error.contains(axis) && error.contains("Regenerate"),
                "{error}"
            );
            assert_eq!(builder.values, previous);

            // Evaluators generated with the complex value use complex arithmetic.
            let mut regenerated = builder.clone();
            regenerated
                .initialize_model_values(&with_coupling(name, [0.3, 0.4]))
                .unwrap();
            let slot = model_parameter_slot(&regenerated, name);
            assert_eq!(regenerated.input_phases()[slot], InputPhase::Complex);
        }
    }

    #[test]
    fn bincode_roundtrip_recomputes_complex_model_parameters() {
        let (mut model, builder) = real_ckm_model_and_builder();
        assert!(
            builder
                .pairs
                .model_parameter_phases
                .contains(&InputPhase::Complex)
        );

        // The state format holds only the parameter groups, in declaration order.
        let encoded_groups: Vec<u8> = (&builder.pairs)
            .into_iter()
            .flat_map(|pair| bincode::encode_to_vec(pair, config::standard()).unwrap())
            .collect();
        assert_eq!(
            bincode::encode_to_vec(&builder.pairs, config::standard()).unwrap(),
            encoded_groups
        );

        let encoded = bincode::encode_to_vec(&builder, config::standard()).unwrap();
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let state_map = State::import(&mut Cursor::new(state), None).unwrap();
        let (mut restored, consumed): (ParamBuilder<f64>, _) =
            bincode::decode_from_slice_with_context(
                &encoded,
                config::standard(),
                GammaLoopContextContainer {
                    state_map: &state_map,
                    model: &Arc::new(model.clone()),
                },
            )
            .unwrap();
        assert_eq!(consumed, encoded.len());
        assert_eq!(
            restored.pairs.model_parameter_phases,
            builder.pairs.model_parameter_phases
        );
        assert_eq!(
            bincode::encode_to_vec(&restored, config::standard()).unwrap(),
            encoded
        );

        let reals = real_inputs(&restored);
        assert_eq!(reals, real_inputs(&builder));
        let [mt, ckm, gc] =
            ["MT", "CKM1x3", "GC_10"].map(|name| model_parameter_slot(&restored, name));
        assert!(reals.contains(&mt) && reals.contains(&gc));
        assert!(!reals.contains(&ckm));
        assert_eq!(restored.input_phases(), builder.input_phases());

        // A loaded builder still accepts a CP-violating CKM phase.
        model
            .apply_param_card(&param_card("etaWS = [0.341, 0.0]"))
            .unwrap();
        restored.update_model_values(&model).unwrap();
        assert!(!restored.values[0][ckm].im.is_zero());
    }

    #[test]
    fn thermal_function_registration_follows_the_selected_medium() {
        // A call must also work before GammaLoop's Symbolica initializer has run.
        let _ = ThermalDistributionCall::atom(0, 0, 1, 1, 1);
        test_initialise().unwrap();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph thermal {
                node [num=1]; edge [num=1 particle="d"];
                A -> B; B -> A [particle="g"];
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let alias = symbolica::function!(symbol!("thermal_mode_test_alias"), 7);
        graph
            .param_builder
            .add_constant(alias.clone(), Rational::from(5).into());
        let vacuum_entries = graph.param_builder.reps.clone();
        assert!(
            !vacuum_entries
                .iter()
                .any(|entry| entry.lhs.contains_symbol(GS.thermal_distribution))
        );
        for mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            graph.set_medium_mode(mode).unwrap();
            let entries = graph.param_builder.reps.clone();
            let calls = entries
                .iter()
                .filter_map(|entry| ThermalDistributionCall::try_from(entry.lhs.as_view()).ok())
                .collect_vec();
            assert!(!calls.is_empty());
            assert!(
                calls.iter().all(|call| call.temperature_flag
                    == Atom::num(i64::from(mode.is_finite_temperature())))
            );
            let expected_orders = if mode.is_finite_temperature() {
                vec![0, 1, 2]
            } else {
                vec![0]
            };
            // Both chemical-potential metadata and its absence use only the
            // ordinary order-zero function at zero temperature.
            // Every order is registered once per contour offset.
            for edge in graph.iter_edge_ids() {
                assert_eq!(
                    calls
                        .iter()
                        .filter(|call| call.edge == edge)
                        .map(|call| (call.derivative_order, call.thermal_sign.clone()))
                        .collect_vec(),
                    expected_orders
                        .iter()
                        .flat_map(|&order| [-1, 0, 1].map(|contour| (order, Atom::num(contour))))
                        .collect_vec(),
                );
            }
            graph.set_medium_mode(mode).unwrap();
            assert_eq!(graph.param_builder.reps, entries);
            assert_eq!(
                alias
                    .evaluator(&[] as &[Atom])
                    .function_map(graph.param_builder.fn_map.clone())
                    .build()
                    .unwrap()
                    .map_coeff(&|coefficient| coefficient.re.to_f64())
                    .evaluate_single(&[]),
                5.0,
            );
        }
        graph.set_medium_mode(MediumMode::Vacuum).unwrap();
        assert_eq!(graph.param_builder.reps, vacuum_entries);
    }

    #[test]
    fn thermal_function_map_uses_explicit_orientation_for_all_derivatives() {
        test_initialise().unwrap();
        let model = load_generic_model("sm");
        for particle in ["d", "G+", "g"] {
            let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
                &(format!(
                    r#"digraph thermal_cycle {{
                    node [num=1]; edge [num=1 particle="{particle}"];
                    A -> B; B -> C; C -> D; D -> E; E -> A;
                }}"#
                )),
                &model,
            )
            .map(|mut graphs| {
                assert_eq!(graphs.len(), 1);
                graphs.remove(0)
            })
            .unwrap();
            let edge = EdgeIndex(0);
            // Concrete orientation calls must not depend on a global sign slot.
            let mut params = vec![GS.ose(edge), GS.inverse_temperature.to_atom()];
            let mut input = vec![1.0, 2.0];
            if let Some(mu) = graph[edge].chemical_potential_atom(&graph.model) {
                params.push(mu);
                input.push(if graph[edge].is_fermion(&graph.model) {
                    1.5
                } else {
                    0.4
                });
            }
            for limit in [
                MediumMode::ThermodynamicEquilibrium,
                MediumMode::ZeroTemperatureEquilibrium,
            ] {
                graph.set_medium_mode(limit).unwrap();
                let orders = match limit {
                    MediumMode::ThermodynamicEquilibrium => 0..=4,
                    _ => 0..=0,
                };
                for order in orders {
                    for thermal_sign in [-1, 0, 1] {
                        for orientation_sign in [-1, 1] {
                            let expressions = [
                                ThermalDistributionCall::atom(
                                    0,
                                    order,
                                    Atom::num(i64::from(limit.is_finite_temperature())),
                                    thermal_sign,
                                    orientation_sign,
                                ),
                                graph
                                    .explicit_thermal_distribution_atom(
                                        &graph.model,
                                        edge,
                                        order as usize,
                                        Atom::num(thermal_sign),
                                        Atom::num(orientation_sign),
                                        limit,
                                    )
                                    .unwrap(),
                            ];
                            let [registered, explicit] = expressions.map(|expression| {
                                expression
                                    .evaluator(&params)
                                    .function_map(graph.param_builder.fn_map.clone())
                                    .build()
                                    .unwrap()
                                    .map_coeff(&|coefficient| coefficient.re.to_f64())
                                    .evaluate_single(&input)
                            });
                            assert!(
                                (registered - explicit).abs() < 1e-13,
                                "{particle}: {limit:?}, order {order}, thermal sign {thermal_sign}, orientation {orientation_sign}"
                            );
                            if order == 0 {
                                let shifted_energy = input[0]
                                    - orientation_sign as f64
                                        * input.get(2).copied().unwrap_or(0.0);
                                let occupation = if limit.is_finite_temperature() {
                                    let tanh = (input[1] * shifted_energy / 2.0).tanh();
                                    if graph[edge].is_fermion(&graph.model) {
                                        tanh
                                    } else {
                                        tanh.recip()
                                    }
                                } else {
                                    shifted_energy.signum()
                                };
                                let expected = (thermal_sign as f64 + occupation) / 2.0;
                                assert!(
                                    (registered - expected).abs() < 1e-13,
                                    "{particle}: {limit:?}, thermal sign {thermal_sign}, orientation {orientation_sign}: {registered} != {expected}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn thermal_weight_wrapper_survives_partial_vacuum_limits_and_evaluates() {
        test_initialise().unwrap();
        let graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph G {
                edge [particle="scalar_1"]; node [num=1];
                v1 -> v2; v1 -> v2;
            }),
            &crate::utils::load_generic_model("scalars"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        let weight = symbolica::function!(
            GS.thermal_weight_wrapper,
            ThermalDistributionCall::atom(0, 0, 1, 1, GS.sign(EdgeIndex(0)))
                * ThermalDistributionCall::atom(1, 0, 1, 1, GS.sign(EdgeIndex(1)))
                - 1
        );
        let partial = graph
            .make_thermal_distributions_explicit(
                &graph.model,
                &weight,
                MediumMode::Vacuum,
                [EdgeIndex(0)],
            )
            .unwrap();
        assert_eq!(
            partial,
            symbolica::function!(
                GS.thermal_weight_wrapper,
                ThermalDistributionCall::atom(1, 0, 1, 1, GS.sign(EdgeIndex(1))) - 1
            )
        );
        assert!(
            graph
                .make_thermal_distributions_explicit(
                    &graph.model,
                    &partial,
                    MediumMode::Vacuum,
                    [EdgeIndex(1)],
                )
                .unwrap()
                .is_zero()
        );

        let params = [ThermalDistributionCall::atom(
            1,
            0,
            1,
            1,
            GS.sign(EdgeIndex(1)),
        )];
        let replacements = graph
            .param_builder
            .reps
            .iter()
            .map(|entry| entry.replacement())
            .collect::<Vec<_>>();
        for explicit_replacements in [false, true] {
            let expression = if explicit_replacements {
                partial.replace_multiple(&replacements)
            } else {
                partial.clone()
            };
            let mut evaluator = expression
                .evaluator(&params)
                .function_map(graph.param_builder.fn_map.clone())
                .build()
                .unwrap()
                .map_coeff(&|coefficient| coefficient.re.to_f64());
            assert_eq!(evaluator.evaluate_single(&[1.25]), 0.25);
        }
    }

    /// Production evaluators must stay within rounding of an Arb oracle from the
    /// bulk to occupations near binary64 underflow. This needs occupations free of
    /// cancellation, a vacuum constant cancelled symbolically and contour offsets
    /// folded into each body. At zero temperature, weights outside the Fermi sea
    /// must vanish exactly.
    #[test]
    fn vacuum_subtracted_thermal_weights_keep_uv_tails_and_exact_zeros() {
        use three_dimensional_reps::ThermalDistributionFactor;
        use three_dimensional_reps::thermal::{
            ThermalNumerator, ThermalWeight, VACUUM_SUBTRACTION,
        };

        use symbolica::evaluate::OptimizationSettings;

        use crate::integrands::process::{GenericEvaluator, GenericEvaluatorFloat};
        use crate::processes::EvaluatorSettings;
        use crate::settings::global::GammaloopCompileOptions;
        use crate::utils::f128;

        test_initialise().unwrap();
        let mut graph: Graph = crate::graph::Graph::unit_numerator_fixtures(
            stringify!(digraph thermal_sunrise {
                node [num=1]
                edge [num=1]
                A -> B [particle="d"]
                B -> A [particle="d"]
                A -> B [particle="g"]
            }),
            &crate::utils::load_generic_model("sm"),
        )
        .map(|mut graphs| {
            assert_eq!(graphs.len(), 1);
            graphs.remove(0)
        })
        .unwrap();
        // Order the edges as quark, quark, gluon; DOT import assigns the indices.
        let mut edges = graph.iter_edge_ids().collect_vec();
        edges.sort_by_key(|&edge| !graph[edge].is_fermion(&graph.model));
        let edges: [EdgeIndex; 3] = edges.try_into().unwrap();
        assert!(
            graph[edges[2]]
                .chemical_potential_atom(&graph.model)
                .is_none()
        );
        let orientations = [1, -1, 1];
        let params = edges
            .map(|edge| GS.ose(edge))
            .into_iter()
            .chain([
                Atom::var(GS.inverse_temperature),
                graph[edges[0]]
                    .chemical_potential_atom(&graph.model)
                    .unwrap(),
            ])
            .collect_vec();
        // With beta = 2, edge e has a = E - sigma*mu = scale * shifts[e], so its
        // occupation is about exp(-2a); the largest one stays a normal binary64.
        let (beta, mu) = (2.0, 0.5);
        let shifts = [1.0, 1.05, 1.1];
        let scales = [0.5, 2.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 300.0];
        let inputs = |shifted: [f64; 3]| {
            let mut input = (0..3)
                .map(|e| {
                    let chemical_shift = if e < 2 {
                        f64::from(orientations[e]) * mu
                    } else {
                        0.0
                    };
                    shifted[e] + chemical_shift
                })
                .collect_vec();
            input.extend([beta, mu]);
            input
        };
        for medium_mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            graph.set_medium_mode(medium_mode).unwrap();
            // Both weights have a nonzero vacuum value, so their vacuum-subtracted
            // forms are exponentially small once every occupation is.
            let expressions = [
                ThermalWeight {
                    medium_mode,
                    numerators: vec![ThermalNumerator {
                        positive_energies: edges.to_vec(),
                        negative_energies: vec![],
                    }],
                    distributions: vec![],
                },
                ThermalWeight {
                    medium_mode,
                    numerators: vec![ThermalNumerator {
                        positive_energies: vec![edges[0], edges[1]],
                        negative_energies: vec![],
                    }],
                    distributions: vec![ThermalDistributionFactor {
                        edge_id: edges[2],
                        sign: 0,
                        derivative_order: 0,
                    }],
                },
            ]
            .map(|weight| {
                edges.into_iter().zip(orientations).fold(
                    weight.to_atom().replace_multiple(&*VACUUM_SUBTRACTION),
                    |atom, (edge, orientation)| {
                        atom.replace(GS.sign(edge)).with(Atom::num(orientation))
                    },
                )
            });
            let build = || {
                GenericEvaluator::new_from_raw_params(
                    expressions.clone(),
                    &params,
                    &graph.param_builder.fn_map,
                    vec![],
                    OptimizationSettings::default(),
                    None,
                    &EvaluatorSettings::default(),
                )
                .unwrap()
            };
            let mut eager = build();
            let mut symjit = build();
            symjit
                .activate_symjit(&GammaloopCompileOptions::default().options_snapshot())
                .unwrap();
            let mut precise = build();
            let evaluate_f64 = |evaluator: &mut GenericEvaluator, input: &[f64]| {
                let input = input.iter().map(|v| Complex::new_re(F(*v))).collect_vec();
                f64::get_evaluator(evaluator)(&input)
                    .into_iter()
                    .map(|value| value.unwrap_real())
                    .collect_vec()
            };
            let mut points = scales
                .map(|scale| shifts.map(|shift| scale * shift))
                .to_vec();
            // Inside the Fermi sea of edge 0 the occupations are of order one.
            points.push([-0.3, 0.7, 0.9]);
            for shifted in points {
                let input = inputs(shifted);
                let arb = ArbPrec::get_evaluator(&mut precise)(
                    &input
                        .iter()
                        .map(|v| Complex::new_re(F(ArbPrec::from_f64_exact_binary(*v))))
                        .collect_vec(),
                )
                .into_iter()
                .map(|value| value.unwrap_real())
                .collect_vec();
                let quad = f128::get_evaluator(&mut eager)(
                    &input
                        .iter()
                        .map(|v| Complex::new_re(F(f128::from_f64_exact_binary(*v))))
                        .collect_vec(),
                )
                .into_iter()
                .map(|value| value.unwrap_real())
                .collect_vec();
                let results = [
                    ("eager f64", evaluate_f64(&mut eager, &input)),
                    ("symjit f64", evaluate_f64(&mut symjit, &input)),
                ];
                for (index, reference) in arb.iter().enumerate() {
                    let context = format!("{medium_mode:?}, weight {index}, a={shifted:?}");
                    let outside_fermi_sea = shifted.iter().all(|a| *a > 0.0);
                    if medium_mode == MediumMode::ZeroTemperatureEquilibrium && outside_fermi_sea {
                        // Every occupation is an exact zero, so no residue may survive.
                        assert!(
                            reference.re.is_zero() && reference.im.is_zero(),
                            "Arb {context}"
                        );
                        assert!(
                            quad[index].re.is_zero() && quad[index].im.is_zero(),
                            "Quad {context}"
                        );
                        for (backend, result) in &results {
                            assert_eq!(
                                result[index],
                                Complex::new_re(F(0.0)),
                                "{backend} {context}"
                            );
                        }
                        continue;
                    }
                    let reference_re = reference.re.into_ff64().0;
                    assert!(reference_re != 0.0, "Arb {context}");
                    let quad_error = ((&quad[index].re.to_arb_exact().unwrap() - &reference.re)
                        / &reference.re)
                        .into_ff64()
                        .0
                        .abs();
                    assert!(
                        quad_error < 1e-28,
                        "Quad {context}: relative error {quad_error:e}"
                    );
                    for (backend, result) in &results {
                        let error = ((result[index].re.0 - reference_re) / reference_re).abs();
                        assert!(
                            error < 1e-13,
                            "{backend} {context}: relative error {error:e}"
                        );
                        assert_eq!(result[index].im.0, 0.0, "{backend} {context}");
                    }
                }
            }
        }
    }

    #[test]
    fn arb_parameter_baseline_uses_decimal_promotion() {
        test_initialise().unwrap();
        fn check<T: FloatLike>()
        where
            ParamBuilder<f64>: UpdateAndGetParams<T>,
        {
            let graph = dot!(
                digraph arb_parameter_baseline { graph [projector=1]
                    edge [num=1 mass=0]
                    node [num=1]
                    A -> B [particle=H id=0]
                }
            )
            .unwrap();
            let mut param_builder = ParamBuilder::<f64>::new_empty();
            param_builder.values = vec![vec![Complex::new(F(0.1_f64), F(-0.3_f64))]];
            let sample = MomentumSample {
                sample: BareMomentumSample {
                    loop_moms: LoopMomenta(Vec::new()),
                    dual_loop_moms: None,
                    loop_mom_cache_id: 0,
                    loop_mom_base_cache_id: 0,
                    external_moms: Vec::new().into(),
                    external_mom_cache_id: 0,
                    external_mom_base_cache_id: 0,
                    external_rotations: Vec::new(),
                    jacobian: F::<T>::from_f64(1.0),
                    orientation: None,
                    parameterization_branch: None,
                },
            };

            let lifted = <ParamBuilder<f64> as UpdateAndGetParams<T>>::update_emr_and_get_params(
                &mut param_builder,
                (false, false),
                &sample,
                &graph,
                &[],
                &[],
                None,
                None,
                None,
            );
            // These fractions give the decimal-promoted values at native precision.
            let zero = F::<T>::default();
            let direct = Complex::new(
                zero.from_i64(1) / zero.from_i64(10),
                zero.from_i64(-3) / zero.from_i64(10),
            );

            assert_eq!(lifted.as_slice(), &[direct]);
        }
        check::<ArbPrec>();
        check::<SamplingFloat>();
    }
}

/// Debug analysis result for cache efficiency
#[derive(Debug, Clone)]
pub struct CacheAnalysisResult<T: FloatLike> {
    _phantom: std::marker::PhantomData<T>,
    pub total_entries: usize,
    pub current_cache_id: usize,
    pub base_cache_id: usize,
    pub entries_since_base: usize,
    pub potential_reuses: usize,
    pub cache_span: usize,
}

impl<T: FloatLike> std::fmt::Display for CacheAnalysisResult<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Cache Analysis: {} entries, current={}, base={}, span={}, potential_reuses={}",
            self.total_entries,
            self.current_cache_id,
            self.base_cache_id,
            self.cache_span,
            self.potential_reuses
        )
    }
}

/// Status of debug cache mode
#[derive(Debug, Clone)]
pub struct DebugCacheStatus {
    pub environment_enabled: bool,
    pub debug_assertions: bool,
    pub verbose_enabled: bool,
    pub effective_enabled: bool,
}

impl std::fmt::Display for DebugCacheStatus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Debug Cache Status: {} (env={}, debug_assertions={}, verbose={})",
            if self.effective_enabled {
                "ENABLED"
            } else {
                "DISABLED"
            },
            self.environment_enabled,
            self.debug_assertions,
            self.verbose_enabled
        )
    }
}
