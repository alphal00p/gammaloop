use super::ExternalCompiledArtifact;
use bincode_trait_derive::{Decode, Encode};
use color_eyre::{Result, Section};
use eyre::{Context, eyre};
use idenso::{
    CookMode, CookSettings,
    color::{ColorSimplifier, ColorSimplifySettings},
    dirac::GammaSimplifySettings,
    tensor::SymbolicTensor,
};
use linnet::half_edge::{
    involution::{EdgeVec, Orientation},
    subgraph::{SubSetIter, SubSetLike, subset::SubSet},
    typed_vec::IndexLike,
};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::{
    algebra::{
        algebraic_traits::RefOne,
        complex::{Complex, symbolica_traits::CompiledComplexEvaluatorSpenso},
    },
    network::{
        DEFAULT_EXACT_JOIN_LIMIT, ExecutionResult, MinIntermediateCost, MinResultRank,
        MinResultRankWith, PAIR_SCORE_ATOM_AWARE, PAIR_SCORE_ENTRY_AWARE,
        PAIR_SCORE_RESULT_RANK_ONLY, ScalarAliases, Sequential, SequentialExtract, SequentialRef,
        SmallestDegree,
        parsing::{ParseSettings, SchoonschipExpansionMode, ShadowedStructure, ShorthandParsing},
        store::TensorScalarStoreMapping,
    },
    shadowing::symbolica_utils::{LogPrint, SpensoPrintSettings},
    structure::{CanonicalLayout, Canonicalized, IndexedStructure},
    tensors::parametric::ParamTensor,
};
use std::iter;
use std::mem;
use std::ops::Neg;
use std::path::Path;
use std::time::Instant;
use std::{
    collections::{HashMap, HashSet},
    ops::Deref,
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};
use symbolica::evaluate::Slot::{Const, Out, Param, Temp};
use symbolica::evaluate::{
    ComplexEvaluatorSettings, ExportedInstructions, InliningPolicy, Instruction,
    JITCompiledEvaluator,
};
use symbolica::get_symbol;
use symbolica::{
    domains::{dual::HyperDual, float::Complex as SymComplex, rational::Fraction},
    prelude::*,
};
use tracing::{debug, instrument};
use typed_index_collections::TiSlice;

use crate::{
    GammaLoopContext,
    cff::expression::OrientationID,
    cff::orientations::GraphOrientation,
    graph::Graph,
    integrands::{
        evaluation::EvaluationMetaData,
        process::param_builder::{FnMapEntry, LUParams, NumeratorDefinition},
    },
    momentum::{Helicity, sample::MomentumSample},
    numerator::{ParsingNet, aind::Aind},
    processes::{
        ContractionMode, EvaluatorBuildTimings, EvaluatorSettings, ExecutionMode,
        TensorNetworkContractionOrder,
    },
    settings::{
        RuntimeSettings,
        global::{CompilationOptionsSnapshot, FrozenCompilationMode, RepresentationMode},
    },
    utils::{
        ArbPrec, F, FUN_LIB, FloatLike, GS, Length, RuntimeCache, SamplingFloat, TENSORLIB, W_,
        f128,
        hyperdual_utils::{DualOrNot, new_from_values},
    },
};

type ParsingTensorMap<'a> = dyn Fn(ParamTensor<ShadowedStructure<Aind>>) -> Result<ParamTensor<ShadowedStructure<Aind>>>
    + 'a;

use super::{
    ParamBuilder,
    param_builder::{ThresholdParams, UpdateAndGetParams},
};

mod compact_factors;
mod family_prep;
mod subexpr_sharing;

pub(crate) use family_prep::PreparedNumeratorFamilyCache;

#[cfg(test)]
use compact_factors::COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES;
#[cfg(test)]
use family_prep::{
    COMPONENT_COLLECTION_TEST_STATE, CacheFormals, CombinedFamilies, FamilyCatalog, FamilySymbols,
    FormalSupportFactors, MONOMIAL_BASIS_MAX_COMPONENT_BYTES, OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES,
    OversizedOpenSums,
};
#[cfg(test)]
use subexpr_sharing::{SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES, SharedComponentSubexpressions};

const NETWORK_SCALAR_ALIAS_MIN_BYTES: usize = 4096;
static NETWORK_SCALAR_ALIAS_SCOPE: AtomicUsize = AtomicUsize::new(0);

const GUARDED_CPE_PASSES: usize = 2;
const GUARDED_CPE_MAX_SOURCE_BYTES: usize = 1024 * 1024;
const GUARDED_CPE_MAX_ORIENTATIONS: usize = 64;
const GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS: usize = 16_384;
const GUARDED_CPE_MAX_BASELINE_ARITHMETIC_PAIRS: usize = 1_000_000;

type RationalProgram = ExportedInstructions<SymComplex<Rational>>;

#[derive(Debug, Default, PartialEq, Eq)]
struct SelectedPathWork {
    instructions: usize,
    additions: usize,
    multiplications: usize,
}

impl SelectedPathWork {
    fn total(&self) -> usize {
        self.instructions + self.additions + self.multiplications
    }
}

/// Measures work along a guarded evaluator's selected path. Restrict
/// branch decisions to exact integer inputs so the path is independent of
/// loop momenta and the evaluator's numeric precision.
struct DispatchWork<'a> {
    program: &'a RationalProgram,
    labels: HashMap<usize, usize>,
}

impl<'a> DispatchWork<'a> {
    fn can_trial(program: &RationalProgram) -> bool {
        if !program.sub_evaluators.is_empty()
            || program.instructions.len() > GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS
        {
            return false;
        }

        // Symbolica enumerates operand pairs within each Add and Mul. A short
        // stream can still be expensive when one instruction has high arity.
        let pairs = program
            .instructions
            .iter()
            .fold(0_usize, |pairs, instruction| {
                let arity = match instruction {
                    Instruction::Add(_, operands, _) | Instruction::Mul(_, operands, _) => {
                        operands.len()
                    }
                    _ => 0,
                };
                pairs.saturating_add(arity.saturating_mul(arity.saturating_sub(1)) / 2)
            });
        pairs <= GUARDED_CPE_MAX_BASELINE_ARITHMETIC_PAIRS
    }

    fn new(program: &'a RationalProgram) -> Self {
        let labels = program
            .instructions
            .iter()
            .enumerate()
            .filter_map(|(index, instruction)| match instruction {
                Instruction::Label(label) => Some((*label, index)),
                _ => None,
            })
            .collect();
        Self { program, labels }
    }

    fn selected_path(&self, parameters: &[Option<i64>]) -> Option<SelectedPathWork> {
        fn exact(value: i64) -> Option<i64> {
            (value.unsigned_abs() <= 1 << 53).then_some(value)
        }

        let mut temporaries = vec![None; self.program.temporary_count];
        let mut outputs = vec![None; self.program.output_count];
        let mut index = 0;
        let mut work = SelectedPathWork::default();
        while let Some(instruction) = self.program.instructions.get(index) {
            let read = |slot| match slot {
                Param(index) => parameters[index].and_then(exact),
                Const(index) => {
                    let constant = &self.program.constants[index];
                    if constant.im == 0
                        && constant.re.denominator_ref() == &Integer::from(1)
                        && !self
                            .program
                            .constant_functions
                            .iter()
                            .any(|function| function.index == index)
                    {
                        exact(constant.re.numerator_ref().to_i64()?)
                    } else {
                        None
                    }
                }
                Temp(index) => temporaries[index],
                Out(index) => outputs[index],
            };
            let (output, value) = match instruction {
                Instruction::IfElse(condition, target) => {
                    let value = read(*condition)?;
                    let next = if value == 0 {
                        *self.labels.get(target)?
                    } else {
                        index + 1
                    };
                    if next <= index {
                        return None;
                    }
                    work.instructions += 1;
                    index = next;
                    continue;
                }
                Instruction::Goto(target) => {
                    let target = *self.labels.get(target)?;
                    if target <= index {
                        return None;
                    }
                    work.instructions += 1;
                    index = target;
                    continue;
                }
                Instruction::Add(output, args, _) => {
                    work.additions += args.len().saturating_sub(1);
                    let value = args
                        .iter()
                        .try_fold(0_i64, |sum, &arg| exact(sum.checked_add(read(arg)?)?));
                    (*output, value)
                }
                Instruction::Mul(output, args, _) => {
                    work.multiplications += args.len().saturating_sub(1);
                    let value = args.iter().try_fold(1_i64, |product, &arg| {
                        exact(product.checked_mul(read(arg)?)?)
                    });
                    (*output, value)
                }
                Instruction::Assign(output, arg) => (*output, read(*arg)),
                Instruction::Join(output, condition, yes, no) => {
                    let value = read(*condition)
                        .and_then(|value| read(if value == 0 { *no } else { *yes }));
                    (*output, value)
                }
                Instruction::Pow(output, arg, exponent, _) => {
                    let value = read(*arg)
                        .and_then(|base| base.checked_pow((*exponent).try_into().ok()?))
                        .and_then(exact);
                    (*output, value)
                }
                Instruction::Powf(output, ..) | Instruction::Fun(output, ..) => (*output, None),
                Instruction::Label(_) => {
                    work.instructions += 1;
                    index += 1;
                    continue;
                }
            };
            work.instructions += 1;
            match output {
                Temp(index) => temporaries[index] = value,
                Out(index) => outputs[index] = value,
                _ => {}
            }
            index += 1;
        }
        Some(work)
    }

    fn improves(
        &self,
        candidate: &Self,
        builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        ids: &[OrientationID],
    ) -> bool {
        let residue_slot = builder.pairs.residue_map_id.value_range.start;
        let sign_range = &builder.pairs.orientations.value_range;
        let input_count = self.program.input_count;
        if candidate.program.input_count != input_count
            || orientations.len() != ids.len()
            || builder.pairs.residue_map_id.value_range.len() != 1
            || residue_slot >= input_count
            || sign_range.end > input_count
            || sign_range.contains(&residue_slot)
            || orientations.iter().any(|orientation| {
                orientation.orientation().into_iter().count() != sign_range.len()
            })
        {
            return false;
        }
        let mut parameters = vec![None; input_count];
        let mut signs = vec![0; sign_range.len()];
        let mut improved = false;
        for (orientation, id) in orientations.iter().zip(ids) {
            parameters[residue_slot] = i64::try_from(id.0).ok();
            InputParams::<f64>::set_orientation_values_impl(&mut signs, 1, 0, 1, 0, orientation);
            for (slot, &sign) in parameters[sign_range.clone()].iter_mut().zip(&signs) {
                *slot = Some(sign);
            }
            let (Some(before), Some(after)) = (
                self.selected_path(&parameters),
                candidate.selected_path(&parameters),
            ) else {
                return false;
            };
            if after.additions > before.additions
                || after.multiplications > before.multiplications
                || after.total() > before.total()
            {
                return false;
            }
            improved |= after.total() < before.total();
        }
        improved
    }
}

#[derive(Clone, Copy)]
pub enum SingleOrAllOrientations<'a, OID> {
    Single {
        orientation: &'a EdgeVec<Orientation>,
        id: OID,
    },
    All {
        all: &'a TiSlice<OID, EdgeVec<Orientation>>,
        filter: &'a SubSet<OID>,
    },
}
impl<'a, OID: IndexLike> SingleOrAllOrientations<'a, OID> {
    pub fn is_all(&self) -> bool {
        let SingleOrAllOrientations::All { filter, .. } = self else {
            return false;
        };
        (**filter).is_full()
    }
    pub fn iter(&self) -> SingleOrAllOrientationsIterator<'_, OID> {
        match self {
            SingleOrAllOrientations::All { all, filter } => SingleOrAllOrientationsIterator::All {
                all: *all,
                filter: (*filter).included_iter(),
            },
            SingleOrAllOrientations::Single { orientation, id } => {
                SingleOrAllOrientationsIterator::Single {
                    orientation: Some(orientation),
                    id: *id,
                }
            }
        }
    }
}

impl<OID: IndexLike> Length for SingleOrAllOrientations<'_, OID> {
    fn len(&self) -> usize {
        match self {
            SingleOrAllOrientations::Single { .. } => 1,
            SingleOrAllOrientations::All { all, filter } => {
                if filter.is_full() {
                    all.len()
                } else {
                    filter.included_iter().count()
                }
            }
        }
    }
}

pub(crate) fn evaluate_evaluator_single<T: FloatLike + GenericEvaluatorFloat>(
    generic_evaluator: &mut GenericEvaluator,
    params: &[Complex<F<T>>],
    evaluation_metadata: &mut EvaluationMetaData,
) -> Complex<F<T>> {
    let start = std::time::Instant::now();
    let result = <T as GenericEvaluatorFloat>::get_evaluator_single(generic_evaluator)(params);
    evaluation_metadata.evaluator_evaluation_time = evaluation_metadata
        .evaluator_evaluation_time
        .saturating_add(start.elapsed());
    result
}

pub(crate) fn evaluate_evaluator<T: FloatLike + GenericEvaluatorFloat>(
    generic_evaluator: &mut GenericEvaluator,
    params: &[Complex<F<T>>],
    evaluation_metadata: &mut EvaluationMetaData,
) -> Vec<DualOrNot<Complex<F<T>>>> {
    let start = std::time::Instant::now();
    let result = <T as GenericEvaluatorFloat>::get_evaluator(generic_evaluator)(params);
    evaluation_metadata.evaluator_evaluation_time = evaluation_metadata
        .evaluator_evaluation_time
        .saturating_add(start.elapsed());
    result
}

#[derive(Clone)]
pub enum SingleOrAllOrientationsIterator<'a, OID> {
    Single {
        orientation: Option<&'a EdgeVec<Orientation>>,
        id: OID,
    },
    All {
        all: &'a TiSlice<OID, EdgeVec<Orientation>>,
        filter: SubSetIter<'a, OID>,
    },
}

impl<'a, OID: IndexLike> Iterator for SingleOrAllOrientationsIterator<'a, OID>
where
    usize: From<OID>,
{
    type Item = (OID, &'a EdgeVec<Orientation>);

    fn next(&mut self) -> Option<Self::Item> {
        match self {
            SingleOrAllOrientationsIterator::Single { orientation, id } => {
                orientation.take().map(|a| (*id, a))
            }
            SingleOrAllOrientationsIterator::All { all, filter } => {
                let a = filter.next()?;
                Some((a, &all[a]))
            }
        }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ActiveF64Backend {
    Eager,
    Cpp,
    Assembly,
    Symjit,
}

impl ActiveF64Backend {
    pub fn as_str(self) -> &'static str {
        match self {
            ActiveF64Backend::Eager => "eager",
            ActiveF64Backend::Cpp => "c++",
            ActiveF64Backend::Assembly => "assembly",
            ActiveF64Backend::Symjit => "symjit",
        }
    }

    pub fn from_frozen_mode(mode: &FrozenCompilationMode) -> Self {
        match mode {
            FrozenCompilationMode::Eager => ActiveF64Backend::Eager,
            FrozenCompilationMode::Symjit(_) => ActiveF64Backend::Symjit,
            FrozenCompilationMode::Cpp(_) => ActiveF64Backend::Cpp,
            FrozenCompilationMode::Assembly(_) => ActiveF64Backend::Assembly,
        }
    }
}

impl std::fmt::Display for ActiveF64Backend {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

#[derive(Debug, Clone, Copy, Default, Encode, Decode, PartialEq, Eq)]
pub enum EvaluatorBackendPolicy {
    #[default]
    FollowIntegrand,
    EagerOnly,
}

#[derive(Clone)]
pub struct SymjitComplexEvaluatorGL(JITCompiledEvaluator<SymComplex<f64>>);

impl std::fmt::Debug for SymjitComplexEvaluatorGL {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SymjitComplexEvaluatorGL(..)")
    }
}

impl SymjitComplexEvaluatorGL {
    pub fn evaluate(&mut self, args: &[Complex<F<f64>>], out: &mut [Complex<F<f64>>]) {
        unsafe {
            self.0.evaluate(
                mem::transmute::<&[Complex<F<f64>>], &[SymComplex<f64>]>(args),
                mem::transmute::<&mut [Complex<F<f64>>], &mut [SymComplex<f64>]>(out),
            );
        }
    }
}
#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object, get_all, set_all))]
#[derive(Debug, Clone, Deserialize, Serialize, Encode, Decode, PartialEq, JsonSchema)]
pub enum EvaluatorMethod {
    SingleParametric,
    Iterative,
    SummedFunctionMap,
    Summed,
}

#[allow(clippy::derivable_impls)]
impl Default for EvaluatorMethod {
    fn default() -> Self {
        EvaluatorMethod::SingleParametric
    }
}

#[derive(Clone, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct EvaluatorStack {
    pub(crate) explicit_orientation_sum_only: bool,
    /// Original generalized-3D-representation map key for each dense runtime
    /// orientation channel. Physical edge directions alone do not identify a
    /// raised-energy/contact residue map.
    production_orientation_ids: Vec<OrientationID>,
    pub single_parametric: GenericEvaluator,
    pub iterative: Option<(GenericEvaluator, usize)>,
    // pub iterative_function_map: Option<GenericEvaluator>,
    pub summed_function_map: Option<GenericEvaluator>,
    pub summed: Option<GenericEvaluator>,
}

impl EvaluatorStack {
    /// Share repeated scalar factors after tensor contraction and factor collection.
    /// Visit the root and retained definitions without unfolding their DAG.
    /// Guards stay at their original use sites inside lazy branches. No subsequent
    /// algebraic collection may move an aliased inverse across them.
    fn share_scalar_factors(atom: AliasedAtom, builder: &ParamBuilder) -> AliasedAtom {
        let started = std::time::Instant::now();
        let input_bytes = atom.get_byte_size();
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_factor_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let (root, aliases) = atom.into_inner_with_aliases();
        // Exact parameter/alias keys and entire functions/powers are opaque.
        // Recursive extraction would also rewrite arguments inside definitions,
        // breaking parameter and function-tag lookup before aliases are resolved.
        let boundaries = (&builder.pairs)
            .into_iter()
            .flat_map(|pair| &pair.params)
            .chain(aliases.keys())
            .map(|key| key.as_view())
            .collect::<HashSet<_>>();
        let max_key_bytes = boundaries
            .iter()
            .map(|key| key.get_data().len())
            .max()
            .unwrap_or(0);
        let is_boundary = |view: AtomView<'_>| {
            view.get_data().len() <= max_key_bytes && boundaries.contains(&view)
        };
        let has_algebra = |view: AtomView<'_>| {
            let mut found = false;
            view.visitor(&mut |part| {
                found |= matches!(part, AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_));
                !found
            });
            found
        };
        let sensitive_keys = boundaries
            .iter()
            .copied()
            .filter(|key| has_algebra(*key))
            .collect::<HashSet<_>>();
        // FunctionMap enforces one tag count per head, including registrations
        // absent from reps. Unknown heads conservatively treat all args as tags.
        let tag_counts = builder
            .reps
            .iter()
            .filter_map(|entry| {
                entry
                    .lhs
                    .as_fun_view()
                    .map(|call| (call.get_symbol(), entry.tags.len()))
            })
            .collect::<HashMap<_, _>>();
        let is_factor = |view: AtomView<'_>| {
            matches!(view, AtomView::Fun(_) | AtomView::Pow(_))
                && !matches!(view, AtomView::Fun(call) if call.get_symbol() == Symbol::IF)
        };
        let mut counts = HashMap::<AtomView<'_>, usize>::new();
        for body in std::iter::once(&root).chain(aliases.values()) {
            body.visitor(&mut |view| {
                if is_boundary(view) {
                    return false;
                }
                if is_factor(view) {
                    *counts.entry(view).or_default() += 1;
                    return false;
                }
                true
            });
        }
        // Sort for stable handles, and store every selected body unchanged.
        let mut candidates = counts.into_iter().collect::<Vec<_>>();
        candidates.sort_unstable_by_key(|(view, _)| *view);
        let mut replacements = HashMap::new();
        for (view, count) in candidates {
            if count < 2
                || [
                    OrientationID::symbol(),
                    GS.theta,
                    GS.orientation_delta,
                    Symbol::IF,
                ]
                .into_iter()
                .any(|guard| view.contains_symbol(guard))
            {
                continue;
            }
            // Symbolica also Horners alias bodies. Preserve exact parameter/tag
            // keys, while allowing arithmetic in ordinary arguments, particularly
            // the OnShellEnergy invariant. Atomic momentum/index labels are safe.
            let mut changes_key = false;
            view.visitor(&mut |part| {
                changes_key |=
                    part.get_data().len() <= max_key_bytes && sensitive_keys.contains(&part);
                if let AtomView::Fun(call) = part {
                    let head = call.get_symbol();
                    let tags = tag_counts.get(&head).copied().unwrap_or_else(|| {
                        if head.is_builtin() {
                            0
                        } else {
                            call.get_nargs()
                        }
                    });
                    changes_key |= call.iter().take(tags).any(has_algebra);
                }
                !changes_key
            });
            if changes_key {
                continue;
            }
            let handle = function!(alias_symbol, replacements.len());
            // Include the stored definition and its key, not just root references.
            if view.get_byte_size().saturating_mul(count - 1)
                > handle.as_view().get_byte_size().saturating_mul(count + 1)
            {
                replacements.insert(view, handle);
            }
        }
        let rewrite = |body: &Atom| {
            body.replace_map(|view, _, out| {
                if is_boundary(view) || is_factor(view) {
                    out.set_from_view(
                        &replacements
                            .get(&view)
                            .map_or(view, |handle| handle.as_view()),
                    );
                }
            })
        };
        let mut shared = AliasedAtom::from(rewrite(&root));
        for (alias, body) in &aliases {
            shared.register_alias(alias.clone(), rewrite(body));
        }
        let aliases_created = replacements.len();
        for (body, handle) in replacements {
            shared.register_alias(handle, body.to_owned());
        }
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_share_scalar_factors_done",
            input_bytes,
            result_bytes = shared.get_byte_size(),
            aliases_created,
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Shared repeated scalar factors without hiding branch guards"
        );
        shared
    }

    fn parametrize_residue_map_selectors<'a>(
        atom: impl Into<AtomOrView<'a>>,
        selected_id: Atom,
    ) -> Atom {
        let atom = atom.into();
        if !atom.contains_symbol(OrientationID::symbol()) {
            return atom.into_owned();
        }
        atom.as_atom_view()
            .replace(function!(OrientationID::symbol(), W_.a_))
            .with(Symbol::IF.call_args([selected_id - Atom::var(W_.a_), Atom::Zero, Atom::one()]))
    }

    fn sum_residue_map_selectors<A: AtomCore>(atom: &A) -> Atom {
        atom.as_atom_view()
            .replace(function!(OrientationID::symbol(), W_.a_))
            .with(Atom::one())
    }

    pub(crate) fn generic_evaluator_count(&self) -> usize {
        let mut count = 1;
        if self.iterative.is_some() {
            count += 1;
        }
        if self.summed_function_map.is_some() {
            count += 1;
        }
        if self.summed.is_some() {
            count += 1;
        }
        count
    }

    pub(crate) fn production_orientation_ids(&self) -> &[OrientationID] {
        &self.production_orientation_ids
    }

    #[instrument(skip_all)]
    fn new_single_parametric(
        parametric_atoms: Vec<AliasedAtom>,
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard = crate::processes::enter_detailed_progress_span(
            "Generating Single Parametric Evaluator",
        );
        let parametric_atoms = parametric_atoms
            .into_iter()
            .map(|atom| {
                let map = |atom| {
                    GS.collect_orientation_if(Self::parametrize_residue_map_selectors(
                        atom,
                        Atom::var(GS.residue_map_id),
                    ))
                };
                let (root, aliases) = atom.into_inner_with_aliases();
                let mut mapped = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    mapped.register_alias(alias, map(body));
                }
                mapped
            })
            .collect::<Vec<_>>();
        let guarded_dispatch = settings.cpe_iterations.is_none()
            && parametric_atoms.iter().any(|atom| {
                iter::once(atom.get_root())
                    .chain(atom.get_aliases().values())
                    .any(|body| {
                        body.contains_symbol(GS.residue_map_id) && body.contains_symbol(Symbol::IF)
                    })
            });
        let build = |atoms, compiler_settings: &EvaluatorSettings| {
            GenericEvaluator::new_from_builder(
                atoms,
                param_builder,
                dual_shape.clone(),
                compiler_settings.optimization_settings(),
                compiler_settings,
            )
        };
        if !guarded_dispatch {
            return build(parametric_atoms, settings);
        }

        let mut compiler_settings = *settings;
        compiler_settings.cpe_iterations = Some(0);
        let source_bytes = parametric_atoms
            .iter()
            .map(AliasedAtom::get_byte_size)
            .sum::<usize>();
        if dual_shape.is_some()
            || orientations.len() > GUARDED_CPE_MAX_ORIENTATIONS
            || source_bytes > GUARDED_CPE_MAX_SOURCE_BYTES
        {
            return build(parametric_atoms, &compiler_settings);
        }

        let baseline = build(parametric_atoms.clone(), &compiler_settings)?;
        let baseline_program = baseline
            .rational
            .as_ref()
            .expect("fresh evaluators retain their rational program")
            .export_instructions();
        if !DispatchWork::can_trial(&baseline_program) {
            return Ok(baseline);
        }
        compiler_settings.cpe_iterations = Some(GUARDED_CPE_PASSES);
        let trial_started = Instant::now();
        let candidate = build(parametric_atoms, &compiler_settings).context(
            "Bounded common-pair elimination failed after zero-pass construction succeeded",
        )?;
        let candidate_program = candidate
            .rational
            .as_ref()
            .expect("fresh evaluators retain their rational program")
            .export_instructions();
        let use_candidate = candidate_program.sub_evaluators.is_empty()
            && DispatchWork::new(&baseline_program).improves(
                &DispatchWork::new(&candidate_program),
                param_builder,
                orientations,
                production_orientation_ids,
            );
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "bounded_guarded_cpe",
            source_bytes,
            selected = use_candidate,
            trial_elapsed_ms = trial_started.elapsed().as_secs_f64() * 1000.0,
            before_instructions = baseline_program.instructions.len(),
            after_instructions = candidate_program.instructions.len(),
            "Bounded common-pair elimination for guarded dispatch"
        );
        if use_candidate {
            Ok(candidate)
        } else {
            Ok(baseline)
        }
    }

    #[instrument(skip_all)]
    fn new_iterative(
        parametric_atom: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(GenericEvaluator, usize)> {
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Generating Iterative Evaluator");
        // Each output group contains one entry per generated orientation.

        Ok((
            GenericEvaluator::new_from_builder(
                parametric_atom.iter().flat_map(|atom| {
                    orientations.iter().zip(production_orientation_ids).map(
                        |(orientation, production_id)| {
                            // Select the complete residue-map entry before
                            // resolving its physical-direction metadata. An
                            // inactive entry may contain a selector-local
                            // inverse which becomes `0^-1` in another entry's
                            // physical sector; eliminating it afterwards is too
                            // late because Symbolica has already formed
                            // infinity.
                            // Each orientation is a separate output, so handles
                            // keep their names. Only bodies still reached after
                            // selection are specialized and retained.
                            let select = Self::residue_map_selector(orientation, *production_id);
                            let selected = Self::select_reachable(
                                atom,
                                |atom| GS.collect_orientation_if(select(atom)),
                                Atom::clone,
                            );
                            debug!(
                                "Selected iterative residue-map branch {}: {}",
                                production_id.0,
                                selected.log_print(Some(240))
                            );
                            selected
                        },
                    )
                }),
                param_builder,
                dual_shape.clone(),
                settings.optimization_settings(),
                settings,
            )?,
            orientations.len(),
        ))
    }

    #[instrument(skip_all)]
    fn new_summed_function_map(
        atoms: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard = crate::processes::enter_detailed_progress_span(
            "Generating Summed Function Map Evaluator",
        );
        if orientations.is_empty() {
            return Err(eyre!(
                "summed function-map evaluator requires at least one residue-map orientation"
            ));
        }
        // Select each residue-map entry symbolically, as the summed evaluator
        // does, and keep it behind the argument-free alias integrand(i, map_id).
        // Passing the selector and signs as call arguments bound them only
        // during linearization, so no downstream call simplified and the
        // program grew by orders of magnitude before common-subexpression
        // elimination.
        let sum = atoms
            .iter()
            .enumerate()
            .map(|(i, atom)| {
                let mut summed = AliasedAtom::default();
                let mut calls = Vec::with_capacity(orientations.len());
                for (orientation, production_id) in
                    orientations.iter().zip(production_orientation_ids)
                {
                    let (root, aliases) =
                        Self::select_orientation(atom, orientation, *production_id)
                            .into_inner_with_aliases();
                    let call = FunctionBuilder::new(GS.integrand)
                        .add_arg(i)
                        .add_arg(production_id.0)
                        .finish();
                    summed.register_alias(call.clone(), root);
                    for (alias, body) in aliases {
                        summed.register_alias(alias, body);
                    }
                    calls.push(call);
                }
                summed.map_root(|_| Atom::sum(calls))
            })
            .collect::<Vec<_>>();
        GenericEvaluator::new_from_builder(
            sum,
            param_builder,
            dual_shape.clone(),
            settings.optimization_settings(),
            settings,
        )
    }

    /// Bind every runtime orientation input after discarding inactive residue maps.
    fn residue_map_selector(
        orientation: &EdgeVec<Orientation>,
        production_id: OrientationID,
    ) -> impl Fn(&Atom) -> Atom + '_ {
        // GraphOrientation::select is a partial selector: undirected edges
        // are wildcards. A compiled evaluator instead binds those inputs to
        // zero, just like InputParams::set_orientation_values_impl.
        let undirected = orientation
            .iter()
            .filter(|(_, direction)| **direction == Orientation::Undirected)
            .map(|(edge, _)| Replacement::new(GS.sign(edge).to_pattern(), Atom::Zero))
            .collect::<Vec<_>>();
        move |atom| {
            let selected = orientation.select(production_id.select(atom));
            if undirected.is_empty() {
                selected
            } else {
                selected.replace_multiple(&undirected)
            }
        }
    }

    /// Specialize the selected alias DAG from its root. Alias handles remain
    /// opaque, and dependencies are discovered only after branch selection, so
    /// inactive scalar bodies never enter orientation substitution.
    fn select_orientation(
        atom: &AliasedAtom,
        orientation: &EdgeVec<Orientation>,
        production_id: OrientationID,
    ) -> AliasedAtom {
        Self::select_reachable(
            atom,
            Self::residue_map_selector(orientation, production_id),
            |alias| {
                let function = alias.as_fun_view().unwrap();
                FunctionBuilder::new(function.get_symbol())
                    .add_args(function.iter())
                    .add_arg(production_id.0)
                    .finish()
            },
        )
    }

    /// Apply `select` to the root and to each alias body reached from it after
    /// selection, renaming every reached handle with the injective `scope`.
    /// Unreached aliases are neither selected nor retained.
    fn select_reachable(
        atom: &AliasedAtom,
        select: impl Fn(&Atom) -> Atom,
        scope: impl Fn(&Atom) -> Atom,
    ) -> AliasedAtom {
        let aliases = atom.get_aliases();
        let max_handle_bytes = aliases
            .keys()
            .map(|handle| handle.as_view().get_data().len())
            .max()
            .unwrap_or(0);
        let mut renames = HashMap::<Atom, Atom>::new();
        let mut pending = Vec::new();
        let specialize =
            |expression: &Atom, renames: &mut HashMap<Atom, Atom>, pending: &mut Vec<Atom>| {
                select(expression).replace_map(|view, _, out| {
                    if view.get_data().len() <= max_handle_bytes
                        && let Some((alias, _)) = aliases.get_key_value(view.get_data())
                    {
                        let scoped = renames.entry(alias.clone()).or_insert_with(|| {
                            // Register before traversing the body: shared
                            // dependencies are visited once, including cycles.
                            pending.push(alias.clone());
                            scope(alias)
                        });
                        out.set_from_view(&scoped.as_view());
                    }
                })
            };
        let mut selected =
            AliasedAtom::from(specialize(atom.get_root(), &mut renames, &mut pending));
        while let Some(alias) = pending.pop() {
            let body = specialize(&aliases[&alias], &mut renames, &mut pending);
            selected.register_alias(renames[&alias].clone(), body);
        }
        selected
    }

    #[instrument(skip_all)]
    fn new_summed(
        atoms: &[AliasedAtom],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: &Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<GenericEvaluator> {
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Generating Summed Evaluator");
        // Atom addition preserves each selected branch's product factors and
        // cancels opposite branches before numerical evaluator construction.
        // Shared numerator bodies remain in the function map.
        let started = std::time::Instant::now();
        let mut selected_alias_bodies = 0;
        let sum = atoms
            .iter()
            .map(|atom| {
                orientations
                    .iter()
                    .zip(production_orientation_ids)
                    .map(|(orientation, production_id)| {
                        let selected = Self::select_orientation(atom, orientation, *production_id);
                        selected_alias_bodies += selected.get_aliases().len();
                        selected
                    })
                    .fold(AliasedAtom::default(), |acc, atom| {
                        acc.try_add(&atom).unwrap()
                    })
            })
            .collect::<Vec<_>>();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_summed_orientation_selection_done",
            atom_count = atoms.len(), orientation_count = orientations.len(),
            candidate_alias_bodies = atoms.iter().map(|atom| atom.get_aliases().len()).sum::<usize>()
                * orientations.len().min(production_orientation_ids.len()),
            selected_alias_bodies,
            summed_aliases = sum.iter().map(|atom| atom.get_aliases().len()).sum::<usize>(),
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Selected reachable scalar aliases before evaluator preparation"
        );

        GenericEvaluator::new_from_builder(
            sum,
            param_builder,
            dual_shape.clone(),
            settings.optimization_settings(),
            settings,
        )
    }
    pub fn new<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        orientations: &[EdgeVec<Orientation>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        let production_orientation_ids = (0..orientations.len())
            .map(OrientationID)
            .collect::<Vec<_>>();
        Ok(Self::new_with_timings(
            atoms,
            param_builder,
            &[],
            orientations,
            &production_orientation_ids,
            dual_shape,
            settings,
        )?
        .0)
    }

    #[cfg(test)]
    pub(crate) fn new_explicit_sum_with_timings<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::new_explicit_sum_with_timings_and_cache(
            atoms,
            param_builder,
            numerator_definitions,
            dual_shape,
            settings,
            None,
        )
    }

    pub(crate) fn new_explicit_sum_with_timings_and_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        let mut direct_settings = *settings;
        direct_settings.iterative_orientation_optimization = false;
        direct_settings.summed_function_map = false;
        direct_settings.summed = false;

        let atoms = atoms
            .iter()
            .map(Self::sum_residue_map_selectors)
            .collect::<Vec<_>>();
        let (mut stack, timings) = Self::new_with_timings_and_cache(
            &atoms,
            param_builder,
            numerator_definitions,
            &[],
            &[],
            dual_shape,
            &direct_settings,
            family_cache,
        )?;
        stack.explicit_orientation_sum_only = true;
        Ok((stack, timings))
    }

    pub(crate) fn from_integrand_with_timings(
        integrand: &Atom,
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        representation: RepresentationMode,
        orientation_catalog: Option<(&[EdgeVec<Orientation>], &[OrientationID])>,
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::from_integrand_with_timings_and_cache(
            integrand,
            param_builder,
            numerator_definitions,
            representation,
            orientation_catalog,
            dual_shape,
            settings,
            None,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn from_integrand_with_timings_and_cache(
        integrand: &Atom,
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        representation: RepresentationMode,
        orientation_catalog: Option<(&[EdgeVec<Orientation>], &[OrientationID])>,
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        if representation == RepresentationMode::Ltd {
            // LTD always executes the complete residue sum. A single internal
            // entry lets the existing evaluator layouts compile that expression
            // without exposing its physical residues as integration channels.
            let integrand = Self::sum_residue_map_selectors(integrand);
            let (mut stack, timings) = Self::new_with_timings_and_cache(
                &[integrand],
                param_builder,
                numerator_definitions,
                &[EdgeVec::from_iter(std::iter::empty::<Orientation>())],
                &[OrientationID(0)],
                dual_shape,
                settings,
                family_cache,
            )?;
            stack.explicit_orientation_sum_only = true;
            return Ok((stack, timings));
        }
        match orientation_catalog {
            Some((orientations, production_orientation_ids)) => Self::new_with_timings_and_cache(
                std::slice::from_ref(integrand),
                param_builder,
                numerator_definitions,
                orientations,
                production_orientation_ids,
                dual_shape,
                settings,
                family_cache,
            ),
            None => Self::new_explicit_sum_with_timings_and_cache(
                std::slice::from_ref(integrand),
                param_builder,
                numerator_definitions,
                dual_shape,
                settings,
                family_cache,
            ),
        }
    }

    fn preprocess_atom<A: AtomCore>(
        a: &A,
        atom_index: usize,
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        tensor_map: Option<&ParsingTensorMap<'_>>,
    ) -> Result<AliasedAtom> {
        let admission_started = std::time::Instant::now();
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(a.as_atom_view())?)?;
        crate::debug_tags!(#generation, #profile, #numerator, #compile, #summary;
            stage = "evaluator_stack_raw_root_admission",
            atom_index,
            input_bytes = a.as_atom_view().get_byte_size(),
            output_bytes = tensor.expression().as_view().get_byte_size(),
            elapsed_ms = admission_started.elapsed().as_secs_f64() * 1000.0,
            "Admitted scalar evaluator root before tensor preprocessing"
        );
        // Family calls have been replaced by their component shadows before
        // this boundary. Lower finite dots inside scalar arguments as well;
        // the component parser deliberately keeps those arguments opaque.
        let components_started = std::time::Instant::now();
        let tensor = tensor.expand_dots()?;
        crate::debug_tags!(#generation, #profile, #numerator, #compile, #summary;
            stage = "evaluator_stack_raw_root_scalar_components",
            atom_index,
            output_bytes = tensor.expression().as_view().get_byte_size(),
            elapsed_ms = components_started.elapsed().as_secs_f64() * 1000.0,
            "Lowered finite dot components in scalar evaluator arguments"
        );
        Self::preprocess_tensor(
            &tensor,
            atom_index,
            settings,
            tensor_map,
            |net, scalar_aliases, term_index, layout| {
                eyre::ensure!(
                    layout.order() == 0,
                    "scalar evaluator input retains {} tensor ports",
                    layout.order(),
                );
                let root = compact_factors::collect_compact_factors_within_budget(
                    match net.result_scalar()? {
                        ExecutionResult::One => Atom::num(1),
                        ExecutionResult::Zero => Atom::Zero,
                        ExecutionResult::Val(value) => value.into_owned(),
                    }
                    .as_view(),
                );
                let started = std::time::Instant::now();
                let input_bytes = root.as_view().get_byte_size();
                let (root, aliases) = net
                    .aliased_atom(scalar_aliases, root)
                    .into_inner_with_aliases();
                let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
                handles.sort();
                let renames = handles
                    .into_iter()
                    .enumerate()
                    .map(|(index, handle)| {
                        (
                            handle,
                            function!(alias_symbol, atom_index, term_index, index),
                        )
                    })
                    .collect::<HashMap<_, _>>();
                // Larger subtrees cannot match a handle; avoid hashing
                // their complete serialized contents during renaming.
                let max_handle_bytes = renames
                    .keys()
                    .map(|handle| handle.as_view().get_data().len())
                    .max()
                    .unwrap_or(0);
                let map = |atom: Atom| {
                    if renames.is_empty() {
                        return atom;
                    }
                    atom.replace_map(|view, _, out| {
                        if view.get_data().len() <= max_handle_bytes
                            && let Some(scoped) = renames.get(view.get_data())
                        {
                            out.set_from_view(&scoped.as_view());
                        }
                    })
                };
                let mut retained = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    // Spenso may store the entire scalar in a definition, leaving
                    // only a handle in the root. Collect each stored body before
                    // factor sharing, while singular factors are still visible.
                    let body = if body == alias {
                        body
                    } else {
                        map(compact_factors::collect_compact_factors_within_budget(
                            body.as_view(),
                        ))
                    };
                    retained.register_alias(renames[&alias].clone(), body);
                }
                crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                    stage = "evaluator_stack_parse_atom_alias_retention_done",
                    atom_index,
                    term_index,
                    input_bytes,
                    result_bytes = retained.get_byte_size(),
                    elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                    "Evaluator timing milestone"
                );
                Ok(retained)
            },
        )
    }

    fn retain_component_scalar_alias(scalar: &Atom) -> bool {
        // Keep guards visible until they enclose the complete branch, including
        // neighboring inverses.
        scalar.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
            && [
                OrientationID::symbol(),
                GS.theta,
                GS.orientation_delta,
                Symbol::IF,
            ]
            .into_iter()
            .all(|selector| !scalar.contains_symbol(selector))
    }

    fn preprocess_tensor(
        a: &SymbolicTensor<IndexedStructure>,
        atom_index: usize,
        settings: &EvaluatorSettings,
        tensor_map: Option<&ParsingTensorMap<'_>>,
        mut finish: impl FnMut(
            &ParsingNet,
            &ScalarAliases,
            usize,
            &CanonicalLayout,
        ) -> Result<AliasedAtom>,
    ) -> Result<AliasedAtom> {
        let atom_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_start",
            atom_index,
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        // The shared carrier owns admission and tensor identities. Physical
        // component indices are reversibly encoded only for that strict boundary.
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let input = if settings.do_algebra {
            a.clone()
        } else {
            a.with_produced_expression(a.expression().to_cof_dimension_invariants())?
        };
        let network_input = if settings.do_algebra {
            let simplified = input.simplify_algebra(&idenso::tensor::AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })?;
            // Algebra borrows its input, whose cached graph is no longer needed.
            drop(input);
            let completion_started = std::time::Instant::now();
            let contracted = simplified.contract(idenso::tensor::ContractSettings {
                collect_chains: false,
                collect_traces: false,
                ..Default::default()
            })?;
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_post_algebra_contraction",
                atom_index,
                certified_complete = simplified.contraction_complete(),
                expression_changed = contracted.expression() != simplified.expression(),
                elapsed_ms = completion_started.elapsed().as_secs_f64() * 1000.0,
                "Completed evaluator structural contraction"
            );
            contracted
        } else {
            input
        };
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_normalization_done",
            atom_index,
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Admitted evaluator tensor input"
        );
        let execute = |net: &mut ParsingNet| -> Result<()> {
            macro_rules! execute_min_result_rank {
                ($execution_strategy:ty) => {
                    match settings.tensor_network_contraction_order {
                        TensorNetworkContractionOrder::IntermediateCost => net
                            .execute::<$execution_strategy, MinIntermediateCost, _, _, _>(
                                TENSORLIB.read().unwrap().deref(),
                                FUN_LIB.deref(),
                            ),
                        TensorNetworkContractionOrder::SparseAtomAware => net
                            .execute::<$execution_strategy, MinResultRank, _, _, _>(
                                TENSORLIB.read().unwrap().deref(),
                                FUN_LIB.deref(),
                            ),
                        TensorNetworkContractionOrder::AtomAware => net
                            .execute::<$execution_strategy, MinResultRankWith<
                                { PAIR_SCORE_ATOM_AWARE },
                                { DEFAULT_EXACT_JOIN_LIMIT },
                            >, _, _, _>(
                                TENSORLIB.read().unwrap().deref(), FUN_LIB.deref()
                            ),
                        TensorNetworkContractionOrder::ResultRankOnly => net
                            .execute::<$execution_strategy, MinResultRankWith<
                                { PAIR_SCORE_RESULT_RANK_ONLY },
                                { DEFAULT_EXACT_JOIN_LIMIT },
                            >, _, _, _>(
                                TENSORLIB.read().unwrap().deref(), FUN_LIB.deref()
                            ),
                        TensorNetworkContractionOrder::EntryAware => net
                            .execute::<$execution_strategy, MinResultRankWith<
                                { PAIR_SCORE_ENTRY_AWARE },
                                { DEFAULT_EXACT_JOIN_LIMIT },
                            >, _, _, _>(
                                TENSORLIB.read().unwrap().deref(), FUN_LIB.deref()
                            ),
                    }
                };
            }

            match settings.spenso_execution_mode {
                (ExecutionMode::Sequential, ContractionMode::SmallestDegree) => {
                    net.execute::<Sequential, SmallestDegree, _, _, _>(
                        TENSORLIB.read().unwrap().deref(),
                        FUN_LIB.deref(),
                    )?;
                }
                (ExecutionMode::Sequential, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(Sequential)?;
                }
                (ExecutionMode::SequentialRef, ContractionMode::SmallestDegree) => {
                    net.execute::<SequentialRef, SmallestDegree, _, _, _>(
                        TENSORLIB.read().unwrap().deref(),
                        FUN_LIB.deref(),
                    )?;
                }
                (ExecutionMode::SequentialRef, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(SequentialRef)?;
                }
                (ExecutionMode::SequentialExtract, ContractionMode::SmallestDegree) => {
                    net.execute::<SequentialExtract, SmallestDegree, _, _, _>(
                        TENSORLIB.read().unwrap().deref(),
                        FUN_LIB.deref(),
                    )?;
                }
                (ExecutionMode::SequentialExtract, ContractionMode::MinResultRank) => {
                    execute_min_result_rank!(SequentialExtract)?;
                }
                _ => {
                    net.execute::<Sequential, SmallestDegree, _, _, _>(
                        TENSORLIB.read().unwrap().deref(),
                        FUN_LIB.deref(),
                    )?;
                }
            }

            // println!("Executing ", net.dot_pretty());
            net.execute::<SequentialRef, SmallestDegree, _, _, _>(
                TENSORLIB.read().unwrap().deref(),
                FUN_LIB.deref(),
            )?;

            Ok(())
        };

        let parse_settings = ParseSettings {
            shorthand_parsing: ShorthandParsing::Expand {
                schoonschip: SchoonschipExpansionMode {
                    inner_products: false,
                    expand_schoonship: true,
                    expand_inside_chains: true,
                },
                trace: true,
                chain: true,
            },
            ..Default::default()
        };
        // Retain the checked carrier until the component library owns its ports.
        // Energy surfaces are scalar functions; their lowering preserves the interface.
        let network_input = if network_input.expression().contains_symbol(GS.esurface) {
            network_input
                .with_produced_expression(GS.lower_esurfaces(network_input.expression()))?
        } else {
            network_input
        };
        let net: Canonicalized<ParsingNet> = network_input.into_network(
            TENSORLIB.read().unwrap().deref(),
            FUN_LIB.deref(),
            &parse_settings,
            Some(&cooking),
        )?;
        let (net, layout) = net.into_parts();
        let mut net = net.map_result(Ok::<_, eyre::Report>, |tensor| match tensor_map {
            Some(map) => map(tensor),
            None => Ok(tensor),
        })?;
        // Component-network scalar storage remains independent of symbolic
        // tensor reduction. The finishers scope those scalar references once.
        let term_index = 0;
        let scalar_aliases =
            net.alias_scalar_refs(|_, scalar| Self::retain_component_scalar_alias(scalar));
        let closed_sum_boundaries = net.graph.contract_ready_sum_boundaries();
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_tensor_boundaries_done",
            atom_index,
            term_index,
            closed_sum_boundaries,
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Prepared finite tensor contractions through retained sums"
        );
        execute(&mut net)?;
        let result = finish(&net, &scalar_aliases, term_index, &layout).map_err(|error| {
            error.with_note(|| format!("Network looks like: {}", net.dot_pretty()))
        });
        crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
            stage = "evaluator_stack_parse_atom_done",
            atom_index,
            success = result.is_ok(),
            result_bytes = result.as_ref().map_or(0, AliasedAtom::get_byte_size),
            elapsed_ms = atom_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        result
    }

    #[instrument(skip_all, err)]
    pub fn new_with_timings<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        Self::new_with_timings_and_cache(
            atoms,
            param_builder,
            numerator_definitions,
            orientations,
            production_orientation_ids,
            dual_shape,
            settings,
            None,
        )
    }

    #[instrument(skip_all, err)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new_with_timings_and_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        numerator_definitions: &[Arc<NumeratorDefinition>],
        orientations: &[EdgeVec<Orientation>],
        production_orientation_ids: &[OrientationID],
        dual_shape: Option<Vec<Vec<usize>>>,
        settings: &EvaluatorSettings,
        family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Self, EvaluatorBuildTimings)> {
        if orientations.len() != production_orientation_ids.len() {
            return Err(eyre!(
                "runtime orientation catalog has {} physical entries but {} exact residue-map IDs",
                orientations.len(),
                production_orientation_ids.len()
            ));
        }
        let _progress_guard =
            crate::processes::enter_detailed_progress_span("Building Evaluator Stack");
        let started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_start",
            atom_count = atoms.len(),
            orientation_count = orientations.len(),
            iterative_orientation_optimization = settings.iterative_orientation_optimization,
            inline_numerator_functions = settings.inline_numerator_functions,
            summed_function_map = settings.summed_function_map,
            summed = settings.summed,
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        let mut timings = EvaluatorBuildTimings::default();
        let spenso_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_parse_atoms_start",
            atom_count = atoms.len(),
            do_algebra = settings.do_algebra,
            "Evaluator timing milestone"
        );
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_scalar_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let (parsed_atoms, prepared_builder) = Self::preprocess_numerator_families_with_cache(
            atoms,
            param_builder,
            numerator_definitions,
            settings,
            alias_symbol,
            if settings.inline_numerator_functions {
                InliningPolicy::Always
            } else {
                InliningPolicy::Never
            },
            family_cache,
        )?;
        let parsed_atoms = parsed_atoms
            .into_iter()
            .map(|atom| Self::share_scalar_factors(atom, &prepared_builder))
            .collect::<Vec<_>>();
        let param_builder = &prepared_builder;
        timings.spenso_time += spenso_started.elapsed();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_parse_atoms_done",
            atom_count = parsed_atoms.len(),
            orientation_count = orientations.len(),
            elapsed_ms = timings.spenso_time.as_secs_f64() * 1000.0,
            total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        let symbolica_started = std::time::Instant::now();
        let iterative_started = std::time::Instant::now();
        let iterative = if settings.iterative_orientation_optimization {
            Some(
                Self::new_iterative(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create iterative evaluator")?,
            )
        } else {
            None
        };
        if settings.iterative_orientation_optimization {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_iterative_done",
                orientation_count = orientations.len(),
                elapsed_ms = iterative_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let summed_function_map_started = std::time::Instant::now();
        let summed_function_map = if settings.summed_function_map {
            Some(
                Self::new_summed_function_map(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create summed function map")?,
            )
        } else {
            None
        };
        if settings.summed_function_map {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_summed_function_map_done",
                orientation_count = orientations.len(),
                elapsed_ms = summed_function_map_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let summed_started = std::time::Instant::now();
        let summed = if settings.summed {
            Some(
                Self::new_summed(
                    &parsed_atoms,
                    param_builder,
                    orientations,
                    production_orientation_ids,
                    &dual_shape,
                    settings,
                )
                .with_context(|| "Failed to create summed ")?,
            )
        } else {
            None
        };
        if settings.summed {
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_stack_new_summed_done",
                orientation_count = orientations.len(),
                elapsed_ms = summed_started.elapsed().as_secs_f64() * 1000.0,
                total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
        }

        let single_started = Instant::now();
        // The optional variants have finished borrowing these scalars. Transfer
        // them to the final evaluator instead of retaining a second full copy.
        let single_parametric = Self::new_single_parametric(
            parsed_atoms,
            param_builder,
            orientations,
            production_orientation_ids,
            &dual_shape,
            settings,
        )
        .with_context(|| "Failed to create parametric")?;
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_single_parametric_done",
            orientation_count = orientations.len(),
            elapsed_ms = single_started.elapsed().as_secs_f64() * 1000.0,
            total_elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        timings.symbolica_time += symbolica_started.elapsed();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_new_done",
            atom_count = atoms.len(),
            orientation_count = orientations.len(),
            elapsed_ms = started.elapsed().as_secs_f64() * 1000.0,
            spenso_ms = timings.spenso_time.as_secs_f64() * 1000.0,
            symbolica_ms = timings.symbolica_time.as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        Ok((
            EvaluatorStack {
                explicit_orientation_sum_only: false,
                production_orientation_ids: production_orientation_ids.to_vec(),
                single_parametric,
                iterative,
                summed_function_map,
                summed,
            },
            timings,
        ))
    }

    fn evaluate_parametric<'a, T: FloatLike, OID: IndexLike>(
        &'a mut self,
        mut input: InputParams<'a, T>,
        orientations: SingleOrAllOrientations<'a, OID>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Vec<DualOrNot<Complex<F<T>>>>
    where
        usize: From<OID>,
    {
        let mut result: Option<Vec<DualOrNot<Complex<F<T>>>>> = None;
        for (orientation_id, e) in orientations.iter() {
            input.set_residue_map_id(self.production_orientation_ids[usize::from(orientation_id)]);
            input.set_orientation_values(e);
            let output = evaluate_evaluator(
                &mut self.single_parametric,
                input.as_slice(),
                evaluation_metadata,
            );
            if let Some(result) = &mut result {
                for (r, v) in result.iter_mut().zip(output) {
                    *r += v;
                }
            } else {
                result = Some(output)
            }
        }
        result.unwrap()
    }

    fn evaluate_iterative<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some((iterative, len)) = &mut self.iterative else {
            return Err(eyre!(
                "Iterative evaluator not available. Regenerate with iterative set to true."
            ));
        };

        let output = evaluate_evaluator(iterative, input.as_slice(), evaluation_metadata);
        if *len == 0 {
            return Err(eyre!("Iterative evaluator has no generated orientations"));
        }

        let mut values = output.into_iter();
        let mut result = Vec::with_capacity(values.len() / *len);
        while let Some(mut sum) = values.next() {
            for _ in 1..*len {
                sum += values
                    .next()
                    .ok_or_else(|| eyre!("Iterative evaluator returned an incomplete group"))?;
            }
            result.push(sum);
        }
        Ok(result)
    }

    fn evaluate_summed_fnmap<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some(summed_function_map) = &mut self.summed_function_map else {
            return Err(eyre!(
                "Runtime requested evaluator_method=SummedFunctionMap, but this integrand was generated without a summed function-map evaluator. Regenerate with global.generation.evaluator.summed_function_map=true, or set process runtime general.evaluator_method=SingleParametric."
            ));
        };

        // if let Some(exprs) = &summed_function_map.exprs {
        //     for e in exprs {
        //         debug!(expr=%e.log_print(None),"Summed evaluator");
        //     }
        // }

        Ok(evaluate_evaluator(
            summed_function_map,
            input.as_slice(),
            evaluation_metadata,
        ))
    }

    fn evaluate_summed<'a, T: FloatLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>> {
        let Some(summed) = &mut self.summed else {
            return Err(eyre!(
                "Summed evaluator not available. Regenerate with summed set to true."
            ));
        };

        Ok(evaluate_evaluator(
            summed,
            input.as_slice(),
            evaluation_metadata,
        ))
    }
    #[instrument(
        name = "evaluate",
        level = "debug",
        skip(
            self,
            input,
            orientations,
            settings,
            evaluation_metadata,
        ),
        fields(
            num_orientations = orientations.len(),
            method = ?settings.general.evaluator_method,
        )
    )]
    pub fn evaluate<'a, T: FloatLike, OID: IndexLike>(
        &'a mut self,
        input: InputParams<'a, T>,
        orientations: SingleOrAllOrientations<'a, OID>,
        settings: &RuntimeSettings,
        evaluation_metadata: &mut EvaluationMetaData,
    ) -> Result<Vec<DualOrNot<Complex<F<T>>>>>
    where
        usize: From<OID>,
    {
        if self.explicit_orientation_sum_only {
            if !orientations.is_all() {
                return Err(eyre!(
                    "An explicit orientation-sum evaluator already contains the complete orientation sum and cannot select an individual orientation"
                ));
            }

            // LTD may compile additional layouts of this same complete sum.
            // CFF explicit-sum stacks retain their single-parametric program.
            match settings.general.evaluator_method {
                EvaluatorMethod::Iterative if self.iterative.is_some() => {
                    return self.evaluate_iterative(input, evaluation_metadata);
                }
                EvaluatorMethod::SummedFunctionMap if self.summed_function_map.is_some() => {
                    return self.evaluate_summed_fnmap(input, evaluation_metadata);
                }
                EvaluatorMethod::Summed if self.summed.is_some() => {
                    return self.evaluate_summed(input, evaluation_metadata);
                }
                _ => {}
            }

            // The atom already contains the complete orientation sum, so
            // applying orientation selection again would double count it.
            return Ok(evaluate_evaluator(
                &mut self.single_parametric,
                input.as_slice(),
                evaluation_metadata,
            ));
        }

        if !orientations.is_all()
            && !matches!(
                settings.general.evaluator_method,
                EvaluatorMethod::SingleParametric
            )
        {
            return Err(eyre!(
                "Runtime evaluator_method={:?} cannot select individual orientations; use SingleParametric for Monte Carlo sampling or runtime filtering over orientations.",
                settings.general.evaluator_method
            ));
        }

        match settings.general.evaluator_method {
            EvaluatorMethod::SingleParametric => {
                Ok(self.evaluate_parametric(input, orientations, evaluation_metadata))
            }
            EvaluatorMethod::Iterative => self.evaluate_iterative(input, evaluation_metadata),
            EvaluatorMethod::SummedFunctionMap => {
                self.evaluate_summed_fnmap(input, evaluation_metadata)
            }
            EvaluatorMethod::Summed => self.evaluate_summed(input, evaluation_metadata),
        }
    }

    #[instrument(
          name = "compile",
          level = "info",
          skip(self, path, name, frozen_mode),
          fields(
              name = %name.as_ref(),
              path = %path.as_ref().display(),
          )
      )]
    pub fn compile(
        &mut self,
        name: impl AsRef<str>,
        path: impl AsRef<Path>,
        frozen_mode: &FrozenCompilationMode,
    ) -> Result<()> {
        let name = name.as_ref();
        self.single_parametric.compile_external(
            path.as_ref().join(name).with_extension("cpp"),
            name,
            path.as_ref().join(name).with_extension("so"),
            frozen_mode,
        )?;

        if let Some((iterative, _)) = &mut self.iterative {
            iterative.compile_external(
                path.as_ref()
                    .join(format!("{}_iterative", name))
                    .with_extension("cpp"),
                format!("{}_iterative", name),
                path.as_ref()
                    .join(format!("{}_iterative", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }

        if let Some(summed_function_map) = &mut self.summed_function_map {
            summed_function_map.compile_external(
                path.as_ref()
                    .join(format!("{}_summed_function_map", name))
                    .with_extension("cpp"),
                format!("{}_summed_function_map", name),
                path.as_ref()
                    .join(format!("{}_summed_function_map", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }

        if let Some(summed) = &mut self.summed {
            summed.compile_external(
                path.as_ref()
                    .join(format!("{}_summed", name))
                    .with_extension("cpp"),
                format!("{}_summed", name),
                path.as_ref()
                    .join(format!("{}_summed", name))
                    .with_extension("so"),
                frozen_mode,
            )?;
        }
        Ok(())
    }

    pub(crate) fn for_each_generic_evaluator_mut(
        &mut self,
        mut f: impl FnMut(&mut GenericEvaluator) -> Result<()>,
    ) -> Result<()> {
        f(&mut self.single_parametric)?;

        if let Some((iterative, _)) = &mut self.iterative {
            f(iterative)?;
        }

        if let Some(summed_function_map) = &mut self.summed_function_map {
            f(summed_function_map)?;
        }

        if let Some(summed) = &mut self.summed {
            f(summed)?;
        }

        Ok(())
    }
}

/// Dual shape and statically zero `(parameter, derivative component)` seeds.
type EvaluatorDualConfig = (Vec<Vec<usize>>, Vec<(usize, usize)>);

#[derive(Clone, Encode, Decode, Debug)]
#[trait_decode(trait = GammaLoopContext)]
pub struct GenericEvaluator {
    /// Stored roots when `store_atom` is enabled; evaluate them with the
    /// associated function map, including the definitions in `fn_map_entries`.
    pub exprs: Option<Vec<Atom>>,
    /// Stored function-map entries, including retained scalar alias definitions.
    pub fn_map_entries: Vec<FnMapEntry>,
    pub exprs_len: usize,
    pub backend_policy: EvaluatorBackendPolicy,
    pub rational: Option<ExpressionEvaluator<symbolica::domains::float::Complex<Rational>>>,
    pub f64_compiled: Option<ExternalCompiledArtifact>,
    pub f64_eager: ExpressionEvaluator<Complex<F<f64>>>,
    pub f128: ExpressionEvaluator<Complex<F<f128>>>,
    pub dual_shape: Option<Vec<Vec<usize>>>,
    pub arb: ExpressionEvaluator<Complex<F<ArbPrec>>>,
    /// Only sampling programs warm this source lane; physical evaluators keep it empty.
    pub(crate) sampling_fixed256: RuntimeCache<ExpressionEvaluator<Complex<F<SamplingFloat>>>>,
    pub(crate) loaded_f64_compiled: RuntimeCache<CompiledComplexEvaluatorSpenso>,
    pub(crate) symjit_f64: RuntimeCache<SymjitComplexEvaluatorGL>,
    pub(crate) active_f64_backend: RuntimeCache<ActiveF64Backend>,
}

impl GenericEvaluator {
    pub(crate) fn into_eager_only(mut self) -> Self {
        self.backend_policy = EvaluatorBackendPolicy::EagerOnly;
        self.activate_eager_only();
        self
    }

    fn activate_eager_only(&mut self) {
        self.f64_compiled = None;
        self.activate_eager();
    }

    pub(super) fn is_eager_only(&self) -> bool {
        matches!(self.backend_policy, EvaluatorBackendPolicy::EagerOnly)
    }

    pub(crate) fn compute_out_size(&self) -> usize {
        let number_type_size = if let Some(dual_shape) = &self.dual_shape {
            dual_shape.len()
        } else {
            1
        };

        number_type_size * self.exprs_len
    }

    pub(crate) fn compile_external(
        &mut self,
        cpp_path: impl AsRef<Path>,
        function_name: impl AsRef<str>,
        lib_path: impl AsRef<Path>,
        frozen_mode: &FrozenCompilationMode,
    ) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        let compile_options = frozen_mode
            .to_symbolica_compile_options()
            .ok_or_else(|| eyre!("Frozen mode {frozen_mode} is not externally compiled"))?;
        let compiled = self
            .f64_eager
            .export_cpp::<Complex<f64>>(
                cpp_path.as_ref(),
                function_name.as_ref(),
                frozen_mode.export_settings(),
            )
            .map_err(|err| eyre!(err))?
            .compile(lib_path.as_ref(), compile_options)
            .map_err(|err| eyre!(err))?;
        let loaded = compiled.load().map_err(|err| eyre!(err))?;

        self.f64_compiled = Some(ExternalCompiledArtifact::new(
            lib_path.as_ref(),
            function_name.as_ref(),
        ));
        self.loaded_f64_compiled.set(loaded);
        self.symjit_f64.invalidate();
        self.active_f64_backend
            .set(ActiveF64Backend::from_frozen_mode(frozen_mode));
        Ok(())
    }

    pub(crate) fn activate_eager(&mut self) {
        self.loaded_f64_compiled.invalidate();
        self.symjit_f64.invalidate();
        self.active_f64_backend.set(ActiveF64Backend::Eager);
    }

    pub(crate) fn activate_symjit(&mut self, options: &CompilationOptionsSnapshot) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        // Use the same numeric program as eager and external compilation. Rational
        // constant slots (such as pi) remain placeholders until domain mapping.
        // SymJIT cannot compact some complex temporary layouts. Direct translation
        // emits real branches and forces O2. The configured level (capped at O2)
        // and cse=false only affect indirect translation: its function-result cache
        // crosses inactive branches, and optimization can drop stores that later
        // calls still read. Symbolica already shares expressions in this program.
        let evaluator = self
            .f64_eager
            .clone()
            .map_coeff(&|c| SymComplex::new(c.re.0, c.im.0))
            .jit_compile(
                JITCompilationSettings::new()
                    .direct_translation(options.jit_direct_translation)
                    .optimization_level(usize::from(options.optimization_level).min(2) as u8)
                    .with_option("compact", "false")
                    .with_option("cse", "false"),
            )
            .map_err(|err| eyre!(err))?;
        self.loaded_f64_compiled.invalidate();
        self.symjit_f64.set(SymjitComplexEvaluatorGL(evaluator));
        self.active_f64_backend.set(ActiveF64Backend::Symjit);
        Ok(())
    }

    pub(crate) fn activate_external_from_artifact(
        &mut self,
        backend: ActiveF64Backend,
    ) -> Result<()> {
        if self.is_eager_only() {
            self.activate_eager_only();
            return Ok(());
        }

        let compiled = self
            .f64_compiled
            .as_ref()
            .ok_or_else(|| eyre!("No external compiled artifact is stored for this evaluator"))?;
        let loaded = compiled.load().map_err(|err| eyre!(err))?;
        self.symjit_f64.invalidate();
        self.loaded_f64_compiled.set(loaded);
        self.active_f64_backend.set(backend);
        Ok(())
    }

    pub(crate) fn has_external_compiled_artifact(&self) -> bool {
        self.is_eager_only() || self.f64_compiled.is_some()
    }

    pub(crate) fn active_f64_backend(&self) -> ActiveF64Backend {
        if self.is_eager_only() {
            return ActiveF64Backend::Eager;
        }

        self.active_f64_backend
            .as_ref()
            .copied()
            .unwrap_or(ActiveF64Backend::Eager)
    }

    pub(crate) fn new_from_builder<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        builder: &ParamBuilder<f64>,
        dual_shape: Option<Vec<Vec<usize>>>,
        optimization_settings: OptimizationSettings,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        let params: Vec<Atom> = (&builder.pairs)
            .into_iter()
            .flat_map(|p| p.params.clone())
            .collect();

        let dual_dim = dual_shape.as_ref().map_or(1, Vec::len);
        let real_params = builder.pairs.real_param_indices(
            dual_dim,
            params.len(),
            builder.values.first().map(Vec::as_slice),
        );
        let dual_config = dual_shape.map(|shape| {
            let zero_components = builder
                .pairs
                .constant_dual_zero_components(shape.len(), params.len());
            (shape, zero_components)
        });

        Self::new_from_raw_params_impl(
            atoms,
            &params,
            &builder.fn_map,
            builder.reps.clone(),
            optimization_settings,
            dual_config,
            &real_params,
            settings,
        )
    }

    pub(crate) fn new_from_raw_params<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        params: &[Atom],
        fn_map: &FunctionMap,
        fn_map_entries: Vec<FnMapEntry>,
        optimization_settings: OptimizationSettings,
        dual_config: Option<EvaluatorDualConfig>,
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        Self::new_from_raw_params_impl(
            atoms,
            params,
            fn_map,
            fn_map_entries,
            optimization_settings,
            dual_config,
            &[],
            settings,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn new_from_raw_params_impl<I: IntoIterator<Item: Into<AliasedAtom>>>(
        atoms: I,
        params: &[Atom],
        fn_map: &FunctionMap,
        mut fn_map_entries: Vec<FnMapEntry>,
        optimization_settings: OptimizationSettings,
        dual_config: Option<EvaluatorDualConfig>,
        real_params: &[usize],
        settings: &EvaluatorSettings,
    ) -> Result<Self> {
        // Known-zero seed components belong to the compiled program. Supplying
        // them to Symbolica avoids evaluating a zero tangent times a singular
        // derivative of a prepared-only subexpression, such as sqrt(m) at m=0.
        // The serialized shape and input layout stay unchanged; simplification
        // is retained in the rational program and every native specialization.
        let (dual_shape, zero_components) =
            dual_config.map_or((None, Vec::new()), |(shape, zeros)| (Some(shape), zeros));
        if let Some(shape) = &dual_shape
            && zero_components.iter().any(|&(parameter, component)| {
                parameter >= params.len() || component == 0 || component >= shape.len()
            })
        {
            return Err(eyre!(
                "statically zero dual seeds must refer to valid derivative components"
            ));
        }
        let evaluator_replacements = if settings.do_fn_map_replacements {
            fn_map_entries
                .iter()
                .filter(|entry| entry.inlining != InliningPolicy::Never)
                .map(|entry| entry.replacement())
                .collect::<Vec<_>>()
        } else {
            Vec::new()
        };

        // Vakint and older Symbolica states represent the imaginary unit as a
        // symbolic constant. The evaluator domain expects the exact complex
        // coefficient used by current Symbolica instead.
        let mut fn_map = fn_map.clone();
        fn_map
            .add_aliases([
                (Atom::var(vakint::symbols::S.cmplx_i), Atom::i()),
                (Atom::var(symbol!("symbolica::𝑖")), Atom::i()),
            ])
            .map_err(|e| eyre!("Failed to register the imaginary-unit constant: {e}"))?;

        for replacement in &evaluator_replacements {
            crate::debug_tags!(#generation, #compile, #term, #dump;
                stage = "evaluator_function_map_replacement",
                file.replacement = %replacement,
                "Evaluator function-map replacement"
            );
        }

        let preparation_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_expression_preparation_start",
            replacement_count = evaluator_replacements.len(),
            "Evaluator timing milestone"
        );
        let atoms: Vec<AliasedAtom> = atoms.into_iter().map(Into::into).collect();
        // A fresh symbol also avoids definitions supplied only through the
        // opaque FunctionMap; its registration API silently keeps duplicate keys.
        let alias_symbol = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let name = format!("gammalooprs::evaluator_retained_scalar_{scope}");
            if get_symbol!(name.as_str()).is_none() {
                break symbol!(name.as_str());
            }
        };
        let exprs: Vec<AliasedAtom> = atoms
            .into_iter()
            .enumerate()
            .map(|(atom_index, atom)| {
                let (root, aliases) = atom.into_inner_with_aliases();
                let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
                handles.sort();
                let renames = handles
                    .into_iter()
                    .enumerate()
                    .map(|(index, handle)| (handle, function!(alias_symbol, atom_index, index)))
                    .collect::<HashMap<_, _>>();
                // Alias keys may have any Atom kind. Their maximum byte length
                // excludes impossible matches without hashing large subtrees.
                let max_handle_bytes = renames
                    .keys()
                    .map(|handle| handle.as_view().get_data().len())
                    .max()
                    .unwrap_or(0);
                let map = |atom: Atom| {
                    let atom = if renames.is_empty() {
                        atom
                    } else {
                        atom.replace_map(|view, _, out| {
                            if view.get_data().len() <= max_handle_bytes
                                && let Some(scoped) = renames.get(view.get_data())
                            {
                                out.set_from_view(&scoped.as_view());
                            }
                        })
                    };
                    // An empty replacement pass still copies the entire Atom.
                    // Preserve ownership when function-map substitution is disabled.
                    if evaluator_replacements.is_empty() {
                        atom
                    } else {
                        atom.replace_multiple(&evaluator_replacements)
                            .replace_multiple(&evaluator_replacements)
                    }
                };
                let mut retained = AliasedAtom::from(map(root));
                for (alias, body) in aliases {
                    let rhs = if body == alias { body } else { map(body) };
                    retained.register_alias(renames[&alias].clone(), rhs);
                }
                retained
            })
            .collect();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_expression_preparation_done",
            atom_count = exprs.len(),
            elapsed_ms = preparation_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );
        // M remains an ordinary runtime input even when `store_atom` is disabled
        // or the emitted sources do not use it. Runtime validation requires a
        // nonzero value without inspecting or expanding shared function bodies.

        let recorded_function_body_bytes = fn_map_entries
            .iter()
            .map(|entry| entry.rhs.as_view().get_byte_size())
            .sum::<usize>();
        let max_recorded_function_body_bytes = fn_map_entries
            .iter()
            .map(|entry| entry.rhs.as_view().get_byte_size())
            .max()
            .unwrap_or(0);
        let shared_function_count = fn_map_entries
            .iter()
            .filter(|entry| entry.inlining == InliningPolicy::Never && !entry.is_alias)
            .count();
        let mut tree: Option<ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>>> = None;
        for (atom_index, n) in exprs.iter().enumerate() {
            // Optional source capture includes recorded function bodies as well
            // as the aliased outer atom. Keep all numerators factorized.
            crate::debug_tags!(#generation, #compile, #evaluator_input, #dump;
                stage = "evaluator_symbolica_input_dump",
                atom_index,
                file.evaluator_input = %serde_json::to_string(&serde_json::json!({
                    "root": n.get_root().to_canonical_string(),
                    "aliases": n.get_aliases().iter().map(|(key, body)|
                        (key.to_canonical_string(), body.to_canonical_string())).collect::<Vec<_>>(),
                    "functions": fn_map_entries.iter().map(|entry| entry.archive::<String>()).collect::<Result<Vec<_>>>()?,
                    "parameters": params.iter().map(AtomCore::to_canonical_string).collect::<Vec<_>>(),
                    "dual_shape": dual_shape,
                    "optimization_settings": optimization_settings,
                }))?,
                "Factorized evaluator source before construction"
            );
            let build_started = std::time::Instant::now();
            crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                stage = "evaluator_symbolica_build_start",
                atom_index,
                atom_bytes = n.get_byte_size(),
                root_bytes = n.get_root().as_view().get_byte_size(),
                scalar_alias_count = n.get_aliases().len(),
                recorded_function_count = fn_map_entries.len(),
                recorded_function_body_bytes,
                max_recorded_function_body_bytes,
                shared_function_count,
                dual = dual_shape.is_some(),
                "Evaluator timing milestone"
            );
            let eval: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = n
                .get_root()
                .evaluator(params)
                .function_map(fn_map.clone())
                .add_aliases(n.get_aliases().iter().map(|(alias, body)| (alias.clone(), body.clone())))
                .map_err(|e| eyre!(e))?
                .optimization_settings(optimization_settings.clone())
                .build()
                .map_err(|e| {
                    let mut settings = SpensoPrintSettings::compact().nice_symbolica();
                    settings.layout.max_line_length = Some(120);
                    settings.namespaces.hide_all_namespaces = false;
                    eyre!(
                        "Failed to create evaluator for atom: {:120}\n: {}, with params: \n {:120}, and fn_map_entries: \n {}",
                        n.render().with(&settings),
                        e,
                        params
                            .iter()
                            .map(|a| a.to_string())
                            .collect::<Vec<_>>()
                            .join(", "),
                        fn_map_entries
                            .iter()
                            .map(|a| format!("{}->{}\n",a.lhs,a.rhs))
                            .collect::<Vec<_>>()
                            .join(", "),
                    )
                })?;

            let operations = eval.count_operations();
            crate::debug_tags!(#generation, #profile, #compile, #term, #summary;
                stage = "evaluator_symbolica_build_done",
                root_additions = operations.additions,
                root_multiplications = operations.multiplications,
                root_inversions = operations.inversions,
                root_function_calls = operations.function_calls,
                atom_index,
                elapsed_ms = build_started.elapsed().as_secs_f64() * 1000.0,
                "Evaluator timing milestone"
            );
            tree = Some(if let Some(mut tree) = tree {
                tree.merge(eval, settings.cpe_iterations)
                    .map_err(|e| eyre!("Failed to merge evaluators: {}", e))?;
                tree
            } else {
                eval
            });
        }

        let mut tree = tree.ok_or_else(|| eyre!("No expressions to evaluate"))?;
        let exprs_len = exprs.len();
        // The program owns its data. Release unstored source expressions before
        // constructing dual and numeric programs, which can themselves be large.
        let exprs = if settings.store_atom {
            Some(
                exprs
                    .into_iter()
                    .map(|atom| {
                        let (root, aliases) = atom.into_inner_with_aliases();
                        for (alias, rhs) in aliases {
                            fn_map_entries.push(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: true,
                                tags: alias
                                    .as_fun_view()
                                    .unwrap()
                                    .iter()
                                    .map(|arg| arg.to_owned())
                                    .collect(),
                                lhs: alias,
                                rhs,
                                args: Vec::new(),
                            });
                        }
                        root
                    })
                    .collect(),
            )
        } else {
            drop(exprs);
            None
        };
        drop(fn_map);

        let domains_started = std::time::Instant::now();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_numeric_programs_start",
            "Evaluator timing milestone"
        );
        if let Some(dual_shape) = &dual_shape {
            let dual = HyperDual::<SymComplex<Rational>>::new(dual_shape.clone());
            let dualizer = Dualizer::new(dual, zero_components);
            tree = tree
                .vectorize(&dualizer)
                .map_err(|error| eyre!("Failed to vectorize evaluator: {error}"))?;
        }
        if !real_params.is_empty() {
            // Physical integrands only take sqrt of non-negative real invariants
            // (on-shell energies sqrt(k^2 + m^2) and positive constants), while
            // log/powf/custom functions stay conservative.
            tree.set_real_params(
                real_params,
                ComplexEvaluatorSettings::new(true, false, false, false),
            )
            .map_err(|error| eyre!("Failed to set real parameters on evaluator: {error}"))?;
        }

        let rational = tree.clone();
        let f64_eager = tree
            .clone()
            .map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));

        let f128 = tree
            .clone()
            .map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));
        let arb: ExpressionEvaluator<Complex<F<ArbPrec>>> =
            tree.map_coeff(&|r| Complex::new(F::from(&r.re), F::from(&r.im)));
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_numeric_programs_done",
            elapsed_ms = domains_started.elapsed().as_secs_f64() * 1000.0,
            "Evaluator timing milestone"
        );

        let evaluator = GenericEvaluator {
            exprs_len,
            fn_map_entries,
            exprs,
            backend_policy: EvaluatorBackendPolicy::FollowIntegrand,
            rational: Some(rational),
            f64_compiled: None,
            f64_eager,
            f128,
            dual_shape,
            arb,
            sampling_fixed256: RuntimeCache::default(),
            loaded_f64_compiled: RuntimeCache::default(),
            symjit_f64: RuntimeCache::default(),
            active_f64_backend: RuntimeCache::default(),
        };

        let mut evaluator = evaluator;
        evaluator.activate_eager();
        Ok(evaluator)
    }
}

pub enum SliceMut<'a, T: FloatLike> {
    Borrowed(&'a mut [Complex<F<T>>]),
    Owned(Vec<Complex<F<T>>>),
}

pub struct InputParams<'a, T: FloatLike> {
    pub values: SliceMut<'a, T>,
    pub residue_map_id_start: usize,
    pub orientations_start: usize,
    pub multiplicative_offset: usize,
}

impl<'a, T: FloatLike> InputParams<'a, T> {
    pub(crate) fn set_residue_map_id(&mut self, id: OrientationID) {
        let index = self.residue_map_id_start * self.multiplicative_offset;
        let value = Complex::new_re(self.as_slice()[index].re.from_usize(id.0));
        self.as_mut_slice()[index] = value;
    }

    pub(crate) fn set_orientation_values_impl<A: Clone + Neg<Output = A>, O: GraphOrientation>(
        values: &mut [A],
        one: A,
        zero: A,
        mult_offset: usize,
        start: usize,
        orientation: &O,
    ) {
        let minusone = -(one.clone());
        let mut o_start = start * mult_offset;

        for (_eid, i) in orientation.orientation() {
            // debug!("Setting orientation input for edge {}: {:?}", eid, i);
            match i {
                Orientation::Default => {
                    values[o_start] = one.clone();
                    o_start += mult_offset;
                }
                Orientation::Reversed => {
                    values[o_start] = minusone.clone();
                    o_start += mult_offset;
                }
                Orientation::Undirected => {
                    values[o_start] = zero.clone();
                    o_start += mult_offset;
                }
            }
        }
    }

    pub(crate) fn set_orientation_values<O: GraphOrientation>(&mut self, orientation: &O) {
        let zero: Complex<F<T>> = Complex::new_re(F(T::from_f64(0.)));
        let one = zero.ref_one();
        let mult_offset = self.multiplicative_offset;
        let start = self.orientations_start;
        Self::set_orientation_values_impl(
            self.as_mut_slice(),
            one,
            zero,
            mult_offset,
            start,
            orientation,
        );
    }

    pub fn as_mut_slice(&mut self) -> &mut [Complex<F<T>>] {
        match &mut self.values {
            SliceMut::Borrowed(s) => s,
            SliceMut::Owned(v) => v,
        }
    }

    pub fn as_slice(&self) -> &[Complex<F<T>>] {
        match &self.values {
            SliceMut::Borrowed(s) => s,
            SliceMut::Owned(v) => v,
        }
    }
}

impl<T: FloatLike> AsMut<[Complex<F<T>>]> for InputParams<'_, T> {
    fn as_mut(&mut self) -> &mut [Complex<F<T>>] {
        self.as_mut_slice()
    }
}

pub trait GenericEvaluatorFloat<T: FloatLike = Self> {
    fn get_evaluator_single(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<T>>]) -> Complex<F<T>>;

    #[allow(clippy::type_complexity)]
    fn get_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<T>>]) -> Vec<DualOrNot<Complex<F<T>>>>;

    #[allow(clippy::too_many_arguments)]
    fn get_parameters<'a>(
        param_builder: &'a mut ParamBuilder,
        cache: (bool, bool),
        graph: &'a Graph,
        sample: &'a MomentumSample<T>,
        helicities: &[Helicity],
        additional_params: &[F<T>],
        left_threshold_params: Option<&ThresholdParams<T>>,
        right_threshold_params: Option<&ThresholdParams<T>>,
        lu_params: Option<&LUParams<T>>,
    ) -> InputParams<'a, T>;
}

impl GenericEvaluatorFloat for f64 {
    #[inline(always)]
    fn get_evaluator_single(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<f64>>]) -> Complex<F<f64>> {
        #[inline(always)]
        |params: &[Complex<F<f64>>]| match generic_evaluator.active_f64_backend() {
            ActiveF64Backend::Eager => generic_evaluator.f64_eager.evaluate_single(params),
            ActiveF64Backend::Cpp | ActiveF64Backend::Assembly => {
                let compiled = generic_evaluator
                    .loaded_f64_compiled
                    .as_mut()
                    .expect("compiled f64 backend should be activated before evaluation");
                let mut out = [Complex::default()];

                unsafe {
                    compiled.evaluate(
                        mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(params),
                        mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(&mut out),
                    );
                }
                out[0]
            }
            ActiveF64Backend::Symjit => {
                let compiled = generic_evaluator
                    .symjit_f64
                    .as_mut()
                    .expect("symjit f64 backend should be activated before evaluation");
                let mut out = [Complex::default()];
                compiled.evaluate(params, &mut out);
                out[0]
            }
        }
    }

    fn get_evaluator(
        generic_evaluator: &mut GenericEvaluator,
    ) -> impl FnMut(&[Complex<F<Self>>]) -> Vec<DualOrNot<Complex<F<Self>>>> {
        |params: &[Complex<F<f64>>]| {
            let mut out = vec![Complex::default(); generic_evaluator.compute_out_size()];
            match generic_evaluator.active_f64_backend() {
                ActiveF64Backend::Eager => {
                    generic_evaluator.f64_eager.evaluate(params, &mut out);
                }
                ActiveF64Backend::Cpp | ActiveF64Backend::Assembly => {
                    let compiled = generic_evaluator
                        .loaded_f64_compiled
                        .as_mut()
                        .expect("compiled f64 backend should be activated before evaluation");
                    unsafe {
                        compiled.evaluate(
                            mem::transmute::<&[Complex<F<f64>>], &[Complex<f64>]>(params),
                            mem::transmute::<&mut [Complex<F<f64>>], &mut [Complex<f64>]>(&mut out),
                        );
                    }
                }
                ActiveF64Backend::Symjit => {
                    let compiled = generic_evaluator
                        .symjit_f64
                        .as_mut()
                        .expect("symjit f64 backend should be activated before evaluation");
                    compiled.evaluate(params, &mut out);
                }
            }

            if let Some(dual_shape) = &generic_evaluator.dual_shape {
                let dual_builder = HyperDual::<Complex<F<f64>>>::new(dual_shape.clone());
                let dual_size = dual_builder.values.len();

                out.chunks(dual_size)
                    .map(|chunk| DualOrNot::Dual(new_from_values(&dual_builder, chunk)))
                    .collect()
            } else {
                out.into_iter().map(DualOrNot::NonDual).collect()
            }
        }
    }

    fn get_parameters<'a>(
        param_builder: &'a mut ParamBuilder,
        cache: (bool, bool),
        graph: &'a Graph,
        sample: &'a MomentumSample<Self>,
        helicities: &[Helicity],
        additional_params: &[F<f64>],
        left_threshold_params: Option<&ThresholdParams<f64>>,
        right_threshold_params: Option<&ThresholdParams<f64>>,
        lu_params: Option<&LUParams<f64>>,
    ) -> InputParams<'a, f64> {
        param_builder.update_emr_and_get_params(
            cache,
            sample,
            graph,
            helicities,
            additional_params,
            left_threshold_params,
            right_threshold_params,
            lu_params,
        )
    }

    // fn get_debug_evaluator(
    //     generic_evaluator: &GenericEvaluatorDebug,
    // ) -> impl Fn(&[Complex<F<Self>>]) -> Complex<F<Self>> {
    //     #[inline(always)]
    //     |params: &[Complex<F<f64>>]| {
    //         // generic_evaluator
    //         //     .builder
    //         //     .borrow_mut()
    //         //     .fill_in_values(Vec::from_iter(params.iter().cloned()));

    //         // let a = generic_evaluator
    //         //     .builder
    //         //     .borrow()
    //         //     .replace(&generic_evaluator.expr);

    //         // debug!("Replaced atom:{:+>}", a);
    //         // generic_evaluator
    //         //     .expr
    //         //     .evaluate(
    //         //         |c| Complex::new_re(F::<f64>::from(c)),
    //         //         const_map,
    //         //         function_map,
    //         //     )
    //         //     .unwrap()

    //         // generic_evaluator.expr.evaluate(coeff_map, const_map, function_map)

    //         if let Some(compiled) = &generic_evaluator.f64_compiled {
    //             let mut out = [Complex::default()];
    //             compiled.borrow_mut().evaluate(params, &mut out);
    //             out[0]
    //         } else {
    //             generic_evaluator
    //                 .f64_eager
    //                 .borrow_mut()
    //                 .evaluate_single(params)
    //         }
    //     }
    // }
}

// Eager scalar and dual dispatch share the same output shape at every native lane.
macro_rules! impl_eager_evaluator_float {
    ($scalar:ty, $evaluator:ident => $program:expr) => {
        impl GenericEvaluatorFloat for $scalar {
            #[inline(always)]
            fn get_evaluator_single(
                $evaluator: &mut GenericEvaluator,
            ) -> impl FnMut(&[Complex<F<Self>>]) -> Complex<F<Self>> {
                // info!("USING COMPLEX EAGER SINGLE");
                #[inline(always)]
                |params: &[Complex<F<Self>>]| ($program).evaluate_single(params)
            }

            fn get_evaluator(
                $evaluator: &mut GenericEvaluator,
            ) -> impl FnMut(&[Complex<F<Self>>]) -> Vec<DualOrNot<Complex<F<Self>>>> {
                |params: &[Complex<F<Self>>]| {
                    // info!("USING COMPLEX EAGER MULTIPLE");
                    let mut out = vec![Complex::default(); $evaluator.compute_out_size()];
                    ($program).evaluate(params, &mut out);

                    if let Some(dual_shape) = &$evaluator.dual_shape {
                        let dual_builder = HyperDual::<Complex<F<Self>>>::new(dual_shape.clone());
                        let dual_size = dual_builder.values.len();

                        out.chunks(dual_size)
                            .map(|chunk| DualOrNot::Dual(new_from_values(&dual_builder, chunk)))
                            .collect()
                    } else {
                        out.into_iter().map(DualOrNot::NonDual).collect()
                    }
                }
            }

            fn get_parameters<'a>(
                param_builder: &'a mut ParamBuilder,
                cache: (bool, bool),
                graph: &'a Graph,
                sample: &'a MomentumSample<Self>,
                helicities: &[Helicity],
                additional_params: &[F<Self>],
                left_threshold_params: Option<&ThresholdParams<Self>>,
                right_threshold_params: Option<&ThresholdParams<Self>>,
                lu_params: Option<&LUParams<Self>>,
            ) -> InputParams<'a, Self> {
                param_builder.update_emr_and_get_params(
                    cache,
                    sample,
                    graph,
                    helicities,
                    additional_params,
                    left_threshold_params,
                    right_threshold_params,
                    lu_params,
                )
            }
        }
    };
}

impl_eager_evaluator_float!(f128, evaluator => &mut evaluator.f128);
impl_eager_evaluator_float!(ArbPrec, evaluator => &mut evaluator.arb);
impl_eager_evaluator_float!(SamplingFloat, evaluator => evaluator.sampling_fixed256.as_mut()
    .expect("fixed256 sampling evaluator must be prepared during warmup"));

#[cfg(test)]
mod hyperbolic_tests;

#[cfg(test)]
mod tests {
    use crate::numerator::symbolica_ext::NumeratorAtomExt;
    use std::env;
    use std::fs;
    use std::io::Cursor;
    use std::process;
    use std::sync::Arc;
    use typed_index_collections::TiVec;

    use idenso::color::CS;
    use idenso::dirac::gamma_tensor;
    use idenso::tensor::{AlgebraSettings, ReductionStatus};
    use idenso::{dirac::AGS, representations::Bispinor};
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::iterators::IteratableTensor;
    use spenso::network::library::symbolic::ETS;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::TensorStructure;
    use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
    use spenso::structure::concrete_index::DualConciousIndex;
    use spenso::structure::representation::{LibraryRep, RepName};
    use spenso::structure::slot::{IsAbstractSlot, Slot};
    use spenso::{tensor_symbol, trace};
    use symbolica::{atom::Symbol, parse_lit, state::State};

    use crate::processes::NumeratorFamilySplit;
    use crate::utils::hyperdual_utils;
    use crate::{
        GammaLoopContextContainer, initialisation::test_initialise,
        integrands::process::param_builder::ParamValuePairs, model::Model,
        settings::global::CompilationOptimizationLevel,
    };

    use std::slice;

    use spenso::shadowing;

    use super::*;

    fn scalar_value(result: Vec<DualOrNot<Complex<F<f64>>>>) -> Complex<F<f64>> {
        let [DualOrNot::NonDual(value)] = result.as_slice() else {
            panic!("expected one scalar evaluator output")
        };
        *value
    }

    /// Overrides the compact-factor budget on this thread until dropped.
    struct CompactFactorBudget(Option<usize>);

    impl CompactFactorBudget {
        fn set(max_bytes: usize) -> Self {
            Self(
                COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES
                    .with(|budget| budget.replace(Some(max_bytes))),
            )
        }
    }

    impl Drop for CompactFactorBudget {
        fn drop(&mut self) {
            COMPACT_FACTOR_COLLECTION_TEST_MAX_BYTES.with(|budget| budget.set(self.0));
        }
    }

    fn evaluate_at(atom: &Atom, params: &[Atom], values: &[f64]) -> Complex<f64> {
        let mut evaluator = atom
            .evaluator(params)
            .build()
            .unwrap()
            .map_coeff(&|c| Complex::new(c.re.to_f64(), c.im.to_f64()));
        evaluator.evaluate_single(
            &values
                .iter()
                .map(|value| Complex::new(*value, 0.0))
                .collect::<Vec<_>>(),
        )
    }

    #[test]
    fn shared_component_subexpressions_store_exact_components_as_a_dag() {
        let x = Atom::var(symbol!("evaluator_test::shared_subexpression_x"));
        let y = Atom::var(symbol!("evaluator_test::shared_subexpression_y"));
        let z = Atom::var(symbol!("evaluator_test::shared_subexpression_z"));
        let opaque = symbol!("evaluator_test::shared_subexpression_opaque");
        let base = Atom::sum((1..20).map(|i| (&x + i) * (&y + 2 * i)));
        assert!(base.as_view().get_byte_size() >= SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES);
        // Each level stores its predecessor twice, as tensor contraction does
        // for a component used by several products.
        let mut nested = base.clone();
        for depth in 0..10 {
            nested = &nested * (&x + depth) + &nested * (&y - depth);
        }
        let key = Atom::sum((1..40).map(|i| (&z + i).pow(3)));
        let guarded = function!(GS.theta, &x) * &base;
        let in_argument = function!(opaque, &base);
        let components = [
            nested.clone(),
            &nested * &z + &guarded * &x + &guarded * &y,
            &in_argument * &x + &in_argument * &y,
            &key * &x + &key * &y,
        ];
        let views = components
            .iter()
            .map(|component| component.as_view())
            .collect::<Vec<_>>();
        let keys = [key.as_view()].into_iter().collect::<HashSet<_>>();
        let handle = symbol!("evaluator_test::shared_subexpression_handle");
        let shared = SharedComponentSubexpressions::new(&views, &keys, handle);

        let input_bytes = views.iter().map(|view| view.get_byte_size()).sum::<usize>();
        let output_bytes = shared
            .bodies
            .iter()
            .chain(shared.definitions.iter().map(|(_, body)| body))
            .map(|body| body.as_view().get_byte_size())
            .sum::<usize>();
        assert!(!shared.definitions.is_empty());
        assert!(
            output_bytes * 50 < input_bytes,
            "{output_bytes} bytes shared from {input_bytes}"
        );
        // Resolving the definitions reproduces every component atom exactly.
        for (component, body) in components.iter().zip(&shared.bodies) {
            let mut aliased = AliasedAtom::from(body.clone());
            for (handle, definition) in &shared.definitions {
                aliased.register_alias(handle.clone(), definition.clone());
            }
            assert_eq!(&aliased.into_inner(), component);
        }
        // Guarded products, function arguments and parameter keys stay intact.
        for (_, definition) in &shared.definitions {
            assert!(!definition.contains_symbol(GS.theta));
            assert_ne!(definition, &key);
            assert_ne!(definition, &in_argument);
        }
        assert!(shared.bodies[1].contains(function!(GS.theta, &x)));
        assert!(shared.bodies[2].contains(&in_argument));
        assert!(shared.bodies[3].contains(&key));
        // Handle numbering is independent of hash-map iteration order.
        let repeated = SharedComponentSubexpressions::new(&views, &keys, handle);
        assert_eq!(repeated.bodies, shared.bodies);
        assert_eq!(repeated.definitions, shared.definitions);
    }

    #[test]
    fn compact_factor_collection_keeps_oversized_bodies_exact() {
        let x = Atom::var(symbol!("evaluator_test::collection_budget_x"));
        let body = (&x + 1) * (&x + 2) + (&x + 1) * (&x + 3);
        let collected = body.collect_compact_factors();
        assert_ne!(collected, body);
        let size = body.as_view().get_byte_size();
        {
            let _budget = CompactFactorBudget::set(size);
            assert_eq!(
                compact_factors::collect_compact_factors_within_budget(body.as_view()),
                collected
            );
        }
        {
            let _budget = CompactFactorBudget::set(size - 1);
            assert_eq!(
                compact_factors::collect_compact_factors_within_budget(body.as_view()),
                body
            );
        }
        assert_eq!(
            compact_factors::collect_compact_factors_within_budget(body.as_view()),
            collected
        );
        let params = [x];
        for value in [-3.25, 0.375, 11.0] {
            let reference = evaluate_at(&collected, &params, &[value]);
            let guarded = evaluate_at(&body, &params, &[value]);
            let difference = reference - guarded;
            assert!(difference.re.hypot(difference.im) <= 1e-12 * reference.re.hypot(reference.im));
        }
    }

    #[test]
    fn oversized_numerator_components_share_exact_caller_scope_aliases() {
        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::oversized_component_q"));
        let x = Atom::var(symbol!("evaluator_test::oversized_component_x"));
        let family = symbol!("evaluator_test::oversized_component_family");
        let u = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_u");
        let v = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_v");
        let w = SPENSO_TAG.tensor_symbol("evaluator_test::oversized_component_w");
        let index = parse_lit!(spenso::mink(4, 1));
        // Small store scalars stay inline in the network. Their common factor,
        // which depends on the formal q, is copied into every component term.
        let common = Atom::sum((1..16).map(|i| (&x + i) * (&q + 2 * i)));
        assert!(common.as_view().get_byte_size() >= SHARED_COMPONENT_SUBEXPRESSION_MIN_BYTES);
        assert!(common.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let rhs =
            &common * (&x + 1) * function!(u, &index) + &common * (&q + 3) * function!(v, &index);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let atom = (function!(family, 0, 2) + function!(family, 0, 5)) * function!(w, &index);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = iter::once(x.clone())
            .chain([u, v, w].into_iter().flat_map(|tensor| {
                (0..4).map(move |i| function!(tensor, function!(AIND_SYMBOLS.cind, i)))
            }))
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let orientations =
            TiVec::<OrientationID, _>::from_iter([EdgeVec::from_iter([Orientation::Default])]);
        let production_ids = [OrientationID(0)];
        // Small enough that every component of this family is oversized.
        let budget = 64;

        // The generated catalog keeps formal-dependent shared bodies as
        // argument-free caller-scope aliases, reached from component bodies.
        let settings = EvaluatorSettings::default();
        let prepare = |budget: Option<usize>| {
            let _budget = budget.map(CompactFactorBudget::set);
            EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                symbol!("evaluator_test::oversized_component_scalar"),
                InliningPolicy::Always,
            )
            .unwrap()
            .1
        };
        let shared_aliases = |prepared: &ParamBuilder| {
            prepared.reps[builder.reps.len()..]
                .iter()
                .filter(|entry| entry.is_alias)
                .map(|entry| {
                    assert!(entry.args.is_empty());
                    assert_eq!(entry.inlining, InliningPolicy::Always);
                    entry.rhs.clone()
                })
                .collect::<Vec<_>>()
        };
        assert!(shared_aliases(&prepare(None)).is_empty());
        let prepared = prepare(Some(budget));
        let aliases = shared_aliases(&prepared);
        assert!(!aliases.is_empty());
        // An alias body uses a formal bound only by its calling component function.
        let formals = prepared.reps[builder.reps.len()..]
            .iter()
            .filter(|entry| !entry.is_alias)
            .flat_map(|entry| entry.args.iter().cloned().map(Atom::from))
            .collect::<Vec<_>>();
        assert!(
            aliases
                .iter()
                .any(|body| formals.iter().any(|formal| body.contains(formal)))
        );

        let values = iter::once(1.75)
            .chain([
                2.0, -3.0, 5.0, 7.0, 11.0, 13.0, -17.0, 19.0, 0.5, -0.25, 1.5, 4.0,
            ])
            .collect::<Vec<_>>();
        let evaluate = |budget: Option<usize>, method: &EvaluatorMethod| {
            let _budget = budget.map(CompactFactorBudget::set);
            let (mut stack, _) = EvaluatorStack::new_with_timings(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &orientations.raw,
                &production_ids,
                None,
                &EvaluatorSettings {
                    summed_function_map: true,
                    summed: true,
                    store_atom: true,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut input = vec![Complex::new_re(F(0.0)); parameter_count];
            for (offset, value) in values.iter().enumerate() {
                input[builder.pairs.additional_params.value_range.start + offset] =
                    Complex::new_re(F(*value));
            }
            let filter = SubSet::full(orientations.len());
            let mut runtime = RuntimeSettings::default();
            runtime.general.evaluator_method = method.clone();
            scalar_value(
                stack
                    .evaluate(
                        InputParams {
                            values: SliceMut::Owned(input),
                            residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                            orientations_start: builder.pairs.orientations.value_range.start,
                            multiplicative_offset: 1,
                        },
                        SingleOrAllOrientations::All {
                            all: &orientations,
                            filter: &filter,
                        },
                        &runtime,
                        &mut EvaluationMetaData::new_empty(),
                    )
                    .unwrap(),
            )
        };
        for method in [
            EvaluatorMethod::SingleParametric,
            EvaluatorMethod::SummedFunctionMap,
            EvaluatorMethod::Summed,
        ] {
            let reference = evaluate(None, &method);
            let shared = evaluate(Some(budget), &method);
            let modulus = |value: Complex<F<f64>>| value.re.0.hypot(value.im.0);
            assert!(modulus(reference).is_finite() && modulus(reference) > 0.0);
            assert!(
                modulus(reference - shared) <= 1e-12 * modulus(reference),
                "{method:?}: {reference:?} != {shared:?}"
            );
        }
    }

    #[test]
    fn guarded_cpe_accounts_for_work_on_the_skipped_path() {
        let input = Param(0);
        let independent = Param(1);
        let temporary = Temp(0);
        let multiply = || Instruction::Mul(temporary, vec![independent, independent], 2);
        let program = |instructions| RationalProgram {
            input_count: 2,
            output_count: 0,
            instructions,
            temporary_count: 1,
            constants: vec![],
            constant_functions: vec![],
            sub_evaluators: vec![],
        };
        let original = program(vec![
            Instruction::IfElse(input, 1),
            multiply(),
            multiply(),
            Instruction::Label(1),
        ]);
        let hoisted = program(vec![
            multiply(),
            Instruction::IfElse(input, 1),
            Instruction::Label(1),
        ]);
        let original = DispatchWork::new(&original);
        let hoisted = DispatchWork::new(&hoisted);

        assert_eq!(
            original
                .selected_path(&[Some(1), None])
                .map(|work| work.total()),
            Some(6)
        );
        assert_eq!(
            hoisted
                .selected_path(&[Some(1), None])
                .map(|work| work.total()),
            Some(4)
        );
        assert_eq!(
            original
                .selected_path(&[Some(0), None])
                .map(|work| work.total()),
            Some(2)
        );
        assert_eq!(
            hoisted
                .selected_path(&[Some(0), None])
                .map(|work| work.total()),
            Some(4)
        );
        assert_eq!(hoisted.selected_path(&[None, None]), None);
    }

    #[test]
    fn guarded_cpe_requires_improvement_without_work_regressions() {
        test_initialise().unwrap();
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        let input_count = builder.pairs.update_ranges();
        let residue = Param(builder.pairs.residue_map_id.value_range.start);
        let sign = Param(builder.pairs.orientations.value_range.start);
        let orientations = [
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Undirected]),
        ];
        let ids = [OrientationID(9), OrientationID(0)];
        let program = |instructions| RationalProgram {
            input_count,
            output_count: 0,
            instructions,
            temporary_count: 1,
            constants: vec![],
            constant_functions: vec![],
            sub_evaluators: vec![],
        };
        let multiply = || Instruction::Mul(Temp(0), vec![sign, sign], 2);

        for guard in [residue, sign] {
            let original = program(vec![
                Instruction::IfElse(guard, 1),
                multiply(),
                multiply(),
                Instruction::Label(1),
            ]);
            let guarded = program(vec![
                Instruction::IfElse(guard, 1),
                multiply(),
                Instruction::Label(1),
            ]);
            let hoisted = program(vec![
                multiply(),
                Instruction::IfElse(guard, 1),
                Instruction::Label(1),
            ]);
            let better = |after: &RationalProgram,
                          orientations: &[EdgeVec<Orientation>],
                          ids: &[OrientationID]| {
                DispatchWork::new(&original).improves(
                    &DispatchWork::new(after),
                    &builder,
                    orientations,
                    ids,
                )
            };
            assert!(better(&guarded, &orientations, &ids));
            assert!(better(&hoisted, &orientations[..1], &ids[..1]));
            assert!(!better(&hoisted, &orientations, &ids));
            let extra_dispatch = program(vec![
                Instruction::Assign(Temp(0), sign),
                Instruction::IfElse(guard, 1),
                multiply(),
                Instruction::Label(1),
            ]);
            // The assignment increases only dispatch work on the skipped path.
            assert!(!better(&extra_dispatch, &orientations, &ids));
            assert!(!better(&original, &orientations, &ids));
            assert!(!better(&guarded, &orientations, &ids[..1]));
            let wrong_sign_layout = [
                EdgeVec::from_iter([Orientation::Undirected; 2]),
                orientations[1].clone(),
            ];
            assert!(!better(&guarded, &wrong_sign_layout, &ids));
            let wrong_input_layout = RationalProgram {
                input_count: input_count - 1,
                ..guarded
            };
            assert!(!better(&wrong_input_layout, &orientations, &ids));
        }

        let add = || Instruction::Add(Temp(0), vec![sign, sign], 2);
        let additions = program(vec![add(), add()]);
        let multiplication = program(vec![multiply()]);
        assert!(!DispatchWork::new(&additions).improves(
            &DispatchWork::new(&multiplication),
            &builder,
            &orientations,
            &ids,
        ));
        assert!(
            !DispatchWork::new(&program(vec![multiply(), multiply()])).improves(
                &DispatchWork::new(&program(vec![add()])),
                &builder,
                &orientations,
                &ids,
            )
        );

        assert!(DispatchWork::can_trial(&additions));
        let long = program(vec![
            Instruction::Label(0);
            GUARDED_CPE_MAX_BASELINE_INSTRUCTIONS + 1
        ]);
        let wide = program(vec![Instruction::Mul(Temp(0), vec![sign; 1500], 1500)]);
        assert!(!DispatchWork::can_trial(&long));
        assert!(!DispatchWork::can_trial(&wide));
    }

    #[test]
    fn guarded_cpe_defaults_and_overrides_preserve_selected_residue_values() {
        test_initialise().unwrap();
        let a = parse_lit!(guarded_cpe_test::a);
        let b = parse_lit!(guarded_cpe_test::b);
        let extras = [
            parse_lit!(guarded_cpe_test::x),
            parse_lit!(guarded_cpe_test::y),
            parse_lit!(guarded_cpe_test::z),
        ];
        let ids = [OrientationID(4), OrientationID(9)];
        let orientations = [
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Undirected]),
        ];
        let source =
            ids[0].atom() * Atom::sum(extras.iter().map(|x| Symbol::SIN.call_args([&a * &b * x])));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = [a, b].into_iter().chain(extras).collect();
        let input_count = builder.pairs.update_ranges();

        let build =
            |iterations, orientations: &[EdgeVec<Orientation>], ids: &[OrientationID], shape| {
                EvaluatorStack::new_single_parametric(
                    vec![source.clone().into()],
                    &builder,
                    orientations,
                    ids,
                    &shape,
                    &EvaluatorSettings {
                        cpe_iterations: iterations,
                        // Direct translation bypasses CPE for a single scalar expression.
                        direct_translation: false,
                        horner_iterations: 0,
                        ..Default::default()
                    },
                )
                .unwrap()
            };
        let instructions = |evaluator: &GenericEvaluator| {
            evaluator
                .rational
                .as_ref()
                .unwrap()
                .export_instructions()
                .instructions
                .len()
        };
        let mut zero = build(Some(0), &orientations, &ids, None);
        let mut default = build(None, &orientations, &ids, None);
        let over_limit = vec![orientations[0].clone(); GUARDED_CPE_MAX_ORIENTATIONS + 1];
        let over_limit_ids = vec![ids[0]; over_limit.len()];
        let explicit = build(Some(GUARDED_CPE_PASSES), &over_limit, &over_limit_ids, None);
        assert_ne!(instructions(&explicit), instructions(&zero));
        assert_eq!(instructions(&default), instructions(&explicit));
        let out_of_bounds = build(None, &over_limit, &over_limit_ids, None);
        assert_eq!(instructions(&out_of_bounds), instructions(&zero));

        for (orientation, id) in orientations.iter().zip(ids) {
            let mut input = vec![Complex::new_re(F(1.0)); input_count];
            input[builder.pairs.residue_map_id.value_range.start] = Complex::new_re(F(id.0 as f64));
            InputParams::<f64>::set_orientation_values_impl(
                &mut input,
                Complex::new_re(F(1.0)),
                Complex::new_re(F(0.0)),
                1,
                builder.pairs.orientations.value_range.start,
                orientation,
            );
            let eval =
                |evaluator| <f64 as GenericEvaluatorFloat>::get_evaluator_single(evaluator)(&input);
            let zero_value = eval(&mut zero);
            if id == ids[0] {
                assert_ne!(zero_value, Complex::new_re(F(0.0)));
            } else {
                assert_eq!(zero_value, Complex::new_re(F(0.0)));
            }
            assert_eq!(eval(&mut default), zero_value);
        }

        let dual_shape = Some(vec![vec![0], vec![1]]);
        let dual_zero = build(Some(0), &orientations, &ids, dual_shape.clone());
        let dual_default = build(None, &orientations, &ids, dual_shape);
        assert_eq!(instructions(&dual_default), instructions(&dual_zero));
    }

    #[test]
    fn generated_numerator_bodies_remain_shared_through_rebuild_and_serialization() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::retained_body_family");
        let q = symbol!("evaluator_test::retained_body_formal");
        let x = parse_lit!(evaluator_test::retained_body_x);
        let g = parse_lit!(evaluator_test::retained_body_global);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                lhs: function!(family, 0, q),
                rhs: Atom::sum((1..=16).map(|i| (Atom::var(q) + &g + i).pow(-1))),
                args: vec![q.into()],
                tags: vec![Atom::num(0)],
                inlining: InliningPolicy::Always,
                is_alias: false,
            })
            .unwrap(),
        );
        let source = Atom::sum((1..=32).map(|j| function!(family, 0, &x + j)));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), g.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let expected: f64 = (1..=32)
            .flat_map(|j| (1..=16).map(move |i| 1.0 / (3 + i + j) as f64))
            .sum();
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                store_atom: true,
                inline_numerator_functions: false,
                do_fn_map_replacements,
                ..Default::default()
            };
            let (stack, _) = EvaluatorStack::new_explicit_sum_with_timings(
                std::slice::from_ref(&source),
                &builder,
                std::slice::from_ref(&definition),
                None,
                &settings,
            )
            .unwrap();
            let mut evaluator = stack.single_parametric;
            assert!(
                evaluator
                    .fn_map_entries
                    .iter()
                    .any(|entry| entry.inlining == InliningPolicy::Never)
            );
            let instructions = evaluator.f64_eager.export_instructions();
            assert!(!instructions.sub_evaluators.is_empty());
            let shared_count = instructions.sub_evaluators.len();
            let root_count = instructions.instructions.len();
            drop(instructions);
            let roots = evaluator.exprs.as_ref().unwrap().clone();
            let mut function_map = FunctionMap::default();
            for entry in &evaluator.fn_map_entries {
                entry.register(&mut function_map).unwrap();
            }
            let mut rebuilt = GenericEvaluator::new_from_raw_params(
                roots.clone(),
                &[x.clone(), g.clone()],
                &function_map,
                evaluator.fn_map_entries.clone(),
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let mut inline_map = FunctionMap::default();
            let mut inline_entries = evaluator.fn_map_entries.clone();
            for entry in &mut inline_entries {
                entry.inlining = InliningPolicy::Always;
                entry.register(&mut inline_map).unwrap();
            }
            let mut inline = GenericEvaluator::new_from_raw_params(
                roots,
                &[x.clone(), g.clone()],
                &inline_map,
                inline_entries,
                settings.optimization_settings(),
                None,
                &EvaluatorSettings {
                    do_fn_map_replacements: false,
                    ..settings
                },
            )
            .unwrap();
            let inline_instructions = inline.f64_eager.export_instructions();
            assert!(inline_instructions.sub_evaluators.is_empty());
            assert!(root_count < inline_instructions.instructions.len());
            let (inline_stack, _) = EvaluatorStack::new_explicit_sum_with_timings(
                std::slice::from_ref(&source),
                &builder,
                std::slice::from_ref(&definition),
                None,
                &EvaluatorSettings {
                    store_atom: true,
                    do_fn_map_replacements: false,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut configured_inline = inline_stack.single_parametric;
            assert!(
                configured_inline
                    .fn_map_entries
                    .iter()
                    .all(|entry| entry.inlining == InliningPolicy::Always)
            );
            assert!(
                configured_inline
                    .f64_eager
                    .export_instructions()
                    .sub_evaluators
                    .is_empty()
            );
            let encoded = bincode::encode_to_vec(&evaluator, bincode::config::standard()).unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(state), None).unwrap();
            let model = crate::utils::load_generic_model("scalars");
            let (mut decoded, _): (GenericEvaluator, _) = bincode::decode_from_slice_with_context(
                &encoded,
                bincode::config::standard(),
                GammaLoopContextContainer {
                    state_map: &state_map,
                    model: &Arc::new(model.clone()),
                },
            )
            .unwrap();
            let values = [Complex::new_re(F(1.0)), Complex::new_re(F(2.0))];
            for shared in [&mut evaluator, &mut rebuilt, &mut decoded] {
                assert_eq!(
                    shared.f64_eager.export_instructions().sub_evaluators.len(),
                    shared_count
                );
                for compiled in [false, true] {
                    if compiled {
                        shared
                            .activate_symjit(&CompilationOptionsSnapshot {
                                optimization_level: CompilationOptimizationLevel::O2,
                                ..Default::default()
                            })
                            .unwrap();
                    }
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(shared)(&values);
                    assert!((actual.re.0 - expected).abs() < 1e-12);
                    assert_eq!(actual.im.0, 0.0);
                }
                let precise = <f128 as GenericEvaluatorFloat>::get_evaluator_single(shared)(&[
                    Complex::new_re(F::<f128>::from_f64(1.0)),
                    Complex::new_re(F::<f128>::from_f64(2.0)),
                ]);
                assert!((precise.re.to_f64() - expected).abs() < 1e-12);
                let arbitrary =
                    <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(shared)(&[
                        Complex::new_re(F::<ArbPrec>::from_f64(1.0)),
                        Complex::new_re(F::<ArbPrec>::from_f64(2.0)),
                    ]);
                assert!((arbitrary.re.to_f64() - expected).abs() < 1e-12);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut inline)(&values);
            assert!((actual.re.0 - expected).abs() < 1e-12);
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                &mut configured_inline,
            )(&values);
            assert!((actual.re.0 - expected).abs() < 1e-12);
            assert_eq!(actual.im.0, 0.0);
            let zero = F(ArbPrec::default());
            let arbitrary_values = [
                Complex::new_re(zero.one()),
                Complex::new_re(zero.from_usize(2)),
            ];
            let retained_arbitrary = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(
                &mut evaluator,
            )(&arbitrary_values);
            let inline_arbitrary = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(
                &mut configured_inline,
            )(&arbitrary_values);
            assert!(
                (inline_arbitrary.re - retained_arbitrary.re).abs()
                    < zero.from_usize(10).powi(-290)
            );
            assert_eq!(inline_arbitrary.im, zero);
        }
        // The same production entry point retains shared sub-evaluators for the
        // hyperdual backend when `inline_numerator_functions = false`.
        let (mut dual, _) = EvaluatorStack::new_explicit_sum_with_timings(
            &[source],
            &builder,
            &[definition],
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            &EvaluatorSettings {
                store_atom: true,
                inline_numerator_functions: false,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            dual.single_parametric
                .fn_map_entries
                .iter()
                .any(|entry| entry.inlining == InliningPolicy::Never)
        );
        assert!(
            !dual
                .single_parametric
                .f64_eager
                .export_instructions()
                .sub_evaluators
                .is_empty()
        );
        let values = [1.0, 1.0, 2.0, 0.0].map(|v| Complex::new_re(F(v)));
        let actual =
            <f64 as GenericEvaluatorFloat>::get_evaluator(&mut dual.single_parametric)(&values);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        let derivative: f64 = (1..=32)
            .flat_map(|j| (1..=16).map(move |i| -1.0 / ((3 + i + j) as f64).powi(2)))
            .sum();
        assert!((actual.values[0].re.0 - expected).abs() < 1e-12);
        assert!((actual.values[1].re.0 - derivative).abs() < 1e-12);
    }

    #[test]
    fn builder_marks_real_params_and_constant_dual_zeros_without_touching_complex_groups() {
        let mut builder = ParamBuilder::<f64>::new_empty();
        let m_real = symbol!("builder_real_test::m_real").to_atom();
        let g_complex = symbol!("builder_real_test::g_complex").to_atom();
        let k_loop = symbol!("builder_real_test::k_loop").to_atom();
        let pol = symbol!("builder_real_test::pol").to_atom();
        let extra = symbol!("builder_real_test::extra").to_atom();

        builder.pairs.model_parameters = [m_real.clone(), g_complex.clone()].into_iter().collect();
        builder.pairs.polarizations = [pol.clone()].into_iter().collect();
        builder.pairs.loop_moms_spatial = [k_loop.clone()].into_iter().collect();
        builder.pairs.additional_params = [extra.clone()].into_iter().collect();
        let param_count = builder.pairs.update_ranges();
        builder.values = vec![vec![
            Complex::new(F(4.7), F(0.0)),
            Complex::new(F(0.0), F(1.2)),
            Complex::new(F(0.5), F(-0.5)),
            Complex::new(F(1.3), F(0.0)),
            Complex::new(F(0.2), F(0.8)),
        ]];

        let m_idx = builder.pairs.model_parameters.value_range.start;
        let g_idx = m_idx + 1;
        let pol_idx = builder.pairs.polarizations.value_range.start;
        let k_idx = builder.pairs.loop_moms_spatial.value_range.start;
        let extra_idx = builder.pairs.additional_params.value_range.start;

        let zeros = builder.pairs.constant_dual_zero_components(2, param_count);
        assert!(zeros.contains(&(m_idx, 1)));
        assert!(zeros.contains(&(g_idx, 1)));
        assert!(zeros.contains(&(pol_idx, 1)));
        assert!(!zeros.contains(&(k_idx, 1)));
        assert!(!zeros.contains(&(extra_idx, 1)));

        let reals_scalar = builder.pairs.real_param_indices(
            1,
            param_count,
            builder.values.first().map(Vec::as_slice),
        );
        assert!(reals_scalar.contains(&m_idx));
        assert!(reals_scalar.contains(&k_idx));
        assert!(!reals_scalar.contains(&g_idx));
        assert!(!reals_scalar.contains(&pol_idx));
        assert!(!reals_scalar.contains(&extra_idx));

        let reals_dual = builder.pairs.real_param_indices(
            2,
            param_count,
            builder.values.first().map(Vec::as_slice),
        );
        assert!(reals_dual.contains(&(m_idx * 2)));
        assert!(reals_dual.contains(&(m_idx * 2 + 1)));
        assert!(reals_dual.contains(&(k_idx * 2)));
        assert!(reals_dual.contains(&(k_idx * 2 + 1)));
        assert!(!reals_dual.contains(&(g_idx * 2)));
        assert!(reals_dual.contains(&(g_idx * 2 + 1)));
        assert!(!reals_dual.contains(&(pol_idx * 2)));
        assert!(!reals_dual.contains(&(extra_idx * 2)));

        let expr = (m_real.pow(2) + k_loop.pow(2)).pow((1, 2)) * &g_complex * &pol + &extra;
        let mut ev = GenericEvaluator::new_from_builder(
            [expr],
            &builder,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            OptimizationSettings::default(),
            &EvaluatorSettings::default(),
        )
        .unwrap();

        let exported = ev.f64_eager.export_instructions();
        assert!(
            exported.instructions.iter().any(|instr| matches!(
                instr,
                Instruction::Fun(_, call, true) if call.0 == Symbol::SQRT
            )),
            "expected sqrt(m_real^2 + k_loop^2) to be marked real"
        );

        let m = 4.7_f64;
        let k = 1.3_f64;
        let g = Complex::new(F(0.0), F(1.2));
        let p = Complex::new(F(0.5), F(-0.5));
        let e = Complex::new(F(0.2), F(0.8));
        let de = Complex::new(F(0.3), F(-0.4));
        let mut inputs = vec![Complex::new(F(0.0), F(0.0)); param_count * 2];
        inputs[m_idx * 2] = Complex::new_re(F(m));
        inputs[g_idx * 2] = g;
        inputs[pol_idx * 2] = p;
        inputs[k_idx * 2] = Complex::new_re(F(k));
        inputs[k_idx * 2 + 1] = Complex::new_re(F(1.0));
        inputs[extra_idx * 2] = e;
        inputs[extra_idx * 2 + 1] = de;

        let out = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut ev)(&inputs);
        let [DualOrNot::Dual(out)] = out.as_slice() else {
            panic!("expected dual output");
        };
        let energy = (m * m + k * k).sqrt();
        let d_energy = k / energy;
        let expected_val = Complex::new_re(F(energy)) * g * p + e;
        let expected_deriv = Complex::new_re(F(d_energy)) * g * p + de;
        assert!((out.values[0].re.0 - expected_val.re.0).abs() < 1e-12);
        assert!((out.values[0].im.0 - expected_val.im.0).abs() < 1e-12);
        assert!((out.values[1].re.0 - expected_deriv.re.0).abs() < 1e-12);
        assert!((out.values[1].im.0 - expected_deriv.im.0).abs() < 1e-12);
    }

    #[test]
    fn shared_numerator_component_memoization_matches_eager_factored_reference() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::memoized_component_family");
        let scalar = symbol!("evaluator_test::memoized_component_scalar");
        let q = Atom::var(symbol!("evaluator_test::memoized_component_q"));
        let x = Atom::var(symbol!("evaluator_test::memoized_component_x"));
        let alias = function!(symbol!("evaluator_test::memoized_component_weight"), 0);
        // This is an original scalar parameter, even though its head resembles
        // a generated numerator component. It must never enter that catalog.
        let foreign_head = symbol!("gammalooprs::numerator_component_0");
        let foreign = function!(foreign_head, 99);
        let weight = (&x + 2) * (&x + 3) * (&x + 5);
        let alias_body = &q * &x * &weight * &foreign;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), foreign.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), alias_body.clone())])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: alias_body.clone(),
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let indices = [
            parse_lit!(spenso::mink(4, 101)),
            parse_lit!(spenso::mink(4, 102)),
            parse_lit!(spenso::mink(4, 103)),
            parse_lit!(spenso::mink(4, 104)),
            parse_lit!(spenso::mink(4, 105)),
            parse_lit!(spenso::mink(4, 106)),
        ];
        let metric_product = Atom::product(
            indices
                .as_chunks::<2>()
                .0
                .iter()
                .map(|pair| function!(ETS.metric, &pair[0], &pair[1])),
        );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: &alias * metric_product,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let declared_slots = definition.rhs.structure().logical_slots();
        assert_eq!(declared_slots.len(), 6);
        let selector = |components: [i64; 6]| {
            Atom::product(indices.iter().zip(components).map(|(index, component)| {
                function!(ETS.delta, function!(AIND_SYMBOLS.cind, component), index)
            }))
        };
        let roots = [
            function!(family, 0, 3) * selector([0, 0, 0, 0, 0, 0]),
            function!(family, 0, 5) * selector([1, 1, 0, 0, 0, 0]),
        ];
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let prepare = |enabled| {
            struct Restore(Option<(bool, [usize; 3])>);
            impl Drop for Restore {
                fn drop(&mut self) {
                    COMPONENT_COLLECTION_TEST_STATE.with(|state| {
                        *state.borrow_mut() = self.0.take();
                    });
                }
            }
            let restore = Restore(
                COMPONENT_COLLECTION_TEST_STATE
                    .with(|state| state.replace(Some((enabled, [0; 3])))),
            );
            let result = EvaluatorStack::preprocess_numerator_families(
                &roots,
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                scalar,
                InliningPolicy::Always,
            )
            .unwrap();
            let counts =
                COMPONENT_COLLECTION_TEST_STATE.with(|state| state.borrow().as_ref().unwrap().1);
            drop(restore);
            (result, counts)
        };
        let ((eager_atoms, eager_builder), eager_counts) = prepare(false);
        let ((cached_atoms, cached_builder), cached_counts) = prepare(true);
        // Three independent Minkowski metrics have 4^3 populated components,
        // with exactly two literal scalar values, +alias and -alias. Captured q
        // prevents closing the family before this finite component boundary.
        assert_eq!(eager_counts, [64, 0, 2]);
        assert_eq!(cached_counts, [64, 62, 2]);
        assert_eq!(definition.rhs.structure().logical_slots(), declared_slots);
        assert_eq!(
            &eager_builder.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        assert_eq!(
            &cached_builder.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        assert_eq!(cached_builder.reps[0].rhs, alias_body);
        assert_eq!(cached_builder.reps.len(), eager_builder.reps.len());
        // Independent sparse contractions enumerate their HashMap components
        // differently. Match the entire catalog by exact physical call arguments,
        // including component indices and formals, without sorting tensor axes.
        let signature = |entry: &FnMapEntry| {
            (
                entry.is_alias,
                entry.tags.clone(),
                entry
                    .args
                    .iter()
                    .cloned()
                    .map(Atom::from)
                    .collect::<Vec<_>>(),
                entry
                    .lhs
                    .as_fun_view()
                    .unwrap()
                    .iter()
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>(),
            )
        };
        let eager_generated = &eager_builder.reps[builder.reps.len()..];
        let cached_generated = &cached_builder.reps[builder.reps.len()..];
        let mut cached_by_signature = HashMap::new();
        for (index, entry) in cached_generated.iter().enumerate() {
            assert!(
                cached_by_signature
                    .insert(signature(entry), (index, entry))
                    .is_none()
            );
        }
        let mut paired = Vec::new();
        let mut eager_signatures = HashSet::new();
        let mut matched_cached = HashSet::new();
        let mut permutation = Vec::new();
        let mut heads = HashMap::new();
        for eager in eager_generated {
            let key = signature(eager);
            assert!(eager_signatures.insert(key.clone()));
            let &(index, cached) = cached_by_signature.get(&key).unwrap();
            assert!(matched_cached.insert(index));
            permutation.push(index);
            paired.push((eager, cached));
            let old = eager.lhs.as_fun_view().unwrap().get_symbol();
            let new = cached.lhs.as_fun_view().unwrap().get_symbol();
            if let Some(previous) = heads.insert(new, old) {
                assert_eq!(previous, old);
            }
        }
        assert_eq!(paired.len(), cached_generated.len());
        assert_eq!(matched_cached.len(), cached_by_signature.len());
        let mut inverse_permutation = vec![usize::MAX; permutation.len()];
        for (old, new) in permutation.iter().copied().enumerate() {
            assert_eq!(inverse_permutation[new], usize::MAX);
            inverse_permutation[new] = old;
        }
        for (old, new) in permutation.iter().copied().enumerate() {
            assert_eq!(inverse_permutation[new], old);
            assert_eq!(permutation[inverse_permutation[new]], new);
        }
        assert!(!heads.contains_key(&foreign_head));
        assert_eq!(
            heads.values().copied().collect::<HashSet<_>>().len(),
            heads.len()
        );
        let inverse = heads
            .iter()
            .map(|(new, old)| (*old, *new))
            .collect::<HashMap<_, _>>();
        assert_eq!(inverse.len(), heads.len());
        // Only the freshly scoped generated function heads differ between the
        // two complete runs; normalize those exact paired heads, never a prefix.
        let rename_heads = |atom: &Atom, names: &HashMap<Symbol, Symbol>| {
            atom.replace_map(|part, _, out| {
                if let AtomView::Fun(call) = part
                    && let Some(head) = names.get(&call.get_symbol())
                {
                    **out = FunctionBuilder::new(*head).add_args(call.iter()).finish();
                }
            })
        };
        let normalize = |atom: &Atom| rename_heads(atom, &heads);
        let restore = |atom: &Atom| rename_heads(atom, &inverse);
        assert_eq!(normalize(&foreign), foreign);
        assert_eq!(restore(&foreign), foreign);
        for (eager, cached) in paired {
            assert_eq!(eager.lhs, normalize(&cached.lhs));
            assert_eq!(eager.rhs, normalize(&cached.rhs));
            assert_eq!(restore(&normalize(&cached.lhs)), cached.lhs);
            assert_eq!(restore(&normalize(&cached.rhs)), cached.rhs);
            assert_eq!(normalize(&restore(&eager.lhs)), eager.lhs);
            assert_eq!(normalize(&restore(&eager.rhs)), eager.rhs);
            assert_eq!(eager.args, cached.args);
            assert_eq!(eager.tags, cached.tags);
            assert_eq!(eager.inlining, cached.inlining);
            assert_eq!(eager.is_alias, cached.is_alias);
        }
        assert_eq!(eager_atoms.len(), cached_atoms.len());
        for (eager, cached) in eager_atoms.iter().zip(&cached_atoms) {
            assert_eq!(eager.get_root(), &normalize(cached.get_root()));
            assert_eq!(&restore(&normalize(cached.get_root())), cached.get_root());
            assert_eq!(&normalize(&restore(eager.get_root())), eager.get_root());
            assert_eq!(eager.get_aliases().len(), cached.get_aliases().len());
            for (handle, body) in cached.get_aliases() {
                assert_eq!(restore(&normalize(handle)), *handle);
                assert_eq!(restore(&normalize(body)), *body);
            }
            for (handle, body) in eager.get_aliases() {
                assert_eq!(normalize(&restore(handle)), *handle);
                assert_eq!(normalize(&restore(body)), *body);
            }
            let normalized_aliases = cached
                .get_aliases()
                .iter()
                .map(|(handle, body)| (normalize(handle), normalize(body)))
                .collect::<HashMap<_, _>>();
            assert_eq!(normalized_aliases.len(), cached.get_aliases().len());
            assert!(
                eager
                    .get_aliases()
                    .iter()
                    .all(|(handle, body)| normalized_aliases.get(handle) == Some(body))
            );
        }
        for (atoms, prepared) in [(eager_atoms, eager_builder), (cached_atoms, cached_builder)] {
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                Some(hyperdual_utils::simple_n_deriv_shape(1)),
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let values = [1.0, 1.0, 7.0, 0.0].map(|v| Complex::new_re(F(v)));
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            assert_eq!(actual.len(), 2);
            for (result, expected) in actual.iter().zip([[1512.0, 2646.0], [-2520.0, -4410.0]]) {
                let DualOrNot::Dual(result) = result else {
                    panic!("expected dual result");
                };
                assert_eq!(
                    result.values,
                    expected.map(|v| Complex::new_re(F(v))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_outer_projectors_prune_unreachable_component_dependencies() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::reachable_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::reachable_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::reachable_numerator_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::reachable_numerator_vector");
        let original = symbol!("evaluator_test::reachable_original_function");
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let spatial = GS.emr_vec(EdgeIndex(7), index.as_view());
        let weight = Atom::sum((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let definitions = [
            // All four components exist, but the outer temporal projector uses one.
            &q * &weight * function!(vector, index),
            // The outer projector kills the entire large spatial summand, including
            // its populated components and their otherwise retained scalar aliases.
            &temporal + &q * weight * spatial,
        ]
        .into_iter()
        .enumerate()
        .map(|(i, rhs)| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, i, q.clone()),
                    rhs,
                    tags: vec![Atom::num(i)],
                    args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [
            x.clone(),
            function!(vector, function!(AIND_SYMBOLS.cind, 0)),
        ]
        .into_iter()
        .collect();
        builder.pairs.update_ranges();
        builder
            .add_tagged_function(
                original,
                vec![Atom::num(0)],
                String::new(),
                Vec::<Indeterminate>::new(),
                x + 11,
            )
            .unwrap();
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[
                function!(family, 0, 3) * &temporal,
                function!(family, 1, 3) * temporal,
                function!(original, 0),
            ],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::reachable_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(
            &prepared.reps[..builder.reps.len()],
            builder.reps.as_slice()
        );
        let generated = &prepared.reps[builder.reps.len()..];
        assert_eq!(
            generated
                .iter()
                .filter(|entry| entry
                    .lhs
                    .as_fun_view()
                    .unwrap()
                    .get_symbol()
                    .get_name()
                    .starts_with("gammalooprs::numerator_component_"))
                .count(),
            2
        );
        assert_eq!(
            generated
                .iter()
                .filter(
                    |entry| entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
                )
                .count(),
            1
        );
        assert!(
            generated
                .iter()
                .any(|entry| entry.lhs == atoms[1].get_root()
                    && entry.rhs.is_one()
                    && entry.args.is_empty())
        );
        for component in 1..4 {
            assert!(generated.iter().all(|entry| {
                !entry
                    .rhs
                    .contains(&function!(vector, function!(AIND_SYMBOLS.cind, component)))
            }));
        }
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let w = (1..512).map(|i| i * i).sum::<i64>() as f64;
        let dw = (1..512).map(|i| 2 * i).sum::<i64>() as f64;
        let values = [0.0, 1.0, 7.0, 0.0].map(|value| Complex::new_re(F(value)));
        for compile in [false, true] {
            if compile {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O0,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(evaluator.active_f64_backend(), ActiveF64Backend::Symjit);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            assert_eq!(actual.len(), 3);
            for (actual, expected) in
                actual
                    .iter()
                    .zip([[21.0 * w, 21.0 * dw], [1.0, 0.0], [11.0, 1.0]])
            {
                let DualOrNot::Dual(actual) = actual else {
                    panic!("expected dual result")
                };
                assert_eq!(
                    actual.values,
                    expected.map(|value| Complex::new_re(F(value))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_families_skip_unused_bodies_and_validate_calls() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::filtered_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::filtered_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::filtered_numerator_x"));
        let tensor = SPENSO_TAG.tensor_symbol("evaluator_test::unused_numerator_tensor");
        let weight = Atom::sum((1..512).map(|i| (&x + i).pow(2)));
        let definitions = [
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, q.clone()),
                    rhs: &q * &x,
                    tags: vec![Atom::num(0)],
                    args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, q.clone()),
                    rhs: weight
                        * function!(
                            tensor,
                            parse_lit!(spenso::mink(evaluator_test::unused_dimension, 1))
                        ),
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(q).unwrap()],
                })
                .unwrap(),
            ),
        ];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let alias = symbol!("evaluator_test::filtered_numerator_scalar");
        let (zero, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[Atom::Zero],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(zero[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());
        let (live, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3)],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(
            prepared
                .reps
                .iter()
                .all(|entry| entry.tags[0] == Atom::num(0))
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            live,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        assert_eq!(
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                Complex::new_re(F(2.0))
            ]),
            Complex::new_re(F(6.0))
        );
        // The unsupported dimension is harmless only while the body is unreferenced.
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[function!(family, 1, 3)],
                &builder,
                &definitions,
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
        for invalid in [
            function!(family, 99, 3),
            function!(family, 0),
            function!(family, 0, 3, 4),
        ] {
            assert!(
                EvaluatorStack::preprocess_numerator_families(
                    &[invalid],
                    &builder,
                    &definitions,
                    &settings,
                    alias,
                    InliningPolicy::Never,
                )
                .is_err()
            );
        }
        let mut conflict = (*definitions[1]).clone();
        conflict.rhs = conflict.rhs.with_checked_expression(Atom::Zero).unwrap();
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[Atom::Zero],
                &builder,
                &[definitions[1].clone(), Arc::new(conflict)],
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
        let mut repeated_formal = (*definitions[0]).clone();
        repeated_formal.args.push(repeated_formal.args[0].clone());
        repeated_formal.lhs = function!(
            family,
            0,
            Atom::from(repeated_formal.args[0].clone()),
            Atom::from(repeated_formal.args[1].clone())
        );
        let error = EvaluatorStack::preprocess_numerator_families(
            &[Atom::Zero],
            &builder,
            &[Arc::new(repeated_formal)],
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("duplicate formal arguments must be rejected even for unused families");
        assert!(
            error
                .to_string()
                .contains("formal arguments must be distinct")
        );
        let mut nested = (*definitions[0]).clone();
        nested.rhs = nested
            .rhs
            .with_checked_expression(function!(family, 1, 3))
            .unwrap();
        assert!(
            EvaluatorStack::preprocess_numerator_families(
                &[function!(family, 0, 3)],
                &builder,
                &[Arc::new(nested), definitions[1].clone()],
                &settings,
                alias,
                InliningPolicy::Never,
            )
            .is_err()
        );
    }

    #[test]
    fn shared_ranked_zero_numerator_preserves_its_interface() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::ranked_zero_family");
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::ranked_zero_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let mut definition = NumeratorDefinition::try_from(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: function!(family, 0),
            rhs: function!(vector, index.clone()),
            tags: vec![Atom::num(0)],
            args: vec![],
        })
        .unwrap();
        definition.rhs = definition.rhs.with_checked_expression(Atom::Zero).unwrap();
        assert_eq!(definition.rhs.structure().logical_slots().len(), 1);
        let definitions = [Arc::new(definition)];
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings::default();
        let alias = symbol!("evaluator_test::ranked_zero_scalar");
        let call = function!(family, 0);

        // A vanishing vector is not a scalar evaluator output.
        let error = EvaluatorStack::preprocess_numerator_families(
            std::slice::from_ref(&call),
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("an uncontracted zero vector must retain its port");
        assert!(
            error.to_string().contains("retains 1 tensor ports"),
            "{error:?}"
        );

        // A matching contraction is a scalar zero and needs no component functions.
        let (contracted, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[&call * GS.energy_delta(index.as_view())],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(contracted[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());

        // Different abstract indices leave an outer product, even when every
        // component vanishes. They cannot silently close the zero family's port.
        let other_index = parse_lit!(spenso::mink(4, 2));
        let error = EvaluatorStack::preprocess_numerator_families(
            &[call * GS.energy_delta(other_index.as_view())],
            &builder,
            &definitions,
            &settings,
            alias,
            InliningPolicy::Never,
        )
        .err()
        .expect("mismatched zero-vector ports must not contract");
        assert!(
            error.to_string().contains("retains 2 tensor ports"),
            "{error:?}"
        );
    }

    #[test]
    fn shared_scalar_zero_numerator_remains_a_scalar_output() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::scalar_zero_family");
        let definitions = [Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0),
                rhs: Atom::Zero,
                tags: vec![Atom::num(0)],
                args: vec![],
            })
            .unwrap(),
        )];
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0)],
            &ParamBuilder::new_empty(),
            &definitions,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::scalar_zero_alias"),
            InliningPolicy::Never,
        )
        .unwrap();
        assert!(atoms[0].get_root().is_zero());
        assert!(prepared.reps.is_empty());
    }

    #[test]
    fn scalar_argument_dots_lower_after_shared_tensor_interfaces_are_resolved() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::scalar_dot_argument_family");
        let index = parse_lit!(spenso::mink(4, 719));
        let definitions = [Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0),
                rhs: GS.energy_delta(index.as_view()),
                tags: vec![Atom::num(0)],
                args: vec![],
            })
            .unwrap(),
        )];
        assert_eq!(definitions[0].rhs.rank(), 1);
        let momentum = GS.emr_mom(EdgeIndex(8), parse_lit!(spenso::mink(4)));
        let squared = function!(SPENSO_TAG.dot, &momentum, &momentum);
        let scalar = function!(GS.tree_denom_wrapper, (&squared - 4).pow(-1))
            + function!(GS.on_shell_energy, 7, &squared + 9);
        let call = function!(family, 0);
        let mut builder = ParamBuilder::new_empty();
        let argument = symbol!("evaluator_test::scalar_dot_argument");
        builder
            .add_function(GS.tree_denom_wrapper, vec![argument], Atom::var(argument))
            .unwrap();
        builder
            .add_function(
                GS.on_shell_energy,
                vec![symbol!("evaluator_test::scalar_dot_owner"), argument],
                Atom::var(argument).pow((1, 2)),
            )
            .unwrap();
        builder.pairs.additional_params = (0..4)
            .map(|component| GS.emr_mom(EdgeIndex(8), GS.cind(component)))
            .collect();
        builder.pairs.update_ranges();
        for do_algebra in [false, true] {
            let settings = EvaluatorSettings {
                do_algebra,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                &[&call * GS.energy_delta(index.as_view()) * &scalar],
                &builder,
                &definitions,
                &settings,
                symbol!("evaluator_test::scalar_dot_alias"),
                InliningPolicy::Never,
            )
            .unwrap();
            assert!(
                std::iter::once(atoms[0].get_root())
                    .chain(atoms[0].get_aliases().values())
                    .chain(prepared.reps.iter().map(|entry| &entry.rhs))
                    .all(|body| !body.contains_symbol(SPENSO_TAG.dot))
            );
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            // q^2 = 25 - 1 - 4 - 4 = 16, so the two scalar arguments
            // independently give 1/(16-4) and sqrt(16+9).
            let values = [5.0, 1.0, 2.0, 2.0].map(|value| Complex::new_re(F(value)));
            let actual =
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values);
            assert!((actual.re.0 - 61.0 / 12.0).abs() < 1e-12);
            assert_eq!(actual.im.0, 0.0);

            let error = EvaluatorStack::preprocess_numerator_families(
                &[&call * &scalar],
                &builder,
                &definitions,
                &settings,
                symbol!("evaluator_test::scalar_dot_open_alias"),
                InliningPolicy::Never,
            )
            .err()
            .expect("lowering scalar arguments must retain the unclosed family port");
            assert!(
                error.to_string().contains("retains 1 tensor ports"),
                "{error:?}"
            );
        }
    }

    #[test]
    fn shared_numerator_call_lookup_binds_function_arguments_simultaneously() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::lookup_numerator_family");
        let other_family = symbol!("evaluator_test::lookup_other_numerator_family");
        let formal = symbol!("evaluator_test::lookup_numerator_argument"; Scalar);
        let nested = symbol!("evaluator_test::lookup_nested_argument"; Scalar);
        let q = function!(formal, 0);
        let r = function!(formal, 1);
        let nested_argument = function!(nested, &q + 1);
        let definitions = [(family, &q + 10 * &r), (other_family, 2 * &q + 3 * &r)]
            .into_iter()
            .map(|(head, rhs)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(head, 7, &q, &r),
                        rhs,
                        tags: vec![Atom::num(7)],
                        args: [&q, &r]
                            .into_iter()
                            .map(|arg| Indeterminate::try_from(arg.clone()).unwrap())
                            .collect(),
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let roots = [
            function!(family, 7, &r, &q),
            function!(family, 7, &nested_argument, &r),
            function!(other_family, 7, &r, &q),
            function!(family, 7, &nested_argument, &q),
        ];
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &ParamBuilder::new_empty(),
            &definitions,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::lookup_numerator_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        let replacements = prepared
            .reps
            .iter()
            .map(|entry| entry.replacement())
            .collect::<Vec<_>>();
        let expected = [
            &r + 10 * &q,
            &nested_argument + 10 * &r,
            2 * &r + 3 * &q,
            nested_argument + 10 * &q,
        ];
        for (atom, expected) in atoms.iter().zip(expected) {
            // Swapping formals and inserting an argument that contains another
            // formal must not substitute into an already inserted argument.
            assert_eq!(atom.get_root().replace_multiple(&replacements), expected);
        }
    }

    #[test]
    fn shared_numerator_components_prune_only_unused_formals_through_aliases() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::pruned_numerator_family");
        // Function-valued formals must be matched as complete atoms, not by head.
        let q1 = function!(symbol!("evaluator_test::pruned_numerator_q"), 0);
        let q2 = function!(symbol!("evaluator_test::pruned_numerator_q"), 1);
        let x = Atom::var(symbol!("evaluator_test::pruned_numerator_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::pruned_numerator_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let weight = Atom::sum((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let formals = [q1.clone(), q2.clone()]
            .into_iter()
            .map(|arg| Indeterminate::try_from(arg).unwrap())
            .collect::<Vec<_>>();
        let definitions = [
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, q1.clone(), q2.clone()),
                    rhs: (&q1 + &x) * &weight * GS.energy_delta(index.as_view()),
                    tags: vec![Atom::num(0)],
                    args: formals.clone(),
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, q1.clone(), q2.clone()),
                    rhs: weight,
                    tags: vec![Atom::num(1)],
                    args: formals,
                })
                .unwrap(),
            ),
        ];
        let roots = [
            function!(family, 0, 3, 5) * function!(vector, index.clone()),
            function!(family, 0, 3, 99) * function!(vector, index),
            function!(family, 1, 3, 5),
            function!(family, 1, 17, 99),
        ];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x, function!(vector, function!(AIND_SYMBOLS.cind, 0))]
            .into_iter()
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            store_atom: true,
            ..Default::default()
        };
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::pruned_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(atoms[0].get_root(), atoms[1].get_root());
        assert_eq!(atoms[2].get_root(), atoms[3].get_root());
        assert!(prepared.reps.iter().any(|entry| {
            entry
                .lhs
                .as_fun_view()
                .unwrap()
                .get_symbol()
                .get_name()
                .starts_with("gammalooprs::numerator_coefficient_")
                && entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
        }));
        let surviving_formals = prepared
            .reps
            .iter()
            .flat_map(|entry| entry.args.iter().cloned())
            .collect::<HashSet<_>>();
        assert_eq!(surviving_formals.len(), 1);
        assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
        // The already scalar family keeps its original boundary. Its additive
        // body can yield several components; none may retain either formal.
        let scalar_entries = prepared
            .reps
            .iter()
            .filter(|entry| entry.tags[0] == Atom::num(1))
            .collect::<Vec<_>>();
        assert!(!scalar_entries.is_empty());
        assert!(scalar_entries.iter().all(|entry| entry.args.is_empty()));
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values = [0.0, 1.0, 7.0, 0.0].map(|v| Complex::new_re(F(v)));
        let w = (1..512).map(|i| i * i).sum::<i64>() as f64;
        let dw = (1..512).map(|i| 2 * i).sum::<i64>() as f64;
        for compile in [false, true] {
            if compile {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O0,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(evaluator.active_f64_backend(), ActiveF64Backend::Symjit);
            }
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            for (i, result) in actual.iter().enumerate() {
                let DualOrNot::Dual(result) = result else {
                    panic!("expected dual result")
                };
                let expected = if i < 2 {
                    [21.0 * w, 7.0 * (w + 3.0 * dw)]
                } else {
                    [w, dw]
                };
                assert_eq!(
                    result.values,
                    expected.map(|v| Complex::new_re(F(v))).to_vec()
                );
            }
        }
    }

    #[test]
    fn shared_numerator_pruning_preserves_formals_captured_by_parameter_aliases() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::captured_numerator_family");
        let alias = function!(symbol!("evaluator_test::captured_numerator_alias"), 0);
        let q = Atom::var(symbol!("evaluator_test::captured_numerator_q"));
        let x = Atom::var(symbol!("evaluator_test::captured_numerator_x"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), &q * &x)])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: &q * x,
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: alias,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3) + function!(family, 0, 5)],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::captured_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.last().unwrap().args.len(), 1);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(2.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        assert_eq!(
            actual.values,
            vec![Complex::new_re(F(16.0)), Complex::new_re(F(8.0))]
        );
    }

    #[test]
    fn shared_numerator_products_close_before_componentization() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::joint_numerator_family");
        let x = Atom::var(symbol!("evaluator_test::joint_numerator_x"));
        let q = Atom::var(symbol!("evaluator_test::joint_numerator_q"));
        let r = Atom::var(symbol!("evaluator_test::joint_numerator_r"));
        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let projector = function!(ETS.metric, &mu, &nu);
        let definitions = [
            (&q, (&q + &x) * (&x + 1) * GS.energy_delta(mu.as_view())),
            (&r, (&r - 2 * &x) * GS.energy_delta(nu.as_view())),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (formal, rhs))| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, index, formal.clone()),
                    rhs,
                    tags: vec![Atom::num(index)],
                    args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        let mut roots = vec![
            (&x + 7) * function!(family, 0, &x + 2) * function!(family, 1, 2 * &x + 3) * &projector,
            (&x + 8) * function!(family, 0, 3 * &x + 4) * function!(family, 1, &x + 5) * projector,
        ];
        // This sum is already scalar, but its interior still needs joint
        // preparation before the outer scalar product makes it opaque.
        roots.push((&x + 9) * (&roots[0] + &roots[1]));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &roots,
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::joint_numerator_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Both argument rows reuse one closed scalar body, rather than the
        // separately materialized open components of either numerator.
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 2);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(1.0)),
            Complex::new_re(F(1.0)),
        ]);
        for (actual, expected) in
            actual
                .iter()
                .zip([[192.0, 216.0], [576.0, 496.0], [7680.0, 7888.0]])
        {
            let DualOrNot::Dual(actual) = actual else {
                panic!("expected dual result")
            };
            assert_eq!(
                actual.values,
                expected.map(|v| Complex::new_re(F(v))).to_vec()
            );
        }
    }

    #[test]
    fn shared_numerator_residue_sum_closes_through_color_trace_and_outer_gamma() {
        use idenso::{color::CS, dirac::gamma_tensor};

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::trace_joint_family");
        let q = Atom::var(symbol!("evaluator_test::trace_joint_q"));
        let x = Atom::var(symbol!("evaluator_test::trace_joint_x"));
        let mu = parse_lit!(spenso::mink(4, 1));
        let left = parse_lit!(spenso::bis(4, 3));
        let right = parse_lit!(spenso::bis(4, 4));
        let generator = CS.chain_t(parse_lit!(spenso::coad(8, 7)));
        let compact_body = (&q + &x)
            * spenso::chain!(
                &left,
                &right,
                function!(
                    idenso::dirac::AGS.gamma,
                    SPENSO_TAG.chain_in,
                    SPENSO_TAG.chain_out,
                    &mu
                )
            );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, &q),
                rhs: (&q + &x) * gamma_tensor(left.clone(), right.clone(), mu.clone()),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let traced = |argument: Atom| {
            function!(
                SPENSO_TAG.trace,
                parse_lit!(spenso::cof(3)),
                spenso::shadowing::cyclic([
                    generator.clone(),
                    generator.clone() * function!(family, 0, argument),
                ])
            )
        };
        let root =
            ((&x + 3) * traced(&x + 2) + 2 * traced(3 * &x + 4)) * gamma_tensor(right, left, mu);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        // Existing compact bodies already own in/out. They must keep their
        // ordinary interface rather than become a nested color/spin binder.
        let compact = Arc::new(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            rhs: definition
                .rhs
                .with_checked_expression(compact_body)
                .unwrap(),
            ..(*definition).clone()
        });
        let CombinedFamilies {
            atoms: unfused,
            joints,
            ..
        } = family_prep::combine_numerator_families(
            std::slice::from_ref(&root),
            &FamilyCatalog::new(&[compact]).unwrap(),
            &builder,
            &FamilySymbols {
                joint: symbol!("evaluator_test::trace_binder_joint"),
                joint_argument: symbol!("evaluator_test::trace_binder_argument"),
                shadow: SPENSO_TAG.tensor_symbol("evaluator_test::trace_binder_shadow"),
                ..FamilySymbols::fresh()
            },
            OversizedOpenSums::Expand,
        )
        .unwrap();
        assert!(joints.is_empty());
        assert!(unfused[0].contains_symbol(family));
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::trace_joint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 1);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(1.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        // Tr_color(T^a T^a)=4 and Tr_spin(gamma_mu gamma^mu)=16.
        // The weighted affine rows give 32 at x=1, with derivative 20.
        assert_eq!(
            actual.values,
            vec![Complex::new_re(F(2048.0)), Complex::new_re(F(1280.0))]
        );
    }

    #[test]
    fn shared_numerator_core_collection_preserves_tensor_sums_and_scalar_boundaries() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::core_boundary_family");
        let joint = symbol!("evaluator_test::core_boundary_joint");
        let argument = symbol!("evaluator_test::core_boundary_argument");
        let shadow = SPENSO_TAG.tensor_symbol("evaluator_test::core_boundary_shadow");
        let q = Atom::var(symbol!("evaluator_test::core_boundary_q"));
        let x = Atom::var(symbol!("evaluator_test::core_boundary_x"));
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::core_boundary_vector");
        let mu = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(mu.as_view());
        let companion = &temporal + &x * function!(vector, mu);
        let definitions = [&q * &temporal, &q + &x]
            .into_iter()
            .enumerate()
            .map(|(index, rhs)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(family, index, &q),
                        rhs,
                        tags: vec![Atom::num(index)],
                        args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let scalar_product = (function!(family, 1, 1) + function!(family, 1, 2))
            * (function!(family, 1, 3) + function!(family, 1, 4));
        let guarded = Symbol::IF.call_args([
            x.clone(),
            function!(family, 0, 1) * &temporal / x.clone(),
            Atom::Zero,
        ]);
        let roots = [
            (function!(family, 0, 1) + function!(family, 0, 2)) * &companion,
            scalar_product.clone(),
            guarded.clone(),
        ];
        let CombinedFamilies {
            atoms: prepared,
            joints,
            ..
        } = family_prep::combine_numerator_families(
            &roots,
            &FamilyCatalog::new(&definitions).unwrap(),
            &ParamBuilder::new_empty(),
            &FamilySymbols {
                joint,
                joint_argument: argument,
                shadow,
                ..FamilySymbols::fresh()
            },
            OversizedOpenSums::Expand,
        )
        .unwrap();
        assert_eq!(joints.len(), 1);
        assert!(joints[0].rhs.expression().contains(&companion));
        assert_eq!(prepared[1], scalar_product);
        assert_eq!(prepared[2], guarded);
        assert!(!joints[0].rhs.expression().contains_symbol(Symbol::IF));
        assert!(!joints[0].rhs.expression().contains(x.pow(-1)));
    }

    #[test]
    fn shared_numerator_product_preserves_private_contractions_per_call() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::repeated_joint_family");
        let q = Atom::var(symbol!("evaluator_test::repeated_joint_q"));
        let x = Atom::var(symbol!("evaluator_test::repeated_joint_x"));
        let p = SPENSO_TAG.tensor_symbol("evaluator_test::repeated_joint_p");
        let r = SPENSO_TAG.tensor_symbol("evaluator_test::repeated_joint_r");
        let internal = parse_lit!(spenso::mink(4, 17));
        let external = parse_lit!(spenso::mink(4, 23));
        let other_internal = parse_lit!(spenso::mink(4, 19));
        let trace = function!(
            SPENSO_TAG.trace,
            parse_lit!(spenso::bis(4)),
            spenso::shadowing::sym([&internal, &other_internal].map(|slot| {
                function!(
                    idenso::dirac::AGS.gamma,
                    SPENSO_TAG.chain_in,
                    SPENSO_TAG.chain_out,
                    slot
                )
            }))
        );
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: (&q + &x)
                    * function!(p, &internal)
                    * function!(r, other_internal)
                    * trace
                    * GS.energy_delta(external.as_view()),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let root = function!(family, 0, 2 * &x + 3) * function!(family, 0, &x + 2);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = std::iter::once(x)
            .chain((0..4).flat_map(|i| {
                [
                    function!(p, function!(AIND_SYMBOLS.cind, i)),
                    function!(r, function!(AIND_SYMBOLS.cind, i)),
                ]
            }))
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::repeated_joint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(prepared.reps.len(), 1);
        assert_eq!(prepared.reps[0].args.len(), 2);
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values = std::iter::once([1.0, 1.0])
            .chain([1.0, 5.0, 2.0, 6.0, 3.0, 7.0, 4.0, 8.0].map(|value| [value, 0.0]))
            .flatten()
            .map(|v| Complex::new_re(F(v)))
            .collect::<Vec<_>>();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        // Tr(sym(gamma_mu, gamma_nu)) = 4 g_mu_nu and p.r = -60.
        // Each body owns its contraction, including slots inside sym.
        // Sharing those indices incorrectly replaces (p.r)^2 by p^2 r^2.
        assert_eq!(actual.values, vec![Complex::new_re(F(1382400.0)); 2]);
    }

    #[test]
    fn open_index_family_products_fuse_unless_factored_and_deduplicate_components_and_bodies() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::open_unfused_family");
        let x = Atom::var(symbol!("evaluator_test::open_unfused_x"));
        let q = Atom::var(symbol!("evaluator_test::open_unfused_q"));
        let r = Atom::var(symbol!("evaluator_test::open_unfused_r"));
        let s = Atom::var(symbol!("evaluator_test::open_unfused_s"));
        let a = parse_lit!(spenso::coad(8, 1));
        let b = parse_lit!(spenso::coad(8, 2));
        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let color = function!(spenso::network::library::symbolic::ETS.metric, &a, &b);
        let lorentz = function!(spenso::network::library::symbolic::ETS.metric, &mu, &nu);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);
        let tensor_basis = &color * &lorentz;
        let definitions = [
            (&q, &tensor_basis * (&q + &x)),
            (&r, &tensor_basis * (&r + &pad)),
            (&s, &tensor_basis * (&s + &pad)),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (formal, rhs))| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, index, formal.clone()),
                    rhs,
                    tags: vec![Atom::num(index)],
                    args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                })
                .unwrap(),
            )
        })
        .collect::<Vec<_>>();
        // pad(1) = 80 and pad'(1) = 3240; each product of two bodies
        // contracts its coad(8) and mink(4) metrics to 32.
        let cases = [
            // A single open sum expands into products that fuse into closed
            // joint bodies:
            // 32 * ((3 + 2x)(3 + pad) + (1 + x)(5 + pad)).
            (
                (function!(family, 0, 1) + function!(family, 0, 2)) * function!(family, 1, 3)
                    + function!(family, 0, 1) * function!(family, 2, 5),
                true,
                [18_720.0, 733_792.0],
            ),
            // A product of open sums stays factored and unfused:
            // 32 * (3 + x + pad)(8 + 2 pad).
            (
                (function!(family, 0, 1) + function!(family, 1, 2))
                    * (function!(family, 1, 3) + function!(family, 2, 5)),
                false,
                [451_584.0, 34_841_856.0],
            ),
        ];
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        for (root, fused, expected) in cases {
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                &[root],
                &builder,
                &definitions,
                &settings,
                symbol!("evaluator_test::open_unfused_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            if fused {
                assert!(prepared.reps.iter().any(|entry| entry.args.len() == 2));
            } else {
                // Distinct non-trivial open families stay unfused (no 2-arg
                // joint body), diagonal coad(8) and spatial mink(4) copies
                // deduplicate to 2 entries per unique family, and
                // alpha-equivalent family 2 reuses family 1's entries.
                assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
                assert_eq!(prepared.reps.len(), 4);
            }
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                Some(hyperdual_utils::simple_n_deriv_shape(1)),
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                Complex::new_re(F(1.0)),
                Complex::new_re(F(1.0)),
            ]);
            let [DualOrNot::Dual(actual)] = actual.as_slice() else {
                panic!("expected dual result")
            };
            assert_eq!(
                actual.values,
                expected.map(|value| Complex::new_re(F(value))).to_vec()
            );
        }
    }

    #[test]
    fn monomial_basis_decomposition_collapses_sign_domain_calls_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::monomial_basis_family");
        let x = Atom::var(symbol!("evaluator_test::monomial_basis_x"));
        let w = Atom::var(symbol!("evaluator_test::monomial_basis_w"));
        let sc = Atom::var(symbol!("evaluator_test::monomial_basis_sc"));
        let su = Atom::var(symbol!("evaluator_test::monomial_basis_su"));
        let st = Atom::var(symbol!("evaluator_test::monomial_basis_st"));
        let r = Atom::var(symbol!("evaluator_test::monomial_basis_r"));
        let su_gen = Atom::var(symbol!("evaluator_test::monomial_basis_su_gen"));
        let st_gen = Atom::var(symbol!("evaluator_test::monomial_basis_st_gen"));
        let sc_gen = Atom::var(symbol!("evaluator_test::monomial_basis_sc_gen"));

        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let lorentz = function!(spenso::network::library::symbolic::ETS.metric, &mu, &nu);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);

        // Family 0: polynomial in (sc, su, st) with higher powers su^2 and st^3.
        // On calls where sc=1, su in {-1,1}, st in {-1,0,1}:
        //   sc * (pad + x + su^2 * x^2 + su * st^3 * (x + 2) + st^2 * 3)
        // reduces to only 3 monomials: {1, st^2, su*st}. The formal-free `pad`
        // makes the family non-trivial, so a product of its open sum with
        // another one stays factored.
        let poly_body = &lorentz
            * &sc
            * (&pad
                + &x
                + su.pow(2) * x.pow(2)
                + &su * st.pow(3) * (&x + Atom::num(2))
                + st.pow(2) * Atom::num(3));
        // Family 1: distinct non-trivial open-index family (resnum analog).
        let resnum_body = &lorentz * (&r + &pad);
        // Family 2: alpha-equivalent to Family 0, but called on non-unit values
        // (su=2 -> su^2=4 != 1) to verify domain-tagged alpha deduplication.
        let poly_body_general = &lorentz
            * &sc_gen
            * (&pad
                + &x
                + su_gen.pow(2) * x.pow(2)
                + &su_gen * st_gen.pow(3) * (&x + Atom::num(2))
                + st_gen.pow(2) * Atom::num(3));

        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, sc.clone(), su.clone(), st.clone()),
                    rhs: poly_body,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(sc).unwrap(),
                        Indeterminate::try_from(su).unwrap(),
                        Indeterminate::try_from(st).unwrap(),
                    ],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, r.clone()),
                    rhs: resnum_body,
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(r).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, sc_gen.clone(), su_gen.clone(), st_gen.clone()),
                    rhs: poly_body_general,
                    tags: vec![Atom::num(2)],
                    args: vec![
                        Indeterminate::try_from(sc_gen).unwrap(),
                        Indeterminate::try_from(su_gen).unwrap(),
                        Indeterminate::try_from(st_gen).unwrap(),
                    ],
                })
                .unwrap(),
            ),
        ];

        // 6 distinct sign tuples for family 0 (Const(1), UnitSign, TernarySign):
        let sign_tuples = [
            (1i64, -1i64, -1i64, 1i64),
            (1, -1, 0, 2),
            (1, -1, 1, 3),
            (1, 1, -1, 4),
            (1, 1, 0, 5),
            (1, 1, 1, 6),
        ];
        let sum0 = Atom::sum(
            sign_tuples
                .iter()
                .map(|&(a, b, c, k)| (&w + Atom::num(k)) * function!(family, 0, a, b, c)),
        );
        // General-domain call on family 2 with su=2, st=2:
        let term2 = function!(family, 2, 1, 2, 2);
        let root = (sum0 + term2) * (function!(family, 1, 3) + function!(family, 1, 4));

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone(), w.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::monomial_basis_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();

        // Family 0 (6 calls -> 3 reduced monomials) must have been decomposed
        // into zero-argument slices (args.is_empty()), while family 1 (2 calls)
        // and family 2 (1 call on non-unit domain) keep their exact semantics.
        let fam0_entries = prepared
            .reps
            .iter()
            .filter(|entry| entry.tags.first() == Some(&Atom::num(0)))
            .collect::<Vec<_>>();
        assert!(!fam0_entries.is_empty());
        assert!(
            fam0_entries.iter().all(|entry| entry.args.is_empty()),
            "expected zero-argument monomial slices for family 0"
        );

        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();

        // Evaluate at x = 1.0, w = 2.0:
        // metric(mu, nu) * metric(mu, nu) = 4 in 4D Minkowski.
        // pad(x=1) = 80, resnum(r=3, x=1) + resnum(r=4, x=1) = 83 + 84.
        let xv = 1.0f64;
        let wv = 2.0f64;
        let eval_poly = |a: f64, b: f64, c: f64| {
            a * (80.0 + xv + b * b * xv * xv + b * c * c * c * (xv + 2.0) + c * c * 3.0)
        };
        let mut expected_scalar = 0.0f64;
        for &(a, b, c, k) in &sign_tuples {
            expected_scalar += (wv + k as f64) * eval_poly(a as f64, b as f64, c as f64);
        }
        expected_scalar += eval_poly(1.0, 2.0, 2.0);
        let expected = 4.0 * (83.0 + 84.0) * expected_scalar;

        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(xv)), Complex::new_re(F(wv))]));
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs(),
            "expected {expected}, got {:?}",
            actual
        );
        assert!(actual.im.0.abs() <= 1e-12);
    }

    #[test]
    fn monomial_basis_decomposition_requires_enough_shared_work() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::monomial_work_family");
        let x = Atom::var(symbol!("evaluator_test::monomial_work_x"));
        let s = Atom::var(symbol!("evaluator_test::monomial_work_s"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        // Both bodies have two monomials for four calls. Only the large one
        // saves more evaluation work than the extra weighted terms cost.
        for (terms, sliced) in [(1i64, false), (200, true)] {
            let coefficient = Atom::sum((1..=terms).map(|k| x.pow(k)).collect::<Vec<_>>());
            let definition = Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, &s),
                    rhs: &s * &coefficient + 1,
                    tags: vec![Atom::num(0)],
                    args: vec![Indeterminate::try_from(s.clone()).unwrap()],
                })
                .unwrap(),
            );
            let root = Atom::sum(
                (2i64..6)
                    .map(|k| (&x + k) * function!(family, 0, k))
                    .collect::<Vec<_>>(),
            );
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                &[root],
                &builder,
                &[definition],
                &settings,
                symbol!("evaluator_test::monomial_work_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            assert_eq!(prepared.reps.len(), if sliced { 2 } else { 1 });
            assert!(
                prepared
                    .reps
                    .iter()
                    .all(|entry| entry.args.is_empty() == sliced)
            );
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            // sum_k (1 + k)(k terms + 1) at x = 1 for k = 2..=5.
            let expected = (2i64..6).map(|k| (1 + k) * (k * terms + 1)).sum::<i64>();
            assert_eq!(
                scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                    &mut evaluator
                )(&[Complex::new_re(F(1.0))])),
                Complex::new_re(F(expected as f64))
            );
        }
    }

    #[test]
    fn canonical_shadow_reuse_respects_combined_monomial_expansion_bound() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::canonical_expansion_bound_family");
        let x = Atom::var(symbol!("evaluator_test::canonical_expansion_bound_x"));
        let s0 = Atom::var(symbol!("evaluator_test::canonical_expansion_bound_s0"));
        let s1 = Atom::var(symbol!("evaluator_test::canonical_expansion_bound_s1"));
        // Heavy coefficients make slicing profitable, so only the expansion
        // bound decides.
        let pad = Atom::sum((1i64..=16).map(|k| x.pow(k)).collect::<Vec<_>>());
        let make_poly = |formal: &Atom, terms: usize| {
            Atom::sum(
                (0..terms)
                    .map(|k| (&pad + Atom::num(k as i64 + 1)) * formal.pow(Atom::num(k as i64)))
                    .collect::<Vec<_>>(),
            )
        };
        let make_definitions = |terms: usize| {
            [(&s0, 0usize), (&s1, 1usize)]
                .into_iter()
                .map(|(formal, index)| {
                    Arc::new(
                        NumeratorDefinition::try_from(FnMapEntry {
                            inlining: InliningPolicy::Always,
                            is_alias: false,
                            lhs: function!(family, index, formal.clone()),
                            rhs: make_poly(formal, terms),
                            tags: vec![Atom::num(index as i64)],
                            args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                        })
                        .unwrap(),
                    )
                })
                .collect::<Vec<_>>()
        };
        // Family 0 has 64 calls (individual budget 32) and alpha-equivalent
        // Family 1 has 1024 calls (individual budget 16); combined budget is
        // `floor(16384 / 1088) = 15`.
        let calls0 = Atom::sum((2i64..66).map(|k| function!(family, 0, k)));
        let calls1 = Atom::sum((2i64..1026).map(|k| function!(family, 1, k)));
        let root = calls0 + calls1;

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();

        // 17 monomials fit Family 0 alone (17 <= 32) but exceed both Family 1
        // and the combined group bound (1088 * 17 = 18496 > 16384). Canonical
        // shadow reuse must keep the unsplit 1-arg body for both families.
        let definitions_17 = make_definitions(17);
        let (_, prepared_17) = EvaluatorStack::preprocess_numerator_families(
            slice::from_ref(&root),
            &builder,
            &definitions_17,
            &settings,
            symbol!("evaluator_test::canonical_expansion_bound_scalar_17"),
            InliningPolicy::Always,
        )
        .unwrap();
        let non_alias_17 = prepared_17
            .reps
            .iter()
            .filter(|entry| !entry.is_alias)
            .collect::<Vec<_>>();
        assert!(!non_alias_17.is_empty());
        assert!(
            non_alias_17.iter().all(|entry| entry.args.len() == 1),
            "17-monomial family must not bypass expansion bound via canonical shadow reuse"
        );

        // 15 monomials fit the combined group bound (1088 * 15 = 16320 <= 16384),
        // so both alpha-equivalent families share one 15-slice decomposition.
        let definitions_15 = make_definitions(15);
        let (_, prepared_15) = EvaluatorStack::preprocess_numerator_families(
            slice::from_ref(&root),
            &builder,
            &definitions_15,
            &settings,
            symbol!("evaluator_test::canonical_expansion_bound_scalar_15"),
            InliningPolicy::Always,
        )
        .unwrap();
        let non_alias_15 = prepared_15
            .reps
            .iter()
            .filter(|entry| !entry.is_alias)
            .collect::<Vec<_>>();
        assert_eq!(non_alias_15.len(), 15);
        assert!(non_alias_15.iter().all(|entry| entry.args.is_empty()));
    }

    #[test]
    fn shared_factor_families_cover_renamed_and_non_proportional_subtraction_terms() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::shared_factor_family");
        let [x, g, w, s0, t0, s1, t1, s2, t2, s3, r4, r5] = [
            "x", "g", "w", "s0", "t0", "s1", "t1", "s2", "t2", "s3", "r4", "r5",
        ]
        .map(|name| Atom::var(symbol!(&format!("evaluator_test::shared_factor_{name}"))));
        let definition = |index: usize, formals: &[&Atom], rhs: Atom| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: FunctionBuilder::new(family)
                        .add_arg(Atom::num(index as i64))
                        .add_args(formals.iter().copied())
                        .finish(),
                    rhs,
                    tags: vec![Atom::num(index as i64)],
                    args: formals
                        .iter()
                        .map(|formal| Indeterminate::try_from((*formal).clone()).unwrap())
                        .collect(),
                })
                .unwrap(),
            )
        };
        let definitions = [
            // An integrand and a local counterterm sharing the factored sum
            // `x + s*g` outside their differing subgraph factor.
            definition(0, &[&s0, &t0], (&x + &s0 * &g) * (&g + &t0 * &x)),
            definition(1, &[&s1, &t1], (&x + &s1 * &g) * (&w + &t1 * &x)),
            // Family 0 up to formal order: a distinct canonical body.
            definition(2, &[&t2, &s2], (&x + &s2 * &g) * (&g + &t2 * &x)),
            // Unrelated to the others.
            definition(3, &[&s3], &g * (&w + &s3 * &g)),
            // Equal positional bodies share one lowered shadow.
            definition(4, &[&r4], &w * (&g + &r4 * &w)),
            definition(5, &[&r5], &w * (&g + &r5 * &w)),
        ];
        let cache_formals = CacheFormals::for_definitions(&definitions);
        assert_eq!(
            family_prep::shared_factor_families(
                &definitions,
                &(0..definitions.len()).collect::<HashSet<_>>(),
                &cache_formals,
                |index| {
                    let def = &definitions[index];
                    let vars = cache_formals.vars(def.args.len());
                    let formals = def.args.iter().cloned().map(Atom::from).collect::<Vec<_>>();
                    let normalized = def.rhs.expression().replace_map(|view, _, out| {
                        if let Some(pos) = formals.iter().position(|f| f.as_view() == view) {
                            **out = Atom::var(vars[pos]);
                        }
                    });
                    family_prep::FamilyShadowInfo {
                        canonical_key: Some(normalized),
                        inlining: def.inlining,
                        unique_call_args: None,
                    }
                },
            ),
            HashSet::from([0, 1, 2])
        );
    }

    #[test]
    fn shared_factor_families_preserve_positional_differences_and_antisymmetric_indices() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::positional_diff_family");
        let vec_fn = SPENSO_TAG.tensor_symbol("evaluator_test::positional_diff_vec");
        let [
            x,
            y,
            z,
            w,
            u,
            v,
            g,
            s0,
            t0,
            s1,
            t1,
            s2,
            t2,
            s3,
            t3,
            s4,
            t4,
            s5,
            t5,
            r6,
            r7,
            r8,
            r9,
            r10,
            r11,
            r12,
            r13,
        ] = [
            "x", "y", "z", "w", "u", "v", "g", "s0", "t0", "s1", "t1", "s2", "t2", "s3", "t3",
            "s4", "t4", "s5", "t5", "r6", "r7", "r8", "r9", "r10", "r11", "r12", "r13",
        ]
        .map(|name| Atom::var(symbol!(&format!("evaluator_test::positional_diff_{name}"))));
        let mu = parse_lit!(spenso::mink(4, 10));
        let nu = parse_lit!(spenso::mink(4, 11));
        let rho = [
            parse_lit!(spenso::mink(4, 1)),
            parse_lit!(spenso::mink(4, 2)),
            parse_lit!(spenso::mink(4, 3)),
            parse_lit!(spenso::mink(4, 4)),
        ];
        let definition = |index: usize, formals: &[&Atom], rhs: Atom| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: FunctionBuilder::new(family)
                        .add_arg(Atom::num(index as i64))
                        .add_args(formals.iter().copied())
                        .finish(),
                    rhs,
                    tags: vec![Atom::num(index as i64)],
                    args: formals
                        .iter()
                        .map(|formal| Indeterminate::try_from((*formal).clone()).unwrap())
                        .collect(),
                })
                .unwrap(),
            )
        };
        let definitions = [
            // Same-order proportional pair whose difference `(s - t)` would
            // algebraically vanish if both formals collapsed to one placeholder.
            definition(0, &[&s0, &t0], g.pow(6) * (&x + (&s0 - &t0) * &y)),
            definition(1, &[&s1, &t1], -g.pow(4) * (&x + (&s1 - &t1) * &y)),
            // Reordered formal order `[s, t]` vs `[t, s]` with a distinct
            // difference factor `(z + (s - t) * w)`: positional cores differ and
            // algebraic erasure would annihilate `s - t`.
            definition(2, &[&s2, &t2], g.pow(6) * (&z + (&s2 - &t2) * &w)),
            definition(3, &[&t3, &s3], -g.pow(4) * (&z + (&s3 - &t3) * &w)),
            // Reordered formals with renamed antisymmetric private indices that
            // would annihilate to zero if private indices collapsed to one symbol.
            definition(
                4,
                &[&s4, &t4],
                g.pow(6)
                    * function!(ETS.metric, &mu, &rho[0])
                    * function!(ETS.metric, &nu, &rho[1])
                    * shadowing::antisym([function!(vec_fn, &rho[0]), function!(vec_fn, &rho[1])])
                    * (&u + (&s4 - &t4) * &v),
            ),
            definition(
                5,
                &[&t5, &s5],
                -g.pow(4)
                    * function!(ETS.metric, &mu, &rho[2])
                    * function!(ETS.metric, &nu, &rho[3])
                    * shadowing::antisym([function!(vec_fn, &rho[2]), function!(vec_fn, &rho[3])])
                    * (&u + (&s5 - &t5) * &v),
            ),
            // Identical bodies with distinct canonical shadow keys (e.g. different
            // argument domains `{-1, 0, 1}` vs `{1}`) whose call sets overlap at `1`
            // must be protected.
            definition(6, &[&r6], &x + &r6 * &z),
            definition(7, &[&r7], &x + &r7 * &z),
            // Identical bodies whose shadow cannot be shared (`None`, e.g. captured
            // arguments) must be conservatively protected.
            definition(8, &[&r8], &y + &r8 * &w),
            definition(9, &[&r9], &y + &r9 * &w),
            // Identical bodies with equal canonical shadow keys share one lowered
            // shadow and stay eligible.
            definition(10, &[&r10], &u + &r10 * &g),
            definition(11, &[&r11], &u + &r11 * &g),
            // Identical bodies with distinct argument domains (`{-1, 1}` vs `{2}`)
            // whose call sets are completely disjoint stay eligible.
            definition(12, &[&r12], &v + &r12 * &g),
            definition(13, &[&r13], &v + &r13 * &g),
        ];
        let calls_sign =
            HashSet::from([vec![Atom::num(-1)], vec![Atom::num(0)], vec![Atom::num(1)]]);
        let calls_unit = HashSet::from([vec![Atom::num(1)]]);
        let calls_two = HashSet::from([vec![Atom::num(2)]]);
        assert_eq!(
            family_prep::shared_factor_families(
                &definitions,
                &(0..definitions.len()).collect::<HashSet<_>>(),
                &CacheFormals::for_definitions(&definitions),
                |index| {
                    let (canonical_key, unique_call_args) = match index {
                        6 => (Some((0usize, "domain_sign_zero")), Some(&calls_sign)),
                        7 => (Some((0usize, "domain_unit")), Some(&calls_unit)),
                        8 | 9 => (None, Some(&calls_unit)),
                        10 | 11 => (Some((10usize, "shared_shadow")), Some(&calls_sign)),
                        12 => (Some((12usize, "domain_sign")), Some(&calls_sign)),
                        13 => (Some((12usize, "domain_general")), Some(&calls_two)),
                        other => (Some((other, "distinct")), None),
                    };
                    family_prep::FamilyShadowInfo {
                        canonical_key,
                        inlining: InliningPolicy::Always,
                        unique_call_args,
                    }
                },
            ),
            HashSet::from([0, 1, 2, 3, 4, 5, 6, 7, 8, 9])
        );
    }

    #[test]
    fn shared_factor_families_keep_joint_components_and_preserve_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::proportional_family");
        let x = Atom::var(symbol!("evaluator_test::proportional_x"));
        let g = Atom::var(symbol!("evaluator_test::proportional_g"));
        let w = Atom::var(symbol!("evaluator_test::proportional_w"));
        let r = Atom::var(symbol!("evaluator_test::proportional_r"));
        let mu = parse_lit!(spenso::mink(4, 1));
        let nu = parse_lit!(spenso::mink(4, 2));
        let lorentz = function!(ETS.metric, &mu, &nu);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        // The formal-free `pad` makes both families non-trivial, so a product
        // of their open sum with another one stays factored.
        let polynomial = |su: &Atom, st: &Atom| -> Atom {
            &pad + &x + su.pow(2) * x.pow(2) + su * st.pow(3) * (&x + Atom::num(2)) + st.pow(2) * 3
        };
        // An integrand and its counterterm: equal bodies up to coupling powers,
        // the names of their private indices and the order of their formals,
        // as for combined families with freshened private indices.
        let su = [
            Atom::var(symbol!("evaluator_test::proportional_su0")),
            Atom::var(symbol!("evaluator_test::proportional_su1")),
        ];
        let st = [
            Atom::var(symbol!("evaluator_test::proportional_st0")),
            Atom::var(symbol!("evaluator_test::proportional_st1")),
        ];
        let rho = [
            parse_lit!(spenso::mink(4, 3)),
            parse_lit!(spenso::mink(4, 5)),
        ];
        let prefactors = [g.pow(6), -g.pow(4)];
        let formal_order = |index: usize| {
            if index == 0 {
                [&su[index], &st[index]]
            } else {
                [&st[index], &su[index]]
            }
        };
        let mut definitions = (0..2)
            .map(|index| {
                let formals = formal_order(index);
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(family, index, formals[0], formals[1]),
                        rhs: &prefactors[index]
                            * function!(ETS.metric, &mu, &rho[index])
                            * function!(ETS.metric, &rho[index], &nu)
                            * polynomial(&su[index], &st[index]),
                        tags: vec![Atom::num(index as i64)],
                        args: formals
                            .map(|formal| Indeterminate::try_from(formal.clone()).unwrap())
                            .to_vec(),
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        definitions.push(Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 2, r.clone()),
                rhs: &lorentz * (&r + &pad),
                tags: vec![Atom::num(2)],
                args: vec![Indeterminate::try_from(r).unwrap()],
            })
            .unwrap(),
        ));
        let referenced = (0..definitions.len()).collect::<HashSet<_>>();
        assert_eq!(
            family_prep::shared_factor_families(
                &definitions,
                &referenced,
                &CacheFormals::for_definitions(&definitions),
                |index| family_prep::FamilyShadowInfo {
                    canonical_key: Some(index),
                    inlining: definitions[index].inlining,
                    unique_call_args: None,
                },
            ),
            HashSet::from([0, 1])
        );

        let sign_tuples = [(-1i64, -1i64), (-1, 0), (-1, 1), (1, -1), (1, 0), (1, 1)];
        let w_ref = &w;
        let calls = Atom::sum((0..2).flat_map(|index| {
            sign_tuples.iter().enumerate().map(move |(k, &(su, st))| {
                let call = if index == 0 {
                    function!(family, index, su, st)
                } else {
                    function!(family, index, st, su)
                };
                (w_ref + Atom::num(k as i64)) * call
            })
        }));
        let root = calls * (function!(family, 2, 3) + function!(family, 2, 4));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x, g, w].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::proportional_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Unlike a lone family with these calls, neither family becomes
        // zero-argument monomial slices.
        for index in 0..2 {
            let entries = prepared
                .reps
                .iter()
                .filter(|entry| entry.tags.first() == Some(&Atom::num(index)))
                .collect::<Vec<_>>();
            assert!(!entries.is_empty());
            assert!(entries.iter().all(|entry| !entry.args.is_empty()));
        }

        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let (xv, gv, wv) = (1.0f64, 0.5f64, 2.0f64);
        let polynomial_value = |su: f64, st: f64| {
            80.0 + xv + su * su * xv * xv + su * st * st * st * (xv + 2.0) + st * st * 3.0
        };
        let calls_value = sign_tuples
            .iter()
            .enumerate()
            .map(|(k, &(su, st))| (wv + k as f64) * polynomial_value(su as f64, st as f64))
            .sum::<f64>();
        // metric(mu, nu) metric(mu, nu) = 4 and r + pad = 83, 84 at x = 1.
        let expected = 4.0 * (83.0 + 84.0) * (gv.powi(6) - gv.powi(4)) * calls_value;
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(
            &[xv, gv, wv].map(|value| Complex::new_re(F(value)))
        ));
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs(),
            "expected {expected}, got {actual:?}"
        );
        assert!(actual.im.0.abs() <= 1e-12);

        // At g = 1 the prefactors g^6 and -g^4 compensate exactly even on
        // non-dyadic inputs, keeping bitwise cancellation.
        let cancelled = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(
            &[0.3, 1.0, 1.7].map(|value| Complex::new_re(F(value)))
        ));
        assert_eq!(cancelled, Complex::new_re(F(0.0)));
    }

    #[test]
    fn color_factoring_and_factored_disjoint_sums_collapse_color_and_preserve_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::color_disjoint_family");
        let x = Atom::var(symbol!("evaluator_test::color_disjoint_x"));
        let s1 = Atom::var(symbol!("evaluator_test::color_disjoint_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::color_disjoint_s2"));
        let r = Atom::var(symbol!("evaluator_test::color_disjoint_r"));

        // Two disjoint open-index families with fundamental color + Minkowski ports,
        // closed by a 4-color / 4-Minkowski cograph `resnum`:
        //   F1(s1) = g(cof(3,1), dind(cof(3,2))) * g(mink(4,1), mink(4,2)) * (s1 + pad)
        //   F2(s2) = g(cof(3,3), dind(cof(3,4))) * g(mink(4,3), mink(4,4)) * (s2 + pad)
        //   resnum(r) = g(cof(3,2), dind(cof(3,3))) * g(cof(3,4), dind(cof(3,1)))
        //             * g(mink(4,1), mink(4,2)) * g(mink(4,3), mink(4,4)) * (r + x)
        let c1 = parse_lit!(spenso::cof(3, 1));
        let c1_d = parse_lit!(spenso::dind(spenso::cof(3, 1)));
        let c2 = parse_lit!(spenso::cof(3, 2));
        let c2_d = parse_lit!(spenso::dind(spenso::cof(3, 2)));
        let c3 = parse_lit!(spenso::cof(3, 3));
        let c3_d = parse_lit!(spenso::dind(spenso::cof(3, 3)));
        let c4 = parse_lit!(spenso::cof(3, 4));
        let c4_d = parse_lit!(spenso::dind(spenso::cof(3, 4)));
        let m1 = parse_lit!(spenso::mink(4, 1));
        let m2 = parse_lit!(spenso::mink(4, 2));
        let m3 = parse_lit!(spenso::mink(4, 3));
        let m4 = parse_lit!(spenso::mink(4, 4));
        let metric = spenso::network::library::symbolic::ETS.metric;

        let color1 = function!(metric, &c1, &c2_d);
        let color2 = function!(metric, &c3, &c4_d);
        let color_res = function!(metric, &c2, &c3_d) * function!(metric, &c4, &c1_d);
        let lorentz1 = function!(metric, &m1, &m2);
        let lorentz2 = function!(metric, &m3, &m4);
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        assert!(pad.as_view().get_byte_size() >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES);

        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone()),
                    rhs: &color1 * &lorentz1 * (&s1 + &pad),
                    tags: vec![Atom::num(0)],
                    args: vec![Indeterminate::try_from(s1).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, s2.clone()),
                    rhs: &color2 * &lorentz2 * (&s2 + &pad),
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(s2).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, r.clone()),
                    rhs: &color_res * &lorentz1 * &lorentz2 * (&r + &x),
                    tags: vec![Atom::num(2)],
                    args: vec![Indeterminate::try_from(r).unwrap()],
                })
                .unwrap(),
            ),
        ];

        // Factored disjoint product of two additive sums multiplied by `resnum`.
        let sum1 = Atom::num(2) * function!(family, 0, 1) + Atom::num(3) * function!(family, 0, -1);
        let sum2 = Atom::num(5) * function!(family, 1, 1) + Atom::num(7) * function!(family, 1, -1);
        let root = sum1 * sum2 * function!(family, 2, 4);

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::color_disjoint_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();

        // Families stay unfused (at most 1 formal argument each) and color ports
        // collapse symbolically before Spenso (no 4-slot color/Lorentz product).
        assert!(prepared.reps.iter().all(|entry| entry.args.len() <= 1));
        assert!(!prepared.reps.is_empty());

        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();

        // At x = 1.0: pad = 80.
        // Color loop: tr(I_3) = 3.
        // Lorentz loops: (g_{m1 m2} g^{m1 m2}) * (g_{m3 m4} g^{m3 m4}) = 4 * 4 = 16.
        // sum1 = 2*(81) + 3*(79) = 399; sum2 = 5*(81) + 7*(79) = 958; resnum = 4 + 1 = 5.
        let expected = 3.0 * 16.0 * 399.0 * 958.0 * 5.0;
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(1.0))]));
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs(),
            "expected {expected}, got {:?}",
            actual
        );
        assert!(actual.im.0.abs() <= 1e-12);
    }

    #[test]
    fn shared_numerator_products_keep_alias_captured_formals_bound() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::joint_captured_family");
        let alias = function!(symbol!("evaluator_test::joint_captured_alias"), 0);
        let q = Atom::var(symbol!("evaluator_test::joint_captured_q"));
        let x = Atom::var(symbol!("evaluator_test::joint_captured_x"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        builder
            .fn_map
            .add_aliases([(alias.clone(), &q * &x)])
            .unwrap();
        builder.reps.push(FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: alias.clone(),
            rhs: &q * x,
            tags: vec![Atom::num(0)],
            args: vec![],
        });
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, q.clone()),
                rhs: alias,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(q.clone()).unwrap()],
            })
            .unwrap(),
        );
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[function!(family, 0, 3) * function!(family, 0, 5)],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::joint_captured_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        assert_eq!(
            prepared.reps.last().unwrap().args,
            vec![Indeterminate::try_from(q).unwrap()]
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
            Complex::new_re(F(2.0)),
            Complex::new_re(F(1.0)),
        ]);
        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("expected dual result")
        };
        assert_eq!(actual.values, vec![Complex::new_re(F(60.0)); 2]);
    }

    #[test]
    fn scalar_products_of_independent_sums_keep_linear_instruction_growth() {
        test_initialise().unwrap();
        for terms in [2, 4, 8] {
            let parameters = (0..3 * terms)
                .map(|i| Atom::var(symbol!(format!("evaluator_test::independent_sum_{i}"))))
                .collect::<Vec<_>>();
            let sums = parameters
                .chunks(terms)
                .map(|chunk| Atom::sum(chunk.iter().cloned()))
                .collect::<Vec<_>>();
            let product = Atom::product(sums.iter().cloned());
            assert!(matches!(product.as_view(), AtomView::Mul(mul) if mul.get_nargs() == 3));
            for alias_kind in 0..3 {
                let mut source = AliasedAtom::from(product.clone());
                let mut function_map = FunctionMap::default();
                if alias_kind != 0 {
                    let aliases = (0..3)
                        .map(|i| function!(symbol!("evaluator_test::independent_sum_alias"), i))
                        .collect::<Vec<_>>();
                    source = Atom::product(aliases.iter().cloned()).into();
                    for (alias, sum) in aliases.into_iter().zip(&sums) {
                        if alias_kind == 1 {
                            source.register_alias(alias, sum.clone());
                        } else {
                            function_map.add_aliases([(alias, sum.clone())]).unwrap();
                        }
                    }
                }
                for direct_translation in [false, true] {
                    for horner_iterations in [0, 1] {
                        let settings = EvaluatorSettings {
                            direct_translation,
                            horner_iterations,
                            ..Default::default()
                        };
                        let mut evaluator = GenericEvaluator::new_from_raw_params(
                            [source.clone()],
                            &parameters,
                            &function_map,
                            vec![],
                            settings.optimization_settings(),
                            None,
                            &settings,
                        )
                        .unwrap();
                        let operations = evaluator.f64_eager.count_operations();
                        assert_eq!(operations.additions, 3 * (terms - 1));
                        assert_eq!(operations.multiplications, 2);
                        let values = vec![Complex::new_re(F(1.0)); parameters.len()];
                        assert_eq!(
                            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                                &values
                            ),
                            Complex::new_re(F((terms * terms * terms) as f64))
                        );
                    }
                }
            }
        }
    }

    #[test]
    #[ignore = "bounded manual preparation comparison; run explicitly with --ignored --nocapture"]
    fn shared_numerator_preparation_comparison() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::preparation_comparison_x"));
        let q1 = Atom::var(symbol!("evaluator_test::preparation_comparison_q1"));
        let q2 = Atom::var(symbol!("evaluator_test::preparation_comparison_q2"));
        let family = symbol!("evaluator_test::preparation_comparison_family");
        let weight_alias = function!(symbol!("evaluator_test::preparation_comparison_weight"), 0);
        let weight = Atom::sum((1..17).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let first_index = parse_lit!(spenso::mink(4, 1));
        let second_index = parse_lit!(spenso::mink(4, 2));
        let metric = function!(ETS.metric, first_index.clone(), second_index.clone());
        let temporal =
            GS.energy_delta(first_index.as_view()) * GS.energy_delta(second_index.as_view());
        let first: Atom = &weight * ((&q1 + &x) * &metric + &q1 * &x * &temporal);
        let second: Atom = &weight * ((&q2 * &x + 1) * &metric + (&q2 + 2 * &x) * &temporal);
        // Both coefficient arguments depend on the same joint (a,b) row. Their
        // residue sums therefore cannot be separated into independent factors.
        let rows = [-1i64, 1]
            .into_iter()
            .flat_map(|a| {
                [-1i64, 0, 1]
                    .into_iter()
                    .map(move |b| (a + 2 * b, 2 * a - b))
            })
            .collect::<Vec<_>>();
        let orientations = TiVec::<OrientationID, _>::from_iter(
            rows.iter()
                .map(|_| EdgeVec::from_iter([Orientation::Default])),
        );
        let production_ids = (0..rows.len())
            .map(|i| OrientationID(10 + 3 * i))
            .collect::<Vec<_>>();
        let mut base_builder = ParamBuilder::new_empty();
        base_builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        base_builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        base_builder.pairs.additional_params = [x.clone()].into_iter().collect();
        let parameter_count = base_builder.pairs.update_ranges();
        base_builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let weight0 = (1..17).map(|i| i * i).sum::<i64>();
        let weight_derivative0 = (1..17).map(|i| 2 * i).sum::<i64>();
        let expected_sum = rows
            .iter()
            .enumerate()
            .map(|(i, (a, b))| (weight0 * weight0 * a * (4 + b)) as f64 / (10 + i) as f64)
            .sum::<f64>();
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: true,
            summed_function_map: true,
            summed: true,
            store_atom: true,
            do_fn_map_replacements: false,
            ..Default::default()
        };
        // Round zero is warm-up only. Rotate the order of the four variants, and
        // report every raw round without asserting a wall-time threshold.
        // The formal-support variant reports its split decision for these rows.
        for round in 0..4 {
            for offset in 0..4 {
                let variant = (round + offset) % 4;
                let variant_name = [
                    "combined_closed_tensor",
                    "separate_open_tensors",
                    "combined_manual_scalar_alias",
                    "combined_formal_support_split",
                ][variant];
                let settings = EvaluatorSettings {
                    numerator_family_split: if variant == 3 {
                        NumeratorFamilySplit::FormalSupport
                    } else {
                        NumeratorFamilySplit::InterfaceSize
                    },
                    ..settings
                };
                let mut builder = base_builder.clone();
                let mut definitions = if variant == 1 {
                    vec![
                        Arc::new(
                            NumeratorDefinition::try_from(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: false,
                                lhs: function!(family, 1, q1.clone()),
                                rhs: first.clone(),
                                tags: vec![Atom::num(1)],
                                args: vec![Indeterminate::try_from(q1.clone()).unwrap()],
                            })
                            .unwrap(),
                        ),
                        Arc::new(
                            NumeratorDefinition::try_from(FnMapEntry {
                                inlining: InliningPolicy::Always,
                                is_alias: false,
                                lhs: function!(family, 2, q2.clone()),
                                rhs: second.clone(),
                                tags: vec![Atom::num(2)],
                                args: vec![Indeterminate::try_from(q2.clone()).unwrap()],
                            })
                            .unwrap(),
                        ),
                    ]
                } else {
                    vec![Arc::new(
                        NumeratorDefinition::try_from(FnMapEntry {
                            inlining: InliningPolicy::Always,
                            is_alias: false,
                            lhs: function!(family, 0, q1.clone(), q2.clone()),
                            rhs: &first * &second,
                            tags: vec![Atom::num(0)],
                            args: [q1.clone(), q2.clone()]
                                .into_iter()
                                .map(|arg| Indeterminate::try_from(arg).unwrap())
                                .collect(),
                        })
                        .unwrap(),
                    )]
                };
                if variant == 2 {
                    builder
                        .fn_map
                        .add_aliases([(weight_alias.clone(), weight.clone())])
                        .unwrap();
                    builder.reps.push(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: weight_alias.clone(),
                        rhs: weight.clone(),
                        tags: vec![Atom::num(0)],
                        args: vec![],
                    });
                    let entry = Arc::make_mut(&mut definitions[0]);
                    entry.rhs = entry
                        .rhs
                        .with_checked_expression(
                            entry
                                .rhs
                                .expression()
                                .replace(weight.to_pattern())
                                .with(weight_alias.clone()),
                        )
                        .unwrap();
                }
                let root = Atom::sum(rows.iter().zip(&production_ids).enumerate().map(
                    |(i, ((a, b), id))| {
                        let numerator = if variant == 1 {
                            function!(family, 1, *a) * function!(family, 2, *b)
                        } else {
                            function!(family, 0, *a, *b)
                        };
                        id.atom() * numerator / (&x + (10 + i))
                    },
                ));
                let input_bytes = root.as_view().get_byte_size();
                let definition_bytes = definitions
                    .iter()
                    .map(|entry| entry.rhs.expression().as_view().get_byte_size())
                    .sum::<usize>()
                    + builder
                        .reps
                        .iter()
                        .map(|entry| entry.rhs.as_view().get_byte_size())
                        .sum::<usize>();
                let (mut stack, timings) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&root),
                    &builder,
                    &definitions,
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || InputParams {
                    values: SliceMut::Owned(vec![Complex::new_re(F(0.0)); parameter_count]),
                    residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                    orientations_start: builder.pairs.orientations.value_range.start,
                    multiplicative_offset: 1,
                };
                let mut metadata = EvaluationMetaData::new_empty();
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime = RuntimeSettings::default();
                    runtime.general.evaluator_method = method;
                    let actual = scalar_value(
                        stack
                            .evaluate(make_input(), all, &runtime, &mut metadata)
                            .unwrap(),
                    );
                    assert!(
                        (actual.re.0 - expected_sum).abs() <= 1e-11 * expected_sum.abs().max(1.0)
                    );
                }
                // Exact rational values for every selected row, independently of
                // source specialization and floating point operation order.
                // This real fixture maps exactly to Q; nonreal coefficients are
                // rejected before evaluating its selector branches in that ring.
                let mut exact_evaluator = stack
                    .single_parametric
                    .rational
                    .as_ref()
                    .unwrap()
                    .clone()
                    .map_to_ring(&Q)
                    .unwrap();
                for (i, ((a, b), id)) in rows.iter().zip(&production_ids).enumerate() {
                    let mut values = vec![
                        SymComplex::new(Rational::from(0), Rational::from(0));
                        parameter_count
                    ];
                    values[builder.pairs.residue_map_id.value_range.start].re =
                        Rational::from(id.0 as i64);
                    values[builder.pairs.orientations.value_range.start].re = Rational::from(1);
                    let mut result = [SymComplex::new(Rational::from(0), Rational::from(0))];
                    result[0].re = exact_evaluator.evaluate_single_in_ring(
                        &values
                            .iter()
                            .map(|value| value.re.clone())
                            .collect::<Vec<_>>(),
                        &Q,
                    );
                    assert_eq!(
                        result[0],
                        SymComplex::new(
                            Rational::new(weight0 * weight0 * a * (4 + b), (10 + i) as i64),
                            Rational::from(0),
                        )
                    );
                }
                let mut values = vec![Complex::new_re(F(0.0)); parameter_count];
                values[builder.pairs.residue_map_id.value_range.start] =
                    Complex::new_re(F(production_ids[0].0 as f64));
                values[builder.pairs.orientations.value_range.start] = Complex::new_re(F(1.0));
                for _ in 0..16 {
                    std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values));
                }
                let runtime_started = std::time::Instant::now();
                for _ in 0..512 {
                    std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values));
                }
                let eager_ns_per_call = runtime_started.elapsed().as_nanos() as f64 / 512.0;
                for (mode, evaluator) in [
                    ("single_parametric", &stack.single_parametric),
                    ("iterative", &stack.iterative.as_ref().unwrap().0),
                    (
                        "summed_function_map",
                        stack.summed_function_map.as_ref().unwrap(),
                    ),
                    ("summed", stack.summed.as_ref().unwrap()),
                ] {
                    let operations = evaluator.f64_eager.count_operations();
                    let program = evaluator.f64_eager.export_instructions();
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "shared_numerator_preparation_mode_structure", variant = variant_name,
                        round, warmup = round == 0, mode,
                        stored_root_bytes = evaluator.exprs.as_ref().unwrap().iter()
                            .map(|atom| atom.as_view().get_byte_size()).sum::<usize>(),
                        retained_definitions = evaluator.fn_map_entries.len(),
                        retained_argument_slots = evaluator.fn_map_entries.iter()
                            .map(|entry| entry.args.len()).sum::<usize>(),
                        zero_argument_definitions = evaluator.fn_map_entries.iter()
                            .filter(|entry| entry.args.is_empty()).count(),
                        instructions = program.instructions.len(), temporaries = program.temporary_count,
                        additions = operations.additions, multiplications = operations.multiplications,
                        "Shared numerator preparation mode structure"
                    );
                }
                let operations = stack.single_parametric.f64_eager.count_operations();
                let instructions = stack.single_parametric.f64_eager.export_instructions();
                crate::debug_tags!(#generation, #profile, #summary;
                    stage = "shared_numerator_preparation_comparison", variant = variant_name, round,
                    warmup = round == 0, input_bytes, definition_bytes, family_count = definitions.len(),
                    retained_definitions = stack.single_parametric.fn_map_entries.len(),
                    preprocessing_ms = timings.spenso_time.as_secs_f64() * 1000.0,
                    symbolica_ms = timings.symbolica_time.as_secs_f64() * 1000.0,
                    instructions = instructions.instructions.len(), temporaries = instructions.temporary_count,
                    additions = operations.additions, multiplications = operations.multiplications,
                    eager_ns_per_call, "Shared numerator preparation comparison"
                );
                if round == 3 {
                    // Archive the complete stack so all four modes retain the same
                    // small component calls and the same common definitions.
                    let encoded =
                        bincode::encode_to_vec(&stack, bincode::config::standard()).unwrap();
                    let mut state = Vec::new();
                    State::export(&mut state).unwrap();
                    let state_map = State::import(&mut Cursor::new(state), None).unwrap();
                    let model = Model::empty("test");
                    let (mut decoded, _): (EvaluatorStack, _) =
                        bincode::decode_from_slice_with_context(
                            &encoded,
                            bincode::config::standard(),
                            GammaLoopContextContainer {
                                state_map: &state_map,
                                model: &Arc::new(model.clone()),
                            },
                        )
                        .unwrap();
                    for method in [
                        EvaluatorMethod::SingleParametric,
                        EvaluatorMethod::Iterative,
                        EvaluatorMethod::SummedFunctionMap,
                        EvaluatorMethod::Summed,
                    ] {
                        let mut runtime = RuntimeSettings::default();
                        runtime.general.evaluator_method = method;
                        let actual = scalar_value(
                            decoded
                                .evaluate(make_input(), all, &runtime, &mut metadata)
                                .unwrap(),
                        );
                        assert!(
                            (actual.re.0 - expected_sum).abs()
                                <= 1e-11 * expected_sum.abs().max(1.0)
                        );
                    }
                    let expected = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values);
                    let compile_started = std::time::Instant::now();
                    stack
                        .single_parametric
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O0,
                            ..Default::default()
                        })
                        .unwrap();
                    let compile_ms = compile_started.elapsed().as_secs_f64() * 1000.0;
                    assert_eq!(
                        stack.single_parametric.active_f64_backend(),
                        ActiveF64Backend::Symjit
                    );
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
                        &mut stack.single_parametric,
                    )(&values);
                    assert!(
                        (actual.re.0 - expected.re.0).abs() <= 1e-11 * expected.re.0.abs().max(1.0)
                    );
                    for _ in 0..16 {
                        std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                            &mut stack.single_parametric,
                        )(&values));
                    }
                    let compiled_started = std::time::Instant::now();
                    for _ in 0..512 {
                        std::hint::black_box(<f64 as GenericEvaluatorFloat>::get_evaluator_single(
                            &mut stack.single_parametric,
                        )(&values));
                    }
                    crate::debug_tags!(#generation, #profile, #summary;
                        stage = "shared_numerator_preparation_compiled_comparison", variant = variant_name,
                        compile_ms, compiled_ns_per_call = compiled_started.elapsed().as_nanos() as f64 / 512.0,
                        "Shared numerator compiled sanity and runtime"
                    );
                    let dual_settings = EvaluatorSettings {
                        iterative_orientation_optimization: false,
                        summed_function_map: false,
                        summed: false,
                        ..settings
                    };
                    let (mut dual, _) = EvaluatorStack::new_with_timings(
                        &[root],
                        &builder,
                        &definitions,
                        &orientations.raw,
                        &production_ids,
                        Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
                        &dual_settings,
                    )
                    .unwrap();
                    for (i, ((a, b), id)) in rows.iter().zip(&production_ids).enumerate() {
                        let mut values = vec![Complex::new_re(F(0.0)); parameter_count * 2];
                        values[2 * builder.pairs.residue_map_id.value_range.start] =
                            Complex::new_re(F(id.0 as f64));
                        values[2 * builder.pairs.orientations.value_range.start] =
                            Complex::new_re(F(1.0));
                        values[2 * builder.pairs.additional_params.value_range.start + 1] =
                            Complex::new_re(F(1.0));
                        let result = <f64 as GenericEvaluatorFloat>::get_evaluator(
                            &mut dual.single_parametric,
                        )(&values);
                        let [DualOrNot::Dual(actual)] = result.as_slice() else {
                            panic!("expected dual result")
                        };
                        let k = a * (4 + b);
                        let k_derivative = 4 + b + 3 * a + 5 * a * b;
                        let d = (10 + i) as f64;
                        let expected = (2 * weight0 * weight_derivative0 * k) as f64 / d
                            + (weight0 * weight0) as f64
                                * (k_derivative as f64 / d - k as f64 / (d * d));
                        assert!(
                            (actual.values[1].re.0 - expected).abs()
                                <= 1e-11 * expected.abs().max(1.0)
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn shared_numerator_family_preserves_free_kinematic_derivatives_and_alias_arguments() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::numerator_family_x"));
        let q = function!(symbol!("evaluator_test::numerator_coefficient"), 2, 0);
        let family = symbol!("evaluator_test::numerator_family");
        let weight = Atom::sum((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 7, q.clone()),
                rhs: &q * &weight + q.pow(2) * &x,
                tags: vec![Atom::num(7)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let atom = function!(family, 7, 3) + 2 * function!(family, 7, -1);
        let expected_body: Atom = weight + 11 * &x;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let dual_shape = Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1));
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                store_atom: true,
                do_fn_map_replacements,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&atom),
                &builder,
                std::slice::from_ref(&definition),
                &settings,
                symbol!("evaluator_test::numerator_family_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            assert!(prepared.reps.iter().any(|entry| {
                entry.rhs.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES
                    && entry.args == definition.args
            }));
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                dual_shape.clone(),
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            let mut expected = GenericEvaluator::new_from_raw_params(
                [expected_body.clone()],
                std::slice::from_ref(&x),
                &FunctionMap::default(),
                vec![],
                settings.optimization_settings(),
                dual_shape.clone().map(|shape| (shape, Vec::new())),
                &settings,
            )
            .unwrap();
            let values = [Complex::new_re(F(0.0)), Complex::new_re(F(1.0))];
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
            let expected = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut expected)(&values);
            let [DualOrNot::Dual(actual)] = actual.as_slice() else {
                panic!("expected dual result")
            };
            let [DualOrNot::Dual(expected)] = expected.as_slice() else {
                panic!("expected dual result")
            };
            assert_eq!(actual.values, expected.values);
            assert_eq!(
                actual.values[1],
                Complex::new_re(F((1..512).map(|i| 2 * i).sum::<i32>() as f64 + 11.0))
            );
        }
    }

    #[test]
    fn two_shared_color_families_preserve_exact_fundamental_casimir() {
        use idenso::{color::CS, representations::ColorFundamental};

        test_initialise().unwrap();
        let family = symbol!("evaluator_test::color_numerator_family");
        let q = Atom::var(symbol!("evaluator_test::color_numerator_q"));
        let left = SPENSO_TAG.tensor_symbol("evaluator_test::color_numerator_left");
        let right = SPENSO_TAG.tensor_symbol("evaluator_test::color_numerator_right");
        let fundamental = ColorFundamental {}.new_rep(3);
        let first = CS.t_pattern(3, 8, 0, 1, 2);
        let second = CS.t_pattern(3, 8, 0, 2, 3);
        let definitions = [first.clone(), second.clone()]
            .into_iter()
            .enumerate()
            .map(|(i, tensor)| {
                Arc::new(
                    NumeratorDefinition::try_from(FnMapEntry {
                        inlining: InliningPolicy::Always,
                        is_alias: false,
                        lhs: function!(family, i, q.clone()),
                        rhs: &q * tensor,
                        tags: vec![Atom::num(i)],
                        args: vec![Indeterminate::try_from(q.clone()).unwrap()],
                    })
                    .unwrap(),
                )
            })
            .collect::<Vec<_>>();
        let outer = function!(
            left,
            fundamental
                .dual()
                .slot::<Aind, _>(Aind::Normal(1))
                .to_atom()
        ) * function!(
            right,
            fundamental.slot::<Aind, _>(Aind::Normal(3)).to_atom()
        );
        let shared = function!(family, 0, Atom::num(3) / Atom::num(2))
            * function!(family, 1, Atom::num(2) / Atom::num(3))
            * &outer;
        let unshared = first * second * outer;
        for do_algebra in [false, true] {
            let settings = EvaluatorSettings {
                do_algebra,
                ..Default::default()
            };
            let (roots, builder) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(&shared),
                &ParamBuilder::new_empty(),
                &definitions,
                &settings,
                symbol!("evaluator_test::shared_color_scalar"),
                InliningPolicy::Never,
            )
            .unwrap();
            let direct = EvaluatorStack::preprocess_atom(
                &unshared,
                0,
                &settings,
                symbol!("evaluator_test::direct_color_scalar"),
                None,
            )
            .unwrap()
            .into_inner();
            let replacements = builder
                .reps
                .iter()
                .map(|entry| entry.replacement())
                .collect::<Vec<_>>();
            let mut resolved = roots[0].clone().into_inner();
            // Resolve only this finite SU(3) tensor-component fixture. The bound
            // covers its flat definitions and retained aliases without expanding
            // any momentum numerator or introducing an unbounded rewrite loop.
            for _ in 0..=builder.reps.len() {
                let next = resolved.replace_multiple(&replacements);
                if next == resolved {
                    break;
                }
                resolved = next;
            }
            assert!(builder.reps.iter().all(|entry| {
                !resolved.contains_symbol(entry.lhs.as_fun_view().unwrap().get_symbol())
            }));
            // Every diagonal and off-diagonal matrix element is checked exactly:
            // sum_a T^a T^a = (4/3) identity in the fundamental representation.
            for i in 0..3 {
                for j in 0..3 {
                    let values = (0..3)
                        .flat_map(|k| {
                            [
                                Replacement::new(
                                    function!(
                                        left,
                                        function!(
                                            AIND_SYMBOLS.cind,
                                            Atom::from(DualConciousIndex::Down(k))
                                        )
                                    )
                                    .to_pattern(),
                                    Atom::num(usize::from(k == i)),
                                ),
                                Replacement::new(
                                    function!(right, function!(AIND_SYMBOLS.cind, k)).to_pattern(),
                                    Atom::num(usize::from(k == j)),
                                ),
                            ]
                        })
                        .collect::<Vec<_>>();
                    let expected = if i == j {
                        Atom::num(4) / Atom::num(3)
                    } else {
                        Atom::Zero
                    };
                    assert_eq!(resolved.replace_multiple(&values), expected);
                    assert_eq!(direct.replace_multiple(&values), expected);
                }
            }
        }
    }

    #[test]
    fn shared_numerator_family_preserves_dual_component_indices() {
        use spenso::structure::representation::Lorentz;

        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::dual_numerator_q"));
        let family = symbol!("evaluator_test::dual_numerator_family");
        let lower = SPENSO_TAG.tensor_symbol("evaluator_test::dual_numerator_lower");
        let upper = SPENSO_TAG.tensor_symbol("evaluator_test::dual_numerator_upper");
        let representation = Lorentz {}.new_rep(4);
        let lower_slot = representation
            .dual()
            .slot::<Aind, _>(Aind::Normal(1))
            .to_atom();
        let upper_slot = representation.slot::<Aind, _>(Aind::Normal(1)).to_atom();
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 5, q.clone()),
                rhs: &q * function!(lower, lower_slot),
                tags: vec![Atom::num(5)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let atom = function!(family, 5, 3) * function!(upper, upper_slot);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = (0..4)
            .flat_map(|i| {
                [
                    function!(
                        lower,
                        function!(AIND_SYMBOLS.cind, Atom::from(DualConciousIndex::Down(i)))
                    ),
                    function!(upper, function!(AIND_SYMBOLS.cind, i)),
                ]
            })
            .collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[atom],
            &builder,
            &[definition],
            &settings,
            symbol!("evaluator_test::dual_numerator_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let values =
            [1.0, 5.0, 2.0, 6.0, 3.0, 7.0, 4.0, 8.0].map(|value| Complex::new_re(F(value)));
        assert_eq!(
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values),
            Complex::new_re(F(210.0)),
        );
    }

    #[test]
    fn shared_sparse_numerator_family_preserves_open_indices_and_residue_map_modes() {
        test_initialise().unwrap();
        let q = Atom::var(symbol!("evaluator_test::sparse_numerator_q"));
        let family = symbol!("evaluator_test::sparse_numerator_family");
        let vector = SPENSO_TAG.tensor_symbol("evaluator_test::sparse_numerator_vector");
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 3, q.clone()),
                rhs: (&q + 1) * temporal,
                tags: vec![Atom::num(3)],
                args: vec![Indeterminate::try_from(q).unwrap()],
            })
            .unwrap(),
        );
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let atom = (production_ids[0].atom() * function!(family, 3, 2)
            + production_ids[1].atom() * function!(family, 3, 5))
            * function!(vector, index);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = (0..4)
            .map(|i| function!(vector, function!(AIND_SYMBOLS.cind, i)))
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        for do_fn_map_replacements in [false, true] {
            for store_atom in [false, true] {
                let settings = EvaluatorSettings {
                    iterative_orientation_optimization: true,
                    summed_function_map: true,
                    summed: true,
                    store_atom,
                    do_fn_map_replacements,
                    ..Default::default()
                };
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&atom),
                    &builder,
                    std::slice::from_ref(&definition),
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || {
                    let mut values = vec![Complex::new_re(F(0.0)); parameter_count];
                    for (i, value) in [7.0, 11.0, 13.0, 17.0].into_iter().enumerate() {
                        values[builder.pairs.additional_params.value_range.start + i] =
                            Complex::new_re(F(value));
                    }
                    InputParams {
                        values: SliceMut::Owned(values),
                        residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                        orientations_start: builder.pairs.orientations.value_range.start,
                        multiplicative_offset: 1,
                    }
                };
                let mut metadata = EvaluationMetaData::new_empty();
                for (id, expected) in [21.0, 42.0].into_iter().enumerate() {
                    assert_eq!(
                        scalar_value(stack.evaluate_parametric(
                            make_input(),
                            SingleOrAllOrientations::Single {
                                orientation: &orientations[OrientationID(id)],
                                id: OrientationID(id),
                            },
                            &mut metadata,
                        )),
                        Complex::new_re(F(expected))
                    );
                }
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime = RuntimeSettings::default();
                    runtime.general.evaluator_method = method;
                    assert_eq!(
                        scalar_value(
                            stack
                                .evaluate(make_input(), all, &runtime, &mut metadata)
                                .unwrap()
                        ),
                        Complex::new_re(F(63.0))
                    );
                }
                if store_atom {
                    // The shared component body must survive archives in every
                    // evaluator mode, including the summed function map.
                    for evaluator in [
                        &stack.single_parametric,
                        &stack.iterative.as_ref().unwrap().0,
                        stack.summed_function_map.as_ref().unwrap(),
                        stack.summed.as_ref().unwrap(),
                    ] {
                        assert!(evaluator.fn_map_entries.iter().any(|entry| {
                            entry
                                .lhs
                                .as_fun_view()
                                .unwrap()
                                .get_symbol()
                                .get_name()
                                .starts_with("gammalooprs::numerator_component_")
                        }));
                    }
                }
            }
        }
    }

    #[test]
    fn selector_free_parametrization_preserves_factorized_scalar() {
        let (a, b, c, d) = symbol!(
            "unselected_scalar_a",
            "unselected_scalar_b",
            "unselected_scalar_c",
            "unselected_scalar_d"
        );
        let expression = (Atom::var(a) + b).pow(7) * (Atom::var(c) + d).pow(5);
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                &expression,
                Atom::var(GS.residue_map_id)
            ),
            expression,
        );
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                expression.clone(),
                Atom::var(GS.residue_map_id)
            ),
            expression,
        );
        let guarded = Symbol::IF.call_args([Atom::var(a), Atom::Zero, expression]);
        assert_eq!(
            EvaluatorStack::parametrize_residue_map_selectors(
                &guarded,
                Atom::var(GS.residue_map_id)
            ),
            guarded,
        );
    }

    #[test]
    fn summed_orientation_selects_reachable_alias_dependencies() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::reachable_alias_x"));
        let y = Atom::var(symbol!("evaluator_test::reachable_alias_y"));
        let head = symbol!("evaluator_test::reachable_alias");
        let outer = function!(head, 0);
        let leaf = function!(head, 1);
        let dead = function!(head, 2);
        // An alias key is opaque: its argument is not a dependency on `dead`.
        let opaque = function!(head, &dead);
        let selected_id = OrientationID(7);
        let other_id = OrientationID(11);
        let sign = GS.sign(EdgeIndex(0));
        let mut source =
            AliasedAtom::from(selected_id.atom() * (&outer + 1).pow(2) + other_id.atom() * &dead);
        source.register_alias(outer, (&leaf + 1) * (&opaque + 2) + other_id.atom() * &dead);
        source.register_alias(leaf, &x * &sign);
        source.register_alias(opaque, y.clone());
        source.register_alias(dead, (&sign - 1).pow(-1));

        let selected = EvaluatorStack::select_orientation(
            &source,
            &EdgeVec::from_iter([Orientation::Default]),
            selected_id,
        );
        assert_eq!(selected.get_aliases().len(), 3);
        assert!(!selected.get_aliases().contains_key(&function!(head, 2, 7)));
        assert_eq!(selected.into_inner(), ((&x + 1) * (&y + 2) + 1).pow(2));
        // Selection owns a separate DAG; the original inactive body survives.
        assert_eq!(source.get_aliases().len(), 4);

        // Iterative outputs keep their handles. Unlike AliasedAtom::prune, which
        // would keep `dead` for its occurrence inside the opaque key, the
        // inactive body selected to 0^-1 is not retained.
        let orientation = EdgeVec::from_iter([Orientation::Default]);
        let iterative = EvaluatorStack::select_reachable(
            &source,
            |atom| GS.collect_orientation_if(orientation.select(selected_id.select(atom))),
            Atom::clone,
        );
        assert_eq!(iterative.get_aliases().len(), 3);
        assert!(!iterative.get_aliases().contains_key(&function!(head, 2)));
        assert!(
            iterative
                .get_aliases()
                .contains_key(&function!(head, function!(head, 2)))
        );
        assert_eq!(iterative.into_inner(), ((&x + 1) * (&y + 2) + 1).pow(2));
    }

    #[test]
    fn summed_orientation_aliases_preserve_lazy_branches_and_numeric_values() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::selected_alias_x"));
        let head = symbol!("evaluator_test::selected_alias");
        let outer = function!(head, 0);
        let leaf = function!(head, 1);
        let dead = function!(head, 2);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let orientations = [
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Reversed]),
        ];
        let mut source =
            AliasedAtom::from((production_ids[0].atom() + production_ids[1].atom()) * &outer);
        source.register_alias(
            outer,
            Symbol::IF.call_args([
                production_ids[0].atom(),
                (&leaf + 1).pow(2),
                (&leaf + 3).pow(2),
            ]),
        );
        source.register_alias(leaf, &x * GS.sign(EdgeIndex(0)));
        source.register_alias(dead, (GS.sign(EdgeIndex(0)) - 1).pow(-1));
        for (index, expected) in [(&x + 1).pow(2), (Atom::num(3) - &x).pow(2)]
            .into_iter()
            .enumerate()
        {
            let selected = EvaluatorStack::select_orientation(
                &source,
                &orientations[index],
                production_ids[index],
            );
            assert_eq!(selected.get_aliases().len(), 2);
            assert_eq!(selected.into_inner(), expected);
        }

        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            direct_translation: true,
            horner_iterations: 0,
            ..Default::default()
        };
        let mut evaluator = EvaluatorStack::new_summed(
            &[source],
            &builder,
            &orientations,
            &production_ids,
            &None,
            &settings,
        )
        .unwrap();
        for (input, expected) in [(0.0, 10.0), (2.0, 10.0), (-3.0, 40.0)] {
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                    Complex::new_re(F(input))
                ]),
                Complex::new_re(F(expected))
            );
        }
    }

    #[test]
    fn summed_orientation_preserves_products_and_exact_cancellation() {
        test_initialise().unwrap();
        let left = Atom::var(symbol!("evaluator_test::summed_branch_left"));
        let right = Atom::var(symbol!("evaluator_test::summed_branch_right"));
        let root = (&left + 1).pow(7) * (&right + 2).pow(5);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(7), OrientationID(11)];
        let cancelling = (production_ids[0].atom() - production_ids[1].atom()) * left.pow(-1);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [left, right].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            store_atom: true,
            direct_translation: true,
            horner_iterations: 0,
            ..Default::default()
        };
        let mut evaluator = EvaluatorStack::new_summed(
            &[
                AliasedAtom::from(root.clone()),
                AliasedAtom::from(cancelling),
            ],
            &builder,
            &orientations.raw,
            &production_ids,
            &None,
            &settings,
        )
        .unwrap();
        assert_eq!(
            evaluator.exprs.as_ref().unwrap(),
            &vec![2 * root, Atom::Zero]
        );
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(
            &[Complex::new_re(F(0.0)); 2],
        );
        let [DualOrNot::NonDual(product), DualOrNot::NonDual(cancelled)] = actual.as_slice() else {
            panic!("expected two scalar outputs");
        };
        assert_eq!(*product, Complex::new_re(F(64.0)));
        assert_eq!(*cancelled, Complex::new_re(F(0.0)));
    }

    #[test]
    fn exact_residue_map_keys_distinguish_duplicate_and_undirected_orientations() {
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0)), GS.sign(EdgeIndex(1))]
            .into_iter()
            .collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];

        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Reversed, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Undirected, Orientation::Undirected]),
        ]);
        let production_ids = [
            OrientationID(4),
            OrientationID(9),
            OrientationID(12),
            OrientationID(15),
        ];
        // The first entry owns the inverse selector in its reversed physical
        // sector. Selecting a default-oriented key must discard that complete
        // entry before resolving the physical selector; otherwise the inactive
        // inverse becomes `0^-1` and contaminates the selected expression.
        let reversed_selector_inverse = GS.sign_theta(-GS.sign(EdgeIndex(0))).pow(-1);
        let atom = production_ids[0].atom() * Atom::num(2) * reversed_selector_inverse
            + production_ids[1].atom() * Atom::num(3)
            + production_ids[2].atom() * Atom::num(5)
            + production_ids[3].atom() * Atom::num(7);
        for ((production_id, orientation), expected) in production_ids
            .iter()
            .zip(orientations.iter())
            .zip([2, 3, 5, 7])
        {
            let selected = production_id.select(&atom);
            assert_eq!(orientation.select(&selected), Atom::num(expected));
        }
        // The public selector keeps an undirected sign symbolic. Compiled
        // orientation sums must instead bind it to zero, independently of a
        // previous evaluation's values in the reusable orientation slots.
        let undirected_sign = GS.sign(EdgeIndex(1));
        assert_eq!(
            orientations[OrientationID(0)].select(&undirected_sign),
            undirected_sign
        );
        let atom = atom + Atom::sum(production_ids.iter().map(|id| id.atom())) * undirected_sign;
        for store_atom in [false, true] {
            let evaluator_settings = EvaluatorSettings {
                iterative_orientation_optimization: true,
                store_atom,
                summed: true,
                summed_function_map: true,
                ..Default::default()
            };
            let (mut stack, _) = EvaluatorStack::new_with_timings(
                std::slice::from_ref(&atom),
                &builder,
                &[],
                &orientations.raw,
                &production_ids,
                None,
                &evaluator_settings,
            )
            .unwrap();

            let make_input = || InputParams {
                values: SliceMut::Owned(vec![Complex::new_re(F(11.0)); parameter_count]),
                residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                orientations_start: builder.pairs.orientations.value_range.start,
                multiplicative_offset: 1,
            };
            let mut metadata = EvaluationMetaData::new_empty();
            for (runtime_id, expected) in [2.0, 3.0, 5.0, 7.0].into_iter().enumerate() {
                let actual = stack.evaluate_parametric(
                    make_input(),
                    SingleOrAllOrientations::Single {
                        orientation: &orientations[OrientationID(runtime_id)],
                        id: OrientationID(runtime_id),
                    },
                    &mut metadata,
                );
                assert_eq!(scalar_value(actual), Complex::new_re(F(expected)));
            }

            let filter = SubSet::full(orientations.len());
            let all = SingleOrAllOrientations::All {
                all: &orientations,
                filter: &filter,
            };
            assert_eq!(
                scalar_value(stack.evaluate_parametric(make_input(), all, &mut metadata)),
                Complex::new_re(F(17.0))
            );

            for method in [
                EvaluatorMethod::Iterative,
                EvaluatorMethod::SummedFunctionMap,
                EvaluatorMethod::Summed,
            ] {
                let mut runtime_settings = RuntimeSettings::default();
                runtime_settings.general.evaluator_method = method;
                assert_eq!(
                    scalar_value(
                        stack
                            .evaluate(make_input(), all, &runtime_settings, &mut metadata)
                            .unwrap()
                    ),
                    Complex::new_re(F(17.0))
                );
            }
        }
    }

    #[test]
    fn parameterless_function_body_preserves_multiparameter_hyperdual_derivatives() {
        let x = Atom::var(symbol!("evaluator_test::function_dual_x"));
        let y = Atom::var(symbol!("evaluator_test::function_dual_y"));
        let body = &x * &x + &x * &y + Atom::num(3) * &y;
        let function_symbol = symbol!("evaluator_test::parameterless_dual_function");
        let call = function!(function_symbol, 0);
        let entry = FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: call.clone(),
            rhs: body.clone(),
            args: Vec::new(),
            tags: vec![Atom::num(0)],
        };
        let mut function_map = FunctionMap::default();
        function_map
            .add_tagged_function(
                function_symbol,
                vec![Atom::num(0)],
                Vec::<Indeterminate>::new(),
                body.clone(),
            )
            .unwrap();
        let dual_shape = Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1));
        let settings = EvaluatorSettings::default();
        let mut function_evaluator = GenericEvaluator::new_from_raw_params(
            [call],
            &[x.clone(), y.clone()],
            &function_map,
            vec![entry],
            OptimizationSettings::default(),
            dual_shape.clone().map(|shape| (shape, Vec::new())),
            &settings,
        )
        .unwrap();
        let mut materialized = GenericEvaluator::new_from_raw_params(
            [body],
            &[x, y],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            dual_shape.map(|shape| (shape, Vec::new())),
            &settings,
        )
        .unwrap();
        let input = [
            Complex::new_re(F(2.0)),
            Complex::new_re(F(7.0)),
            Complex::new_re(F(5.0)),
            Complex::new_re(F(11.0)),
        ];
        let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut function_evaluator)(&input);
        let expected = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut materialized)(&input);

        let [DualOrNot::Dual(actual)] = actual.as_slice() else {
            panic!("function evaluator did not return the requested dual output")
        };
        let [DualOrNot::Dual(expected)] = expected.as_slice() else {
            panic!("materialized evaluator did not return the requested dual output")
        };
        assert_eq!(actual.values, expected.values);
        assert_eq!(actual.values[0], Complex::new_re(F(29.0)));
        assert_eq!(actual.values[1], Complex::new_re(F(118.0)));
    }

    #[test]
    fn evaluator_source_retention_preserves_nested_functions_and_multiple_outputs() {
        let x = Atom::var(symbol!("evaluator_test::retained_source_x"));
        let inner = symbol!("evaluator_test::retained_inner");
        let outer = symbol!("evaluator_test::retained_outer");
        let inner_call = function!(inner);
        let outer_call = function!(outer);
        let inner_body = (&x + 2).pow(3);
        let outer_body = &inner_call + 1;
        let mut fn_map = FunctionMap::default();
        let mut entries = Vec::new();
        for (symbol, lhs, rhs) in [
            (inner, inner_call.clone(), inner_body),
            (outer, outer_call.clone(), outer_body),
        ] {
            fn_map
                .add_function(symbol, Vec::<Indeterminate>::new(), rhs.clone())
                .unwrap();
            entries.push(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs,
                rhs,
                args: Vec::new(),
                tags: Vec::new(),
            });
        }
        let source = [outer_call.clone(), inner_call * outer_call];
        for store_atom in [false, true] {
            for do_fn_map_replacements in [false, true] {
                let settings = EvaluatorSettings {
                    store_atom,
                    do_fn_map_replacements,
                    ..Default::default()
                };
                let mut evaluator = GenericEvaluator::new_from_raw_params(
                    source.clone(),
                    std::slice::from_ref(&x),
                    &fn_map,
                    entries.clone(),
                    settings.optimization_settings(),
                    None,
                    &settings,
                )
                .unwrap();
                assert_eq!(evaluator.exprs.is_some(), store_atom);
                if let Some(stored) = &evaluator.exprs
                    && !do_fn_map_replacements
                {
                    assert_eq!(stored, &source);
                }
                for (input, expected) in [(2.0, [65.0, 4160.0]), (-1.0, [2.0, 2.0])] {
                    let values = [Complex::new_re(F(input))];
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&values);
                    assert_eq!(
                        actual
                            .into_iter()
                            .map(DualOrNot::unwrap_real)
                            .collect::<Vec<_>>(),
                        expected.map(|value| Complex::new_re(F(value)))
                    );
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_preserve_collisions_substitutions_and_archives() {
        use spenso::network::{
            Network,
            store::{NetworkStore, TensorScalarStore},
            tags::scalar_store_alias,
        };

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::retained_alias_x"));
        let unregistered = scalar_store_alias(99);
        let original_handle = function!(symbol!("evaluator_test::retained_original"), 0, 0);
        let model_function = symbol!("evaluator_test::retained_alias_model");
        let model_call = function!(model_function);
        let mut builder = ParamBuilder::<f64>::new_empty();
        builder
            .add_function(model_function, Vec::<Indeterminate>::new(), &x + 1)
            .unwrap();
        // A function may be registered without a persistence entry. It still
        // owns its name and must never capture a newly scoped network handle.
        builder
            .fn_map
            .add_tagged_function(
                symbol!("evaluator_retained_scalar_0"),
                vec![Atom::num(0), Atom::num(0)],
                Vec::<Indeterminate>::new(),
                Atom::num(12345),
            )
            .unwrap();

        builder
            .fn_map
            .add_tagged_function(
                symbol!(
                    "gammalooprs::retained_alternate",
                    aliases = ["gammalooprs::evaluator_retained_scalar_1"]
                ),
                vec![Atom::num(0), Atom::num(0)],
                Vec::<Indeterminate>::new(),
                Atom::num(67890),
            )
            .unwrap();

        let mut first: Network<NetworkStore<(), Atom>, i8, i8> =
            Network::from_scalar(model_call.clone());
        first.store.add_scalar(scalar_store_alias(3) * 2);
        first.store.add_scalar(model_call);
        first.store.add_scalar(scalar_store_alias(0) + 3);
        let aliases = first.alias_scalar_refs(|_, _| true);
        let first = first.aliased_atom(
            &aliases,
            scalar_store_alias(1) + scalar_store_alias(2).pow(2) + &unregistered + &original_handle,
        );
        let mut second: Network<NetworkStore<(), Atom>, i8, i8> = Network::from_scalar(&x + 7);
        let aliases = second.alias_scalar_refs(|_, _| true);
        let second = second.aliased_atom(&aliases, scalar_store_alias(0));
        let source = [first, second];
        let original = source.clone().map(AliasedAtom::into_inner);
        let params = [x, unregistered, original_handle];

        for store_atom in [false, true] {
            for do_fn_map_replacements in [false, true] {
                for dual_shape in [
                    None,
                    Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
                ] {
                    let settings = EvaluatorSettings {
                        store_atom,
                        do_fn_map_replacements,
                        ..Default::default()
                    };
                    let mut retained = GenericEvaluator::new_from_raw_params(
                        source.clone(),
                        &params,
                        &builder.fn_map,
                        builder.reps.clone(),
                        settings.optimization_settings(),
                        dual_shape.clone().map(|shape| (shape, Vec::new())),
                        &settings,
                    )
                    .unwrap();
                    let mut direct = GenericEvaluator::new_from_raw_params(
                        original.clone(),
                        &params,
                        &builder.fn_map,
                        builder.reps.clone(),
                        settings.optimization_settings(),
                        dual_shape.clone().map(|shape| (shape, Vec::new())),
                        &settings,
                    )
                    .unwrap();
                    let mut rebuilt = retained.exprs.as_ref().map(|roots| {
                        let mut function_map = FunctionMap::default();
                        for entry in &retained.fn_map_entries {
                            entry.register(&mut function_map).unwrap();
                        }
                        GenericEvaluator::new_from_raw_params(
                            roots.clone(),
                            &params,
                            &function_map,
                            retained.fn_map_entries.clone(),
                            settings.optimization_settings(),
                            dual_shape.clone().map(|shape| (shape, Vec::new())),
                            &EvaluatorSettings {
                                do_fn_map_replacements: false,
                                ..settings
                            },
                        )
                        .unwrap()
                    });
                    let encoded =
                        bincode::encode_to_vec(&retained, bincode::config::standard()).unwrap();
                    let mut state = Vec::new();
                    State::export(&mut state).unwrap();
                    let state_map = State::import(&mut Cursor::new(state), None).unwrap();
                    let model = Model::empty("test");
                    let (mut decoded, _): (GenericEvaluator, _) =
                        bincode::decode_from_slice_with_context(
                            &encoded,
                            bincode::config::standard(),
                            GammaLoopContextContainer {
                                state_map: &state_map,
                                model: &Arc::new(model.clone()),
                            },
                        )
                        .unwrap();
                    let values = if dual_shape.is_some() {
                        vec![2.0, 1.0, 5.0, 0.0, 11.0, 0.0]
                    } else {
                        vec![2.0, 5.0, 11.0]
                    }
                    .into_iter()
                    .map(|value| Complex::new_re(F(value)))
                    .collect::<Vec<_>>();
                    let expected =
                        <f64 as GenericEvaluatorFloat>::get_evaluator(&mut direct)(&values);
                    for evaluator in [&mut retained, &mut decoded]
                        .into_iter()
                        .chain(rebuilt.iter_mut())
                    {
                        let actual =
                            <f64 as GenericEvaluatorFloat>::get_evaluator(evaluator)(&values);
                        for (actual, expected) in actual.iter().zip(&expected) {
                            match (actual, expected) {
                                (DualOrNot::NonDual(actual), DualOrNot::NonDual(expected)) => {
                                    assert_eq!(actual, expected)
                                }
                                (DualOrNot::Dual(actual), DualOrNot::Dual(expected)) => {
                                    assert_eq!(actual.values, expected.values)
                                }
                                _ => panic!("retained aliases changed the output domain"),
                            }
                        }
                    }
                    if !store_atom && !do_fn_map_replacements && dual_shape.is_none() {
                        retained
                            .activate_symjit(&CompilationOptionsSnapshot {
                                optimization_level: CompilationOptimizationLevel::O0,
                                ..Default::default()
                            })
                            .unwrap();
                        let actual =
                            <f64 as GenericEvaluatorFloat>::get_evaluator(&mut retained)(&values);
                        assert_eq!(
                            actual
                                .into_iter()
                                .map(DualOrNot::unwrap_real)
                                .collect::<Vec<_>>(),
                            expected
                                .into_iter()
                                .map(DualOrNot::unwrap_real)
                                .collect::<Vec<_>>()
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_skip_inactive_singular_definitions() {
        let x = Atom::var(symbol!("evaluator_test::retained_singular_x"));
        let active = function!(symbol!("evaluator_test::retained_singular"), 0);
        let finite = function!(symbol!("evaluator_test::retained_singular"), 1);
        let mut atom =
            AliasedAtom::from(Symbol::IF.call_args([x.clone(), active.clone(), finite.clone()]));
        atom.register_alias(active, x.pow(-1));
        atom.register_alias(finite, &x + 7);
        for do_fn_map_replacements in [false, true] {
            let settings = EvaluatorSettings {
                do_fn_map_replacements,
                ..Default::default()
            };
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [atom.clone()],
                std::slice::from_ref(&x),
                &FunctionMap::new(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            for compiled in [false, true] {
                if compiled {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O0,
                            ..Default::default()
                        })
                        .unwrap();
                }
                for (input, expected) in [(0.0, 7.0), (2.0, 0.5)] {
                    assert_eq!(
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                            Complex::new_re(F(input))
                        ]),
                        Complex::new_re(F(expected))
                    );
                }
            }
        }
    }

    #[test]
    fn weighted_orientation_alias_preserves_inactive_pole_laziness() {
        test_initialise().unwrap();
        let key = Atom::var(symbol!("evaluator_test::weighted_guard_key"));
        let x = Atom::var(symbol!("evaluator_test::weighted_guard_x"));
        let weight = function!(symbol!("evaluator_test::weighted_guard_alias"), 7);
        let collected = GS.collect_orientation_if(
            Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3)]) * &weight,
        );
        assert_eq!(
            collected,
            Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3) * &weight])
        );
        let mut retained = AliasedAtom::from(collected);
        retained.register_alias(weight, x.pow(-1));
        let protected = Symbol::IF.call_args([key.clone(), Atom::Zero, Atom::num(3) / &x]);
        let params = [key, x];
        let settings = EvaluatorSettings::default();
        let mut evaluators = [retained, AliasedAtom::from(protected)].map(|atom| {
            GenericEvaluator::new_from_raw_params(
                [atom],
                &params,
                &FunctionMap::new(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap()
        });
        for optimization in [
            None,
            Some(CompilationOptimizationLevel::O0),
            Some(CompilationOptimizationLevel::O2),
        ] {
            for evaluator in &mut evaluators {
                if let Some(optimization) = optimization {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: optimization,
                            jit_direct_translation: false,
                            ..Default::default()
                        })
                        .unwrap();
                } else {
                    evaluator.activate_eager();
                }
                // The inverse is singular only in the inactive branch. Compare
                // with an explicitly protected expression, not the original 0/0.
                for (key, x, expected) in [(1.0, 0.0, 0.0), (0.0, 2.0, 1.5)] {
                    assert_eq!(
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(evaluator)(&[
                            Complex::new_re(F(key)),
                            Complex::new_re(F(x)),
                        ]),
                        Complex::new_re(F(expected))
                    );
                }
            }
        }
    }

    #[test]
    fn evaluator_retained_aliases_preserve_residue_map_modes() {
        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::retained_orientation_x"));
        let weight = Atom::sum((1..512).map(|i| (&x + i).pow(2)));
        assert!(weight.as_view().get_byte_size() >= NETWORK_SCALAR_ALIAS_MIN_BYTES);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Reversed]),
            EdgeVec::from_iter([Orientation::Default]),
        ]);
        let production_ids = [OrientationID(4), OrientationID(9)];
        let temporal = GS.energy_delta(parse_lit!(spenso::mink(4, 1)));
        // Open tensor sums keep the large scalar weights separate from the
        // outer guards during parsing. The second temporal vector closes each
        // sum with T.T = 1 before the retained scalars reach the evaluator.
        let reversed = &weight * &temporal + (&weight + 1) * &temporal;
        let default = (&weight + 5) * &temporal + (&weight + 6) * &temporal;
        let atom = production_ids[0].atom()
            * reversed
            * &temporal
            * GS.sign_theta(-GS.sign(EdgeIndex(0))).pow(-1)
            + production_ids[1].atom() * default * &temporal;
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = [GS.sign(EdgeIndex(0))].into_iter().collect();
        builder.pairs.additional_params = [x].into_iter().collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        let weight_at_zero = (1..512).map(|i| (i * i) as f64).sum::<f64>();
        for do_fn_map_replacements in [false, true] {
            for store_atom in [false, true] {
                let settings = EvaluatorSettings {
                    summed: true,
                    summed_function_map: true,
                    iterative_orientation_optimization: true,
                    do_fn_map_replacements,
                    store_atom,
                    ..Default::default()
                };
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    std::slice::from_ref(&atom),
                    &builder,
                    &[],
                    &orientations.raw,
                    &production_ids,
                    None,
                    &settings,
                )
                .unwrap();
                let make_input = || InputParams {
                    values: SliceMut::Owned(vec![Complex::new_re(F(0.0)); parameter_count]),
                    residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
                    orientations_start: builder.pairs.orientations.value_range.start,
                    multiplicative_offset: 1,
                };
                let mut metadata = EvaluationMetaData::new_empty();
                for (id, expected) in [2.0 * weight_at_zero + 1.0, 2.0 * weight_at_zero + 11.0]
                    .into_iter()
                    .enumerate()
                {
                    let selected = SingleOrAllOrientations::Single {
                        orientation: &orientations[OrientationID(id)],
                        id: OrientationID(id),
                    };
                    assert_eq!(
                        scalar_value(stack.evaluate_parametric(
                            make_input(),
                            selected,
                            &mut metadata,
                        )),
                        Complex::new_re(F(expected))
                    );
                }
                let filter = SubSet::full(orientations.len());
                let all = SingleOrAllOrientations::All {
                    all: &orientations,
                    filter: &filter,
                };
                for method in [
                    EvaluatorMethod::SingleParametric,
                    EvaluatorMethod::Iterative,
                    EvaluatorMethod::SummedFunctionMap,
                    EvaluatorMethod::Summed,
                ] {
                    let mut runtime_settings = RuntimeSettings::default();
                    runtime_settings.general.evaluator_method = method;
                    assert_eq!(
                        scalar_value(
                            stack
                                .evaluate(make_input(), all, &runtime_settings, &mut metadata,)
                                .unwrap()
                        ),
                        Complex::new_re(F(4.0 * weight_at_zero + 12.0))
                    );
                }
            }
        }
    }

    #[test]
    fn ltd_complete_sum_uses_requested_layout_without_changing_cff_inventory() {
        test_initialise().unwrap();
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: true,
            summed_function_map: true,
            summed: true,
            ..Default::default()
        };
        let (cff, _) = EvaluatorStack::from_integrand_with_timings(
            &Atom::num(13),
            &builder,
            &[],
            RepresentationMode::Cff,
            None,
            None,
            &settings,
        )
        .unwrap();
        assert!(cff.explicit_orientation_sum_only);
        assert!(cff.iterative.is_none());
        assert!(cff.summed_function_map.is_none());
        assert!(cff.summed.is_none());
        assert!(cff.production_orientation_ids.is_empty());

        let residue_sum = OrientationID(5).atom() * 2 + OrientationID(9).atom() * 3;
        let (mut ltd, _) = EvaluatorStack::from_integrand_with_timings(
            &residue_sum,
            &builder,
            &[],
            RepresentationMode::Ltd,
            None,
            None,
            &settings,
        )
        .unwrap();
        assert!(ltd.explicit_orientation_sum_only);
        assert!(ltd.iterative.is_some());
        assert!(ltd.summed_function_map.is_some());
        assert!(ltd.summed.is_some());
        assert_eq!(ltd.production_orientation_ids, [OrientationID(0)]);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter(std::iter::empty::<Orientation>()),
            EdgeVec::from_iter(std::iter::empty::<Orientation>()),
        ]);
        let filter = SubSet::full(orientations.len());
        let all = SingleOrAllOrientations::All {
            all: &orientations,
            filter: &filter,
        };
        let make_input = || InputParams {
            values: SliceMut::Owned(Vec::new()),
            residue_map_id_start: 0,
            orientations_start: 0,
            multiplicative_offset: 1,
        };
        let mut runtime = RuntimeSettings::default();
        let mut metadata = EvaluationMetaData::new_empty();
        for method in [
            EvaluatorMethod::SingleParametric,
            EvaluatorMethod::Iterative,
            EvaluatorMethod::SummedFunctionMap,
            EvaluatorMethod::Summed,
        ] {
            runtime.general.evaluator_method = method;
            assert_eq!(
                scalar_value(
                    ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                        .unwrap()
                ),
                Complex::new_re(F(5.0))
            );
        }

        // Distinguish dispatch from a silent fallback to the single program:
        // replacing that program must not affect the requested summed map.
        ltd.single_parametric = cff.single_parametric;
        runtime.general.evaluator_method = EvaluatorMethod::SummedFunctionMap;
        assert_eq!(
            scalar_value(
                ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                    .unwrap()
            ),
            Complex::new_re(F(5.0))
        );
        runtime.general.evaluator_method = EvaluatorMethod::SingleParametric;
        assert_eq!(
            scalar_value(
                ltd.evaluate(make_input(), all, &runtime, &mut metadata)
                    .unwrap()
            ),
            Complex::new_re(F(13.0))
        );
    }

    #[test]
    fn explicit_sum_preprocesses_tensor_integrands() {
        test_initialise().unwrap();
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings {
            do_algebra: true,
            ..Default::default()
        };
        let body = Bispinor {}.new_rep(4).g(9, 9);
        let (mut stack, _) =
            EvaluatorStack::new_explicit_sum_with_timings(&[body], &builder, &[], None, &settings)
                .unwrap();
        let (mut expected, _) = EvaluatorStack::new_explicit_sum_with_timings(
            &[Atom::num(4)],
            &builder,
            &[],
            None,
            &settings,
        )
        .unwrap();

        let actual =
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut stack.single_parametric)(&[]);
        let expected = <f64 as GenericEvaluatorFloat>::get_evaluator_single(
            &mut expected.single_parametric,
        )(&[]);

        assert_eq!(actual, expected);
    }

    #[test]
    fn evaluator_preprocess_constant_tensor_factors_preserve_numeric_domains() {
        use spenso::network::library::symbolic::ETS;

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::constant_tensor_factor_x"));
        // Deliberately reverse the index labels. The metric and temporal pair
        // are both indexed tensors; their sum must retain its slot ownership.
        let left = parse_lit!(spenso::mink(4, 9));
        let right = parse_lit!(spenso::mink(4, 2));
        let metric = function!(ETS.metric, left.clone(), right.clone());
        let temporal = GS.energy_delta(left.as_view()) * GS.energy_delta(right.as_view());
        let branches = &x * &temporal + (&x + 1) * &temporal;
        for (a, b) in [
            (Atom::num(1) + 2 * Atom::i(), Atom::num(2) - Atom::i()),
            (Atom::num(1) / Atom::num(3), Atom::num(2) / Atom::num(5)),
            (Atom::num(1u64 << 54), Atom::num(1)),
            (Atom::num(1u64 << 51), Atom::num(1)),
            (x.clone(), Atom::num(2)),
        ] {
            let numerator = (a * &metric + b * &temporal) * &branches;
            // The unchanged complete-input route is the numeric oracle for
            // admitted integers and declined rational and symbolic data.
            let mut whole = numerator.parse_into_net().unwrap();
            whole.graph.contract_ready_sum_boundaries();
            whole
                .execute::<SequentialRef, SmallestDegree, _, _, _>(
                    TENSORLIB.read().unwrap().deref(),
                    FUN_LIB.deref(),
                )
                .unwrap();
            let ExecutionResult::Val(expected) = whole.result_scalar().unwrap() else {
                panic!("expected an indexed contraction to produce a scalar");
            };
            for mode in [
                ExecutionMode::Sequential,
                ExecutionMode::SequentialRef,
                ExecutionMode::SequentialExtract,
            ] {
                for contraction in [
                    ContractionMode::SmallestDegree,
                    ContractionMode::MinResultRank,
                ] {
                    let settings = EvaluatorSettings {
                        spenso_execution_mode: (mode, contraction),
                        tensor_network_contraction_order:
                            TensorNetworkContractionOrder::IntermediateCost,
                        ..Default::default()
                    };
                    let actual = EvaluatorStack::preprocess_atom(
                        &numerator,
                        0,
                        &settings,
                        symbol!("evaluator_test::constant_tensor_factor_alias"),
                        None,
                    )
                    .unwrap();
                    let mut evaluator = GenericEvaluator::new_from_raw_params(
                        [actual, expected.as_ref().clone().into()],
                        std::slice::from_ref(&x),
                        &FunctionMap::default(),
                        vec![],
                        settings.optimization_settings(),
                        None,
                        &settings,
                    )
                    .unwrap();
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                        Complex::new_re(F(2.0)),
                    ])
                    .into_iter()
                    .map(DualOrNot::unwrap_real)
                    .collect::<Vec<_>>();
                    assert_eq!(actual[0], actual[1], "{mode:?}, {contraction:?}");
                    let actual =
                        <ArbPrec as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                            Complex::new_re(F::<ArbPrec>::from_f64(2.0)),
                        ])
                        .into_iter()
                        .map(DualOrNot::unwrap_real)
                        .collect::<Vec<_>>();
                    assert_eq!(actual[0], actual[1], "Arb: {mode:?}, {contraction:?}");
                }
            }
        }
    }
    #[test]
    fn evaluator_scalar_invariant_rewrite_keeps_declared_axes_and_ranked_zero() {
        use idenso::{color::CS, representations::ColorFundamental};
        use spenso::structure::{abstract_index::AbstractIndex, representation::Minkowski};

        test_initialise().unwrap();
        let rep = Minkowski {}.new_rep(4).to_lib();
        let slots =
            [48013, 48017].map(|index| rep.slot::<AbstractIndex, _>(AbstractIndex::Normal(index)));
        let invariant = function!(CS.idx, 2, ColorFundamental {}.new_rep(3).to_symbolic([]));
        let expression = invariant
            * GS.emr_vec(EdgeIndex(7), slots[0].to_atom())
            * GS.emr_vec(EdgeIndex(8), slots[1].to_atom());
        assert_ne!(expression.to_cof_dimension_invariants(), expression);
        let structure = IndexedStructure::from_iter([slots[1], slots[0]]);
        let source = SymbolicTensor::from_indexed_parts(expression, structure).unwrap();
        let zero = source.with_checked_expression(Atom::Zero).unwrap();
        let expected_slots = [slots[1].to_atom(), slots[0].to_atom()];
        let settings = EvaluatorSettings {
            do_algebra: false,
            ..Default::default()
        };

        for (input, is_zero) in [(&source, false), (&zero, true)] {
            EvaluatorStack::preprocess_tensor(input, 0, &settings, None, |net, _, _, layout| {
                let library = TENSORLIB.read().unwrap();
                let ExecutionResult::Val(tensor) = net.result_tensor(library.deref())? else {
                    panic!("an open matrix, including zero, must retain both axes");
                };
                assert_eq!(layout.order(), 2);
                assert_eq!(
                    layout
                        .canonical_to_logical(&tensor.external_structure())
                        .into_iter()
                        .map(|slot| slot.to_atom())
                        .collect::<Vec<_>>(),
                    expected_slots,
                );
                let components = tensor
                    .iter_expanded()
                    .map(|(indices, body)| (layout.canonical_to_logical(&indices), body.to_owned()))
                    .collect::<HashMap<_, _>>();
                if is_zero {
                    assert!(components.values().all(Atom::is_zero));
                } else {
                    // The logical axes are (nu, mu), so these two distinct
                    // components must not be transposed by scalar rewriting.
                    let nu_one_mu_two = GS.emr_vec(EdgeIndex(7), GS.cind(2))
                        * GS.emr_vec(EdgeIndex(8), GS.cind(1))
                        / Atom::num(2);
                    let nu_two_mu_one = GS.emr_vec(EdgeIndex(7), GS.cind(1))
                        * GS.emr_vec(EdgeIndex(8), GS.cind(2))
                        / Atom::num(2);
                    assert_ne!(nu_one_mu_two, nu_two_mu_one);
                    assert_eq!(components[&vec![1, 2]], nu_one_mu_two);
                    assert_eq!(components[&vec![2, 1]], nu_two_mu_one);
                    assert!(
                        components
                            .values()
                            .all(|body| !body.contains_symbol(CS.idx))
                    );
                }
                Ok(Atom::Zero.into())
            })
            .unwrap();
        }
    }

    #[test]
    fn evaluator_preprocess_scalarizes_abstract_minkowski_contractions_without_algebra() {
        test_initialise().unwrap();
        let abstract_index = parse_lit!(spenso::mink(4, 1));
        let edge = EdgeIndex(7);
        let mapped_momentum = GS.emr_vec(edge, abstract_index.as_view())
            + GS.ose(edge) * GS.energy_delta(abstract_index.as_view());
        let numerator = &mapped_momentum * &mapped_momentum;
        let settings = EvaluatorSettings::default();
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let algebraic_scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings {
                do_algebra: true,
                ..settings
            },
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();

        assert!((scalar - algebraic_scalar).expand().is_zero());
    }

    #[test]
    fn evaluator_preprocess_additive_tensor_terms_matches_whole_network() {
        test_initialise().unwrap();
        let index = parse_lit!(spenso::mink(4, 1));
        let temporal = GS.energy_delta(index.as_view());
        let momentum = GS.emr_vec(EdgeIndex(7), index.as_view()) + GS.ose(EdgeIndex(7)) * &temporal;
        let numerator = &momentum * &momentum + Atom::num(3) * &temporal * &momentum + Atom::num(5);
        let mut whole = numerator.parse_into_net().unwrap();
        whole
            .execute::<SequentialRef, SmallestDegree, _, _, _>(
                TENSORLIB.read().unwrap().deref(),
                FUN_LIB.deref(),
            )
            .unwrap();
        let ExecutionResult::Val(expected) = whole.result_scalar().unwrap() else {
            panic!("expected a nonconstant scalar");
        };
        for mode in [
            ExecutionMode::Sequential,
            ExecutionMode::SequentialRef,
            ExecutionMode::SequentialExtract,
            ExecutionMode::Parallel,
        ] {
            for (contraction, order) in [
                (
                    ContractionMode::SmallestDegree,
                    TensorNetworkContractionOrder::IntermediateCost,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::IntermediateCost,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::SparseAtomAware,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::AtomAware,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::ResultRankOnly,
                ),
                (
                    ContractionMode::MinResultRank,
                    TensorNetworkContractionOrder::EntryAware,
                ),
            ] {
                let settings = EvaluatorSettings {
                    spenso_execution_mode: (mode, contraction),
                    tensor_network_contraction_order: order,
                    ..Default::default()
                };
                assert_eq!(
                    EvaluatorStack::preprocess_atom(
                        &numerator,
                        0,
                        &settings,
                        symbol!("evaluator_test::preprocess_scalar"),
                        None
                    )
                    .unwrap()
                    .into_inner(),
                    *expected,
                    "{mode:?}, {contraction:?}, {order:?}",
                );
            }
        }
    }

    #[test]
    fn evaluator_preprocess_preserves_large_factorized_coefficients() {
        test_initialise().unwrap();
        let coefficients: Vec<_> = [
            symbol!("evaluator_test::sum_coefficient_left"),
            symbol!("evaluator_test::sum_coefficient_right"),
        ]
        .into_iter()
        .map(|symbol| Atom::sum((0..512).map(|i| function!(symbol, i)).collect::<Vec<_>>()).pow(7))
        .collect();
        let numerator = Bispinor {}.new_rep(4).g(9, 9) * &coefficients[0]
            + Bispinor {}.new_rep(4).g(8, 8) * &coefficients[1];
        let expected = Atom::num(4) * (&coefficients[0] + &coefficients[1]);
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        // Exact Atom equality checks both aliases without expanding the
        // factorized scalar blocks.
        assert_eq!(scalar, expected);
    }

    #[test]
    fn evaluator_preprocess_collects_retained_scalar_definitions() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::retained_collection_x);
        let y = parse_lit!(evaluator_test::retained_collection_y);
        let z = parse_lit!(evaluator_test::retained_collection_z);
        let factors = (0..256)
            .map(|i| function!(symbol!("evaluator_test::retained_collection_factor"), i))
            .collect::<Vec<_>>();
        // A product keeps the scalar in one network instead of separate
        // top-level summands, matching the projected-4D input shape.
        let source = &z * Atom::sum(factors.iter().map(|factor| &x * factor + &y * factor));
        let expected = z * (&x + &y) * Atom::sum(factors);
        let scalar = EvaluatorStack::preprocess_atom(
            &source,
            0,
            &EvaluatorSettings::default(),
            symbol!("evaluator_test::retained_collection_alias"),
            None,
        )
        .unwrap();
        assert!(!scalar.get_aliases().is_empty());
        assert!(scalar.get_byte_size() < source.as_view().get_byte_size());
        assert_eq!(scalar.into_inner(), expected);
    }

    #[test]
    fn evaluator_preprocess_preserves_symbolic_empty_trace() {
        test_initialise().unwrap();
        let dimension = Atom::var(symbol!("evaluator_test::symbolic_empty_trace_dimension"));
        let trace = function!(
            SPENSO_TAG.trace,
            parse_lit!(spenso::mink(evaluator_test::symbolic_empty_trace_dimension))
        );
        let scalar = EvaluatorStack::preprocess_atom(
            &trace,
            0,
            &EvaluatorSettings {
                do_algebra: false,
                ..Default::default()
            },
            symbol!("evaluator_test::symbolic_empty_trace_scalar"),
            None,
        )
        .unwrap();
        assert_eq!(scalar.get_root(), &dimension);
        assert!(scalar.get_aliases().is_empty());
    }

    #[test]
    fn evaluator_preprocess_preserves_closed_zeros_and_rejects_open_sums() {
        test_initialise().unwrap();
        let settings = EvaluatorSettings::default();
        let index = parse_lit!(spenso::mink(4, 1));
        let spatial = GS.emr_vec(EdgeIndex(7), index.as_view());
        let temporal = GS.energy_delta(index.as_view());
        let closed_zero = &spatial * &temporal;
        let cancellation =
            Bispinor {}.new_rep(4).g(9, 9) - Bispinor {}.new_rep(4).g(8, 8) + closed_zero;
        assert!(
            EvaluatorStack::preprocess_atom(
                &cancellation,
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .unwrap()
            .into_inner()
            .is_zero()
        );
        assert!(
            EvaluatorStack::preprocess_atom(
                &(spatial + temporal),
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .is_err()
        );
        assert!(
            EvaluatorStack::preprocess_atom(
                &Atom::Zero,
                0,
                &settings,
                symbol!("evaluator_test::preprocess_scalar"),
                None
            )
            .unwrap()
            .into_inner()
            .is_zero()
        );
    }

    #[test]
    fn evaluator_algebra_certifies_factored_numerator_with_spatial_momentum() {
        test_initialise().unwrap();
        let slash = GS.emr_vec(EdgeIndex(7), parse_lit!(spenso::mink(4, 1)))
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 2),
                spenso::bis(4, 3),
                spenso::mink(4, 1)
            ));
        let mass = parse_lit!(test_mass * spenso::g(spenso::bis(4, 2), spenso::bis(4, 3)));
        let outer = GS.emr_vec(EdgeIndex(8), parse_lit!(spenso::mink(4, 4)))
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 3),
                spenso::bis(4, 2),
                spenso::mink(4, 4)
            ));
        let generator = CS.chain_t(parse_lit!(spenso::coad(8, 5)));
        let color = trace!(parse_lit!(spenso::cof(3)), &generator, &generator);
        let replays = Arc::new(AtomicUsize::new(0));
        let calls = Arc::clone(&replays);
        let counting_tensor = tensor_symbol!(
            "evaluator_test::counting_tensor",
            norm = move |_, _| {
                calls.fetch_add(1, Ordering::Relaxed);
            }
        );
        let shared_slot = parse_lit!(spenso::mink(4, 1));
        let counted = function!(counting_tensor, &shared_slot);
        let spectator_tensor = tensor_symbol!("evaluator_test::spectator_tensor");
        let spectator = Atom::one() + counted * function!(spectator_tensor, &shared_slot);
        assert!(replays.load(Ordering::Relaxed) > 0);
        let numerator = (mass + slash) * outer * color * spectator;
        assert!(numerator.contains_symbol(GS.emr_vec));
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let input =
            SymbolicTensor::infer_indexed(cooking.try_cook(numerator.as_view()).unwrap()).unwrap();
        replays.store(0, Ordering::Relaxed);
        let simplified = input
            .simplify_algebra(&AlgebraSettings {
                color: Some(ColorSimplifySettings::default().with_cof_dimension_invariants()),
                gamma: Some(GammaSimplifySettings::default()),
                epsilon: true,
                ..Default::default()
            })
            .unwrap();
        assert_eq!(replays.load(Ordering::Relaxed), 0);
        assert_eq!(simplified.reduction_status(), ReductionStatus::Complete);
        assert!(simplified.contraction_complete());
    }

    #[test]
    fn evaluator_preprocess_scalarizes_temporal_emr_gamma_slash() {
        test_initialise().unwrap();
        let momentum_index = parse_lit!(spenso::mink(4, 1));
        let compact_minkowski = parse_lit!(spenso::mink(4));
        let left_index = parse_lit!(spenso::bis(4, 2));
        let right_index = parse_lit!(spenso::bis(4, 3));
        let edge = EdgeIndex(7);
        let temporal_momentum = GS.ose(edge) * GS.energy_delta(compact_minkowski.as_view());
        let gamma_factor = FunctionBuilder::new(AGS.gamma)
            .add_arg(Atom::var(SPENSO_TAG.chain_in))
            .add_arg(Atom::var(SPENSO_TAG.chain_out))
            .add_arg(&temporal_momentum)
            .finish();
        let gamma_slash = FunctionBuilder::new(SPENSO_TAG.chain)
            .add_arg(&left_index)
            .add_arg(&right_index)
            .add_arg(gamma_factor)
            .finish();
        let numerator = function!(GS.vbar, 0, left_index)
            * gamma_slash
            * function!(GS.u, 1, right_index.clone());
        let explicit_numerator = function!(GS.vbar, 0, parse_lit!(spenso::bis(4, 2)))
            * GS.ose(edge)
            * GS.energy_delta(momentum_index.as_view())
            * parse_lit!(spenso::gamma(
                spenso::bis(4, 2),
                spenso::bis(4, 3),
                spenso::mink(4, 1)
            ))
            * function!(GS.u, 1, right_index);
        let settings = EvaluatorSettings::default();
        let scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let explicit_scalar = EvaluatorStack::preprocess_atom(
            &explicit_numerator,
            0,
            &settings,
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();
        let algebraic_scalar = EvaluatorStack::preprocess_atom(
            &numerator,
            0,
            &EvaluatorSettings {
                do_algebra: true,
                ..settings
            },
            symbol!("evaluator_test::preprocess_scalar"),
            None,
        )
        .unwrap()
        .into_inner();

        assert!((&scalar - explicit_scalar).expand().is_zero());
        assert!((scalar - algebraic_scalar).expand().is_zero());
    }

    #[test]
    fn evaluator_archives_numerator_sampling_scale_input_without_stored_atoms() {
        test_initialise().unwrap();
        let source_function = symbol!("evaluator_test::sampled_source");
        let source_call = FunctionBuilder::new(source_function).finish();
        let scale = Atom::var(GS.numerator_sampling_scale);
        let source_body = &scale + Atom::num(1);
        let mut function_map = FunctionMap::default();
        function_map
            .add_function(
                source_function,
                Vec::<Indeterminate>::new(),
                source_body.clone(),
            )
            .unwrap();
        let source_entry = FnMapEntry {
            inlining: InliningPolicy::Always,
            is_alias: false,
            lhs: source_call.clone(),
            rhs: source_body,
            args: Vec::new(),
            tags: Vec::new(),
        };
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [source_call.clone()],
            std::slice::from_ref(&scale),
            &function_map,
            vec![source_entry.clone()],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&input),
                Complex::new_re(F(value + 1.0)),
            );
        }

        let encoded = bincode::encode_to_vec(&evaluator, bincode::config::standard()).unwrap();
        let mut state = Vec::new();
        State::export(&mut state).unwrap();
        let state_map = State::import(&mut Cursor::new(state), None).unwrap();
        let model = Model::empty("test");
        let (mut decoded, _): (GenericEvaluator, _) = bincode::decode_from_slice_with_context(
            &encoded,
            bincode::config::standard(),
            GammaLoopContextContainer {
                state_map: &state_map,
                model: &Arc::new(model.clone()),
            },
        )
        .unwrap();

        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut decoded)(&input),
                Complex::new_re(F(value + 1.0)),
            );
        }

        // Argument substitution cannot introduce an absent symbol, but a custom
        // normalizer can introduce M when a formal argument becomes concrete.
        // Reachable bodies can also cancel M during substitution. Neither case
        // changes the registered M input, including for an evaluator with only
        // an unrelated M-bearing shared function body.
        let mut independent = GenericEvaluator::new_from_raw_params(
            [Atom::num(1)],
            std::slice::from_ref(&scale),
            &function_map,
            vec![source_entry],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for value in [1.0, -2.0] {
            let input = [Complex::new_re(F(value))];
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut independent)(&input),
                Complex::new_re(F(1.0)),
            );
        }
    }

    #[test]
    fn evaluator_treats_vakint_imaginary_symbol_as_exact_constant() {
        test_initialise().unwrap();
        for (index, symbolic_i) in [
            Atom::var(vakint::symbols::S.cmplx_i),
            Atom::var(symbol!("symbolica::𝑖")),
        ]
        .into_iter()
        .enumerate()
        {
            let source_symbol = symbol!(&format!("evaluator_test::imaginary_source_{index}"));
            let source_call = FunctionBuilder::new(source_symbol).finish();
            let mut function_map = FunctionMap::default();
            function_map
                .add_function(
                    source_symbol,
                    Vec::<Indeterminate>::new(),
                    symbolic_i.clone(),
                )
                .unwrap();

            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [symbolic_i + source_call],
                &[],
                &function_map,
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[]);

            assert_eq!(actual, Complex::new(F(0.0), F(2.0)));
        }
    }

    #[test]
    fn shared_scalar_factors_preserve_exact_expression_and_existing_aliases() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::shared_factor_x);
        let factor = (&x + 2).pow(-3);
        let old = function!(symbol!("evaluator_test::existing_factor_alias"));
        let source =
            Atom::sum((0..32).map(|i| OrientationID(i).atom() * &factor * (&x + i + &old)));
        let mut input = AliasedAtom::from(source.clone());
        input.register_alias(old.clone(), &x + 7);
        let expected = input.clone().into_inner();
        let input_bytes = input.get_byte_size();
        let shared = EvaluatorStack::share_scalar_factors(input, &ParamBuilder::new_empty());
        assert!(shared.get_aliases().len() > 1);
        assert!(shared.get_byte_size() < input_bytes);
        assert_eq!(shared.get_aliases()[&old], &x + 7);
        assert!(shared.get_root().contains_symbol(OrientationID::symbol()));
        assert!(
            shared
                .get_aliases()
                .values()
                .all(|body| { !body.contains_symbol(OrientationID::symbol()) })
        );
        assert_eq!(shared.into_inner(), expected);
    }

    #[test]
    fn shared_scalar_factors_preserve_parameter_tag_and_alias_keys() {
        test_initialise().unwrap();
        let x = parse_lit!(evaluator_test::shared_key_x);
        let y = parse_lit!(evaluator_test::shared_key_y);
        let key = Atom::sum((1..=8).map(|power| x.pow(power))).pow(-1);
        let free = Atom::sum((1..=8).map(|power| y.pow(power))).pow(-1);
        let head = symbol!("evaluator_test::shared_key_function");
        let call = function!(head, &key);
        let source = Atom::sum(
            (1..=4).map(|i| (&x + i) * call.pow(2) + (&y + i) * &key + (&x + &y + i) * &free),
        );
        for mode in 0..5 {
            let mut builder = ParamBuilder::new_empty();
            let mut input = AliasedAtom::from(source.clone());
            let mut params = vec![x.clone(), y.clone()];
            match mode {
                0 => {
                    // Atomic parameters take precedence over functions with the
                    // same head. Its catalog declares an ordinary argument.
                    params.push(call.clone());
                    builder
                        .add_function(
                            head,
                            vec![symbol!("evaluator_test::shared_key_formal")],
                            Atom::num(99),
                        )
                        .unwrap();
                }
                1 => builder
                    .add_tagged_function(
                        head,
                        vec![key.clone()],
                        String::new(),
                        Vec::<Indeterminate>::new(),
                        Atom::num(7),
                    )
                    .unwrap(),
                2 => builder
                    .fn_map
                    .add_tagged_function(
                        head,
                        vec![key.clone()],
                        Vec::<Indeterminate>::new(),
                        Atom::num(7),
                    )
                    .unwrap(),
                3 => input.register_alias(call.clone(), Atom::num(7)),
                4 => builder
                    .add_function(
                        head,
                        vec![symbol!("evaluator_test::shared_key_ordinary_argument")],
                        Atom::num(7),
                    )
                    .unwrap(),
                _ => unreachable!(),
            }
            builder.pairs.additional_params = params.iter().cloned().collect();
            let expected = input.clone().into_inner();
            let shared = EvaluatorStack::share_scalar_factors(input, &builder);
            assert!(shared.get_aliases().values().any(|body| body == &free));
            assert_eq!(shared.clone().into_inner(), expected);
            if mode == 3 {
                assert_eq!(shared.get_aliases()[&call], Atom::num(7));
            }
            if mode == 4 {
                assert!(
                    shared
                        .get_aliases()
                        .values()
                        .any(|body| body == &call.pow(2))
                );
            }
            let settings = EvaluatorSettings {
                do_fn_map_replacements: false,
                ..Default::default()
            };
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [shared],
                &params,
                &builder.fn_map,
                builder.reps.clone(),
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let mut values = vec![Complex::new_re(F(1.0)); params.len()];
            if mode == 0 {
                values[2] = Complex::new_re(F(7.0));
            }
            assert_eq!(
                <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&values),
                Complex::new_re(F(690.0)),
                "mode={mode}",
            );
        }
    }

    #[test]
    fn shared_scalar_factors_remain_lazy_in_independent_branches() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::shared_singular_q);
        let r = parse_lit!(evaluator_test::shared_singular_r);
        let key = Atom::var(GS.residue_map_id);
        let inverse = Atom::sum((1..=8).map(|power| q.pow(power))).pow(-1);
        let source = Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.clone()])
            + Symbol::IF.call_args([&key - 9, Atom::Zero, (&r + 1) * &inverse])
            + Symbol::IF.call_args([&key - 17, Atom::Zero, Atom::num(5)]);
        let shared =
            EvaluatorStack::share_scalar_factors(source.into(), &ParamBuilder::new_empty());
        assert!(shared.get_aliases().values().any(|body| body == &inverse));
        assert!(shared.get_root().contains_symbol(Symbol::IF));
        let collected = shared.map_root(|root| GS.collect_orientation_if(root));
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [collected],
            &[key, q, r],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for jit_direct_translation in [None, Some(false), Some(true)] {
            if let Some(jit_direct_translation) = jit_direct_translation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O2,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            }
            for (inputs, expected) in [
                ([4.0, 1.0, 0.0], 0.125),
                ([9.0, 1.0, 3.0], 0.5),
                ([17.0, 0.0, 0.0], 5.0),
                ([23.0, 0.0, 0.0], 0.0),
            ] {
                let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                    &inputs.map(|value| Complex::new_re(F(value))),
                );
                assert_eq!(
                    actual,
                    Complex::new_re(F(expected)),
                    "jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                );
            }
        }
    }

    #[test]
    fn shared_scalar_factors_inside_alias_dag_remain_lazy_and_idempotent() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::shared_dag_q);
        let r = parse_lit!(evaluator_test::shared_dag_r);
        let key = Atom::var(GS.residue_map_id);
        let inverse = Atom::sum((1..=8).map(|power| q.pow(power))).pow(-1);
        let old_a = function!(symbol!("evaluator_test::shared_dag_a"));
        let old_b = function!(symbol!("evaluator_test::shared_dag_b"));
        let outer = function!(symbol!("evaluator_test::shared_dag_outer"));
        let source = Symbol::IF.call_args([&key - 4, Atom::Zero, old_a.clone()])
            + Symbol::IF.call_args([&key - 9, Atom::Zero, old_b.clone()])
            + Symbol::IF.call_args([&key - 17, Atom::Zero, Atom::num(5)]);
        let mut input = AliasedAtom::from(outer.clone());
        input.register_alias(outer.clone(), source.clone());
        input.register_alias(old_a.clone(), inverse.clone());
        input.register_alias(old_b.clone(), &old_a + &r * &inverse);
        let expected = input.clone().into_inner();
        let input_bytes = input.get_byte_size();
        let builder = ParamBuilder::new_empty();
        let shared = EvaluatorStack::share_scalar_factors(input, &builder);
        assert_eq!(shared.get_aliases().len(), 4);
        assert!(shared.get_byte_size() < input_bytes);
        assert_eq!(shared.get_root(), &outer);
        assert_eq!(shared.get_aliases()[&outer], source);
        let factor_alias = &shared.get_aliases()[&old_a];
        assert_eq!(shared.get_aliases()[factor_alias], inverse);
        assert_eq!(shared.get_aliases()[&old_b], &old_a + &r * factor_alias);
        assert_eq!(shared.clone().into_inner(), expected);
        let repeated = EvaluatorStack::share_scalar_factors(shared.clone(), &builder);
        assert_eq!(repeated.get_root(), shared.get_root());
        assert_eq!(repeated.get_aliases(), shared.get_aliases());
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [shared],
            &[key, q, r],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for jit_direct_translation in [None, Some(false), Some(true)] {
            if let Some(jit_direct_translation) = jit_direct_translation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level: CompilationOptimizationLevel::O2,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            }
            for (inputs, expected) in [
                ([4.0, 1.0, 0.0], 0.125),
                ([9.0, 1.0, 3.0], 0.5),
                ([17.0, 0.0, 0.0], 5.0),
                ([23.0, 0.0, 0.0], 0.0),
            ] {
                let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                    &inputs.map(|value| Complex::new_re(F(value))),
                );
                assert_eq!(
                    actual,
                    Complex::new_re(F(expected)),
                    "jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                );
            }
        }
    }

    #[test]
    fn collected_residue_map_guards_preserve_lazy_values() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::collected_guard_q);
        let r = parse_lit!(evaluator_test::collected_guard_r);
        let key = Atom::var(GS.residue_map_id);
        let alias = function!(symbol!("evaluator_test::collected_guard_alias"));
        for retained in [false, true] {
            let inverse = if retained { alias.clone() } else { q.pow(-1) };
            let source = Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.clone()])
                + Symbol::IF.call_args([&key - 4, Atom::Zero, inverse.pow(2)])
                + Symbol::IF.call_args([&key - 9, Atom::Zero, r.pow(-1)]);
            let mut source = AliasedAtom::from(source);
            if retained {
                source.register_alias(alias.clone(), q.pow(-1));
            }
            let collected =
                EvaluatorStack::share_scalar_factors(source, &ParamBuilder::new_empty())
                    .map_root(|root| GS.collect_orientation_if(root));
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [collected],
                &[key.clone(), q.clone(), r.clone()],
                &FunctionMap::default(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            for jit_direct_translation in [None, Some(false), Some(true)] {
                if let Some(jit_direct_translation) = jit_direct_translation {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: CompilationOptimizationLevel::O2,
                            jit_direct_translation,
                            ..Default::default()
                        })
                        .unwrap();
                } else {
                    evaluator.activate_eager();
                }
                for (inputs, expected) in [
                    ([4.0, 2.0, 0.0], 0.75),
                    ([9.0, 0.0, 2.0], 0.5),
                    ([17.0, 0.0, 0.0], 0.0),
                ] {
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(
                            &inputs.map(|value| Complex::new_re(F(value))),
                        );
                    assert_eq!(
                        actual,
                        Complex::new_re(F(expected)),
                        "retained={retained}, jit_direct_translation={jit_direct_translation:?}, inputs={inputs:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn symjit_preserves_independently_guarded_function_results() {
        test_initialise().unwrap();
        let q = parse_lit!(evaluator_test::cached_power_q);
        let s = parse_lit!(evaluator_test::cached_power_s);
        let t = parse_lit!(evaluator_test::cached_power_t);
        let power = q.pow(parse_lit!(-1 / 2));
        let sources = [s.clone(), t.clone()]
            .map(|guard| Symbol::IF.call_args([guard, power.clone(), Atom::Zero]));
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            sources,
            &[q, s, t],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        for compilation in [
            None,
            Some((CompilationOptimizationLevel::O0, false)),
            Some((CompilationOptimizationLevel::O0, true)),
            Some((CompilationOptimizationLevel::O2, false)),
            Some((CompilationOptimizationLevel::O2, true)),
        ] {
            if let Some((optimization_level, jit_direct_translation)) = compilation {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
            } else {
                evaluator.activate_eager();
            }
            for (q, expected_power) in [
                (Complex::new_re(F(4.0)), (0.5, 0.0)),
                (Complex::new(F(0.0), F(2.0)), (0.5, -0.5)),
            ] {
                // The second guard must work when the first call never ran,
                // and when both calls ran but the shared result was reused.
                for guards in [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]] {
                    let actual = <f64 as GenericEvaluatorFloat>::get_evaluator(&mut evaluator)(&[
                        q,
                        Complex::new_re(F(guards[0])),
                        Complex::new_re(F(guards[1])),
                    ]);
                    assert_eq!(actual.len(), 2);
                    for (actual, guard) in actual.into_iter().zip(guards) {
                        let actual = actual.unwrap_real();
                        let expected = if guard == 0.0 {
                            (0.0, 0.0)
                        } else {
                            expected_power
                        };
                        let difference = (actual.re.0 - expected.0).hypot(actual.im.0 - expected.1);
                        let scale = actual
                            .re
                            .0
                            .hypot(actual.im.0)
                            .max(expected.0.hypot(expected.1));
                        assert!(actual.re.0.is_finite() && actual.im.0.is_finite());
                        assert!(
                            difference <= 1e-12 * scale,
                            "compilation={compilation:?}, q={q:?}, guards={guards:?}, actual={actual:?}, expected={expected:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn symjit_direct_translation_survives_reload() {
        use crate::settings::global::GammaloopCompileOptions;

        test_initialise().unwrap();
        let parameter = Atom::var(symbol!("jit_direct_translation_parameter"));
        for jit_direct_translation in [true, false] {
            let settings = EvaluatorSettings {
                compile: true,
                ..Default::default()
            };
            let compilation = GammaloopCompileOptions {
                jit_direct_translation,
                ..Default::default()
            }
            .frozen_mode(&settings);
            let evaluator = GenericEvaluator::new_from_raw_params(
                [&parameter * &parameter + Atom::num(3)],
                std::slice::from_ref(&parameter),
                &FunctionMap::default(),
                vec![],
                settings.optimization_settings(),
                None,
                &settings,
            )
            .unwrap();
            let encoded =
                bincode::encode_to_vec((&evaluator, &compilation), bincode::config::standard())
                    .unwrap();
            let mut state = Vec::new();
            State::export(&mut state).unwrap();
            let state_map = State::import(&mut Cursor::new(state), None).unwrap();
            let model = Model::empty("evaluator_fixture");
            let ((mut decoded, decoded_compilation), _): (
                (GenericEvaluator, FrozenCompilationMode),
                _,
            ) = bincode::decode_from_slice_with_context(
                &encoded,
                bincode::config::standard(),
                GammaLoopContextContainer {
                    state_map: &state_map,
                    model: &Arc::new(model.clone()),
                },
            )
            .unwrap();
            assert_eq!(decoded_compilation, compilation);
            let FrozenCompilationMode::Symjit(options) = decoded_compilation else {
                panic!("expected frozen JIT compilation settings");
            };
            decoded.activate_symjit(&options).unwrap();
            assert_eq!(decoded.active_f64_backend(), ActiveF64Backend::Symjit);
            // Symbolica serializes the compiled instance as (external functions,
            // IR, settings); inspect those settings to test actual forwarding.
            let compiled = serde_json::to_value(&decoded.symjit_f64.as_ref().unwrap().0).unwrap();
            assert_eq!(
                compiled[2]["direct_translation"].as_bool(),
                Some(jit_direct_translation)
            );
            let actual = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut decoded)(&[
                Complex::new(F(2.0), F(1.0)),
            ]);
            assert_eq!(actual, Complex::new(F(6.0), F(4.0)));
        }
    }

    #[test]
    fn symjit_resolves_builtin_constant_slots() {
        test_initialise().unwrap();
        let pi = Atom::var(Symbol::PI);
        for (source, expected) in [
            (pi.clone(), std::f64::consts::PI),
            (pi.pow(-3), std::f64::consts::PI.powi(-3)),
        ] {
            let mut evaluator = GenericEvaluator::new_from_raw_params(
                [source],
                &[],
                &FunctionMap::default(),
                vec![],
                OptimizationSettings::default(),
                None,
                &EvaluatorSettings::default(),
            )
            .unwrap();
            evaluator.activate_eager();
            let eager = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                &mut evaluator,
            )(&[]));
            for jit_direct_translation in [false, true] {
                for level in [
                    CompilationOptimizationLevel::O0,
                    CompilationOptimizationLevel::O3,
                ] {
                    evaluator
                        .activate_symjit(&CompilationOptionsSnapshot {
                            optimization_level: level,
                            jit_direct_translation,
                            ..Default::default()
                        })
                        .unwrap();
                    let jit = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                        &mut evaluator,
                    )(&[]));
                    for actual in [eager, jit] {
                        assert!(actual.re.0.is_finite() && actual.im.0.is_finite());
                        assert!(
                            (actual.re.0 - expected).abs() <= 4.0 * f64::EPSILON * expected.abs(),
                            "level={level}, jit_direct_translation={jit_direct_translation}, actual={actual:?}, expected={expected}"
                        );
                        assert_eq!(actual.im.0, 0.0);
                    }
                }
            }
        }
    }

    #[test]
    fn cross_evaluator_family_cache_reuses_contracted_families_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::cached_family");
        let s = Atom::var(symbol!("evaluator_test::cached_s"));
        let x = Atom::var(symbol!("evaluator_test::cached_x"));
        let m1 = parse_lit!(spenso::mink(4, 101));
        let m2 = parse_lit!(spenso::mink(4, 102));
        let g = function!(spenso::network::library::symbolic::ETS.metric, &m1, &m2);
        let def = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, s.clone()),
                rhs: &g * (&s * &x + 3 * &x.pow(2)),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(s.clone()).unwrap()],
            })
            .unwrap(),
        );
        let root_a: Atom = &g * (function!(family, 0, 1) + 2 * function!(family, 0, -1));
        let root_b: Atom = &g * (3 * function!(family, 0, 1) - function!(family, 0, -1));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let mut cache = PreparedNumeratorFamilyCache::default();
        let (atoms_a, prep_a) = EvaluatorStack::preprocess_numerator_families_with_cache(
            std::slice::from_ref(&root_a),
            &builder,
            std::slice::from_ref(&def),
            &settings,
            symbol!("evaluator_test::cached_scalar_a"),
            InliningPolicy::Always,
            Some(&mut cache),
        )
        .unwrap();
        assert_eq!(cache.misses(), 1);
        assert_eq!(cache.hits(), 0);
        let (atoms_b, prep_b) = EvaluatorStack::preprocess_numerator_families_with_cache(
            std::slice::from_ref(&root_b),
            &builder,
            std::slice::from_ref(&def),
            &settings,
            symbol!("evaluator_test::cached_scalar_b"),
            InliningPolicy::Always,
            Some(&mut cache),
        )
        .unwrap();
        assert_eq!(cache.misses(), 1);
        assert_eq!(cache.hits(), 1);
        let mut eval_a = GenericEvaluator::new_from_builder(
            atoms_a,
            &prep_a,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let mut eval_b = GenericEvaluator::new_from_builder(
            atoms_b,
            &prep_b,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xv = 2.5f64;
        let va = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(&mut eval_a)(
            &[Complex::new_re(F(xv))],
        ));
        let vb = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(&mut eval_b)(
            &[Complex::new_re(F(xv))],
        ));
        // g_{mu nu} g^{mu nu} = 4.
        // root_a = 4 * ((x + 3x^2) + 2*(-x + 3x^2)) = 4 * (-x + 9x^2)
        // root_b = 4 * (3*(x + 3x^2) - (-x + 3x^2)) = 4 * (4x + 6x^2)
        let exp_a = 4.0 * (-xv + 9.0 * xv * xv);
        let exp_b = 4.0 * (4.0 * xv + 6.0 * xv * xv);
        assert!((va.re.0 - exp_a).abs() < 1e-12);
        assert!((vb.re.0 - exp_b).abs() < 1e-12);
    }

    /// Closed family `(s1 + pad) g_{mu nu} (s2 + 2 pad) g^{nu mu}` whose two
    /// Lorentz-bridged factors each depend on one sign formal.
    struct FormalSupportFixture {
        family: Symbol,
        s1: Atom,
        s2: Atom,
        x: Atom,
        definition: Arc<NumeratorDefinition>,
    }

    impl FormalSupportFixture {
        fn new() -> Self {
            let family = symbol!("evaluator_test::formal_support_family");
            let s1 = Atom::var(symbol!("evaluator_test::formal_support_s1"));
            let s2 = Atom::var(symbol!("evaluator_test::formal_support_s2"));
            let x = Atom::var(symbol!("evaluator_test::formal_support_x"));
            let mu = parse_lit!(spenso::mink(4, 301));
            let nu = parse_lit!(spenso::mink(4, 302));
            let metric = spenso::network::library::symbolic::ETS.metric;
            let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
            let first = &s1 * function!(metric, &mu, &nu) + &pad * function!(metric, &mu, &nu);
            let second = &s2 * function!(metric, &nu, &mu) + 2 * &pad * function!(metric, &nu, &mu);
            // Class bodies this large stay separate families after combination.
            for factor in [&first, &second] {
                let bytes = factor.as_view().get_byte_size();
                assert!(
                    bytes >= OPEN_FAMILY_KEEP_SEPARATE_MIN_BYTES,
                    "factor bytes = {bytes}"
                );
            }
            let definition = Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone(), s2.clone()),
                    rhs: first * second,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(s1.clone()).unwrap(),
                        Indeterminate::try_from(s2.clone()).unwrap(),
                    ],
                })
                .unwrap(),
            );
            Self {
                family,
                s1,
                s2,
                x,
                definition,
            }
        }

        /// Weighted sum of family calls over the Cartesian product of rows.
        fn root(&self, first_rows: &[i64], second_rows: &[i64]) -> Atom {
            let mut root = Atom::Zero;
            let mut weight = 1;
            for &a in first_rows {
                for &b in second_rows {
                    root += Atom::num(weight) * function!(self.family, 0, a, b);
                    weight += 1;
                }
            }
            root
        }

        fn expected(&self, first_rows: &[i64], second_rows: &[i64], x: f64) -> f64 {
            let mut expected = 0.0;
            let mut weight = 1.0;
            for &a in first_rows {
                for &b in second_rows {
                    expected += weight * Self::call_value(a, b, x);
                    weight += 1.0;
                }
            }
            expected
        }

        fn call(&self, a: i64, b: i64) -> Atom {
            function!(self.family, 0, a, b)
        }

        fn call_value(a: i64, b: i64, x: f64) -> f64 {
            let pad = (1..=80).map(|k| x.powi(k)).sum::<f64>();
            4.0 * (a as f64 + pad) * (b as f64 + 2.0 * pad)
        }

        /// Value of `root` after preprocessing the family under `rule`.
        fn evaluate(&self, root: &Atom, rule: NumeratorFamilySplit, x: f64) -> f64 {
            let settings = EvaluatorSettings {
                numerator_family_split: rule,
                ..Default::default()
            };
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                std::slice::from_ref(root),
                &self.builder(),
                std::slice::from_ref(&self.definition),
                &settings,
                symbol!("evaluator_test::formal_support_evaluated_scalar"),
                InliningPolicy::Always,
            )
            .unwrap();
            let mut evaluator = GenericEvaluator::new_from_builder(
                atoms,
                &prepared,
                None,
                settings.optimization_settings(),
                &settings,
            )
            .unwrap();
            <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                Complex::new_re(F(x)),
            ])
            .re
            .0
        }

        fn builder(&self) -> ParamBuilder {
            let mut builder = ParamBuilder::new_empty();
            builder.pairs.additional_params = [self.x.clone()].into_iter().collect();
            builder.pairs.update_ranges();
            builder
        }

        fn split(
            &self,
            root: &Atom,
            rule: NumeratorFamilySplit,
            formal_support_symbol: Symbol,
        ) -> (Vec<Atom>, Vec<Arc<NumeratorDefinition>>) {
            let mut catalog = FamilyCatalog::new(std::slice::from_ref(&self.definition)).unwrap();
            let atoms = family_prep::factor_disconnected_tensor_families(
                slice::from_ref(root),
                &mut catalog,
                &HashSet::from([0]),
                &self.builder(),
                rule,
                &FamilySymbols {
                    split_factored: symbol!("evaluator_test::formal_support_split_factored"),
                    formal_support: formal_support_symbol,
                    ..FamilySymbols::fresh()
                },
            )
            .unwrap()
            .into_owned();
            (atoms, catalog.definitions().to_vec())
        }
    }

    fn term_count(atom: &Atom) -> usize {
        match atom.as_view() {
            AtomView::Add(add) => add.get_nargs(),
            _ => 1,
        }
    }

    #[test]
    fn formal_support_split_reproduces_family_body_with_complete_class_signatures() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_classes");
        let rows = [-1, 1, 2];
        let root = fixture.root(&rows, &rows);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);

        // Obligation 2: each class lists exactly the formals of its body.
        let classes = &definitions[1..];
        assert_eq!(classes.len(), 2);
        let mut signatures = classes
            .iter()
            .map(|class| {
                assert_eq!(class.lhs.as_fun_view().unwrap().get_symbol(), head);
                assert_eq!(class.inlining, InliningPolicy::Always);
                let formals = class
                    .args
                    .iter()
                    .cloned()
                    .map(Atom::from)
                    .collect::<Vec<_>>();
                for formal in [&fixture.s1, &fixture.s2] {
                    assert_eq!(
                        formals.contains(formal),
                        class.rhs.expression().contains(formal)
                    );
                }
                formals
            })
            .collect::<Vec<_>>();
        signatures.sort();
        let mut expected_signatures = vec![vec![fixture.s1.clone()], vec![fixture.s2.clone()]];
        expected_signatures.sort();
        assert_eq!(signatures, expected_signatures);

        // Obligation 3: the rewritten root keeps one term per family call.
        assert_eq!(atoms.len(), 1);
        assert_eq!(term_count(&atoms[0]), term_count(&root));

        // Obligation 1: substituting the class bodies restores the original body.
        let substitute = |atom: &Atom, definitions: &[Arc<NumeratorDefinition>]| {
            atom.replace_map(|view, _, out| {
                let AtomView::Fun(call) = view else {
                    return;
                };
                let Some(definition) = definitions.iter().find(|definition| {
                    let lhs = definition.lhs.as_fun_view().unwrap();
                    lhs.get_symbol() == call.get_symbol()
                        && definition
                            .tags
                            .iter()
                            .zip(call.iter())
                            .all(|(tag, arg)| tag.as_view() == arg)
                }) else {
                    return;
                };
                **out = definition.rhs.expression().replace_multiple(
                    definition
                        .args
                        .iter()
                        .cloned()
                        .map(Atom::from)
                        .zip(call.iter().skip(definition.tags.len()))
                        .map(|(formal, arg)| Replacement::new(formal.to_pattern(), arg.to_owned())),
                );
            })
        };
        assert_eq!(
            substitute(&atoms[0], classes).expand(),
            substitute(&root, std::slice::from_ref(&fixture.definition)).expand()
        );
    }

    #[test]
    fn formal_support_split_requires_fewer_projected_calls_and_explicit_setting() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_guarded_classes");
        // Two rows per formal project to 2 + 2 class calls: no fewer than 4 joint calls.
        let root = fixture.root(&[-1, 1], &[-1, 1]);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root]);

        let root = fixture.root(&[-1, 1, 2], &[-1, 1, 2]);
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::InterfaceSize, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root]);
    }

    #[test]
    fn formal_support_split_is_blocked_by_calls_in_two_factors_of_a_product() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_self_product_classes");
        let rows = [-1, 1, 2];
        let accepted = fixture.root(&rows, &rows);
        let (_, definitions) = fixture.split(&accepted, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 3);

        // Both calls would contract the same bridge indices inside one product.
        let root = &accepted + fixture.call(1, 1) * (1 + fixture.call(-1, 1));
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root.clone()]);

        let x = 0.5;
        let expected = fixture.expected(&rows, &rows, x)
            + FormalSupportFixture::call_value(1, 1, x)
                * (1.0 + FormalSupportFixture::call_value(-1, 1, x));
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            let actual = fixture.evaluate(&root, rule, x);
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs(),
                "{rule:?}: actual={actual}, expected={expected}"
            );
        }
    }

    #[test]
    fn formal_support_split_is_blocked_inside_conditionals_and_powers() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_opaque_classes");
        let rows = [-1, 1, 2];
        let accepted = fixture.root(&rows, &rows);
        let conditional = Symbol::IF.call_args([fixture.x.clone(), fixture.call(1, 1), Atom::Zero]);
        // The tensor network contracts no bridge inside a conditional, and a
        // power repeats the bridges of its base.
        for opaque in [
            conditional.clone(),
            fixture.call(1, 1).pow(2),
            fixture.x.pow(fixture.call(1, 1)),
        ] {
            let root = &accepted + &opaque;
            let (atoms, definitions) =
                fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
            assert_eq!(definitions.len(), 1, "{opaque}");
            assert_eq!(atoms, vec![root], "{opaque}");
        }

        let root = &accepted + &conditional;
        let x = 0.5;
        let expected =
            fixture.expected(&rows, &rows, x) + FormalSupportFixture::call_value(1, 1, x);
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            let actual = fixture.evaluate(&root, rule, x);
            assert!(
                (actual - expected).abs() <= 1e-12 * expected.abs(),
                "{rule:?}: actual={actual}, expected={expected}"
            );
        }
    }

    #[test]
    fn formal_support_classes_keep_their_inlining_beside_an_equal_opaque_family() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::closed_classes_family");
        let s1 = Atom::var(symbol!("evaluator_test::closed_classes_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::closed_classes_s2"));
        let x = Atom::var(symbol!("evaluator_test::closed_classes_x"));
        let g = |a: i64, b: i64| {
            function!(
                spenso::network::library::symbolic::ETS.metric,
                function!(symbol!("spenso::mink"), 4, a),
                function!(symbol!("spenso::mink"), 4, b)
            )
        };
        let pad = (1..=80).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        // Two closed classes; the first equals the body of the opaque family 1.
        let first = (&s1 * g(501, 502) + &pad * g(501, 502)) * g(502, 501);
        let second = (&s2 * g(503, 504) + 2 * &pad * g(503, 504)) * g(504, 503);
        let definition = |tag: i64, rhs: Atom, args: &[&Atom]| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Never,
                    is_alias: false,
                    lhs: FunctionBuilder::new(family)
                        .add_arg(Atom::num(tag))
                        .add_args(args.iter().copied())
                        .finish(),
                    rhs,
                    tags: vec![Atom::num(tag)],
                    args: args
                        .iter()
                        .map(|arg| Indeterminate::try_from((*arg).clone()).unwrap())
                        .collect(),
                })
                .unwrap(),
            )
        };
        let definitions = [
            definition(0, &first * &second, &[&s1, &s2]),
            definition(1, first, &[&s1]),
        ];
        let rows = [-1i64, 1, 2];
        let mut root = Atom::Zero;
        for &a in &rows {
            for &b in &rows {
                root += Atom::num(a + 3 * b + 7) * function!(family, 0, a, b);
            }
            root += function!(family, 1, a);
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings {
            numerator_family_split: NumeratorFamilySplit::FormalSupport,
            ..Default::default()
        };
        let (_, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::closed_classes_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        // The classes follow the two original families. Each class lowers its
        // own inlined body instead of rebinding the opaque family 1.
        let policies = |family_index: i64| {
            prepared
                .reps
                .iter()
                .filter(|rep| rep.tags.first() == Some(&Atom::num(family_index)))
                .map(|rep| rep.inlining)
                .collect::<Vec<_>>()
        };
        let reps = prepared
            .reps
            .iter()
            .map(|rep| format!("{:?} {:?}", rep.tags, rep.inlining))
            .collect::<Vec<_>>();
        assert!(
            !policies(1).is_empty()
                && policies(1)
                    .iter()
                    .all(|&policy| policy == InliningPolicy::Never),
            "{reps:#?}"
        );
        for class in [2, 3] {
            let class_policies = policies(class);
            assert!(
                !class_policies.is_empty()
                    && class_policies
                        .iter()
                        .all(|&policy| policy == InliningPolicy::Always),
                "class {class}: {reps:#?}"
            );
        }
    }

    #[test]
    fn formal_support_split_attaches_formal_free_block_through_metrics() {
        test_initialise().unwrap();
        let s1 = Atom::var(symbol!("evaluator_test::metric_bridge_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::metric_bridge_s2"));
        let x = Atom::var(symbol!("evaluator_test::metric_bridge_x"));
        let mink = |id: i64| function!(symbol!("spenso::mink"), 4, id);
        let bis = |id: i64| function!(symbol!("spenso::bis"), 4, id);
        let g =
            |a: &Atom, b: &Atom| function!(spenso::network::library::symbolic::ETS.metric, a, b);
        let [m1, m2, k1, k2, i, j] = [401, 402, 403, 404, 405, 406].map(mink);
        let [b1, b2] = [411, 412].map(bis);
        let factors = [
            &s1 * g(&m1, &m2) + &x * g(&m1, &m2),
            &s2 * g(&m2, &m1) * g(&k1, &k2) + &x * g(&m2, &m1) * g(&k2, &k1),
            // A formal-free trace that reaches the s2 class only through the
            // two propagator metrics below.
            gamma_tensor(b1.clone(), b2.clone(), i.clone()),
            gamma_tensor(b2, b1, j.clone()),
            g(&i, &k1),
            g(&j, &k2),
        ];
        let views = factors.iter().map(Atom::as_view).collect::<Vec<_>>();
        let factor_slots = factors
            .iter()
            .map(|factor| {
                let mut slots = Vec::new();
                factor.as_view().visitor(&mut |part| {
                    if let Ok(slot) = Slot::<LibraryRep, AbstractIndex>::try_from(part) {
                        slots.push(slot);
                        false
                    } else {
                        true
                    }
                });
                slots
            })
            .collect::<Vec<_>>();
        let tensor_indices = (0..factors.len()).collect::<Vec<_>>();
        let formal_args = [s1, s2];
        let no_slots = HashSet::new();
        let split = FormalSupportFactors {
            factors: &views,
            factor_slots: &factor_slots,
            tensor_indices: &tensor_indices,
            formal_args: &formal_args,
            ports: &no_slots,
            reserved: &no_slots,
            definition_slot_counts: &HashMap::new(),
        }
        .split()
        .unwrap();

        // Attaching the trace to the s1 class would bridge it through both
        // metrics and exceed the class interface bound.
        assert!(split.bridge_metrics.is_empty());
        assert_eq!(split.bridge_components, 16);
        let trace_class = split
            .classes
            .iter()
            .position(|class| class.expression().contains_symbol(AGS.gamma))
            .unwrap();
        assert_eq!(split.class_formals[trace_class], vec![1]);
    }

    #[test]
    fn formal_support_split_preserves_values_in_double_and_quad_precision() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let rows = [-1, 1, 2];
        let root = fixture.root(&rows, &rows);
        let builder = fixture.builder();
        let xv = 0.5;
        let expected = fixture.expected(&rows, &rows, xv);
        for rule in [
            NumeratorFamilySplit::InterfaceSize,
            NumeratorFamilySplit::FormalSupport,
        ] {
            for inlining in [InliningPolicy::Never, InliningPolicy::Always] {
                let settings = EvaluatorSettings {
                    numerator_family_split: rule,
                    ..Default::default()
                };
                let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
                    std::slice::from_ref(&root),
                    &builder,
                    std::slice::from_ref(&fixture.definition),
                    &settings,
                    symbol!("evaluator_test::formal_support_scalar"),
                    inlining,
                )
                .unwrap();
                let component_entries = prepared
                    .reps
                    .iter()
                    .filter(|entry| !entry.is_alias)
                    .collect::<Vec<_>>();
                assert!(!component_entries.is_empty());
                let family_tags = component_entries
                    .iter()
                    .filter_map(|entry| entry.tags.first())
                    .collect::<HashSet<_>>();
                if rule == NumeratorFamilySplit::FormalSupport {
                    assert_eq!(
                        family_tags.len(),
                        2,
                        "FormalSupport classes must survive combination as two separate families"
                    );
                    assert!(
                        component_entries.iter().all(|entry| entry.args.len() <= 1
                            && entry.inlining == InliningPolicy::Always),
                        "FormalSupport classes must survive combination unfused and keep forced inlining: {:?}",
                        component_entries
                            .iter()
                            .map(|entry| (&entry.tags, entry.args.len(), entry.inlining))
                            .collect::<Vec<_>>()
                    );
                } else {
                    assert_eq!(
                        family_tags.len(),
                        1,
                        "InterfaceSize should keep one unsplit family"
                    );
                    assert!(
                        component_entries
                            .iter()
                            .all(|entry| entry.inlining == inlining),
                        "InterfaceSize should preserve the caller's inlining policy"
                    );
                }
                let mut evaluator = GenericEvaluator::new_from_builder(
                    atoms,
                    &prepared,
                    None,
                    settings.optimization_settings(),
                    &settings,
                )
                .unwrap();
                let double =
                    <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                        Complex::new_re(F(xv)),
                    ]);
                assert!(
                    (double.re.0 - expected).abs() <= 1e-12 * expected.abs(),
                    "{rule:?} {inlining:?}: actual={}, expected={expected}",
                    double.re.0
                );
                let quad =
                    <f128 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                        Complex::new_re(F::<f128>::from_f64(xv)),
                    ]);
                assert!(
                    (quad.re.to_f64() - expected).abs() <= 1e-12 * expected.abs(),
                    "{rule:?} {inlining:?}: quad={}, expected={expected}",
                    quad.re.to_f64()
                );
            }
        }
    }

    #[test]
    fn disconnected_four_bispinor_family_splits_into_independent_blocks_and_preserves_values() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::split_4bis_family");
        let s1 = Atom::var(symbol!("evaluator_test::split_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::split_s2"));
        let x = Atom::var(symbol!("evaluator_test::split_x"));
        let b1 = parse_lit!(spenso::bis(4, 201));
        let b2 = parse_lit!(spenso::bis(4, 202));
        let b3 = parse_lit!(spenso::bis(4, 203));
        let b4 = parse_lit!(spenso::bis(4, 204));
        let g12 = function!(spenso::network::library::symbolic::ETS.metric, &b1, &b2);
        let g34 = function!(spenso::network::library::symbolic::ETS.metric, &b3, &b4);
        let pad = (1..=40).fold(Atom::Zero, |acc, k| acc + x.pow(k));
        // 4-bispinor (256-component) disconnected outer product: block1(s1) * block2(s2)
        let resnum_rhs = (&g12 * (&s1 + &pad)) * (&g34 * (&s2 + 2 * &pad));
        let se1_rhs = &g12 * (&s1 * &x + 1);
        let se2_rhs = &g34 * (&s2 * &x + 3);
        let definitions = vec![
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 0, s1.clone(), s2.clone()),
                    rhs: resnum_rhs,
                    tags: vec![Atom::num(0)],
                    args: vec![
                        Indeterminate::try_from(s1.clone()).unwrap(),
                        Indeterminate::try_from(s2.clone()).unwrap(),
                    ],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 1, s1.clone()),
                    rhs: se1_rhs,
                    tags: vec![Atom::num(1)],
                    args: vec![Indeterminate::try_from(s1.clone()).unwrap()],
                })
                .unwrap(),
            ),
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, 2, s2.clone()),
                    rhs: se2_rhs,
                    tags: vec![Atom::num(2)],
                    args: vec![Indeterminate::try_from(s2.clone()).unwrap()],
                })
                .unwrap(),
            ),
        ];
        let mut root = Atom::Zero;
        for a in [-1i64, 1] {
            for b in [-1i64, 1] {
                root +=
                    function!(family, 0, a, b) * function!(family, 1, a) * function!(family, 2, b);
            }
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &definitions,
            &settings,
            symbol!("evaluator_test::split_4bis_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Splitting avoids materializing a 256-component outer product; each
        // diagonal 4x4 block has 4 nonzero entries (1 unique body after dedup).
        assert!(
            prepared.reps.len() <= 24,
            "expected split 4x4 blocks with minimal reps, got {}",
            prepared.reps.len()
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xv = 0.5f64;
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&[Complex::new_re(F(xv))]));
        let pad_v: f64 = (1..=40).map(|k| xv.powi(k)).sum();
        let mut expected = 0.0;
        for a in [-1.0, 1.0] {
            for b in [-1.0, 1.0] {
                // Tr(g12 * g12) = 4, Tr(g34 * g34) = 4 => 16
                expected +=
                    16.0 * (a + pad_v) * (a * xv + 1.0) * (b + 2.0 * pad_v) * (b * xv + 3.0);
            }
        }
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "actual={}, expected={}",
            actual.re.0,
            expected
        );
    }

    #[test]
    fn large_scalar_polynomial_family_decomposes_into_zero_arg_monomial_slices() {
        test_initialise().unwrap();
        let family = symbol!("evaluator_test::large_scalar_mono_family");
        let s1 = Atom::var(symbol!("evaluator_test::large_scalar_s1"));
        let s2 = Atom::var(symbol!("evaluator_test::large_scalar_s2"));
        let s3 = Atom::var(symbol!("evaluator_test::large_scalar_s3"));
        let xs = [
            Atom::var(symbol!("evaluator_test::large_scalar_x0")),
            Atom::var(symbol!("evaluator_test::large_scalar_x1")),
            Atom::var(symbol!("evaluator_test::large_scalar_x2")),
            Atom::var(symbol!("evaluator_test::large_scalar_x3")),
        ];
        // Build a contracted scalar tensor whose individual scalar inputs stay
        // below `NETWORK_SCALAR_ALIAS_MIN_BYTES` (no scalar aliases) while the
        // contracted scalar body exceeds `MONOMIAL_BASIS_MAX_COMPONENT_BYTES`
        // (64 KiB) and fits `MONOMIAL_BASIS_MAX_SCALAR_BYTES`.
        let metric = spenso::network::library::symbolic::ETS.metric;
        let mut rhs_terms = Vec::with_capacity(28);
        let mut expected_scalar_poly = Atom::Zero;
        for k in 0..28i64 {
            let mut p_terms = Vec::with_capacity(36);
            for b in 0..6i64 {
                for c in 0..6i64 {
                    let coeff = 1 + k + 2 * b + 3 * c;
                    p_terms.push(Atom::num(coeff) * xs[0].pow(k) * xs[1].pow(b) * xs[2].pow(c));
                }
            }
            let pk = Atom::sum(p_terms);
            let chunk_raw: Atom =
                &s1 * &pk + &s2 * (&pk + xs[3].pow(k + 1)) + &s3 * (&pk + 2 * xs[3].pow(k + 1));
            let chunk = chunk_raw.expand();
            assert!(
                chunk.as_view().get_byte_size() < NETWORK_SCALAR_ALIAS_MIN_BYTES,
                "chunk {k} bytes = {}",
                chunk.as_view().get_byte_size()
            );
            expected_scalar_poly += 4 * &chunk;
            let mu_k = function!(symbol!("spenso::mink"), 4, 200 + 2 * k);
            let nu_k = function!(symbol!("spenso::mink"), 4, 201 + 2 * k);
            rhs_terms
                .push(chunk * function!(metric, &mu_k, &nu_k) * function!(metric, &nu_k, &mu_k));
        }
        assert!(
            expected_scalar_poly.as_view().get_byte_size() > MONOMIAL_BASIS_MAX_COMPONENT_BYTES,
            "contracted scalar bytes = {}",
            expected_scalar_poly.as_view().get_byte_size()
        );
        let rhs = Atom::sum(rhs_terms);
        let def = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, s1.clone(), s2.clone(), s3.clone()),
                rhs,
                tags: vec![Atom::num(0)],
                args: vec![
                    Indeterminate::try_from(s1).unwrap(),
                    Indeterminate::try_from(s2).unwrap(),
                    Indeterminate::try_from(s3).unwrap(),
                ],
            })
            .unwrap(),
        );
        let mut root = Atom::Zero;
        for a in [-1i64, 1] {
            for b in [-1i64, 1] {
                for c in [-1i64, 1] {
                    root += Atom::num(a + 2 * b + 3 * c + 7) * function!(family, 0, a, b, c);
                }
            }
        }
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = xs.into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            &[root],
            &builder,
            &[def],
            &settings,
            symbol!("evaluator_test::large_scalar_mono_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        // Should decompose into 3 zero-argument monomial slices (s1, s2, s3), all inlined.
        assert_eq!(prepared.reps.len(), 3);
        assert!(prepared.reps.iter().all(|e| e.args.is_empty()));
        assert!(
            prepared
                .reps
                .iter()
                .all(|e| e.inlining == InliningPolicy::Always)
        );
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let xvs = [0.2f64, 0.3, 0.4, 0.5];
        let actual = scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
            &mut evaluator,
        )(&xvs.map(|v| Complex::new_re(F(v)))));
        let mut expected = 0.0;
        for a in [-1.0, 1.0] {
            for b in [-1.0, 1.0] {
                for c in [-1.0, 1.0] {
                    let mut sum_k = 0.0;
                    for k in 0..28i32 {
                        let mut pk_v = 0.0;
                        for bi in 0..6i32 {
                            for ci in 0..6i32 {
                                pk_v += (1 + k + 2 * bi + 3 * ci) as f64
                                    * xvs[0].powi(k)
                                    * xvs[1].powi(bi)
                                    * xvs[2].powi(ci);
                            }
                        }
                        let shift = xvs[3].powi(k + 1);
                        sum_k += 4.0 * (a * pk_v + b * (pk_v + shift) + c * (pk_v + 2.0 * shift));
                    }
                    expected += (a + 2.0 * b + 3.0 * c + 7.0) * sum_k;
                }
            }
        }
        assert!(
            (actual.re.0 - expected).abs() <= 1e-10 * expected.abs().max(1.0),
            "actual={}, expected={}",
            actual.re.0,
            expected
        );
    }

    #[test]
    fn formal_support_split_is_blocked_by_duplicate_calls_in_trace_arguments() {
        test_initialise().unwrap();
        let fixture = FormalSupportFixture::new();
        let head = symbol!("evaluator_test::formal_support_trace_dup_classes");
        let rows = [-1, 1, 2];
        let accepted = fixture.root(&rows, &rows);
        // `trace(...)` is a structural function whose arguments multiply, so two
        // calls of the same family in different arguments would collide on bridges.
        let dup_in_trace = trace!(fixture.call(1, 1), fixture.call(-1, 1));
        let root = &accepted + &dup_in_trace;
        let (atoms, definitions) = fixture.split(&root, NumeratorFamilySplit::FormalSupport, head);
        assert_eq!(definitions.len(), 1);
        assert_eq!(atoms, vec![root]);
    }

    #[test]
    fn tier2_bridge_split_declines_colliding_private_lorentz_index_across_families() {
        test_initialise().unwrap();
        let s = Atom::var(symbol!("evaluator_test::tier2_collision_s"));
        let x = Atom::var(symbol!("evaluator_test::tier2_collision_x"));
        let mink = |id: i64| function!(symbol!("spenso::mink"), 4, id);
        let bis = |id: i64| function!(symbol!("spenso::bis"), 4, id);
        let [b1, b2, b3, b4, b5, b6, b7, b8] = [501, 502, 503, 504, 505, 506, 507, 508].map(bis);
        let shared_mu = mink(510);
        let fam_sym = symbol!("evaluator_test::tier2_collision_fam");
        let make_def = |tag: i64, a1: Atom, a2: Atom, a3: Atom, a4: Atom, scale: i64| {
            let rhs = gamma_tensor(a1, a2, shared_mu.clone())
                * gamma_tensor(a3, a4, shared_mu.clone())
                * (&s + scale * &x);
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Never,
                    is_alias: false,
                    lhs: function!(fam_sym, tag, s.clone()),
                    rhs,
                    tags: vec![Atom::num(tag)],
                    args: vec![Indeterminate::try_from(s.clone()).unwrap()],
                })
                .unwrap(),
            )
        };
        // Both families have 4^4 = 256 > 64 open bispinor components and share
        // internal Lorentz index `shared_mu`.
        let defs = vec![
            make_def(0, b1.clone(), b2.clone(), b3.clone(), b4.clone(), 2),
            make_def(1, b5.clone(), b6.clone(), b7.clone(), b8.clone(), 3),
        ];
        // Close each family into `Tr(gamma^mu gamma_mu) = 16` so the scalar is non-zero.
        let bmetric = |a: &Atom, b: &Atom| function!(ETS.metric, a, b);
        let root = function!(fam_sym, 0, 1)
            * function!(fam_sym, 1, -1)
            * bmetric(&b2, &b3)
            * bmetric(&b4, &b1)
            * bmetric(&b6, &b7)
            * bmetric(&b8, &b5);
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();

        let mut catalog = FamilyCatalog::new(&defs).unwrap();
        family_prep::factor_disconnected_tensor_families(
            slice::from_ref(&root),
            &mut catalog,
            &(0..defs.len()).collect(),
            &builder,
            NumeratorFamilySplit::InterfaceSize,
            &FamilySymbols {
                split_factored: symbol!("evaluator_test::tier2_collision_split"),
                formal_support: symbol!("evaluator_test::tier2_collision_fs"),
                ..FamilySymbols::fresh()
            },
        )
        .unwrap();
        let split_defs = catalog.definitions();
        // Neither family should promote `shared_mu` into the caller product.
        assert_eq!(split_defs.len(), defs.len());

        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            std::slice::from_ref(&root),
            &builder,
            &defs,
            &settings,
            symbol!("evaluator_test::tier2_collision_scalar"),
            InliningPolicy::Never,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        // Each family contracts to `Tr(gamma^mu gamma_mu) = 16`, so expected is
        // `16 * (1 + 2 * 1.25) * 16 * (-1 + 3 * 1.25) = 256 * 3.5 * 2.75 = 2464`.
        let val = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
            Complex::new_re(F(1.25)),
        ]);
        let expected = 16.0 * (1.0 + 2.0 * 1.25) * 16.0 * (-1.0 + 3.0 * 1.25);
        assert!(
            (val.re.0 - expected).abs() < 1e-10 && val.im.0.abs() < 1e-10,
            "val={val}, expected={expected}"
        );
    }

    #[test]
    fn color_factoring_freshens_private_contractions_in_scalar_remainders() {
        test_initialise().unwrap();
        let c1 = parse_lit!(spenso::coad(8, 601));
        let c2 = parse_lit!(spenso::coad(8, 602));
        let c3 = parse_lit!(spenso::coad(8, 603));
        let m1 = parse_lit!(spenso::mink(4, 604));
        let m2 = parse_lit!(spenso::mink(4, 605));
        let m3 = parse_lit!(spenso::mink(4, 606));
        let color_id = function!(ETS.metric, &c1, &c2);
        let lorentz_loop = function!(ETS.metric, &m1, &m2)
            * function!(ETS.metric, &m2, &m3)
            * function!(ETS.metric, &m3, &m1);
        let fam_sym = symbol!("evaluator_test::color_scalar_rem_fam");
        let s = Atom::var(symbol!("evaluator_test::color_scalar_rem_s"));
        let def = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(fam_sym, 0, s.clone()),
                // Formal-free scalar remainder `g_{m1 m2} g^{m2 m3} g_{m3}^{m1} = 4`
                // owns private Lorentz indices `m1, m2, m3`.
                rhs: &color_id * &lorentz_loop,
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(s).unwrap()],
            })
            .unwrap(),
        );
        // Caller reuses `m1, m2, m3` in its own loop (`= 4`) and closes adjoint color
        // (`delta_{c1 c2} delta^{c2 c3} delta_{c3 c1} = 8`), so expected = 8 * 4 * 4 = 128.
        let root = function!(ETS.metric, &c2, &c3)
            * function!(ETS.metric, &c3, &c1)
            * &lorentz_loop
            * function!(fam_sym, 0, 1);
        let builder = ParamBuilder::new_empty();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families(
            std::slice::from_ref(&root),
            &builder,
            std::slice::from_ref(&def),
            &settings,
            symbol!("evaluator_test::color_scalar_rem_scalar"),
            InliningPolicy::Always,
        )
        .unwrap();
        let mut evaluator = GenericEvaluator::new_from_builder(
            atoms,
            &prepared,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();
        let val = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[]);
        assert!(
            (val.re.0 - 128.0).abs() < 1e-12 && val.im.0.abs() < 1e-12,
            "val={val}"
        );
    }

    #[test]
    fn real_param_export_preserves_complex_abs_and_real_sqrt() {
        test_initialise().unwrap();
        let r = Atom::var(symbol!("evaluator_test::real_abs_r"));
        let z = Atom::var(symbol!("evaluator_test::real_abs_z"));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.external_energies = [r.clone()].into_iter().collect();
        builder.pairs.polarizations = [z.clone()].into_iter().collect();
        let count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); count]];
        let r_idx = builder.pairs.external_energies.value_range.start;
        let z_idx = builder.pairs.polarizations.value_range.start;

        let expr = function!(Symbol::ABS, &z) + function!(Symbol::SQRT, &r);
        let settings = EvaluatorSettings::default();
        let mut evaluator = GenericEvaluator::new_from_builder(
            [expr],
            &builder,
            None,
            settings.optimization_settings(),
            &settings,
        )
        .unwrap();

        // Export C++ with inline ASM enabled and confirm `std::abs` does not strip
        // the imaginary part of the complex parameter `z`.
        let cpp_path = env::temp_dir().join(format!(
            "gammaloop_complex_abs_real_sqrt_{}.cpp",
            process::id()
        ));
        let export_settings =
            FrozenCompilationMode::Assembly(CompilationOptionsSnapshot::default())
                .export_settings();
        evaluator
            .f64_eager
            .export_cpp::<Complex<f64>>(&cpp_path, "complex_abs_real_sqrt", export_settings)
            .unwrap();
        let cpp = fs::read_to_string(&cpp_path).unwrap();
        let _ = fs::remove_file(&cpp_path);
        assert!(
            cpp.contains("std::abs("),
            "expected std::abs in exported C++:\n{cpp}"
        );
        assert!(
            !cpp.lines()
                .any(|line| line.contains("std::abs(") && line.contains(".real()")),
            "exported C++ stripped imaginary part of complex abs:\n{cpp}"
        );

        let mut inputs = vec![Complex::new_re(F(0.0)); count];
        inputs[r_idx] = Complex::new_re(F(9.0));
        inputs[z_idx] = Complex::new(F(3.0), F(4.0));
        let eager = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&inputs);
        assert!(
            (eager.re.0 - 8.0).abs() < 1e-12 && eager.im.0.abs() < 1e-12,
            "eager={eager}"
        );

        evaluator
            .activate_symjit(&CompilationOptionsSnapshot::default())
            .unwrap();
        let jit = <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&inputs);
        assert!(
            (jit.re.0 - 8.0).abs() < 1e-12 && jit.im.0.abs() < 1e-12,
            "jit={jit}"
        );
    }

    #[test]
    fn pi_eval() {
        let mut evaluator = GenericEvaluator::new_from_raw_params(
            [Atom::var(Symbol::PI)],
            &[],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &EvaluatorSettings::default(),
        )
        .unwrap();
        // The built-in constant must be created in the active numeric domain;
        // otherwise precision escalation merely pads an f64 approximation.
        let actual = <ArbPrec as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[]);
        let zero = F(ArbPrec::default());
        let expected = Complex::new_re(zero.PI());
        assert!((actual - expected).norm().re <= zero.epsilon());
    }
}
