use super::ExternalCompiledArtifact;
use bincode_trait_derive::{Decode, Encode};
use color_eyre::{Result, Section};
use eyre::{Context, eyre};
use idenso::{
    CookMode, CookSettings, IndexTooling,
    color::{ColorSimplifier, ColorSimplifySettings},
    dirac::GammaSimplifySettings,
    tensor::{SymbolicTensor, composition::validate_explicit_index_occurrences},
};
use itertools::Itertools;
use linnet::half_edge::{
    involution::{EdgeVec, Orientation},
    subgraph::{SubSetIter, SubSetLike, subset::SubSet},
    typed_vec::IndexLike,
};
use rayon::iter::{IntoParallelIterator, ParallelIterator};
use spenso::structure::{OrderedStructure, ScalarStructure};

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use spenso::{
    algebra::{
        algebraic_traits::{RefOne, RefZero},
        complex::{Complex, symbolica_traits::CompiledComplexEvaluatorSpenso},
    },
    iterators::IteratableTensor,
    network::{
        DEFAULT_EXACT_JOIN_LIMIT, ExecutionResult, MinIntermediateCost, MinResultRank,
        MinResultRankWith, PAIR_SCORE_ATOM_AWARE, PAIR_SCORE_ENTRY_AWARE,
        PAIR_SCORE_RESULT_RANK_ONLY, ScalarAliases, Sequential, SequentialExtract, SequentialRef,
        SmallestDegree,
        parsing::{
            AtomStructureExt, ParseSettings, SchoonschipExpansionMode, ShadowedStructure,
            ShorthandParsing, StrictTensorFilter,
        },
        store::TensorScalarStoreMapping,
        tags::SPENSO_TAG,
    },
    shadowing::{
        ANTISYM, CYCLIC, Collectable, SYM,
        symbolica_utils::{LogPrint, SpensoPrintSettings},
    },
    structure::{
        CanonicalLayout, Canonicalized, IndexedStructure, TensorStructure,
        abstract_index::AIND_SYMBOLS,
        concrete_index::{DualConciousExpandedIndex, DualConciousIndex, FlatIndex},
        representation::{LibraryRep, RepName},
        slot::{IsAbstractSlot, Slot},
    },
    tensors::{
        data::{DataTensor, SparseTensor, StorageTensor},
        parametric::ParamTensor,
    },
};
use std::iter;
use std::mem;
use std::ops::Neg;
use std::path::Path;
use std::time::Instant;
use std::{
    collections::{BTreeSet, HashMap, HashSet},
    ops::Deref,
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};
use symbolica::atom::representation::FunView;
use symbolica::coefficient::CoefficientView;
use symbolica::evaluate::Slot::{Const, Out, Param, Temp};
use symbolica::evaluate::{
    ComplexEvaluatorSettings, EvaluatorComposer, ExportedInstructions, InliningPolicy, Instruction,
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
    numerator::{ParsingNet, aind::Aind, symbolica_ext::NumeratorAtomExt},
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
        hyperdual_utils::{DualOrNot, new_constant, new_from_values},
    },
};

type ParsingTensorMap<'a> = dyn Fn(ParamTensor<ShadowedStructure<Aind>>) -> Result<ParamTensor<ShadowedStructure<Aind>>>
    + 'a;

use super::{
    ParamBuilder,
    param_builder::{ThresholdParams, UpdateAndGetParams},
};

mod family_cache;

use ValueSign::{NonNegative, Pending, Real, Unknown};
pub(crate) use family_cache::PreparedNumeratorFamilyCache;
use family_cache::{FormalBinding, PreparedFamily, RegisteredFamilies};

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

/// What is known about the sign of an evaluator value, from most to least
/// precise. `Pending` is the identity of [`ValueSign::join`]: a call result
/// not analysed yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum ValueSign {
    Pending,
    NonNegative,
    Real,
    Unknown,
}

impl ValueSign {
    fn join(self, other: Self) -> Self {
        self.max(other)
    }
}

/// Proves that the square roots of an evaluator take non-negative real
/// arguments. With `sqrt_real`, Symbolica compiles every square root of a
/// real argument as a real square root, so a negative argument, such as a
/// real model parameter later updated to a negative value, would evaluate to
/// NaN instead of to an imaginary root.
///
/// Symbolica allocates temporaries in instruction order and joins branch
/// results explicitly, so one pass in instruction order sees, at every read,
/// the value written last on the executed path. Sub-evaluator inputs join
/// the facts of all their call sites and are reanalysed until no fact grows.
struct SquareRootSigns<'a> {
    programs: Vec<&'a RationalProgram>,
    bodies: HashMap<(Symbol, &'a [Atom]), usize>,
    inputs: Vec<Vec<ValueSign>>,
    results: Vec<ValueSign>,
    analysed: Vec<bool>,
    callers: Vec<HashSet<usize>>,
}

impl<'a> SquareRootSigns<'a> {
    /// Whether every square root of `root` and of its sub-evaluators has a
    /// non-negative argument when the `real_params` inputs are real.
    fn are_real(root: &'a RationalProgram, real_params: &[usize]) -> bool {
        let mut analysis = Self {
            programs: vec![root],
            bodies: HashMap::new(),
            inputs: vec![vec![ValueSign::Unknown; root.input_count]],
            results: vec![ValueSign::Pending],
            analysed: vec![false],
            callers: vec![HashSet::new()],
        };
        for input in real_params {
            if let Some(sign) = analysis.inputs[0].get_mut(*input) {
                *sign = ValueSign::Real;
            }
        }
        analysis.collect_bodies(root);
        let mut pending = std::collections::VecDeque::from([0]);
        let mut queued = vec![false; analysis.programs.len()];
        queued[0] = true;
        while let Some(program) = pending.pop_front() {
            queued[program] = false;
            analysis.analysed[program] = true;
            let mut grown = Vec::new();
            let (outputs, _) = analysis.pass(program, |analysis, body, arguments| {
                analysis.callers[body].insert(program);
                let inputs = &mut analysis.inputs[body];
                let before = inputs.clone();
                for (input, argument) in inputs.iter_mut().zip(arguments) {
                    *input = input.join(*argument);
                }
                if *inputs != before || !analysis.analysed[body] {
                    grown.push(body);
                }
            });
            if program != 0 {
                let result = analysis.results[program].join(outputs);
                if result != analysis.results[program] {
                    analysis.results[program] = result;
                    grown.extend(analysis.callers[program].iter().copied());
                }
            }
            for program in grown {
                if !queued[program] {
                    queued[program] = true;
                    pending.push_back(program);
                }
            }
        }
        (0..analysis.programs.len()).all(|program| analysis.pass(program, |_, _, _| {}).1)
    }

    fn collect_bodies(&mut self, program: &'a RationalProgram) {
        for body in &program.sub_evaluators {
            let key = (body.symbol, body.tags.as_slice());
            if self.bodies.contains_key(&key) {
                continue;
            }
            self.bodies.insert(key, self.programs.len());
            self.programs.push(&body.instructions);
            self.inputs
                .push(vec![ValueSign::Pending; body.instructions.input_count]);
            self.results.push(ValueSign::Pending);
            self.analysed.push(false);
            self.callers.push(HashSet::new());
            self.collect_bodies(&body.instructions);
        }
    }

    /// Run `program` once with the current facts. Returns the join of its
    /// outputs and whether each of its square roots has a non-negative argument.
    fn pass(
        &mut self,
        program: usize,
        mut call: impl FnMut(&mut Self, usize, &[ValueSign]),
    ) -> (ValueSign, bool) {
        let code = self.programs[program];
        let mut temporaries = vec![Pending; code.temporary_count];
        let mut outputs = vec![Pending; code.output_count];
        let mut real_roots = true;
        for instruction in &code.instructions {
            let sign = |slot: &symbolica::evaluate::Slot| match *slot {
                Param(index) => self.inputs[program][index],
                Const(index) => {
                    let constant = &code.constants[index];
                    if code
                        .constant_functions
                        .iter()
                        .any(|function| function.index == index)
                        || !constant.im.is_zero()
                    {
                        Unknown
                    } else if constant.re.is_negative() {
                        Real
                    } else {
                        NonNegative
                    }
                }
                Temp(index) => temporaries[index],
                Out(index) => outputs[index],
            };
            let (output, value) = match instruction {
                Instruction::Add(output, arguments, _) => (
                    output,
                    arguments.iter().map(sign).fold(NonNegative, |sum, sign| {
                        if sum == Pending || sign == Pending {
                            Pending
                        } else {
                            sum.join(sign)
                        }
                    }),
                ),
                Instruction::Mul(output, arguments, _) => {
                    let signs = arguments.iter().map(sign).collect_vec();
                    let value = if signs.contains(&Pending) {
                        Pending
                    } else if signs.contains(&Unknown) {
                        Unknown
                    } else if arguments
                        .iter()
                        .zip(&signs)
                        .filter(|(_, sign)| **sign == Real)
                        .counts_by(|(slot, _)| *slot)
                        .values()
                        .all(|count| count % 2 == 0)
                    {
                        // Real factors that appear an even number of times.
                        NonNegative
                    } else {
                        Real
                    };
                    (output, value)
                }
                Instruction::Pow(output, base, exponent, _) => (
                    output,
                    match sign(base) {
                        Real if exponent % 2 == 0 => NonNegative,
                        sign => sign,
                    },
                ),
                Instruction::Powf(output, ..) => (output, Unknown),
                Instruction::Fun(output, function, _) => {
                    let (symbol, tags, arguments) = &**function;
                    let arguments = arguments.iter().map(sign).collect_vec();
                    if let Some(&body) = self.bodies.get(&(*symbol, tags.as_slice())) {
                        call(self, body, &arguments);
                        (output, self.results[body])
                    } else {
                        let argument = match arguments.as_slice() {
                            [argument] if tags.is_empty() => *argument,
                            _ => Unknown,
                        };
                        if *symbol == Symbol::SQRT {
                            real_roots &= argument == NonNegative;
                        }
                        let value = if argument == Pending {
                            Pending
                        } else if *symbol == Symbol::ABS
                            || (*symbol == Symbol::SQRT && argument == NonNegative)
                            || (*symbol == Symbol::EXP && argument <= Real)
                        {
                            NonNegative
                        } else if (*symbol == Symbol::SIN || *symbol == Symbol::COS)
                            && argument <= Real
                        {
                            Real
                        } else if *symbol == Symbol::CONJ {
                            argument
                        } else {
                            Unknown
                        };
                        (output, value)
                    }
                }
                Instruction::Assign(output, argument) => (output, sign(argument)),
                Instruction::Join(output, _, yes, no) => (output, sign(yes).join(sign(no))),
                Instruction::IfElse(..) | Instruction::Goto(_) | Instruction::Label(_) => {
                    continue;
                }
            };
            match *output {
                Temp(index) => temporaries[index] = value,
                Out(index) => outputs[index] = value,
                Param(_) | Const(_) => {}
            }
        }
        (
            outputs.into_iter().fold(Pending, ValueSign::join),
            real_roots,
        )
    }
}

// The reference switch and counters exist only in native unit-test binaries.
// Both modes execute this same lowering pipeline; the reference mode recomputes
// the existing pure scalar collection for every component.
#[cfg(test)]
thread_local! {
    static COMPONENT_COLLECTION_TEST_STATE: std::cell::RefCell<Option<(bool, [usize; 3])>> =
        const { std::cell::RefCell::new(None) };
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
    /// Whether each runtime orientation channel can be nonzero. Empty when unknown.
    reachable_residue_maps: Vec<bool>,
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

    /// Residue-map IDs whose selection can leave a nonzero prepared scalar, or
    /// `None` when any ID can. Exact on selector structure: `sigma(k)` gives
    /// `{k}`, zero gives `{}`, sums unite, products intersect and positive
    /// integer powers and alias handles take the support of their base or body.
    /// Every other node is conservatively universal.
    fn residue_map_support<'a>(atom: &'a AliasedAtom) -> Option<BTreeSet<usize>> {
        type Memo = HashMap<Vec<u8>, Option<BTreeSet<usize>>>;
        fn support<'a>(
            view: AtomView<'a>,
            alias: &dyn Fn(&[u8]) -> Option<&'a Atom>,
            memo: &mut Memo,
            visiting: &mut HashSet<Vec<u8>>,
        ) -> Option<BTreeSet<usize>> {
            if let Some(body) = alias(view.get_data()) {
                let key = view.get_data().to_vec();
                if let Some(known) = memo.get(&key) {
                    return known.clone();
                }
                if !visiting.insert(key.clone()) {
                    return None;
                }
                let result = support(body.as_view(), alias, memo, visiting);
                visiting.remove(&key);
                memo.insert(key, result.clone());
                return result;
            }
            match view {
                AtomView::Num(_) if view.is_zero() => Some(BTreeSet::new()),
                AtomView::Fun(selector)
                    if selector.get_symbol() == OrientationID::symbol()
                        && selector.get_nargs() == 1 =>
                {
                    let id = selector.iter().next().unwrap();
                    usize::try_from(i64::try_from(id).ok()?)
                        .ok()
                        .map(|id| BTreeSet::from([id]))
                }
                AtomView::Add(sum) => sum.iter().try_fold(BTreeSet::new(), |mut acc, term| {
                    acc.extend(support(term, alias, memo, visiting)?);
                    Some(acc)
                }),
                AtomView::Mul(product) => product.iter().fold(None, |acc, factor| {
                    match (acc, support(factor, alias, memo, visiting)) {
                        (None, factor) => factor,
                        (acc, None) => acc,
                        (Some(acc), Some(factor)) => {
                            Some(acc.intersection(&factor).copied().collect())
                        }
                    }
                }),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    match i64::try_from(exponent) {
                        Ok(exponent) if exponent > 0 => support(base, alias, memo, visiting),
                        _ => None,
                    }
                }
                _ => None,
            }
        }
        let aliases = atom.get_aliases();
        let max_handle_bytes = aliases
            .keys()
            .map(|handle| handle.as_view().get_data().len())
            .max()
            .unwrap_or(0);
        let alias = |data: &[u8]| -> Option<&'a Atom> {
            (data.len() <= max_handle_bytes)
                .then(|| aliases.get(data))
                .flatten()
        };
        support(
            atom.get_root().as_view(),
            &alias,
            &mut Memo::new(),
            &mut HashSet::new(),
        )
    }

    fn reaches(support: &Option<BTreeSet<usize>>, production_id: OrientationID) -> bool {
        support
            .as_ref()
            .is_none_or(|support| support.contains(&production_id.0))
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
                // Residue maps outside the exact support select to zero.
                let support = Self::residue_map_support(atom);
                for (orientation, production_id) in orientations
                    .iter()
                    .zip(production_orientation_ids)
                    .filter(|(_, production_id)| Self::reaches(&support, **production_id))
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
        let mut skipped_residue_maps = 0;
        let sum = atoms
            .iter()
            .map(|atom| {
                // Skip residue maps outside the exact support, then add all
                // selected roots at once instead of re-normalizing and copying
                // the alias map once per orientation.
                let support = Self::residue_map_support(atom);
                let selected = orientations
                    .iter()
                    .zip(production_orientation_ids)
                    .filter(|(_, production_id)| {
                        let reached = Self::reaches(&support, **production_id);
                        skipped_residue_maps += usize::from(!reached);
                        reached
                    })
                    .map(|(orientation, production_id)| {
                        Self::select_orientation(atom, orientation, *production_id)
                    })
                    .collect::<Vec<_>>();
                let mut summed =
                    AliasedAtom::from(Atom::sum(selected.iter().map(AliasedAtom::get_root)));
                for selected in selected {
                    let (_, aliases) = selected.into_inner_with_aliases();
                    selected_alias_bodies += aliases.len();
                    for (alias, body) in aliases {
                        // Scoped handles are unique per residue map; equal
                        // bodies are shared and conflicting ones panic.
                        summed.register_alias(alias, body);
                    }
                }
                summed
            })
            .collect::<Vec<_>>();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_summed_orientation_selection_done",
            atom_count = atoms.len(), orientation_count = orientations.len(),
            skipped_residue_maps,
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

    fn new_explicit_sum_with_timings_and_cache<A: AtomCore>(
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

    /// [`Self::from_integrand_with_timings`] sharing closed numerator families
    /// with the other stacks of one graph through `family_cache`.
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
            false,
            |net, scalar_aliases, term_index, layout| {
                eyre::ensure!(
                    layout.order() == 0,
                    "scalar evaluator input retains {} tensor ports",
                    layout.order(),
                );
                let root = match net.result_scalar()? {
                    ExecutionResult::One => Atom::num(1),
                    ExecutionResult::Zero => Atom::Zero,
                    ExecutionResult::Val(value) => value.into_owned(),
                }
                .collect_compact_factors();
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
                        map(body.collect_compact_factors())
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
        factor_summands: bool,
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
        // Summands of a closed family body repeat scalar brackets and vertex
        // projector sums. Contracting them once per product keeps the scalar
        // components compact.
        let factored = factor_summands
            .then(|| factor_family_summands(network_input.expression()))
            .flatten();
        let network_input = match factored {
            Some(factored) => network_input.with_produced_expression(factored)?,
            None => network_input,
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

    /// Close products of shared tensor bodies before enumerating their components.
    /// Each joint body keeps fresh formals per call occurrence and is reused across
    /// physical argument rows. Only residue sums over opaque calls are collected;
    /// scalar weights and factorized numerator sums retain their boundaries.
    fn combine_numerator_families<A: AtomCore>(
        atoms: &[A],
        definitions: &[Arc<NumeratorDefinition>],
        param_builder: &ParamBuilder,
        families: &HashMap<(Symbol, Vec<Atom>), usize>,
        tag_counts: &HashMap<Symbol, usize>,
        symbols: (Symbol, Symbol, Symbol),
        joint_index_prefix: &str,
    ) -> Result<(Vec<Atom>, Vec<Arc<NumeratorDefinition>>)> {
        let (joint_symbol, argument_symbol, shadow_symbol) = symbols;
        // Renaming a formal hidden inside a parameter alias would lose its
        // lexical binding. Leave those families at the existing open interface.
        let interfaces = definitions
            .iter()
            .map(|definition| {
                let captured = definition.args.iter().any(|formal| {
                    let formal = Atom::from(formal.clone());
                    param_builder
                        .reps
                        .iter()
                        .any(|entry| entry.rhs.contains(&formal))
                });
                // Strict admission gives every retained external axis an index,
                // including a zero body. Keep the declared logical order here.
                let slots = definition
                    .rhs
                    .structure()
                    .logical_slots()
                    .into_iter()
                    .map(|slot| slot.to_atom())
                    .collect::<Vec<_>>();
                let mut parameterized_slot = slots.iter().any(|slot| {
                    definition
                        .args
                        .iter()
                        .any(|formal| slot.contains(Atom::from(formal.clone())))
                });
                definition.rhs.expression().visitor(&mut |part| {
                    if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                        parameterized_slot |= definition
                            .args
                            .iter()
                            .any(|formal| part.contains(Atom::from(formal.clone())));
                    }
                    !parameterized_slot
                });
                // Row-dependent ports must be bound before contracting families.
                // Joint formals describe scalar energies, not tensor interfaces.
                if captured || parameterized_slot {
                    return None;
                }
                Some(slots)
            })
            .collect::<Vec<_>>();
        let family_call = |view: AtomView<'_>| {
            let AtomView::Fun(call) = view else {
                return None;
            };
            let &tag_count = tag_counts.get(&call.get_symbol())?;
            let tags = call.iter().take(tag_count).map(|a| a.to_owned()).collect();
            let &family = families.get(&(call.get_symbol(), tags))?;
            (interfaces[family].is_some()
                && call.get_nargs() == tag_count + definitions[family].args.len())
            .then(|| {
                (
                    family,
                    call.iter()
                        .skip(tag_count)
                        .map(|a| a.to_owned())
                        .collect::<Vec<_>>(),
                )
            })
        };
        let has_family =
            |view: AtomView<'_>| tag_counts.keys().any(|head| view.contains_symbol(*head));
        let structural_function = |view: AtomView<'_>| {
            view.is_tensorial(StrictTensorFilter::Tagged)
                || matches!(view, AtomView::Fun(fun)
                    if [*SYM, *ANTISYM, *CYCLIC].contains(&fun.get_symbol()))
        };
        // Infer closure from small interface shadows, never by copying a body
        // into every physical residue row. Functions keep their argument scope.
        let dangling = |view: AtomView<'_>| {
            let mut valid = true;
            let shadow = view.replace_map(|part, _, out| {
                if let Some((family, _)) = family_call(part) {
                    **out = FunctionBuilder::new(shadow_symbol)
                        .add_arg(family)
                        .add_args(interfaces[family].as_ref().unwrap())
                        .finish();
                } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                    && !structural_function(part)
                {
                    valid &= !has_family(part);
                    out.set_from_view(&part);
                }
            });
            valid.then(|| shadow.list_dangling::<Aind>().ok()).flatten()
        };
        let mut combined = Vec::<Arc<NumeratorDefinition>>::new();
        let mut cached = HashMap::<Atom, Option<usize>>::new();
        let mut combination_error = None;
        let mut join = |core: AtomView<'_>| -> Atom {
            let mut calls = Vec::new();
            core.visitor(&mut |part| {
                if let Some((family, arguments)) = family_call(part) {
                    calls.push((family, arguments, calls.len()));
                    false
                } else {
                    !matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                        || structural_function(part)
                }
            });
            if calls.is_empty() {
                return core.to_owned();
            }
            // Physical arguments can reorder a commutative product. Bind in
            // family order, while retaining each occurrence's literal context.
            calls.sort_by_key(|(family, _, _)| *family);
            let mut positions = vec![0; calls.len()];
            for (position, (_, _, original)) in calls.iter().enumerate() {
                positions[*original] = position;
            }
            let mut occurrence = 0;
            let skeleton = core.replace_map(|part, _, out| {
                if let Some((family, _)) = family_call(part) {
                    **out = function!(joint_symbol, family, positions[occurrence]);
                    occurrence += 1;
                } else if matches!(part, AtomView::Fun(_) | AtomView::Pow(_))
                    && !structural_function(part)
                {
                    out.set_from_view(&part);
                }
            });
            let index = *cached.entry(skeleton.clone()).or_insert_with(|| {
                // Do not materialize disconnected open outer products: a joint
                // body must remove the entire finite component interface.
                if !dangling(core).is_some_and(|slots| slots.is_empty()) {
                    return None;
                }
                let index = combined.len();
                let mut formals = Vec::new();
                let mut bodies = Vec::new();
                // Inputs may already use a generated name. Skipping every
                // symbol of the caller and member bodies keeps the numbering
                // a function of the inputs alone, so equal bodies stay equal.
                let mut used = core.get_all_symbols(true);
                for (family, _, _) in &calls {
                    used.extend(definitions[*family].rhs.expression().get_all_symbols(true));
                }
                let mut private_count = 0usize;
                for (occurrence, (family, _, _)) in calls.iter().enumerate() {
                    let family = *family;
                    let definition = &definitions[family];
                    let arguments = (0..definition.args.len())
                        .map(|position| function!(argument_symbol, index, occurrence, position))
                        .collect::<Vec<_>>();
                    // Each occurrence owns private contractions; only its free
                    // ports can connect it to other factors in this template.
                    let interface = interfaces[family].as_ref().unwrap();
                    let mut private_indices = HashMap::new();
                    let body = definition.rhs.expression().replace_map(|part, _, output| {
                        if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
                            if !interface.contains(&part.to_owned()) {
                                // Contraction removes private indices, so their
                                // names need only be distinct within this body
                                // and from every other index.
                                let fresh =
                                    private_indices.entry(slot.aind()).or_insert_with(|| {
                                        loop {
                                            let name =
                                                format!("{joint_index_prefix}_{private_count}");
                                            private_count += 1;
                                            let symbol = symbol!(&name);
                                            if used.insert(symbol) {
                                                break Atom::var(symbol);
                                            }
                                        }
                                    });
                                **output = slot.rep().to_symbolic([fresh.clone()]);
                            } else {
                                // A dual slot owns its inner representation;
                                // do not revisit that as a separate base slot.
                                output.set_from_view(&part);
                            }
                        } else if let AtomView::Fun(function) = part
                            && !part.is_tensorial(StrictTensorFilter::Tagged)
                            && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
                        {
                            // Scalar function payloads are opaque to the
                            // tensor interface, including parameter aliases.
                            output.set_from_view(&part);
                        }
                    });

                    bodies.push(
                        body.replace_multiple(
                            definition
                                .args
                                .iter()
                                .cloned()
                                .map(Atom::from)
                                .zip(&arguments)
                                .map(|(formal, argument)| {
                                    Replacement::new(formal.to_pattern(), argument.clone())
                                }),
                        ),
                    );
                    formals.extend(arguments);
                }
                let rhs = skeleton.replace_map(|part, _, out| {
                    if let AtomView::Fun(call) = part
                        && call.get_symbol() == joint_symbol
                    {
                        let position = usize::try_from(call.iter().nth(1).unwrap()).unwrap();
                        **out = bodies[position].clone();
                    }
                });
                // A body may already own a chain/trace binder. Inserting that
                // body inside another binder would change the shared in/out scope;
                // leave such calls at their existing tensor interface instead.
                if rhs.validate_chain_like_nesting().is_err() {
                    return None;
                }
                // The endpoint plan above established a closed joint body;
                // its private index allocation cannot create a free port.
                let rhs = match SymbolicTensor::from_produced_indexed_parts(
                    rhs,
                    IndexedStructure::identity(OrderedStructure::scalar_structure()),
                ) {
                    Ok(tensor) => tensor,
                    Err(error) => {
                        combination_error = Some(error);
                        return None;
                    }
                };
                combined.push(Arc::new(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: FunctionBuilder::new(joint_symbol)
                        .add_arg(index)
                        .add_args(&formals)
                        .finish(),
                    rhs,
                    args: formals
                        .into_iter()
                        .map(|arg| Indeterminate::try_from(arg).unwrap())
                        .collect(),
                    tags: vec![Atom::num(index)],
                }));
                Some(index)
            });
            match index {
                Some(index) => FunctionBuilder::new(joint_symbol)
                    .add_arg(index)
                    .add_args(calls.into_iter().flat_map(|(_, arguments, _)| arguments))
                    .finish(),
                None => core.to_owned(),
            }
        };
        let mut prepare_scope = |root: AtomView<'_>| {
            // Collect only the explicit sum over family calls. Complete tensor
            // numerator sums stay opaque, as do independent scalar sums and all
            // function/power scopes. Scalar weights are restored outside the
            // callback by the existing collector, never put in the function map.
            let collected = root.collect_with_map(|part| match part {
                AtomView::Fun(_) | AtomView::Pow(_) => true,
                AtomView::Add(_) => {
                    !has_family(part)
                        || (part != root && dangling(part).is_none_or(|slots| slots.is_empty()))
                }
                _ => false,
            });
            collected
                .into_inner()
                .map_collects(|wrapped, _, out| {
                    let core = wrapped.as_fun_view().unwrap().iter().next().unwrap();
                    let factors = match core {
                        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                        _ => vec![core],
                    };
                    let mut open = Vec::new();
                    let mut remaining = Vec::new();
                    for factor in factors {
                        let mut eligible = !matches!(factor, AtomView::Pow(_))
                            && (family_call(factor).is_some()
                                || factor.is_tensorial(StrictTensorFilter::Tagged));
                        factor.visitor(&mut |part| {
                            eligible &= match part {
                                AtomView::Pow(power) => {
                                    i64::try_from(power.get_base_exp().1)
                                        .is_ok_and(|exponent| exponent >= 0)
                                        && !has_family(part)
                                }
                                AtomView::Fun(fun) => {
                                    ![
                                        OrientationID::symbol(),
                                        GS.theta,
                                        GS.orientation_delta,
                                        Symbol::IF,
                                    ]
                                    .contains(&fun.get_symbol())
                                        && (!tag_counts.contains_key(&fun.get_symbol())
                                            || family_call(part).is_some())
                                }
                                _ => true,
                            };
                            eligible && family_call(part).is_none()
                        });
                        // Keep an already closed family sum separate from
                        // the surrounding tensor contractions.
                        eligible &= !matches!(factor, AtomView::Add(_)) || !has_family(factor);
                        if !eligible {
                            remaining.push(factor.to_owned());
                        } else if dangling(factor).is_some_and(|slots| slots.is_empty()) {
                            remaining.push(if family_call(factor).is_some() {
                                factor.to_owned()
                            } else {
                                join(factor)
                            });
                        } else {
                            open.push(factor);
                        }
                    }
                    if !open.is_empty() {
                        remaining.push(join(Atom::product(open).as_view()));
                    }
                    **out = Atom::product(remaining);
                })
                .unwrap_collect()
        };
        let atoms = atoms
            .iter()
            .map(|atom| {
                let root = atom.as_atom_view();
                let mut scopes = vec![root.to_owned()];
                root.visitor(&mut |part| {
                    if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                        return false;
                    }
                    if part != root
                        && matches!(part, AtomView::Add(_))
                        && has_family(part)
                        && dangling(part).is_some_and(|slots| slots.is_empty())
                    {
                        scopes.push(part.to_owned());
                    }
                    true
                });
                // Prepare closed sums independently, from the inside out. They stay
                // opaque in their parent product, but their own residue rows still
                // reuse closed bodies. A scoped worklist preserves function/power
                // barriers that an unrestricted bottom-up traversal would cross.
                let mut prepared = HashMap::<Atom, Atom>::new();
                for scope in scopes.into_iter().rev() {
                    if prepared.contains_key(&scope) {
                        continue;
                    }
                    let inner = scope.replace_map(|part, _, out| {
                        if matches!(part, AtomView::Fun(_) | AtomView::Pow(_)) {
                            out.set_from_view(&part);
                        } else if let Some(replacement) = prepared.get(part.get_data()) {
                            **out = replacement.clone();
                        }
                    });
                    prepared.insert(scope, prepare_scope(inner.as_view()));
                }
                prepared.remove(root.get_data()).unwrap()
            })
            .collect();
        if let Some(error) = combination_error {
            return Err(eyre!(error).wrap_err("while composing shared numerator tensors"));
        }
        Ok((atoms, combined))
    }

    /// [`Self::preprocess_numerator_families_with_cache`] without a family cache.
    #[cfg(test)]
    fn preprocess_numerator_families<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        Self::preprocess_numerator_families_with_cache(
            atoms,
            param_builder,
            definitions,
            settings,
            alias_symbol,
            inlining,
            None,
        )
    }

    /// Contract each shared numerator body once, then expose only its scalar
    /// components to the evaluator. Formal branch coefficients remain arguments
    /// of both component functions and the scalar aliases they retain.
    ///
    /// With `family_cache`, a closed family whose formals no alias captures is
    /// taken from the cache when another stack of the same graph has already
    /// lowered an equal body; the families lowered here are stored for others.
    fn preprocess_numerator_families_with_cache<A: AtomCore>(
        atoms: &[A],
        param_builder: &ParamBuilder,
        definitions: &[Arc<NumeratorDefinition>],
        settings: &EvaluatorSettings,
        alias_symbol: Symbol,
        inlining: InliningPolicy,
        mut family_cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> Result<(Vec<AliasedAtom>, ParamBuilder)> {
        let mut builder = param_builder.clone();
        if definitions.is_empty() {
            let atoms = atoms
                .iter()
                .enumerate()
                .map(|(index, atom)| {
                    Self::preprocess_atom(atom, index, settings, alias_symbol, None)
                })
                .collect::<Result<_>>()?;
            return Ok((atoms, builder));
        }
        let family_preparation_started = std::time::Instant::now();
        let (
            shadow_symbol,
            component_symbol,
            coefficient_symbol,
            joint_symbol,
            argument_symbol,
            joint_index_prefix,
        ) = loop {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.fetch_add(1, Ordering::Relaxed);
            let names = [
                format!("gammalooprs::numerator_tensor_{scope}"),
                format!("gammalooprs::numerator_component_{scope}"),
                format!("gammalooprs::numerator_coefficient_{scope}"),
                format!("gammalooprs::numerator_joint_{scope}"),
                format!("gammalooprs::numerator_joint_argument_{scope}"),
                format!("gammalooprs::numerator_joint_index_{scope}"),
            ];
            if names
                .iter()
                .all(|name| get_symbol!(name.as_str()).is_none())
            {
                break (
                    SPENSO_TAG.tensor_symbol(&names[0]),
                    symbol!(&names[1]),
                    symbol!(&names[2]),
                    symbol!(&names[3]),
                    symbol!(&names[4]; Scalar),
                    names[5].clone(),
                );
            }
        };
        // Joint bodies lowered through the cache must name their private
        // indices alike in every stack that shares it.
        let joint_index_prefix = family_cache.as_deref().map_or(joint_index_prefix, |cache| {
            cache.joint_index_prefix().to_owned()
        });
        // Validate the flat physical family catalog before selecting bodies.
        // Unused Taylor coefficients need no tensor contraction, but malformed
        // signatures and conflicting definitions must remain errors.
        let mut families: HashMap<(Symbol, Vec<Atom>), usize> = HashMap::new();
        let mut tag_counts = HashMap::new();
        for (family_index, definition) in definitions.iter().enumerate() {
            let head = definition
                .lhs
                .as_fun_view()
                .ok_or_else(|| eyre!("shared numerator definition requires a function call"))?
                .get_symbol();
            if let Some(tag_count) = tag_counts.insert(head, definition.tags.len())
                && tag_count != definition.tags.len()
            {
                return Err(eyre!("inconsistent shared numerator tag count"));
            }
            if let Some(previous) = families.get(&(head, definition.tags.clone())) {
                if definitions[*previous] != *definition {
                    return Err(eyre!("conflicting shared numerator definitions"));
                }
                continue;
            }
            families.insert((head, definition.tags.clone()), family_index);
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            if definition.lhs
                != FunctionBuilder::new(head)
                    .add_args(&definition.tags)
                    .add_args(&formal_args)
                    .finish()
            {
                return Err(eyre!(
                    "shared numerator tags and formal arguments do not match its call"
                ));
            }
            if formal_args.iter().collect::<HashSet<_>>().len() != formal_args.len() {
                return Err(eyre!("shared numerator formal arguments must be distinct"));
            }
        }
        if definitions.iter().any(|definition| {
            tag_counts
                .keys()
                .any(|head| definition.rhs.expression().contains_symbol(*head))
        }) {
            return Err(eyre!("nested shared numerator families are unsupported"));
        }
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let atoms = atoms
            .iter()
            .map(|atom| cooking.try_cook(atom.as_atom_view()))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let combination_started = std::time::Instant::now();
        let (atoms, combined) = Self::combine_numerator_families(
            &atoms,
            definitions,
            param_builder,
            &families,
            &tag_counts,
            (joint_symbol, argument_symbol, shadow_symbol),
            &joint_index_prefix,
        )?;
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_families_combined",
            elapsed_ms = combination_started.elapsed().as_secs_f64() * 1000.0,
            supplied_families = definitions.len(), combined_families = combined.len(),
            "Combined closed numerator tensor families"
        );
        let mut definitions = definitions.to_vec();
        for entry in combined {
            families.insert((joint_symbol, entry.tags.clone()), definitions.len());
            tag_counts.insert(joint_symbol, entry.tags.len());
            definitions.push(entry);
        }
        let mut referenced = HashSet::new();
        let mut reference_error = None;
        for atom in &atoms {
            atom.as_atom_view().visitor(&mut |view| {
                let AtomView::Fun(call) = view else {
                    return true;
                };
                let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                    return true;
                };
                let tags = call
                    .iter()
                    .take(tag_count)
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>();
                let Some(&index) = families.get(&(call.get_symbol(), tags)) else {
                    reference_error = Some("unknown shared numerator family tags");
                    return false;
                };
                if call.get_nargs() != tag_count + definitions[index].args.len() {
                    reference_error = Some("invalid shared numerator family argument count");
                    return false;
                }
                referenced.insert(index);
                true
            });
        }
        if let Some(error) = reference_error {
            return Err(eyre!(error));
        }
        // Family definitions are flat. Calls hidden inside existing parameter
        // functions cannot be lowered through the outer tensor interface.
        if param_builder.reps.iter().any(|entry| {
            tag_counts
                .keys()
                .any(|head| entry.rhs.contains_symbol(*head))
        }) {
            return Err(eyre!(
                "shared numerator calls inside parameter functions are unsupported"
            ));
        }
        // This catalog belongs to this lowering operation. An omitted sparse
        // component is zero only for a known family and a valid component index.
        // Each populated component keeps only its required backend arguments;
        // incoming physical family calls retain their complete signature.
        type FamilyComponents = (Vec<(usize, bool)>, HashMap<Atom, Vec<usize>>, usize);
        let mut components = HashMap::<(usize, usize), FamilyComponents>::new();
        let mut shadows = HashMap::new();
        let mut generated = Vec::new();
        let mut registered_families = RegisteredFamilies::default();
        let cache_hits_before = family_cache.as_ref().map_or(0, |cache| cache.hits());
        let cache_misses_before = family_cache.as_ref().map_or(0, |cache| cache.misses());
        let mut component_collection_requests = 0usize;
        let mut component_collection_cache_hits = 0usize;
        let mut component_collection_unique_inputs = 0usize;
        #[cfg(test)]
        let collection_cache_enabled = COMPONENT_COLLECTION_TEST_STATE
            .with(|state| state.borrow().as_ref().is_none_or(|(enabled, _)| *enabled));
        #[cfg(not(test))]
        let collection_cache_enabled = true;
        for (family_index, definition) in definitions.iter().enumerate() {
            if !referenced.contains(&family_index) {
                continue;
            }
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            let formals = FormalBinding::new(&formal_args);
            // An existing zero-argument parameter alias can capture a formal
            // without mentioning it in the family body. Keep such formals
            // conservatively; generated scalar aliases are analyzed exactly below.
            let capture_started = std::time::Instant::now();
            let captured_arguments = formal_args
                .iter()
                .enumerate()
                .filter_map(|(index, formal)| {
                    param_builder
                        .reps
                        .iter()
                        .any(|entry| entry.rhs.contains(formal))
                        .then_some(index)
                })
                .collect::<HashSet<_>>();
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_family_captured_arguments",
                family_index,
                formal_count = formal_args.len(),
                captured_count = captured_arguments.len(),
                elapsed_ms = capture_started.elapsed().as_secs_f64() * 1000.0,
                "Resolved captured numerator arguments"
            );
            // A closed family whose formals no alias captures lowers to scalar
            // component functions of its formals alone. Share it through the
            // graph-scoped cache; lower every other family in this stack.
            let cache_key = match family_cache.as_deref_mut() {
                Some(cache)
                    if captured_arguments.is_empty()
                        && definition.rhs.structure().logical_slots().is_empty() =>
                {
                    cache.check_settings(settings, inlining)?;
                    let key = cache.key(definition.rhs.expression(), formal_args.len(), &formals);
                    if let Some(id) = cache.lookup(&key) {
                        registered_families.register(cache, id, &mut generated);
                        let family = cache.family(id);
                        shadows.insert(
                            family_index,
                            (family.shadow.clone(), family.formals.clone()),
                        );
                        continue;
                    }
                    Some((key, cache.next_id(), cache.symbols()))
                }
                _ => None,
            };
            // Cached families take tags and heads unique within the graph.
            let (tag, component_symbol, coefficient_symbol) = match &cache_key {
                Some((_, id, symbols)) => (*id, symbols.component, symbols.coefficient),
                None => (family_index, component_symbol, coefficient_symbol),
            };
            let first_generated = generated.len();
            let shadow = Self::preprocess_tensor(
                &definition.rhs,
                family_index,
                settings,
                None,
                // Only closed families are factored; open interfaces keep their sums.
                definition.rhs.structure().logical_slots().is_empty(),
                |net, scalar_aliases, term_index, layout| {
                    let tensor = match net.result_tensor(TENSORLIB.read().unwrap().deref())? {
                        ExecutionResult::One => {
                            eyre::ensure!(
                                layout.order() == 0,
                                "tensor identity lost its declared ports"
                            );
                            return Ok(Atom::num(1).into());
                        }
                        ExecutionResult::Zero => {
                            eyre::ensure!(
                                layout.order() == 0,
                                "tensor zero lost its declared ports"
                            );
                            return Ok(Atom::Zero.into());
                        }
                        ExecutionResult::Val(tensor) => tensor.into_owned(),
                    };
                    let representations = tensor.external_reps_iter().collect::<Vec<_>>();
                    let dimensions = layout
                        .canonical_to_logical(&representations)
                        .into_iter()
                        .map(|rep| Ok((usize::try_from(rep.dim)?, !rep.rep.is_base())))
                        .collect::<Result<Vec<_>>>()?;
                    eyre::ensure!(
                        cache_key.is_none() || dimensions.is_empty(),
                        "closed numerator family {family_index} lowered to open components"
                    );
                    let tags = vec![Atom::num(tag), Atom::num(term_index)];
                    let (_, aliases) = net
                        .aliased_atom(scalar_aliases, Atom::Zero)
                        .into_inner_with_aliases();
                    let mut handles = aliases.keys().cloned().collect::<Vec<_>>();
                    handles.sort();
                    let handle_positions = handles
                        .iter()
                        .cloned()
                        .enumerate()
                        .map(|(index, handle)| (handle, index))
                        .collect::<HashMap<_, _>>();
                    let max_handle_bytes = handle_positions
                        .keys()
                        .map(|handle| handle.as_view().get_data().len())
                        .max()
                        .unwrap_or(0);
                    let dependencies = |body: &Atom| {
                        let mut arguments = captured_arguments.clone();
                        let mut referenced_aliases = HashSet::new();
                        body.visitor(&mut |view| {
                            if let Some(index) = formals.position(view) {
                                arguments.insert(index);
                                false
                            } else if view.get_data().len() <= max_handle_bytes
                                && let Some(index) = handle_positions.get(view.get_data())
                            {
                                referenced_aliases.insert(*index);
                                false
                            } else {
                                true
                            }
                        });
                        (arguments, referenced_aliases)
                    };
                    let (mut alias_arguments, alias_dependencies): (Vec<_>, Vec<_>) = handles
                        .iter()
                        .map(|handle| dependencies(&aliases[handle]))
                        .unzip();
                    // Propagate only small argument sets, never inline alias
                    // bodies. At most one pass per alias reaches the fixed point.
                    for _ in 0..handles.len() {
                        let mut changed = false;
                        for index in 0..handles.len() {
                            let mut required = alias_arguments[index].clone();
                            for dependency in &alias_dependencies[index] {
                                required.extend(alias_arguments[*dependency].iter().copied());
                            }
                            changed |= required != alias_arguments[index];
                            alias_arguments[index] = required;
                        }
                        if !changed {
                            break;
                        }
                    }
                    let argument_positions = |body: &Atom| {
                        let (mut required, dependencies) = dependencies(body);
                        for index in dependencies {
                            required.extend(alias_arguments[index].iter().copied());
                        }
                        let mut required = required.into_iter().collect::<Vec<_>>();
                        required.sort_unstable();
                        required
                    };
                    let renames = handles
                        .iter()
                        .cloned()
                        .enumerate()
                        .map(|(index, handle)| {
                            let alias_tags = [tags.clone(), vec![Atom::num(index)]].concat();
                            let mut positions =
                                alias_arguments[index].iter().copied().collect::<Vec<_>>();
                            positions.sort_unstable();
                            let call = FunctionBuilder::new(coefficient_symbol)
                                .add_args(&alias_tags)
                                .add_args(positions.iter().map(|index| &formal_args[*index]))
                                .finish();
                            (handle, (alias_tags, call, positions))
                        })
                        .collect::<HashMap<_, _>>();
                    let rename = |atom: Atom| {
                        if renames.is_empty() {
                            return atom;
                        }
                        atom.replace_map(|view, _, out| {
                            if view.get_data().len() <= max_handle_bytes
                                && let Some((_, call, _)) = renames.get(view.get_data())
                            {
                                out.set_from_view(&call.as_view());
                            }
                        })
                    };
                    for (alias, body) in aliases {
                        let body = if body == alias {
                            body
                        } else {
                            rename(body.collect_compact_factors())
                        };
                        generated.push(FnMapEntry {
                            inlining,
                            is_alias: false,
                            lhs: renames[&alias].1.clone(),
                            rhs: body,
                            tags: renames[&alias].0.clone(),
                            args: renames[&alias]
                                .2
                                .iter()
                                .map(|index| definition.args[*index].clone())
                                .collect(),
                        });
                    }
                    let mut populated = HashMap::new();
                    // Borrow exact raw scalar keys only while this contracted
                    // family tensor is alive. No tensor, support, component index,
                    // formal signature or proof is cached or rewritten here.
                    // Distinct values are independent, so collect them in parallel.
                    let collected_components = if collection_cache_enabled {
                        tensor
                            .iter_flat()
                            .filter_map(|(_, body)| (!body.is_zero()).then_some(body))
                            .collect::<HashSet<_>>()
                            .into_par_iter()
                            .map(|raw| {
                                let started = std::time::Instant::now();
                                let collected = raw.collect_compact_factors();
                                (raw, (collected, started.elapsed()))
                            })
                            .collect::<HashMap<AtomView<'_>, _>>()
                    } else {
                        HashMap::new()
                    };
                    let mut seen_components = HashSet::new();
                    for (index, body) in tensor.iter_flat() {
                        if body.is_zero() {
                            continue;
                        }
                        let logical_index: DualConciousExpandedIndex = layout
                            .canonical_to_logical(&tensor.co_expanded_index(index)?)
                            .into();
                        let index = Atom::from(logical_index);
                        // Component contraction exposes new repeated scalar
                        // factors. Collect them before registration so inlining
                        // does not make the scalar compiler share unnecessary
                        // arithmetic across different orientation branches.
                        // Powers and lazy guards keep their existing boundaries.
                        let input_bytes = body.get_byte_size();
                        let cache_hit = !seen_components.insert(body) && collection_cache_enabled;
                        // Report the time spent collecting this body, once.
                        let (body, elapsed) = match collected_components.get(&body) {
                            Some((collected, elapsed)) => (
                                collected.clone(),
                                if cache_hit {
                                    Default::default()
                                } else {
                                    *elapsed
                                },
                            ),
                            None => {
                                let started = std::time::Instant::now();
                                let collected = body.collect_compact_factors();
                                (collected, started.elapsed())
                            }
                        };
                        component_collection_requests += 1;
                        component_collection_cache_hits += usize::from(cache_hit);
                        crate::debug_tags!(#generation, #profile, #compile, #summary;
                            stage = "evaluator_component_factor_collection",
                            family_index,
                            input_bytes,
                            output_bytes = body.as_view().get_byte_size(),
                            cache_hit,
                            unique_inputs = seen_components.len(),
                            elapsed_ms = elapsed.as_secs_f64() * 1000.0,
                            "Collected completed numerator component factors"
                        );
                        let positions = argument_positions(&body);
                        populated.insert(index.clone(), positions.clone());
                        generated.push(FnMapEntry {
                            inlining,
                            is_alias: false,
                            lhs: FunctionBuilder::new(component_symbol)
                                .add_args(&tags)
                                .add_arg(&index)
                                .add_args(positions.iter().map(|index| &formal_args[*index]))
                                .finish(),
                            rhs: rename(body),
                            tags: [tags.clone(), vec![index]].concat(),
                            args: positions
                                .iter()
                                .map(|index| definition.args[*index].clone())
                                .collect(),
                        });
                    }
                    component_collection_unique_inputs += seen_components.len();
                    if dimensions.is_empty() {
                        if populated.is_empty() {
                            return Ok(Atom::Zero.into());
                        }
                        return Ok(FunctionBuilder::new(component_symbol)
                            .add_args(&tags)
                            .add_arg(function!(AIND_SYMBOLS.cind))
                            .add_args(
                                populated[&function!(AIND_SYMBOLS.cind)]
                                    .iter()
                                    .map(|index| &formal_args[*index]),
                            )
                            .finish()
                            .into());
                    }
                    let logical_slots = layout.canonical_to_logical(&tensor.external_structure());
                    let shadow = FunctionBuilder::new(shadow_symbol)
                        .add_args(&tags)
                        .add_args(&formal_args)
                        .add_args(logical_slots.into_iter().map(|slot| slot.to_atom()))
                        .finish();
                    components.insert(
                        (family_index, term_index),
                        (dimensions, populated, formal_args.len()),
                    );
                    Ok(shadow.into())
                },
            )?;
            let shadow = shadow.into_inner();
            if let (Some((key, _, _)), Some(cache)) = (cache_key, family_cache.as_deref_mut()) {
                let id = cache.insert(
                    key,
                    PreparedFamily {
                        shadow: shadow.clone(),
                        formals: formals.clone(),
                        generated: generated[first_generated..].to_vec(),
                    },
                )?;
                registered_families.mark_lowered(id);
            }
            shadows.insert(family_index, (shadow, formals));
        }
        #[cfg(test)]
        COMPONENT_COLLECTION_TEST_STATE.with(|state| {
            if let Some((_, counts)) = state.borrow_mut().as_mut() {
                *counts = [
                    component_collection_requests,
                    component_collection_cache_hits,
                    component_collection_unique_inputs,
                ];
            }
        });
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_families_prepared",
            elapsed_ms = family_preparation_started.elapsed().as_secs_f64() * 1000.0,
            referenced_families = referenced.len(), generated_definitions = generated.len(),
            component_collection_requests,
            component_collection_cache_hits,
            component_collection_unique_inputs,
            family_cache_hits = family_cache.as_ref().map_or(0, |cache| cache.hits()) - cache_hits_before,
            family_cache_misses = family_cache.as_ref().map_or(0, |cache| cache.misses()) - cache_misses_before,
            "Prepared shared numerator scalar components"
        );
        let down_symbol = Atom::from(DualConciousIndex::Down(0))
            .as_fun_view()
            .unwrap()
            .get_symbol();
        let lower_component_call = |call: FunView<'_>| -> Result<Atom> {
            let mut args = call.iter();
            let family = args.next().and_then(|family| usize::try_from(family).ok());
            let term = args.next().and_then(|term| usize::try_from(term).ok());
            let (Some(family), Some(term)) = (family, term) else {
                return Err(eyre!("invalid numerator tensor component family tags"));
            };
            let (dimensions, populated, argument_count) = components
                .get(&(family, term))
                .ok_or_else(|| eyre!("unknown numerator tensor component family"))?;
            if call.get_nargs() != argument_count + 3 {
                return Err(eyre!("invalid numerator tensor component argument count"));
            }
            let AtomView::Fun(index) = call.get(argument_count + 2) else {
                return Err(eyre!("invalid numerator tensor component index"));
            };
            let valid_index = index.get_symbol() == AIND_SYMBOLS.cind
                && index.get_nargs() == dimensions.len()
                && index
                    .iter()
                    .zip(dimensions)
                    .all(|(index, (dimension, down))| {
                        let index = if *down {
                            let AtomView::Fun(wrapper) = index else {
                                return false;
                            };
                            if wrapper.get_symbol() != down_symbol || wrapper.get_nargs() != 1 {
                                return false;
                            }
                            wrapper.get(0)
                        } else {
                            index
                        };
                        matches!(index, AtomView::Num(number)
                        if matches!(number.get_coeff_view(),
                            CoefficientView::Natural(i, 1, 0, 1)
                                if usize::try_from(i).is_ok_and(|i| i < *dimension)))
                    });
            if !valid_index {
                return Err(eyre!("invalid numerator tensor component index"));
            }
            let index = AtomView::Fun(index);
            let Some(positions) = populated.get(index.get_data()) else {
                return Ok(Atom::Zero);
            };
            let mut lowered = FunctionBuilder::new(component_symbol)
                .add_arg(family)
                .add_arg(term)
                .add_arg(index);
            // Argument positions are sorted, so a single pass through the
            // original call binds the selected formals without copying others.
            let mut next_argument = 0;
            for &position in positions {
                let argument = args
                    .nth(position - next_argument)
                    .expect("a populated component uses its validated formal signature");
                lowered = lowered.add_arg(argument);
                next_argument = position + 1;
            }
            Ok(lowered.finish())
        };
        let lower_components = |atom: Atom| -> Result<Atom> {
            if let AtomView::Fun(call) = atom.as_view()
                && call.get_symbol() == shadow_symbol
            {
                return lower_component_call(call);
            }
            if !atom.contains_symbol(shadow_symbol) {
                return Ok(atom);
            }
            let mut error = None;
            let atom = atom.replace_map(|view, _, out| {
                if let AtomView::Fun(call) = view
                    && call.get_symbol() == shadow_symbol
                {
                    match lower_component_call(call) {
                        Ok(lowered) => **out = lowered,
                        Err(report) => error = Some(report),
                    }
                }
            });
            if let Some(error) = error {
                return Err(error);
            }
            Ok(atom)
        };
        let lower_shadow_components = |mut param: ParamTensor<ShadowedStructure<Aind>>| {
            param.tensor = match param.tensor {
                DataTensor::Dense(dense) => {
                    // Lowering an absent component gives an exact zero. The
                    // source and destination share flat order, so keep the
                    // surviving entries directly without allocating a second
                    // dense buffer or converting each index through coordinates.
                    let mut sparse = SparseTensor::empty(dense.structure, Atom::Zero);
                    for (index, value) in dense.data.into_iter().enumerate() {
                        let lowered = lower_components(value)?;
                        if lowered != Atom::Zero {
                            sparse.elements.insert(FlatIndex::from(index), lowered);
                        }
                    }
                    DataTensor::Sparse(sparse)
                }
                DataTensor::Sparse(mut sparse) => DataTensor::Sparse(
                    sparse.map_data_ref_mut_result(|value| lower_components(mem::take(value)))?,
                ),
            };
            Ok(param)
        };
        let atoms = atoms
            .iter()
            .enumerate()
            .map(|(index, atom)| {
                let lowering_started = std::time::Instant::now();
                let mut lowered_calls = 0usize;
                let shadowed = atom.replace_map(|view, _, out| {
                    let AtomView::Fun(call) = view else {
                        return;
                    };
                    let Some(&tag_count) = tag_counts.get(&call.get_symbol()) else {
                        return;
                    };
                    let tags = call
                        .iter()
                        .take(tag_count)
                        .map(|arg| arg.to_owned())
                        .collect();
                    let family = families[&(call.get_symbol(), tags)];
                    let (shadow, formals) = &shadows[&family];
                    let arguments = call.iter().skip(tag_count).collect::<Vec<_>>();
                    // Calls and signatures were validated above. Dispatch by their
                    // catalog key, then bind exact formals simultaneously: inserted
                    // arguments must not be visited or substituted a second time.
                    // A cached shadow keeps the formals of the family that
                    // lowered it, which share this call's positions.
                    out.set_from_view(&formals.bind(shadow, &arguments).as_view());
                    lowered_calls += 1;
                });
                crate::debug_tags!(#generation, #profile, #summary;
                    stage = "evaluator_stack_numerator_calls_lowered",
                    atom_index = index, lowered_calls,
                    input_bytes = atom.as_view().get_byte_size(),
                    output_bytes = shadowed.as_view().get_byte_size(),
                    elapsed_ms = lowering_started.elapsed().as_secs_f64() * 1000.0,
                    "Lowered shared numerator calls by their catalog keys"
                );
                let (root, aliases) = Self::preprocess_atom(
                    &shadowed,
                    index,
                    settings,
                    alias_symbol,
                    Some(&lower_shadow_components),
                )?
                .into_inner_with_aliases();
                let mut result = AliasedAtom::from(lower_components(root)?);
                for (alias, body) in aliases {
                    result.register_alias(alias, lower_components(body)?);
                }
                result.prune();
                Ok(result)
            })
            .collect::<Result<Vec<_>>>()?;
        // Outer projectors can discard populated tensor components. Keep only
        // generated functions reached by the final roots and retained aliases;
        // every original parameter function remains in the cloned builder.
        let generated_heads = iter::once([component_symbol, coefficient_symbol])
            .chain(family_cache.as_ref().map(|cache| {
                let symbols = cache.symbols();
                [symbols.component, symbols.coefficient]
            }))
            .flatten()
            .collect::<Vec<_>>();
        let generated_keys = generated
            .iter()
            .enumerate()
            .map(|(index, entry)| {
                (
                    (
                        entry.lhs.as_fun_view().unwrap().get_symbol(),
                        entry.tags.clone(),
                    ),
                    index,
                )
            })
            .collect::<HashMap<_, _>>();
        let mut pending = atoms
            .iter()
            .flat_map(|atom| std::iter::once(atom.get_root()).chain(atom.get_aliases().values()))
            .collect::<Vec<_>>();
        let mut reachable = HashSet::new();
        while let Some(body) = pending.pop() {
            let mut error = None;
            body.visitor(&mut |view| {
                let AtomView::Fun(call) = view else {
                    return true;
                };
                if !generated_heads.contains(&call.get_symbol()) {
                    return true;
                }
                // Generated functions use family, term and component/alias tags.
                let tags = call
                    .iter()
                    .take(3)
                    .map(|arg| arg.to_owned())
                    .collect::<Vec<_>>();
                let Some(&index) = generated_keys.get(&(call.get_symbol(), tags)) else {
                    error = Some("unknown generated numerator function");
                    return false;
                };
                if call.get_nargs() != 3 + generated[index].args.len() {
                    error = Some("invalid generated numerator function arguments");
                    return false;
                }
                if reachable.insert(index) {
                    pending.push(&generated[index].rhs);
                }
                true
            });
            if let Some(error) = error {
                return Err(eyre!(error));
            }
        }
        crate::debug_tags!(#generation, #profile, #summary;
            stage = "evaluator_stack_numerator_components_reachable",
            supplied_families = definitions.len(), referenced_families = referenced.len(),
            generated_definitions = generated.len(), retained_generated_definitions = reachable.len(),
            "Retained numerator functions after outer tensor contraction"
        );
        for (index, entry) in generated.into_iter().enumerate() {
            if reachable.contains(&index) {
                builder
                    .add_function_entry(entry)
                    .map_err(|error| eyre!(error))?;
            }
        }
        Ok((atoms, builder))
    }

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
    fn new_with_timings_and_cache<A: AtomCore>(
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
            // Hyperdual programs keep shared numerator functions as dual
            // sub-evaluators unless the settings ask for inlining.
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

        // SingleParametric evaluates every residue map separately. Those outside
        // the exact support of all scalars evaluate to zero and are skipped.
        let supports = parsed_atoms
            .iter()
            .map(Self::residue_map_support)
            .collect::<Vec<_>>();
        let reachable_residue_maps = production_orientation_ids
            .iter()
            .map(|id| supports.iter().any(|support| Self::reaches(support, *id)))
            .collect::<Vec<_>>();
        crate::debug_tags!(#generation, #profile, #compile, #summary;
            stage = "evaluator_stack_residue_map_support",
            orientation_count = orientations.len(),
            reachable = reachable_residue_maps.iter().filter(|reached| **reached).count(),
            "Computed exact residue-map support"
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
                reachable_residue_maps,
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
            // Unreachable residue maps evaluate to exact zeros.
            if !self
                .reachable_residue_maps
                .get(usize::from(orientation_id))
                .copied()
                .unwrap_or(true)
            {
                continue;
            }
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
        // No requested residue map can be nonzero, or none was requested.
        result.unwrap_or_else(|| {
            let zero = input
                .as_slice()
                .first()
                .map_or_else(|| Complex::new_re(F::new_zero()), RefZero::ref_zero);
            self.zero_parametric_output(zero)
        })
    }

    /// Exact zeros in the output shape of the SingleParametric evaluator.
    fn zero_parametric_output<T: FloatLike>(
        &self,
        zero: Complex<F<T>>,
    ) -> Vec<DualOrNot<Complex<F<T>>>> {
        let value = match &self.single_parametric.dual_shape {
            Some(shape) => DualOrNot::Dual(new_constant(
                &HyperDual::<Complex<F<T>>>::new(shape.clone()),
                &zero,
            )),
            None => DualOrNot::NonDual(zero),
        };
        vec![value; self.single_parametric.exprs_len]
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

    /// The number of flat inputs one evaluation reads: each parameter with every component of
    /// its dual shape.
    pub(crate) fn input_len(&self) -> usize {
        self.f64_eager.get_input_len()
    }

    /// The number of parameters this evaluator was built from, before their dual expansion.
    pub(crate) fn parameter_count(&self) -> usize {
        self.input_len() / self.dual_shape.as_ref().map_or(1, Vec::len)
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

    /// Build the evaluator programs. The flat (dual-expanded) inputs listed in
    /// `real_params` are known to be real at runtime, so square roots of them
    /// compile as real square roots.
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
            // Root-scope vectorization unfolds every sum and product into
            // binary instructions and skips common-subexpression elimination.
            // Recompose the dual program to flatten them again and share equal
            // dual components. Pair elimination costs more than it saves here.
            let (mut composer, inputs) = EvaluatorComposer::new_with_inputs(tree.get_input_len());
            match composer.add(&tree, &inputs) {
                Ok(outputs) => {
                    // The composer owns a copy; release the uncomposed program
                    // before CSE. Finishing only rejects foreign output slots.
                    drop(tree);
                    tree = composer
                        .finish(
                            &outputs,
                            optimization_settings.clone().cpe_iterations(Some(0)),
                        )
                        .map_err(|error| eyre!("Failed to optimize dual evaluator: {error}"))?;
                }
                Err(error) => tracing::warn!(
                    %error,
                    "Keeping the dual evaluator without common-subexpression elimination"
                ),
            }
        }
        if !real_params.is_empty() {
            // On-shell energies sqrt(k^2 + m^2) compile as real square roots
            // only when every square root provably has a non-negative argument;
            // a real parameter, such as a model coupling, may still turn
            // negative. Log, powf and custom functions stay complex.
            let sqrt_real = SquareRootSigns::are_real(&tree.export_instructions(), real_params);
            crate::debug_tags!(#generation, #profile, #compile, #summary;
                stage = "evaluator_real_square_roots",
                sqrt_real,
                "Classified evaluator square roots"
            );
            tree.set_real_params(
                real_params,
                ComplexEvaluatorSettings::new(sqrt_real, false, false, false),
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

/// Factor shared summand factors out of a closed family body when that
/// shrinks it. Guarded bodies are left alone: a factor hoisted out of a
/// residue-map selector, theta or conditional branch, such as a denominator,
/// would be evaluated where that branch is inactive.
fn factor_family_summands(expression: &Atom) -> Option<Atom> {
    if [
        OrientationID::symbol(),
        GS.theta,
        GS.orientation_delta,
        Symbol::IF,
    ]
    .into_iter()
    .any(|guard| expression.contains_symbol(guard))
    {
        return None;
    }
    let factored = factor_common_summand_factors(expression.as_view());
    // The factoring steps keep the scopes they merge valid. Whatever they
    // produce, an expression with an index used more than twice never reaches
    // the tensor network.
    (factored.as_view().get_byte_size() < expression.as_view().get_byte_size()
        && has_valid_explicit_indices(&factored))
    .then_some(factored)
}

/// Whether every explicit index of `atom` occurs at most twice in each scope.
fn has_valid_explicit_indices(atom: &Atom) -> bool {
    !atom.is_tensorial(StrictTensorFilter::ContainsReps)
        || validate_explicit_index_occurrences(atom).is_ok()
}

/// Greedily factor repeated factors out of the sums of `view`:
/// `f a + f b + c -> f (a + b) + c`, most frequent factor first. Function
/// arguments and powers are opaque, numbers stay with their summands, and bare
/// tensor calls are never factored out.
fn factor_common_summand_factors(view: AtomView<'_>) -> Atom {
    match view {
        AtomView::Add(add) => {
            factor_common_terms(&add.iter().map(factor_common_summand_factors).collect_vec())
        }
        AtomView::Mul(mul) => {
            // A factored tensor sum that is no longer a sum merges into this
            // product, together with the indices it now contracts outside its
            // summands. Should that use an index a third time, the sum's
            // private dummy scope met the other factors: such sums keep their
            // factored summands but stay sums.
            let factors = mul
                .iter()
                .map(|factor| match factor {
                    AtomView::Add(add) => {
                        let terms = add.iter().map(factor_common_summand_factors).collect_vec();
                        let factored = factor_common_terms(&terms);
                        let merges = !matches!(factored.as_view(), AtomView::Add(_))
                            && factor.is_tensorial(StrictTensorFilter::ContainsReps);
                        (factored, merges.then_some(terms))
                    }
                    _ => (factor_common_summand_factors(factor), None),
                })
                .collect_vec();
            let product = Atom::product(factors.iter().map(|(factored, _)| factored));
            if factors.iter().all(|(_, terms)| terms.is_none())
                || has_valid_explicit_indices(&product)
            {
                return product;
            }
            Atom::product(factors.iter().map(|(factored, terms)| match terms {
                Some(terms) => Atom::sum(terms),
                None => factored.clone(),
            }))
        }
        _ => view.to_owned(),
    }
}

/// Whether `factor` may be factored out of the summands that share it.
fn is_shared_summand_factor(factor: AtomView<'_>) -> bool {
    !matches!(factor, AtomView::Num(_))
        && !(matches!(factor, AtomView::Fun(_)) && factor.is_tensorial(StrictTensorFilter::Tagged))
}

/// A factor ordered as Symbolica sorts expressions, with the encoding
/// breaking the ties of that order.
#[derive(Clone, Copy, PartialEq, Eq)]
struct CanonicalFactor<'a>(AtomView<'a>);

impl Ord for CanonicalFactor<'_> {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        AtomView::cmp(&self.0, &other.0).then_with(|| self.0.get_data().cmp(other.0.get_data()))
    }
}

impl PartialOrd for CanonicalFactor<'_> {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

/// Factor the most frequent shared factor out of `terms`, then the most
/// frequent one among the remaining terms, and so on. Each term is indexed
/// once and the factor counts are updated as terms are factored, so many
/// disjoint groups of terms cost no rescans. The recursion into the cofactors
/// of a group removes one factor per level, so its depth is bounded by the
/// arity of the largest product.
fn factor_common_terms(terms: &[Atom]) -> Atom {
    // Ties prefer the larger factor, then the canonical order, so the result
    // is deterministic.
    fn rank(
        factor: AtomView<'_>,
        count: usize,
    ) -> (usize, usize, std::cmp::Reverse<CanonicalFactor<'_>>) {
        (
            count,
            factor.get_byte_size(),
            std::cmp::Reverse(CanonicalFactor(factor)),
        )
    }

    let factor_lists = terms
        .iter()
        .map(|term| match term.as_view() {
            AtomView::Mul(mul) => mul.iter().collect_vec(),
            view => vec![view],
        })
        .collect_vec();
    let shared_lists = factor_lists
        .iter()
        .map(|factors| {
            factors
                .iter()
                .copied()
                .filter(|factor| is_shared_summand_factor(*factor))
                .unique()
                .collect_vec()
        })
        .collect_vec();
    let mut sharing = HashMap::<AtomView<'_>, Vec<usize>>::new();
    for (index, factors) in shared_lists.iter().enumerate() {
        for factor in factors {
            sharing.entry(*factor).or_default().push(index);
        }
    }
    let mut counts = sharing
        .iter()
        .map(|(factor, sharing)| (*factor, sharing.len()))
        .collect::<HashMap<_, _>>();
    let mut ranking = counts
        .iter()
        .filter(|(_, count)| **count > 1)
        .map(|(factor, count)| rank(*factor, *count))
        .collect::<BTreeSet<_>>();
    let mut factored = vec![false; terms.len()];
    let mut summands = Vec::new();
    while let Some((_, _, std::cmp::Reverse(CanonicalFactor(common)))) = ranking.pop_last() {
        let group = sharing[&common]
            .iter()
            .copied()
            .filter(|index| !factored[*index])
            .collect_vec();
        for index in &group {
            factored[*index] = true;
            for factor in &shared_lists[*index] {
                let count = counts
                    .get_mut(factor)
                    .expect("every shared factor is counted");
                if *count > 1 {
                    ranking.remove(&rank(*factor, *count));
                }
                *count -= 1;
                if *count > 1 {
                    ranking.insert(rank(*factor, *count));
                }
            }
        }
        let cofactors = group
            .iter()
            .map(|index| {
                let mut factors = factor_lists[*index].clone();
                let position = factors
                    .iter()
                    .position(|factor| *factor == common)
                    .expect("the group shares the common factor");
                let _ = factors.swap_remove(position);
                Atom::product(factors)
            })
            .collect_vec();
        let inner = factor_common_terms(&cofactors);
        // A cofactor sum that cancels or collapses to one product merges into
        // the common factor, exposing the dummy indices its summands kept
        // private. Keep such a group unfactored.
        let collapsed = !matches!(inner.as_view(), AtomView::Add(_));
        let candidate = common.to_owned() * inner;
        summands.push(if !collapsed || has_valid_explicit_indices(&candidate) {
            candidate
        } else {
            Atom::sum(group.iter().map(|index| &terms[*index]))
        });
    }
    summands.extend(
        terms
            .iter()
            .zip(&factored)
            .filter(|(_, factored)| !**factored)
            .map(|(term, _)| term.clone()),
    );
    Atom::sum(summands)
}

#[cfg(test)]
mod hyperbolic_tests;

#[cfg(test)]
mod tests {
    use crate::numerator::symbolica_ext::NumeratorAtomExt;
    use std::io::Cursor;
    use std::sync::Arc;
    use typed_index_collections::TiVec;

    use idenso::color::CS;
    use idenso::tensor::{AlgebraSettings, ReductionStatus};
    use idenso::{dirac::AGS, representations::Bispinor};
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::network::tags::SPENSO_TAG;
    use spenso::structure::representation::RepName;
    use spenso::{tensor_symbol, trace};
    use symbolica::{atom::Symbol, parse_lit, state::State};

    use crate::{
        GammaLoopContextContainer, initialisation::test_initialise,
        integrands::process::param_builder::ParamValuePairs, model::Model,
        settings::global::CompilationOptimizationLevel,
    };

    use super::*;

    fn scalar_value(result: Vec<DualOrNot<Complex<F<f64>>>>) -> Complex<F<f64>> {
        let [DualOrNot::NonDual(value)] = result.as_slice() else {
            panic!("expected one scalar evaluator output")
        };
        *value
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

    /// Bare and threshold-counterterm integrands of one graph scope their UV
    /// formals independently. Equal closed bodies must still share one lowering
    /// across those stacks: a closed family called directly and the joint body
    /// that closes an open family with a private contraction in its caller.
    #[test]
    fn family_cache_shares_closed_families_across_independently_scoped_formals() {
        test_initialise().unwrap();
        let metric = spenso::network::library::symbolic::ETS.metric;
        let x = Atom::var(symbol!("evaluator_test::scoped_cache_x"));
        let [mu, nu, rho, sigma] = [
            parse_lit!(spenso::mink(4, 211)),
            parse_lit!(spenso::mink(4, 212)),
            parse_lit!(spenso::mink(4, 213)),
            parse_lit!(spenso::mink(4, 214)),
        ];
        let definition = |family: Symbol, tag: usize, formal: &Atom, rhs: Atom| {
            Arc::new(
                NumeratorDefinition::try_from(FnMapEntry {
                    inlining: InliningPolicy::Always,
                    is_alias: false,
                    lhs: function!(family, tag, formal.clone()),
                    rhs,
                    tags: vec![Atom::num(tag)],
                    args: vec![Indeterminate::try_from(formal.clone()).unwrap()],
                })
                .unwrap(),
            )
        };
        let scoped = |scope: &str| {
            let family = symbol!(&format!("evaluator_test::scoped_cache_{scope}_family"));
            let s = Atom::var(symbol!(&format!("evaluator_test::scoped_cache_{scope}_s")));
            let closed = function!(metric, &mu, &nu) * function!(metric, &nu, &mu) * (&s * &x + 1);
            let open =
                function!(metric, &mu, &sigma) * function!(metric, &sigma, &rho) * (&s + x.pow(2));
            let definitions = vec![
                definition(family, 0, &s, closed),
                definition(family, 1, &s, open),
            ];
            let root = function!(family, 0, 2) - 2 * function!(family, 0, -1)
                + function!(metric, &mu, &rho)
                    * (function!(family, 1, 1) + 3 * function!(family, 1, -2));
            (root, definitions)
        };
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x.clone()].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let prepare = |scope: &str, cache: &mut PreparedNumeratorFamilyCache| {
            let (root, definitions) = scoped(scope);
            let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families_with_cache(
                &[root],
                &builder,
                &definitions,
                &settings,
                symbol!(&format!("evaluator_test::scoped_cache_{scope}_scalar")),
                InliningPolicy::Always,
                Some(cache),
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
            move |value: f64| {
                scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                    &mut evaluator,
                )(&[Complex::new_re(F(value))]))
            }
        };

        let mut shared = PreparedNumeratorFamilyCache::default();
        let mut bare = prepare("bare", &mut shared);
        assert_eq!((shared.hits(), shared.misses()), (0, 2));
        let mut counterterm = prepare("counterterm", &mut shared);
        assert_eq!((shared.hits(), shared.misses()), (2, 2));
        let mut fresh = prepare("counterterm", &mut PreparedNumeratorFamilyCache::default());

        for value in [0.5, 2.5, -1.25] {
            // 4 (2x + 1) - 8 (1 - x) + 4 ((1 + x^2) + 3 (x^2 - 2)).
            let expected = 16.0 * value * value + 16.0 * value - 24.0;
            for result in [bare(value), counterterm(value), fresh(value)] {
                assert!(
                    (result.re.0 - expected).abs() < 1e-12,
                    "{result} != {expected}"
                );
                assert_eq!(result.im.0, 0.0);
            }
        }
    }

    /// Prepare `g(a, j) (f(1) + 3 f(-2))` with the open family
    /// `f(s) = g(a, i) g(i, j) (s + x^2)`, whose index `j` is named `dummy`.
    fn prepare_joint_dummy_collision(
        scope: &str,
        dummy: Symbol,
        cache: Option<&mut PreparedNumeratorFamilyCache>,
    ) -> (ParamBuilder, impl FnMut(f64) -> Complex<F<f64>> + use<>) {
        let metric = spenso::network::library::symbolic::ETS.metric;
        let x = Atom::var(symbol!("evaluator_test::joint_dummy_x"));
        let a = parse_lit!(spenso::mink(4, 221));
        let i = parse_lit!(spenso::mink(4, 222));
        let j = Slot::<LibraryRep, Aind>::try_from(a.as_view())
            .unwrap()
            .rep()
            .to_symbolic([Atom::var(dummy)]);
        let family = symbol!(&format!("evaluator_test::joint_dummy_{scope}_family"));
        let s = Atom::var(symbol!(&format!("evaluator_test::joint_dummy_{scope}_s")));
        let definition = Arc::new(
            NumeratorDefinition::try_from(FnMapEntry {
                inlining: InliningPolicy::Always,
                is_alias: false,
                lhs: function!(family, 0, s.clone()),
                rhs: function!(metric, &a, &i) * function!(metric, &i, &j) * (&s + x.pow(2)),
                tags: vec![Atom::num(0)],
                args: vec![Indeterminate::try_from(s).unwrap()],
            })
            .unwrap(),
        );
        let root =
            function!(metric, &a, &j) * (function!(family, 0, 1) + 3 * function!(family, 0, -2));
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.additional_params = [x].into_iter().collect();
        builder.pairs.update_ranges();
        let settings = EvaluatorSettings::default();
        let (atoms, prepared) = EvaluatorStack::preprocess_numerator_families_with_cache(
            &[root],
            &builder,
            &[definition],
            &settings,
            symbol!(&format!("evaluator_test::joint_dummy_{scope}_scalar")),
            InliningPolicy::Always,
            cache,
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
        (prepared, move |value: f64| {
            scalar_value(<f64 as GenericEvaluatorFloat>::get_evaluator(
                &mut evaluator,
            )(&[Complex::new_re(F(value))]))
        })
    }

    fn assert_joint_dummy_collision_value(mut evaluate: impl FnMut(f64) -> Complex<F<f64>>) {
        for value in [0.5, 2.5, -1.25] {
            // g(a, i) g(i, j) g(a, j) = 4, so 4 ((1 + x^2) + 3 (x^2 - 2)).
            let expected = 16.0 * value * value - 20.0;
            let result = evaluate(value);
            assert!(
                (result.re.0 - expected).abs() < 1e-12,
                "{result} != {expected}"
            );
            assert_eq!(result.im.0, 0.0);
        }
    }

    /// A caller index may already carry the first private index name of a
    /// cached joint body. Every stack sharing the cache must skip it alike.
    #[test]
    fn family_cache_joint_private_indices_avoid_caller_indices() {
        test_initialise().unwrap();
        let mut cache = PreparedNumeratorFamilyCache::default();
        let dummy = symbol!(&format!("{}_0", cache.joint_index_prefix()));
        let (_, bare) = prepare_joint_dummy_collision("cached_bare", dummy, Some(&mut cache));
        assert_eq!((cache.hits(), cache.misses()), (0, 1));
        let (_, counterterm) =
            prepare_joint_dummy_collision("cached_counterterm", dummy, Some(&mut cache));
        assert_eq!((cache.hits(), cache.misses()), (1, 1));
        assert_joint_dummy_collision_value(bare);
        assert_joint_dummy_collision_value(counterterm);
    }

    /// Without a cache, the stack's own prefix may likewise name a caller
    /// index. The prefix comes from a shared counter, so retry when another
    /// stack takes the predicted scope first.
    #[test]
    fn joint_private_indices_avoid_caller_indices_without_cache() {
        test_initialise().unwrap();
        for attempt in 0..8 {
            let scope = NETWORK_SCALAR_ALIAS_SCOPE.load(Ordering::Relaxed);
            let dummy = symbol!(&format!("gammalooprs::numerator_joint_index_{scope}_0"));
            let (prepared, evaluate) =
                prepare_joint_dummy_collision(&format!("uncached_{attempt}"), dummy, None);
            assert_joint_dummy_collision_value(evaluate);
            let name = format!("gammalooprs::numerator_component_{scope}");
            if get_symbol!(name.as_str()).is_some_and(|component| {
                prepared
                    .reps
                    .iter()
                    .any(|entry| entry.lhs.contains_symbol(component))
            }) {
                return;
            }
        }
        panic!("no stack used the predicted joint index prefix");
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
                Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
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
        let (unfused, joints) = EvaluatorStack::combine_numerator_families(
            std::slice::from_ref(&root),
            &[compact],
            &builder,
            &HashMap::from([((family, vec![Atom::num(0)]), 0)]),
            &HashMap::from([(family, 1)]),
            (
                symbol!("evaluator_test::trace_binder_joint"),
                symbol!("evaluator_test::trace_binder_argument"),
                SPENSO_TAG.tensor_symbol("evaluator_test::trace_binder_shadow"),
            ),
            "evaluator_test::trace_binder_index",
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
        let calls = HashMap::from([
            ((family, vec![Atom::num(0)]), 0),
            ((family, vec![Atom::num(1)]), 1),
        ]);
        let tag_counts = HashMap::from([(family, 1)]);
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
        let (prepared, joints) = EvaluatorStack::combine_numerator_families(
            &roots,
            &definitions,
            &ParamBuilder::new_empty(),
            &calls,
            &tag_counts,
            (joint, argument, shadow),
            "evaluator_test::joint_body_index",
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
        // Round zero is warm-up only. Rotate the order of the three variants, and
        // report every raw round without asserting a wall-time threshold.
        for round in 0..4 {
            for offset in 0..3 {
                let variant = (round + offset) % 3;
                let variant_name = [
                    "combined_closed_tensor",
                    "separate_open_tensors",
                    "combined_manual_scalar_alias",
                ][variant];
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
                    .into_ring_evaluator(&Q)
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
                    result[0].re = exact_evaluator.evaluate_single(
                        &values
                            .iter()
                            .map(|value| value.re.clone())
                            .collect::<Vec<_>>(),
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

    fn residue_map_test_builder(additional: &[Atom], edges: usize) -> (ParamBuilder, usize) {
        let mut builder = ParamBuilder::new_empty();
        builder.pairs.residue_map_id = ParamValuePairs::default_from_symbol(GS.residue_map_id);
        builder.pairs.orientations = (0..edges).map(|edge| GS.sign(EdgeIndex(edge))).collect();
        builder.pairs.additional_params = additional.iter().cloned().collect();
        let parameter_count = builder.pairs.update_ranges();
        builder.values = vec![vec![Complex::new_re(F(0.0)); parameter_count]];
        (builder, parameter_count)
    }

    /// Dual-layout inputs with every additional parameter set to `value` and
    /// seeded in the first derivative direction.
    fn residue_map_test_input<T: FloatLike>(
        builder: &ParamBuilder,
        parameter_count: usize,
        dual_len: usize,
        value: f64,
    ) -> InputParams<'static, T> {
        let mut values = vec![Complex::new_re(F::<T>::from_f64(0.0)); parameter_count * dual_len];
        for parameter in builder.pairs.additional_params.value_range.clone() {
            values[parameter * dual_len] = Complex::new_re(F::<T>::from_f64(value));
            if dual_len > 1 {
                values[parameter * dual_len + 1] = Complex::new_re(F::<T>::from_f64(1.0));
            }
        }
        InputParams {
            values: SliceMut::Owned(values),
            residue_map_id_start: builder.pairs.residue_map_id.value_range.start,
            orientations_start: builder.pairs.orientations.value_range.start,
            multiplicative_offset: dual_len,
        }
    }

    #[test]
    fn residue_map_support_is_conservative_for_every_selector_shape() {
        test_initialise().unwrap();
        let [x, y] =
            ["x", "y"].map(|name| Atom::var(symbol!(&format!("evaluator_test::support_{name}"))));
        let sigma = |id: usize| OrientationID(id).atom();
        let selector = OrientationID::symbol();
        let opaque = symbol!("evaluator_test::support_opaque");
        let alias = symbol!("evaluator_test::support_alias");
        let [s0, s1] = [0, 1].map(|edge| GS.sign(EdgeIndex(edge)));
        // Duplicate physical orientations and an undirected edge: physical
        // signs alone do not identify the residue map.
        let orientations = [
            EdgeVec::from_iter([Orientation::Reversed, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Default, Orientation::Undirected]),
            EdgeVec::from_iter([Orientation::Undirected, Orientation::Default]),
        ];
        let production_ids = [4, 9, 12, 15].map(OrientationID);
        let support = |ids: &[usize]| Some(ids.iter().copied().collect::<BTreeSet<_>>());

        let mut aliased = AliasedAtom::from(function!(alias, 0) + sigma(15) * &y);
        aliased.register_alias(function!(alias, 0), sigma(4) * function!(alias, 1));
        aliased.register_alias(function!(alias, 1), &x * &s1 + &s0);
        let cases = [
            (AliasedAtom::from(Atom::Zero), support(&[])),
            (AliasedAtom::from(sigma(4) * &x), support(&[4])),
            (
                AliasedAtom::from(sigma(4) * &x + sigma(12) * &y * &s0),
                support(&[4, 12]),
            ),
            // Products intersect, also through a sum and a positive power.
            (
                AliasedAtom::from(sigma(9) * (sigma(9) * &x + sigma(15) * &y)),
                support(&[9]),
            ),
            (
                AliasedAtom::from((sigma(4) * &x + sigma(9)).pow(3)),
                support(&[4, 9]),
            ),
            // Inverses, roots and zeroth powers do not vanish with their base.
            (AliasedAtom::from((sigma(4) * &x + sigma(9)).pow(-1)), None),
            (
                AliasedAtom::from((sigma(4) * &x + &y).pow(Atom::num((1, 2)))),
                None,
            ),
            (
                AliasedAtom::from(sigma(12) * (sigma(4) * &x + sigma(9)).pow(-2)),
                support(&[12]),
            ),
            // Opaque functions are universal.
            (AliasedAtom::from(function!(opaque, sigma(4))), None),
            (
                AliasedAtom::from(sigma(4) * function!(opaque, sigma(9))),
                support(&[4]),
            ),
            // Malformed selectors are universal.
            (
                AliasedAtom::from(function!(selector, Atom::num((1, 2))) * &x),
                None,
            ),
            (AliasedAtom::from(function!(selector, -1) * &x), None),
            (AliasedAtom::from(function!(selector, 4, 9) * &x), None),
            (aliased, support(&[4, 15])),
        ];
        // Runtime guards are lazy: a vanishing owner is zero whatever its
        // inverse selects to. Model that by keeping inverses opaque.
        let lazy = symbol!("evaluator_test::support_lazy_inverse");
        let lazy_inverses = |atom: &AliasedAtom| {
            let mut lazy_atom = AliasedAtom::from(atom.get_root().replace_map(|view, _, out| {
                if let AtomView::Pow(power) = view
                    && !i64::try_from(power.get_exp()).is_ok_and(|exponent| exponent > 0)
                {
                    **out = function!(lazy, view.to_owned());
                }
            }));
            for (handle, body) in atom.get_aliases() {
                lazy_atom.register_alias(handle.clone(), body.clone());
            }
            lazy_atom
        };
        for (atom, expected) in cases {
            let predicted = EvaluatorStack::residue_map_support(&atom);
            assert_eq!(predicted, expected, "support of {}", atom.get_root());
            let lazy_atom = lazy_inverses(&atom);
            for (orientation, production_id) in orientations.iter().zip(production_ids) {
                if !EvaluatorStack::reaches(&predicted, production_id) {
                    let selected =
                        EvaluatorStack::select_orientation(&lazy_atom, orientation, production_id);
                    assert_eq!(
                        selected.into_inner(),
                        Atom::Zero,
                        "{} at residue map {}",
                        atom.get_root(),
                        production_id.0
                    );
                }
            }
        }

        // Alias cycles terminate and treat the cyclic dependency as universal.
        let mut cyclic = AliasedAtom::from(function!(alias, 2));
        cyclic.register_alias(function!(alias, 2), sigma(4) * function!(alias, 3));
        cyclic.register_alias(function!(alias, 3), function!(alias, 2) + &x);
        assert_eq!(EvaluatorStack::residue_map_support(&cyclic), support(&[4]));
        let mut self_cycle = AliasedAtom::from(function!(alias, 4));
        self_cycle.register_alias(function!(alias, 4), function!(alias, 4) + &x);
        assert_eq!(EvaluatorStack::residue_map_support(&self_cycle), None);
    }

    #[test]
    fn unreachable_residue_maps_skip_selected_inactive_inverses() {
        test_initialise().unwrap();
        let [a, b] = ["a", "b"]
            .map(|name| Atom::var(symbol!(&format!("evaluator_test::inactive_inverse_{name}"))));
        let production_ids = [1, 2, 3].map(OrientationID);
        let sigma = |index: usize| production_ids[index].atom();
        // At residue map 3 the inverse selects to 0^-1 while its owner selects
        // to zero: the channel is unreachable and must contribute exactly 0.
        let atom = sigma(0) * (sigma(0) * &a + sigma(1) * &b).pow(-1);
        assert_eq!(
            EvaluatorStack::residue_map_support(&AliasedAtom::from(atom.clone())),
            Some(BTreeSet::from([1]))
        );
        let (builder, parameter_count) = residue_map_test_builder(&[a, b], 1);
        let orientations = TiVec::<OrientationID, _>::from_iter(
            [Orientation::Default; 3].map(|orientation| EdgeVec::from_iter([orientation])),
        );
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: false,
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
            &settings,
        )
        .unwrap();
        assert_eq!(stack.reachable_residue_maps, [true, false, false]);
        let make_input = || residue_map_test_input::<f64>(&builder, parameter_count, 1, 2.0);
        let mut metadata = EvaluationMetaData::new_empty();
        for (index, expected) in [0.5, 0.0, 0.0].into_iter().enumerate() {
            let single = SingleOrAllOrientations::Single {
                orientation: &orientations[OrientationID(index)],
                id: OrientationID(index),
            };
            assert_eq!(
                scalar_value(stack.evaluate_parametric(make_input(), single, &mut metadata)),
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
                Complex::new_re(F(0.5))
            );
        }
    }

    #[test]
    fn unreachable_residue_maps_evaluate_to_shaped_zeros() {
        fn check<T: FloatLike>(
            stack: &mut EvaluatorStack,
            orientations: &TiVec<OrientationID, EdgeVec<Orientation>>,
            make_input: impl Fn() -> InputParams<'static, T>,
            dual_len: usize,
        ) {
            let mut metadata = EvaluationMetaData::new_empty();
            let assert_zeros = |values: Vec<DualOrNot<Complex<F<T>>>>| {
                assert_eq!(values.len(), 2);
                for value in values {
                    let components = match value {
                        DualOrNot::Dual(dual) => dual.values,
                        DualOrNot::NonDual(value) => vec![value],
                    };
                    assert_eq!(components.len(), dual_len);
                    assert!(components.iter().all(|v| *v == v.ref_zero()));
                }
            };
            let unreachable = SingleOrAllOrientations::Single {
                orientation: &orientations[OrientationID(1)],
                id: OrientationID(1),
            };
            assert_zeros(stack.evaluate_parametric(make_input(), unreachable, &mut metadata));
            let mut filter = SubSet::empty(orientations.len());
            assert_zeros(stack.evaluate_parametric(
                make_input(),
                SingleOrAllOrientations::All {
                    all: orientations,
                    filter: &filter,
                },
                &mut metadata,
            ));
            linnet::half_edge::subgraph::ModifySubSet::add(&mut filter, OrientationID(1));
            assert_zeros(stack.evaluate_parametric(
                make_input(),
                SingleOrAllOrientations::All {
                    all: orientations,
                    filter: &filter,
                },
                &mut metadata,
            ));
            if stack.reachable_residue_maps[0] {
                // The reachable channel keeps the same output shape.
                let reachable = SingleOrAllOrientations::Single {
                    orientation: &orientations[OrientationID(0)],
                    id: OrientationID(0),
                };
                let values = stack.evaluate_parametric(make_input(), reachable, &mut metadata);
                assert_eq!(values.len(), 2);
                for value in values {
                    let length = match value {
                        DualOrNot::Dual(dual) => dual.values.len(),
                        DualOrNot::NonDual(_) => 1,
                    };
                    assert_eq!(length, dual_len);
                }
            } else {
                assert_zeros(stack.evaluate_parametric(
                    make_input(),
                    SingleOrAllOrientations::All {
                        all: orientations,
                        filter: &SubSet::full(orientations.len()),
                    },
                    &mut metadata,
                ));
            }
        }

        test_initialise().unwrap();
        let x = Atom::var(symbol!("evaluator_test::shaped_zero_x"));
        let selected = OrientationID(4).atom();
        let atoms = [
            &selected * (&x + 2) * GS.sign(EdgeIndex(0)),
            &selected * &x * &x,
        ];
        let (builder, parameter_count) = residue_map_test_builder(std::slice::from_ref(&x), 1);
        let orientations = TiVec::<OrientationID, _>::from_iter([
            EdgeVec::from_iter([Orientation::Default]),
            EdgeVec::from_iter([Orientation::Reversed]),
        ]);
        let settings = EvaluatorSettings {
            iterative_orientation_optimization: false,
            summed: false,
            summed_function_map: false,
            ..Default::default()
        };
        for dual_shape in [
            None,
            Some(crate::utils::hyperdual_utils::simple_n_deriv_shape(1)),
        ] {
            let dual_len = dual_shape.as_ref().map_or(1, Vec::len);
            // Either only the second channel is unreachable, or both are.
            for production_ids in [[4, 9], [9, 12]].map(|ids| ids.map(OrientationID)) {
                let (mut stack, _) = EvaluatorStack::new_with_timings(
                    &atoms,
                    &builder,
                    &[],
                    &orientations.raw,
                    &production_ids,
                    dual_shape.clone(),
                    &settings,
                )
                .unwrap();
                assert_eq!(
                    stack.reachable_residue_maps,
                    [production_ids[0] == OrientationID(4), false]
                );
                let builder = &builder;
                check::<f64>(
                    &mut stack,
                    &orientations,
                    || residue_map_test_input(builder, parameter_count, dual_len, 3.0),
                    dual_len,
                );
                check::<f128>(
                    &mut stack,
                    &orientations,
                    || residue_map_test_input(builder, parameter_count, dual_len, 3.0),
                    dual_len,
                );
                check::<ArbPrec>(
                    &mut stack,
                    &orientations,
                    || residue_map_test_input(builder, parameter_count, dual_len, 3.0),
                    dual_len,
                );
            }
        }
    }

    #[test]
    fn dual_composition_preserves_every_exact_component() {
        test_initialise().unwrap();
        let [x, y] = ["x", "y"]
            .map(|name| Atom::var(symbol!(&format!("evaluator_test::dual_compose_{name}"))));
        let shared = (&x * &y + 1).pow(2);
        let guarded = Symbol::IF.call_args([&y - 1, &shared * &x * &x, (&shared + &x).pow(-1)]);
        let expression = &shared * (&x + 2) + &guarded * &shared + (&x + &y).pow(3);
        let params = [x, y];
        let shape = crate::utils::hyperdual_utils::mixed_derivative_shape(&[2, 1]);
        let composed = GenericEvaluator::new_from_raw_params(
            [expression.clone()],
            &params,
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            Some((shape.clone(), Vec::new())),
            &EvaluatorSettings::default(),
        )
        .unwrap()
        .rational
        .unwrap();
        let uncomposed: ExpressionEvaluator<SymComplex<Fraction<IntegerRing>>> = expression
            .evaluator(&params)
            .function_map(FunctionMap::default())
            .optimization_settings(OptimizationSettings::default())
            .build()
            .unwrap()
            .vectorize(&Dualizer::new(
                HyperDual::<SymComplex<Rational>>::new(shape.clone()),
                Vec::new(),
            ))
            .unwrap();
        assert!(
            composed.export_instructions().instructions.len()
                <= uncomposed.export_instructions().instructions.len()
        );
        let mut composed = composed.into_ring_evaluator(&Q).unwrap();
        let mut uncomposed = uncomposed.into_ring_evaluator(&Q).unwrap();
        let seed = |direction: &[usize]| shape.iter().position(|c| c == direction).unwrap();
        // Both guard branches, each seeded in its own derivative direction.
        for y_value in [1, 2] {
            let mut inputs = vec![Rational::from(0); params.len() * shape.len()];
            inputs[0] = Rational::from((3, 2));
            inputs[seed(&[1, 0])] = Rational::from(1);
            inputs[shape.len()] = Rational::from(y_value);
            inputs[shape.len() + seed(&[0, 1])] = Rational::from(1);
            let mut expected = vec![Rational::from(0); shape.len()];
            let mut actual = expected.clone();
            uncomposed.evaluate(&inputs, &mut expected);
            composed.evaluate(&inputs, &mut actual);
            assert!(expected.iter().any(|component| !component.is_zero()));
            assert_eq!(actual, expected);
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
            EvaluatorStack::preprocess_tensor(
                input,
                0,
                &settings,
                None,
                false,
                |net, _, _, layout| {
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
                        .map(|(indices, body)| {
                            (layout.canonical_to_logical(&indices), body.to_owned())
                        })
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
                },
            )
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
    fn common_summand_factors_are_extracted_without_moving_tensor_calls() {
        test_initialise().unwrap();
        let [a, b, c, x, y] = ["a", "b", "c", "x", "y"]
            .map(|name| Atom::var(symbol!(&format!("evaluator_test::summand_factor_{name}"))));
        let bracket = &a + &b;
        let gamma = Bispinor {}.new_rep(4).g(1, 2);
        let source = Atom::num(2) * &bracket * &x * &gamma + &bracket * &y * &gamma + &c * &gamma;
        let factored = factor_common_summand_factors(source.as_view());
        assert_eq!((&factored - &source).expand(), Atom::Zero);
        assert!(factored.as_view().get_byte_size() < source.as_view().get_byte_size());
        // The bracket is shared by two summands; the bare tensor call is not
        // pulled out although every summand carries it.
        let AtomView::Add(sum) = factored.as_view() else {
            panic!("expected a sum, got {factored}");
        };
        assert_eq!(sum.get_nargs(), 2);
        assert!(sum.iter().any(|term| matches!(term, AtomView::Mul(product)
            if product.iter().any(|factor| factor == bracket.as_view()))));
        // Without a repeated factor the sum is returned unchanged.
        let distinct = &a * &x + &b * &y;
        assert_eq!(factor_common_summand_factors(distinct.as_view()), distinct);
    }

    #[test]
    fn common_summand_factors_keep_nested_private_dummy_scopes() {
        test_initialise().unwrap();
        let i = parse_lit!(spenso::mink(4, 1));
        let [c, d, p, q, x, y] = ["c", "d", "p", "q", "x", "y"].map(|name| {
            function!(
                SPENSO_TAG.tensor_symbol(&format!("evaluator_test::nested_scope_{name}")),
                &i
            )
        });
        let contract = contract_closed;
        // The sum contracts its own private `i` between V and X or Y. Factoring
        // V out would merge V (X + Y) into the outer product, where `i` already
        // contracts C with D.
        let shared = &p + &q;
        let nested = &shared * &x + &shared * &y;
        let source = &c * &d * &nested;
        let factored = factor_common_summand_factors(source.as_view());
        assert_eq!(factored, source);
        assert_eq!(contract(&factored), contract(&source));
        // Without the enclosing product the same sum is factored.
        let factored = factor_common_summand_factors(nested.as_view());
        assert_eq!(factored, &shared * (&x + &y));
        assert_eq!(contract(&factored), contract(&nested));
        // So it is when the enclosing product contracts a different index.
        let j = parse_lit!(spenso::mink(4, 2));
        let [e, g] = ["e", "g"].map(|name| {
            function!(
                SPENSO_TAG.tensor_symbol(&format!("evaluator_test::nested_scope_{name}")),
                &j
            )
        });
        let source = &e * &g * &nested;
        let factored = factor_common_summand_factors(source.as_view());
        assert_eq!(factored, &e * &g * &shared * (&x + &y));
        assert_eq!(contract(&factored), contract(&source));
    }

    /// Contract a closed tensor expression to its expanded scalar value.
    fn contract_closed(atom: &Atom) -> Atom {
        let mut net = atom.parse_into_net().unwrap();
        net.execute::<SequentialRef, SmallestDegree, _, _, _>(
            TENSORLIB.read().unwrap().deref(),
            FUN_LIB.deref(),
        )
        .unwrap();
        let ExecutionResult::Val(value) = net.result_scalar().unwrap() else {
            panic!("expected a nonconstant scalar");
        };
        value.expand()
    }

    /// Contract a closed tensor expression through evaluator preprocessing,
    /// with or without factoring its summands first.
    fn preprocessed_closed(source: &Atom, do_algebra: bool, factor_summands: bool) -> Atom {
        let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
        let tensor =
            SymbolicTensor::infer_indexed(cooking.try_cook(source.as_view()).unwrap()).unwrap();
        let settings = EvaluatorSettings {
            do_algebra,
            ..Default::default()
        };
        EvaluatorStack::preprocess_tensor(
            &tensor,
            0,
            &settings,
            None,
            factor_summands,
            |net, _, _, layout| {
                assert_eq!(layout.order(), 0);
                Ok(match net.result_scalar()? {
                    ExecutionResult::One => Atom::num(1),
                    ExecutionResult::Zero => Atom::Zero,
                    ExecutionResult::Val(value) => value.into_owned(),
                }
                .into())
            },
        )
        .unwrap()
        .into_inner()
        .expand()
    }

    /// Factoring `source` keeps every index scope valid and its contraction.
    fn assert_factoring_preserves_contraction(source: &Atom) {
        let factored = factor_common_summand_factors(source.as_view());
        validate_explicit_index_occurrences(&factored).unwrap();
        assert_eq!(contract_closed(&factored), contract_closed(source));
        if let Some(factored) = factor_family_summands(source) {
            validate_explicit_index_occurrences(&factored).unwrap();
            assert_eq!(contract_closed(&factored), contract_closed(source));
        }
        for do_algebra in [false, true] {
            assert_eq!(
                preprocessed_closed(source, do_algebra, true),
                preprocessed_closed(source, do_algebra, false),
                "do_algebra = {do_algebra}"
            );
        }
    }

    #[test]
    fn common_summand_factors_keep_scopes_of_cancelled_cofactors() {
        test_initialise().unwrap();
        let i = parse_lit!(spenso::mink(4, 1));
        let [p, q, r, s, x, y] = ["p", "q", "r", "s", "x", "y"].map(|name| {
            function!(
                SPENSO_TAG.tensor_symbol(&format!("evaluator_test::cancelled_scope_{name}")),
                &i
            )
        });
        let z = Atom::var(symbol!("evaluator_test::cancelled_scope_z"));
        let a = &p + &q;
        let b = &r + &s;
        // Factoring A and then B out of both summands leaves the cofactor sum
        // (X Y + z) - z, which cancels to X Y and would merge the private `i`
        // of X Y with the one A and B contract.
        let source = &a * &b * (&x * &y + &z) - &a * &b * &z;
        assert!(validate_explicit_index_occurrences(&(&a * &b * &x * &y)).is_err());
        assert_factoring_preserves_contraction(&source);
        // A valid peer sum of the same expression is still factored.
        let w = Atom::var(symbol!("evaluator_test::cancelled_scope_w"));
        let peer = &w * &x * &y + &w * &r * &s;
        let factored = factor_common_summand_factors((&source + &peer).as_view());
        validate_explicit_index_occurrences(&factored).unwrap();
        assert!(matches!(factored.as_view(), AtomView::Add(sum)
            if sum.iter().any(|term| term == (&w * (&x * &y + &r * &s)).as_view())));
        assert_factoring_preserves_contraction(&(&source + &peer));
    }

    #[test]
    fn common_summand_factors_distinguish_indices_of_different_representations() {
        test_initialise().unwrap();
        let m = parse_lit!(spenso::mink(4, 1));
        let b = parse_lit!(spenso::bis(4, 1));
        let [c, d] = ["c", "d"].map(|name| {
            function!(
                SPENSO_TAG.tensor_symbol(&format!("evaluator_test::two_rep_scope_{name}")),
                &m
            )
        });
        let [p, q, x, y] = ["p", "q", "x", "y"].map(|name| {
            function!(
                SPENSO_TAG.tensor_symbol(&format!("evaluator_test::two_rep_scope_{name}")),
                &m,
                &b
            )
        });
        let shared = &p + &q;
        // The Minkowski and bispinor indices share the label 1. Factoring
        // P + Q out of the bracket would use the Minkowski index four times.
        let source = &c * &d * (&shared * &x + &shared * &y);
        assert!(validate_explicit_index_occurrences(&(&c * &d * &shared * (&x + &y))).is_err());
        assert_eq!(factor_common_summand_factors(source.as_view()), source);
        assert_factoring_preserves_contraction(&source);
    }

    #[test]
    fn square_roots_are_real_only_for_provably_non_negative_arguments() {
        let ose = symbol!("evaluator_test::real_root_ose");
        let program = |instructions, temporary_count, sub_evaluators| RationalProgram {
            input_count: 2,
            output_count: 1,
            instructions,
            temporary_count,
            constants: vec![SymComplex::new(Rational::from(-1), Rational::zero())],
            constant_functions: vec![],
            sub_evaluators,
        };
        let root = |body: Vec<Instruction>, temporary_count, instructions| {
            program(
                instructions,
                temporary_count,
                vec![symbolica::evaluate::ExportedSubEvaluator {
                    symbol: ose,
                    tags: vec![],
                    input_count: 2,
                    output_count: 1,
                    instructions: Arc::new(program(body, 3, vec![])),
                }],
            )
        };
        let root_of = |argument| {
            Instruction::Fun(
                Out(0),
                Box::new((Symbol::SQRT, vec![], vec![argument])),
                false,
            )
        };
        let call = Instruction::Fun(
            Temp(0),
            Box::new((ose, vec![], vec![Param(0), Param(1)])),
            false,
        );
        // ose(q, m) = sqrt(q q + m m), as an on-shell energy.
        let energy = vec![
            Instruction::Mul(Temp(0), vec![Param(0), Param(0)], 0),
            Instruction::Mul(Temp(1), vec![Param(1), Param(1)], 0),
            Instruction::Add(Temp(2), vec![Temp(0), Temp(1)], 0),
            root_of(Temp(2)),
        ];
        let calls_energy = root(
            energy.clone(),
            2,
            vec![call.clone(), Instruction::Assign(Out(0), Temp(0))],
        );
        assert!(SquareRootSigns::are_real(&calls_energy, &[0, 1]));
        // A complex mass makes the radicand complex.
        assert!(!SquareRootSigns::are_real(&calls_energy, &[0]));
        // A real but signed radicand, such as a coupling, may be negative.
        let signed = vec![
            Instruction::Mul(Temp(0), vec![Param(0), Param(1)], 0),
            root_of(Temp(0)),
        ];
        assert!(!SquareRootSigns::are_real(
            &root(
                signed,
                1,
                vec![call.clone(), Instruction::Assign(Out(0), Temp(0))]
            ),
            &[0, 1]
        ));
        // Call results carry their sign into the caller.
        let doubled = vec![
            call.clone(),
            Instruction::Add(Temp(1), vec![Temp(0), Temp(0)], 0),
            root_of(Temp(1)),
        ];
        assert!(SquareRootSigns::are_real(
            &root(energy.clone(), 2, doubled),
            &[0, 1]
        ));
        let negated = vec![
            call,
            Instruction::Mul(Temp(1), vec![Temp(0), Const(0)], 0),
            root_of(Temp(1)),
        ];
        assert!(!SquareRootSigns::are_real(
            &root(energy, 2, negated),
            &[0, 1]
        ));
    }

    #[test]
    fn compiled_square_roots_of_real_parameters_keep_their_sign() {
        test_initialise().unwrap();
        let real_root_is_real = |evaluator: &GenericEvaluator| {
            evaluator
                .f64_eager
                .export_instructions()
                .instructions
                .iter()
                .find_map(|instruction| match instruction {
                    Instruction::Fun(_, call, real) if call.0 == Symbol::SQRT => Some(*real),
                    _ => None,
                })
                .expect("the evaluator takes a square root")
        };
        // On-shell energies keep their real square root.
        let [q1, q2, q3, m] = ["q1", "q2", "q3", "m"]
            .map(|name| Atom::var(symbol!(&format!("evaluator_test::real_root_{name}"))));
        let energy = GenericEvaluator::new_from_raw_params_impl(
            [(q1.pow(2) + q2.pow(2) + q3.pow(2) + m.pow(2)).pow((1, 2))],
            &[q1, q2, q3, m],
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &[0, 1, 2, 3],
            &EvaluatorSettings::default(),
        )
        .unwrap();
        assert!(real_root_is_real(&energy));

        // A real parameter generated at lambda = 4 may later be negative.
        let lambda = Atom::var(symbol!("evaluator_test::real_root_lambda"));
        let mut evaluator = GenericEvaluator::new_from_raw_params_impl(
            [lambda.pow((1, 2))],
            std::slice::from_ref(&lambda),
            &FunctionMap::default(),
            vec![],
            OptimizationSettings::default(),
            None,
            &[0],
            &EvaluatorSettings::default(),
        )
        .unwrap();
        assert!(!real_root_is_real(&evaluator));
        for jit_direct_translation in [false, true] {
            for optimization_level in [
                CompilationOptimizationLevel::O0,
                CompilationOptimizationLevel::O2,
            ] {
                evaluator
                    .activate_symjit(&CompilationOptionsSnapshot {
                        optimization_level,
                        jit_direct_translation,
                        ..Default::default()
                    })
                    .unwrap();
                assert_eq!(evaluator.active_f64_backend(), ActiveF64Backend::Symjit);
                for (lambda, expected) in [(4.0, (2.0, 0.0)), (-4.0, (0.0, 2.0))] {
                    let actual =
                        <f64 as GenericEvaluatorFloat>::get_evaluator_single(&mut evaluator)(&[
                            Complex::new_re(F(lambda)),
                        ]);
                    assert!(
                        (actual.re.0 - expected.0).abs() < 1e-12
                            && (actual.im.0 - expected.1).abs() < 1e-12,
                        "level={optimization_level}, direct={jit_direct_translation}, lambda={lambda}, actual={actual:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn guarded_family_sums_keep_their_denominators() {
        test_initialise().unwrap();
        let [a, b, x, y] = ["a", "b", "x", "y"]
            .map(|name| Atom::var(symbol!(&format!("evaluator_test::guarded_sum_{name}"))));
        let denominator = (&a + &b).pow(-1);
        let unguarded = &x * &denominator + &y * &denominator;
        assert_eq!(
            factor_family_summands(&unguarded),
            Some(&denominator * (&x + &y))
        );
        // A denominator shared by inactive branches stays inside them.
        let guarded = [
            OrientationID(1).atom() * &x * &denominator
                + OrientationID(2).atom() * &y * &denominator,
            Symbol::IF.call_args([a.clone(), &x * &denominator, Atom::Zero]) + &y * &denominator,
            GS.sign_theta(GS.sign(EdgeIndex(0))) * &x * &denominator + &y * &denominator,
        ];
        for source in guarded {
            assert_eq!(factor_family_summands(&source), None, "{source}");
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
