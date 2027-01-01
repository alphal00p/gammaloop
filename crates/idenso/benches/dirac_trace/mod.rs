//! Dirac trace workloads shared by the wall-clock and Criterion benchmarks.
//!
//! Every workload is a closed or open spinor word built from explicit
//! `trace(...)` and `chain(...)` nodes, so the measurements isolate trace
//! evaluation and the following Lorentz contraction from chain collection.

use std::env;
use std::fmt::{Display, Formatter, Result as FmtResult};

use idenso::dirac::GammaSimplifySettings;
use idenso::representations;
use idenso::representations::Bispinor;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{gamma, gamma5};
use spenso::network::tags::SPENSO_TAG as T;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{Minkowski, RepName, Representation};
use spenso::structure::slot::IsAbstractSlot;
use spenso::{chain, trace};
use symbolica::atom::{Atom, FunctionBuilder};
use symbolica::license::LicenseManager;
use symbolica::symbol;

/// Momentum labels of the second word start here, keeping the words' slashes distinct.
const SECOND_WORD_MOMENTA: usize = 100;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Spacetime {
    Four,
    Generic,
}

impl Display for Spacetime {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(match self {
            Self::Four => "4d",
            Self::Generic => "dd",
        })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    Single,
    Coupled,
    Disjoint,
    TraceChain,
    Chain,
}

impl Display for Category {
    fn fmt(&self, f: &mut Formatter<'_>) -> FmtResult {
        f.write_str(match self {
            Self::Single => "single",
            Self::Coupled => "coupled",
            Self::Disjoint => "disjoint",
            Self::TraceChain => "trace_chain",
            Self::Chain => "chain",
        })
    }
}

/// One letter of a spinor word.
#[derive(Clone, Copy, Debug)]
enum Letter {
    /// A gamma carrying the explicit Lorentz index `mu{k}`.
    Index(usize),
    /// A gamma contracted with the momentum `p{k}`.
    Slash(usize),
    Gamma5,
}

pub struct Workload {
    pub name: String,
    pub expression: Atom,
}

struct Letters {
    mink: Representation<Minkowski>,
    spin: Representation<Bispinor>,
}

impl Letters {
    fn new(spacetime: Spacetime) -> Self {
        let mink = match spacetime {
            Spacetime::Four => Minkowski {}.new_rep(4),
            Spacetime::Generic => Minkowski {}.new_rep(symbol!("dirac_trace_bench::D")),
        };
        Self {
            mink,
            spin: Bispinor {}.new_rep(4),
        }
    }

    fn index(&self, label: usize) -> Atom {
        self.mink
            .slot::<AbstractIndex, _>(symbol!(format!("dirac_trace_bench::mu{label}")))
            .to_atom()
    }

    fn momentum(&self, label: usize) -> Atom {
        FunctionBuilder::new(T.rank_one_tensor_symbol(&format!("dirac_trace_bench::p{label}")))
            .add_arg(self.mink.to_symbolic([]))
            .finish()
    }

    fn factor(&self, letter: Letter) -> Atom {
        match letter {
            Letter::Index(label) => gamma!(self.index(label)),
            Letter::Slash(label) => gamma!(self.momentum(label)),
            Letter::Gamma5 => gamma5!(),
        }
    }

    fn trace(&self, word: &[Letter]) -> Atom {
        trace!(self.spin.to_symbolic([]); word.iter().map(|&letter| self.factor(letter)))
    }

    fn chain(&self, word: &[Letter]) -> Atom {
        let start = self
            .spin
            .slot::<AbstractIndex, _>(symbol!("dirac_trace_bench::i"));
        let end = self
            .spin
            .slot::<AbstractIndex, _>(symbol!("dirac_trace_bench::j"));
        chain!(start, end; word.iter().map(|&letter| self.factor(letter)))
    }
}

fn free_word(length: usize) -> Vec<Letter> {
    (0..length).map(Letter::Index).collect()
}

fn slashed_word(length: usize, first_momentum: usize) -> Vec<Letter> {
    (first_momentum..first_momentum + length)
        .map(Letter::Slash)
        .collect()
}

/// Two interleaved repeated index pairs; the remaining gammas are slashed.
fn contracted_word(length: usize) -> Vec<Letter> {
    let mut word = slashed_word(length, 0);
    for (label, positions) in [(0, [0, length / 2]), (1, [length / 4, 3 * length / 4])] {
        for position in positions {
            word[position] = Letter::Index(label);
        }
    }
    word
}

/// Order in which a word carries its shared dummy indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum IndexOrder {
    Forward,
    /// The second word of a product carries the indices in reverse order.
    Reversed,
}

/// Spread `shared` dummy indices evenly over a word of `length` gammas.
fn sharing_word(
    length: usize,
    shared: usize,
    first_momentum: usize,
    order: IndexOrder,
) -> Vec<Letter> {
    let mut word = slashed_word(length, first_momentum);
    for k in 0..shared {
        let label = match order {
            IndexOrder::Forward => k,
            IndexOrder::Reversed => shared - 1 - k,
        };
        word[k * length / shared] = Letter::Index(label);
    }
    word
}

fn axial(mut word: Vec<Letter>) -> Vec<Letter> {
    word.insert(0, Letter::Gamma5);
    word
}

fn workload(
    category: Category,
    spacetime: Spacetime,
    name: impl Display,
    expression: Atom,
) -> Workload {
    Workload {
        name: format!("{category}/{spacetime}/{name}"),
        expression,
    }
}

/// The single-trace workloads: free, slashed and contracted words in both
/// spacetimes, and single-`gamma5` words in four dimensions.
pub fn single_traces() -> Vec<Workload> {
    let mut workloads = Vec::new();
    for spacetime in [Spacetime::Four, Spacetime::Generic] {
        let letters = Letters::new(spacetime);
        for length in [6, 8, 10, 12] {
            for (shape, word) in [
                ("free", free_word(length)),
                ("slashed", slashed_word(length, 0)),
                ("contracted", contracted_word(length)),
            ] {
                workloads.push(workload(
                    Category::Single,
                    spacetime,
                    format_args!("{shape}_{length}"),
                    letters.trace(&word),
                ));
            }
        }
    }
    let letters = Letters::new(Spacetime::Four);
    for length in [6, 8, 10] {
        for (shape, word) in [
            ("axial_free", axial(free_word(length))),
            ("axial_slashed", axial(slashed_word(length, 0))),
        ] {
            workloads.push(workload(
                Category::Single,
                Spacetime::Four,
                format_args!("{shape}_{length}"),
                letters.trace(&word),
            ));
        }
    }
    workloads
}

/// `Tr(A) Tr(B)` sharing `shared` contracted Lorentz dummies.
pub fn coupled_traces() -> Vec<Workload> {
    let mut workloads = Vec::new();
    for spacetime in [Spacetime::Four, Spacetime::Generic] {
        let letters = Letters::new(spacetime);
        for (length, shared) in [(4, 2), (4, 4), (6, 2), (6, 4), (6, 6), (8, 4), (8, 6)] {
            let first = letters.trace(&sharing_word(length, shared, 0, IndexOrder::Forward));
            let second = letters.trace(&sharing_word(
                length,
                shared,
                SECOND_WORD_MOMENTA,
                IndexOrder::Reversed,
            ));
            workloads.push(workload(
                Category::Coupled,
                spacetime,
                format_args!("{length}x{length}_shared{shared}"),
                first * second,
            ));
        }
    }
    workloads
}

/// `Tr(p1..p6) Tr(q1..q6)` without shared indices.
pub fn disjoint_traces() -> Vec<Workload> {
    [Spacetime::Four, Spacetime::Generic]
        .into_iter()
        .map(|spacetime| {
            let letters = Letters::new(spacetime);
            let first = letters.trace(&slashed_word(6, 0));
            let second = letters.trace(&slashed_word(6, SECOND_WORD_MOMENTA));
            workload(Category::Disjoint, spacetime, "6x6", first * second)
        })
        .collect()
}

/// `Tr(gamma^mu ...) chain(... gamma_mu ...)` sharing `shared` dummies.
pub fn trace_chains() -> Vec<Workload> {
    let mut workloads = Vec::new();
    for spacetime in [Spacetime::Four, Spacetime::Generic] {
        let letters = Letters::new(spacetime);
        for (trace_length, chain_length, shared) in [(4, 3, 2), (6, 4, 2), (6, 5, 4), (8, 6, 4)] {
            let closed = letters.trace(&sharing_word(trace_length, shared, 0, IndexOrder::Forward));
            let open = letters.chain(&sharing_word(
                chain_length,
                shared,
                SECOND_WORD_MOMENTA,
                IndexOrder::Reversed,
            ));
            workloads.push(workload(
                Category::TraceChain,
                spacetime,
                format_args!("tr{trace_length}_chain{chain_length}_shared{shared}"),
                closed * open,
            ));
        }
    }
    workloads
}

/// One open chain with two interleaved repeated index pairs: the residual
/// word left after a trace's metrics contract into a chain.
pub fn open_chains() -> Vec<Workload> {
    let mut workloads = Vec::new();
    for spacetime in [Spacetime::Four, Spacetime::Generic] {
        let letters = Letters::new(spacetime);
        for length in [6, 8] {
            workloads.push(workload(
                Category::Chain,
                spacetime,
                format_args!("contracted_{length}"),
                letters.chain(&contracted_word(length)),
            ));
        }
    }
    workloads
}

pub fn all_workloads() -> Vec<Workload> {
    activate_symbolica_license();
    representations::initialize();
    let mut workloads = single_traces();
    workloads.extend(coupled_traces());
    workloads.extend(disjoint_traces());
    workloads.extend(trace_chains());
    workloads.extend(open_chains());
    workloads
}

/// An admitted benchmark input. Every pipeline borrows it, so the timed
/// region excludes outer admission, input cloning and output drops.
pub type Tensor = SymbolicTensor<PartialStructure>;

/// A timed simplification route over an admitted input.
pub type Pipeline = fn(&Tensor) -> Tensor;

/// The compared routes. `gamma` is Dirac reduction alone, `full` the
/// canonical algebra and contraction route, `traces` closed-trace evaluation
/// skipping inter-trace contraction (`evaluate_closed_traces` still re-admits
/// each isolated word and may contract internal indices), and `traces+contract`
/// that evaluation followed by contraction. Comparing them separates trace
/// evaluation, product contraction and open-chain reduction.
pub const PIPELINES: [(&str, Pipeline); 4] = [
    ("gamma", simplify_gamma),
    ("full", simplify_full),
    ("traces", evaluate_traces),
    ("traces+contract", evaluate_traces_then_contract),
];

/// Admit `expression` as a tensor; benchmarks call this outside the timed
/// region. Admission fills lazy proof caches on the returned tensor, so each
/// timed run receives a freshly admitted tensor rather than a reused one.
pub fn admit(expression: &Atom) -> Tensor {
    SymbolicTensor::infer(expression.clone()).expect("benchmark words are valid tensors")
}

/// Dirac reduction alone: trace evaluation and chain identities, with only
/// the contractions those identities require.
fn simplify_gamma(tensor: &Tensor) -> Tensor {
    tensor
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            contract: AlgebraContraction::None,
            ..Default::default()
        })
        .expect("Dirac reduction succeeds")
}

/// `evaluate_closed_traces` borrows the admitted tensor; its only `AtomView`
/// argument is the optional set of extra reserved indices, unused here.
fn closed_traces(tensor: &Tensor) -> Tensor {
    tensor
        .evaluate_closed_traces(
            &AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                ..Default::default()
            },
            None,
        )
        .expect("closed trace evaluation succeeds")
}

fn final_contraction() -> ContractSettings<'static> {
    ContractSettings {
        collect_chains: false,
        collect_traces: false,
        ..Default::default()
    }
}

/// Evaluate each closed trace in isolation, leaving open chains and every
/// Lorentz contraction between the evaluated traces untouched.
fn evaluate_traces(tensor: &Tensor) -> Tensor {
    closed_traces(tensor)
}

/// Evaluate each closed trace in isolation, then contract the products of
/// the resulting metric polynomials. Open chains stay unreduced.
fn evaluate_traces_then_contract(tensor: &Tensor) -> Tensor {
    closed_traces(tensor)
        .contract(final_contraction())
        .expect("contraction succeeds")
}

/// The canonical full pipeline of the Dirac tests: algebra with Levi-Civita
/// identities and full contraction, followed by a final contraction.
fn simplify_full(tensor: &Tensor) -> Tensor {
    tensor
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            epsilon: true,
            ..Default::default()
        })
        .expect("algebra reduction succeeds")
        .contract(final_contraction())
        .expect("final contraction succeeds")
}

fn activate_symbolica_license() {
    if let Ok(key) = env::var("SYMBOLICA_LICENSE") {
        let _ = LicenseManager::set_license_key(&key);
    }
}
