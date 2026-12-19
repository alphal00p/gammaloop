//! Compare opt-in dummy collection with full canonicalization on saved
//! production inputs.
//!
//! Run with
//! `bash scripts/develop.sh --backend cargo run -p idenso --example dummy_collection
//! --features bincode -- [--repeats N] [--warmup N] [--case NAME]...`
//! The default runs every case with one warmup and nine measurements.
//! Repeat `--case` to select multiple inputs.
//!
//! Untouched inputs are the GL16 `aa -> aa` two-loop numerator after metric
//! simplification (a flat sum) and its odd-trace summand, the projected FK0032
//! numerator and the massive fermion ladder (factored graph numerators, never
//! expanded here), and the contracted D11 temporal chain. Post-operation cases
//! first apply production contraction, gamma or colour simplification. These
//! examples exercise inputs where no further terms combine. The
//! `xs_trace_pairs_*` cases use the observed partner colour traces of XS
//! GL204/205 and GL282/283. Their differences must cancel and their sum must
//! collect into one term.
//!
//! Before timing, every case checks that `collect_dummies` keeps the ordered
//! interface, that its canonical form equals the canonical form of the untouched
//! input, and that the four partner traces already merge or cancel before
//! canonicalization. Each repeat times `collect_dummies` and `canonize` in
//! alternating order after the warmups. The medians exclude parsing, symbol
//! registration, admission, preparatory operations, checks and result destruction.
//!
//! As in the chain precheck tests, momenta become rank-one tensors and edge
//! labels become index symbols in a local namespace. The example omits the
//! production print callbacks and display tags.

use std::env;
use std::hint::black_box;
use std::time::{Duration, Instant};

use eyre::{Result, WrapErr, bail, ensure, eyre};
use idenso::color::{CS, ColorSimplifySettings};
use idenso::dirac::GammaSimplifySettings;
use idenso::representations::{self, ColorAdjoint, ColorFundamental};
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing;
use spenso::structure::partial::{PartialStructure, PartialStructureExt};
use spenso::structure::representation::RepName;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::parser::ParseSettings;
use symbolica::{function, symbol};

type Tensor = SymbolicTensor<PartialStructure>;

const CASES: [&str; 10] = [
    "gl16",
    "gl16_odd_trace",
    "fk0032",
    "ladder",
    "d11_chain",
    "gl16_contracted",
    "gl16_gamma",
    "fk0032_color",
    "xs_trace_pairs_cancel",
    "xs_trace_pairs_collect",
];

/// Saved inputs of real GammaLoop workflows.
#[derive(Clone, Copy)]
enum Fixture {
    Gl16,
    Gl16OddTrace,
    Fk0032,
    Ladder,
    D11Chain,
}

impl Fixture {
    fn source(self) -> &'static str {
        match self {
            Self::Gl16 => include_str!(
                "../tests/fixtures/aa_aa_2l_gl16_integrated_uv_start_after_simplify_metrics.sym"
            ),
            Self::Gl16OddTrace => {
                include_str!("../tests/fixtures/aa_aa_2l_gl16_odd_trace_term.sym")
            }
            Self::Fk0032 => include_str!("../benches/data/fk0032-projected.expr"),
            Self::Ladder => include_str!("../benches/data/massive-fermion-ladder.expr"),
            Self::D11Chain => include_str!("../tests/fixtures/d11_contracted_temporal_chain.sym"),
        }
    }

    fn admit(self) -> Result<Tensor> {
        let source = self
            .source()
            .replace("gammalooprs::", "dummy_collection::")
            .replace("subclass_preservation_benchmark::", "dummy_collection::");
        let atom = Atom::parse(&source, "spenso", ParseSettings::symbolica())
            .map_err(|error| eyre!("parsing a saved workflow input: {error}"))?;
        Ok(Tensor::infer(atom)?)
    }
}

/// Closed quark traces of sampled XS diagrams GL204/205 (also GL206/207) and
/// GL282/283, as `(left, right)` partners that differ only by exchanging two
/// contracted adjoint labels. The two pairs are also alpha-equivalent to each
/// other.
fn xs_trace_pairs() -> [(Atom, Atom); 2] {
    let nc = Atom::var(CS.nc);
    let adjoint_dimension = nc.clone().pow(2) - Atom::one();
    let fundamental = ColorFundamental {}.to_symbolic([nc]);
    let hedge = index_label("hedge");
    let trace = |labels: [i64; 6]| {
        shadowing::trace(
            fundamental.clone(),
            labels.map(|label| {
                CS.chain_t(
                    ColorAdjoint {}
                        .to_symbolic([adjoint_dimension.clone(), function!(hedge, label)]),
                )
            }),
        )
    };
    [
        ([6, 10, 12, 6, 10, 12], [6, 12, 10, 6, 12, 10]),
        ([6, 14, 10, 6, 14, 10], [6, 10, 14, 6, 10, 14]),
    ]
    .map(|(left, right)| (trace(left), trace(right)))
}

/// An admitted input and the number of terms expected after collecting trace partners.
struct Case {
    name: &'static str,
    input: Tensor,
    expected_terms: Option<usize>,
}

impl Case {
    fn build(name: &'static str) -> Result<Self> {
        let input = match name {
            "gl16" => Fixture::Gl16.admit()?,
            "gl16_odd_trace" => Fixture::Gl16OddTrace.admit()?,
            "fk0032" => Fixture::Fk0032.admit()?,
            "ladder" => Fixture::Ladder.admit()?,
            "d11_chain" => Fixture::D11Chain.admit()?,
            "gl16_contracted" => Fixture::Gl16
                .admit()?
                .contract(ContractSettings::default())?,
            "gl16_gamma" => Fixture::Gl16.admit()?.simplify_algebra(&AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                ..Default::default()
            })?,
            "fk0032_color" => Fixture::Fk0032
                .admit()?
                .simplify_algebra(&AlgebraSettings {
                    color: Some(ColorSimplifySettings::default()),
                    ..Default::default()
                })?,
            "xs_trace_pairs_cancel" => Tensor::infer(Atom::sum(
                xs_trace_pairs().map(|(left, right)| left - right),
            ))?,
            "xs_trace_pairs_collect" => Tensor::infer(Atom::sum(
                xs_trace_pairs()
                    .into_iter()
                    .flat_map(|(left, right)| [left, right]),
            ))?,
            _ => bail!("unknown case {name}; expected one of {CASES:?}"),
        };
        Ok(Self {
            name,
            input,
            expected_terms: match name {
                "xs_trace_pairs_cancel" => Some(0),
                "xs_trace_pairs_collect" => Some(1),
                _ => None,
            },
        })
    }

    /// Check the candidate against the canonical form of the untouched input,
    /// returning the collected and canonized results.
    fn check(&self) -> Result<(Tensor, Tensor)> {
        let collected = self.input.collect_dummies()?;
        ensure!(
            collected.structure() == self.input.structure()
                && collected.structure().logical_slots() == self.input.structure().logical_slots(),
            "collection changed the ordered interface"
        );
        if let Some(expected) = self.expected_terms {
            ensure!(
                terms(self.input.expression()) == 4,
                "expected four distinct traces"
            );
            let actual = terms(collected.expression());
            ensure!(
                actual == expected,
                "the partner traces left {actual} terms, expected {expected}"
            );
        }
        let oracle = self.input.canonize()?;
        let canonical = collected.canonize()?;
        ensure!(
            canonical.expression() == oracle.expression()
                && canonical.structure() == oracle.structure(),
            "canonical form of the collected result differs from the input's"
        );
        Ok((collected, oracle))
    }
}

/// The edge and half-edge labels of the saved inputs are index symbols.
fn index_label(name: &str) -> Symbol {
    symbol!(
        &format!("dummy_collection::{name}"),
        tags = [SPENSO_TAG.index.clone()]
    )
}

fn terms(expression: &Atom) -> usize {
    match expression.as_view() {
        AtomView::Add(sum) => sum.get_nargs(),
        _ if expression.is_zero() => 0,
        _ => 1,
    }
}

fn timed(operation: impl Fn() -> Result<Tensor>) -> Result<Duration> {
    let start = Instant::now();
    let result = black_box(operation()?);
    let elapsed = start.elapsed();
    drop(result);
    Ok(elapsed)
}

fn median(samples: &mut [Duration]) -> Duration {
    samples.sort_unstable();
    let middle = samples.len() / 2;
    if samples.len().is_multiple_of(2) {
        (samples[middle - 1] + samples[middle]) / 2
    } else {
        samples[middle]
    }
}

struct Options {
    repeats: usize,
    warmup: usize,
    cases: Vec<&'static str>,
}

impl Options {
    fn parse() -> Result<Self> {
        let mut options = Self {
            repeats: 9,
            warmup: 1,
            cases: Vec::new(),
        };
        let mut arguments = env::args().skip(1);
        while let Some(flag) = arguments.next() {
            let value = arguments
                .next()
                .ok_or_else(|| eyre!("{flag} needs a value"))?;
            match flag.as_str() {
                "--repeats" => options.repeats = value.parse().wrap_err("--repeats")?,
                "--warmup" => options.warmup = value.parse().wrap_err("--warmup")?,
                "--case" => options.cases.push(
                    CASES
                        .into_iter()
                        .find(|case| *case == value)
                        .ok_or_else(|| eyre!("unknown case {value}; expected one of {CASES:?}"))?,
                ),
                _ => bail!("unknown argument {flag}"),
            }
        }
        ensure!(options.repeats > 0, "--repeats must be positive");
        if options.cases.is_empty() {
            options.cases = CASES.to_vec();
        }
        Ok(options)
    }
}

fn register_symbols() {
    representations::initialize();
    for momentum in ["Q", "K", "P"] {
        SPENSO_TAG.rank_one_tensor_symbol(&format!("dummy_collection::{momentum}"));
    }
    for name in ["hedge", "edge"] {
        index_label(name);
    }
}

fn main() -> Result<()> {
    let options = Options::parse()?;
    register_symbols();
    println!(
        "{:<24} {:>6} {:>9} {:>9} {:>12} {:>12} {:>7}",
        "case", "input", "collected", "canonized", "collect", "canonize", "ratio"
    );
    for name in options.cases {
        let case = Case::build(name).wrap_err_with(|| format!("building {name}"))?;
        let (collected, canonized) = case.check().wrap_err_with(|| format!("checking {name}"))?;
        let mut collect_times = Vec::with_capacity(options.repeats);
        let mut canonize_times = Vec::with_capacity(options.repeats);
        for repeat in 0..options.warmup + options.repeats {
            let collect_first = repeat % 2 == 0;
            let mut pair = [Duration::ZERO; 2];
            for order in 0..2 {
                if (order == 0) == collect_first {
                    pair[0] = timed(|| Ok(case.input.collect_dummies()?))?;
                } else {
                    pair[1] = timed(|| Ok(case.input.canonize()?))?;
                }
            }
            if repeat >= options.warmup {
                collect_times.push(pair[0]);
                canonize_times.push(pair[1]);
            }
        }
        let collect_median = median(&mut collect_times);
        let canonize_median = median(&mut canonize_times);
        println!(
            "{:<24} {:>6} {:>9} {:>9} {:>12.3?} {:>12.3?} {:>7.3}",
            case.name,
            terms(case.input.expression()),
            terms(collected.expression()),
            terms(canonized.expression()),
            collect_median,
            canonize_median,
            collect_median.as_secs_f64() / canonize_median.as_secs_f64(),
        );
    }
    Ok(())
}
