//! Shared performance producer for `idenso` operations outside the GammaLoop CLI.
//!
//! `idenso_sample CASE ITERATIONS OUTPUT_JSON` is compiled unchanged against each
//! measured revision, so it uses only public APIs and dependencies that `idenso`
//! already has. A new benchmark adds a [`Case`] to [`Case::ALL`] and a workload of the
//! `idenso` family to `suite.toml`, which also declares the timed iterations; the
//! timing, canonical witness and JSON stay shared. No alternate reduction or
//! reference algebra belongs here.

use std::array;
use std::env;
use std::fmt::{Display, Formatter, Result as FmtResult};
use std::fs;
use std::hint;
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use eyre::{ContextCompat, Result, WrapErr, bail, ensure};
use idenso::color::ColorSimplifySettings;
use idenso::dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::epsilon;
use idenso::representations;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ReductionStatus, SymbolicTensor};
use idenso::{bis, color_t, gamma, gamma5};
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{Minkowski, RepName, Representation};
use spenso::structure::slot::IsAbstractSlot;
use spenso::{chain, trace};
use symbolica::prelude::*;

type Tensor = SymbolicTensor<PartialStructure>;
type Reduction = dyn Fn(&Tensor) -> Result<Tensor>;

/// One independently timed reduction of a case.
struct Operation {
    /// The gate reads the metric `<name>_seconds_per_sample`.
    name: &'static str,
    input: Atom,
    reduce: Box<Reduction>,
    /// Brings a reduced result into the form that its witness records,
    /// outside the timed reduction. Without one the witness records the
    /// reduced result itself.
    canonicalize: Option<Box<Reduction>>,
}

/// One entry of the benchmark table.
struct Case {
    name: &'static str,
    operations: fn() -> Result<Vec<Operation>>,
}

impl Case {
    const ALL: &[Self] = &[
        Self {
            name: "bmhv-settled-summands",
            operations: SettledSummands::operations,
        },
        Self {
            name: "colour-first-scheduling",
            operations: ColourFirst::operations,
        },
        Self {
            name: "dirac-open-chain-kernel",
            operations: OpenChains::operations,
        },
        Self {
            name: "dirac-4d-chisholm-merging",
            operations: CoupledWords::operations,
        },
    ];

    fn named(name: &str) -> Result<&'static Self> {
        Self::ALL
            .iter()
            .find(|case| case.name == name)
            .with_context(|| format!("unknown idenso case {name}"))
    }

    fn measure(&self, iterations: NonZeroUsize) -> Result<Vec<Measurement>> {
        representations::initialize();
        (self.operations)()?
            .iter()
            .map(|operation| operation.measure(iterations))
            .collect()
    }
}

/// Large BMHV sums in which most summands are fixed points of every tensor pass.
///
/// A few active products contain several independent contractions of full
/// indices with subspace embeddings. Each pass resolves one per product, so
/// every settled summand is visited again in each pass. All summands share the
/// two free full indices `mu` and `nu`.
struct SettledSummands {
    spaces: BmhvSpaces,
}

impl SettledSummands {
    const SIMPLIFY_SETTLED: usize = 200;
    const PROJECTION_SETTLED: usize = 320;
    /// Independent embedding contractions of the longest active product.
    const ACTIVE_CONTRACTIONS: usize = 12;
    const VECTORS: usize = 6;
    /// Weights are distinct monomials, so at most `2^COUPLINGS` summands.
    const COUPLINGS: usize = 9;

    fn operations() -> Result<Vec<Operation>> {
        let case = Self {
            spaces: BmhvSpaces::new(symbol!("idenso_sample::d"), symbol!("idenso_sample::dh"))?,
        };
        let spaces = case.spaces;
        let settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
            epsilon: true,
            ..Default::default()
        };
        Ok(vec![
            Operation {
                name: "simplify",
                input: case.simplify_input(),
                reduce: Box::new(move |tensor| {
                    let reduced = tensor.simplify_algebra(&settings)?;
                    ensure!(
                        reduced.reduction_status() == ReductionStatus::Complete,
                        "BMHV simplification did not reach a fixed point"
                    );
                    Ok(reduced)
                }),
                canonicalize: None,
            },
            Operation {
                name: "projection",
                input: case.projection_input(),
                reduce: Box::new(move |tensor| Ok(spaces.physical_projection(tensor)?)),
                canonicalize: None,
            },
        ])
    }

    fn weight(family: &str, index: usize) -> Atom {
        Atom::var(symbol!(&format!("idenso_sample::{family}{index}")))
    }

    fn slot(space: Representation<Minkowski>, index: &str) -> Atom {
        space.to_symbolic([Atom::var(symbol!(&format!("idenso_sample::{index}")))])
    }

    fn metric(space: Representation<Minkowski>, left: &str, right: &str) -> Atom {
        ETS.metric_literal(Self::slot(space, left), Self::slot(space, right))
    }

    /// The compact vector `p{n}` in `space`, on a slot if `index` is given.
    fn vector(space: Representation<Minkowski>, n: usize, index: Option<&str>) -> Atom {
        let port = index.map_or_else(|| space.to_symbolic([]), |index| Self::slot(space, index));
        let name = format!("idenso_sample::p{}", n % Self::VECTORS);
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&name))
            .add_arg(port)
            .finish()
    }

    fn product(space: Representation<Minkowski>, left: usize, right: usize) -> Atom {
        ETS.metric_literal(
            Self::vector(space, left, None),
            Self::vector(space, right, None),
        )
    }

    fn embedding(&self, space: Representation<Minkowski>, full: &str, sub: &str) -> Atom {
        ETS.proj_literal(
            Self::slot(self.spaces.full_rep(), full),
            Self::slot(space, sub),
        )
    }

    fn free_metric(&self) -> Atom {
        Self::metric(self.spaces.full_rep(), "mu", "nu")
    }

    /// Distinct weighted products of invariants with the free full metric or two
    /// full vectors. Every `hatted_every`-th summand also has hatted invariants.
    fn settled(&self, count: usize, hatted_every: usize) -> impl Iterator<Item = Atom> {
        let (full, bar, hat) = (
            self.spaces.full_rep(),
            self.spaces.bar_rep(),
            self.spaces.hat_rep(),
        );
        let metric = self.free_metric();
        (0..count).map(move |i| {
            let barred = Self::product(bar, i, i / Self::VECTORS)
                * Self::product(bar, i + 1, i + 2)
                * Self::product(bar, i + 3, i + 5);
            let invariants = if i % hatted_every == 0 {
                barred * Self::product(hat, i, i + 1) * Self::product(hat, i + 2, i + 4)
            } else {
                barred
            };
            let tensor = if i % 3 == 0 {
                metric.clone()
            } else {
                Self::vector(full, i, Some("mu"))
                    * Self::vector(full, i / Self::VECTORS, Some("nu"))
            };
            let weight = (0..Self::COUPLINGS)
                .filter(|bit| i >> bit & 1 == 1)
                .fold(Atom::num(2 * i as i64 + 1), |weight, bit| {
                    weight * Self::weight("c", bit)
                });
            weight * invariants * tensor
        })
    }

    /// `count` independent closed cycles `Pi(a, x) Pi(a, y) g(x, y)`, one of
    /// which each pass starts to contract.
    fn cycles(&self, family: &str, count: usize, hatted: bool) -> Atom {
        (0..count).fold(self.free_metric(), |product, i| {
            let space = if hatted && i % 2 == 1 {
                self.spaces.hat_rep()
            } else {
                self.spaces.bar_rep()
            };
            let [full, left, right] = ["a", "x", "y"].map(|label| format!("{family}_{label}{i}"));
            product
                * self.embedding(space, &full, &left)
                * self.embedding(space, &full, &right)
                * Self::metric(space, &left, &right)
        })
    }

    /// The Levi-Civita tensor on both free indices and two full vectors.
    fn full_epsilon(&self) -> Atom {
        let full = self.spaces.full_rep();
        epsilon::epsilon([
            Self::slot(full, "mu"),
            Self::slot(full, "nu"),
            Self::vector(full, 0, None),
            Self::vector(full, 1, None),
        ])
    }

    /// Vectors of the subspaces `left` and `right` embedded on the free indices.
    fn embedded_vectors(
        &self,
        family: &str,
        left: Representation<Minkowski>,
        right: Representation<Minkowski>,
    ) -> Atom {
        let [x, y] = ["x", "y"].map(|label| format!("{family}_{label}"));
        self.embedding(left, "mu", &x)
            * Self::vector(left, 2, Some(&x))
            * self.embedding(right, "nu", &y)
            * Self::vector(right, 3, Some(&y))
    }

    fn simplify_input(&self) -> Atom {
        let full = self.spaces.full_rep();
        let trace = trace!(bis!(4); [
            gamma!(Self::slot(full, "mu")),
            gamma!(Self::slot(full, "nu")),
        ]);
        let active = [
            self.cycles("long", Self::ACTIVE_CONTRACTIONS, true),
            self.cycles("short", Self::ACTIVE_CONTRACTIONS / 2, true),
            trace,
            self.full_epsilon(),
            self.embedded_vectors("mixed", self.spaces.bar_rep(), self.spaces.hat_rep()),
        ];
        Self::sum(self.settled(Self::SIMPLIFY_SETTLED, 2), active)
    }

    /// The projection refuses open hatted dummies and drops hatted external
    /// vectors, so one summand in eight checks that rule and the others survive.
    fn projection_input(&self) -> Atom {
        let active = [
            self.cycles("long", Self::ACTIVE_CONTRACTIONS, false),
            self.cycles("short", Self::ACTIVE_CONTRACTIONS / 2, false),
            self.full_epsilon(),
            self.embedded_vectors("barred", self.spaces.bar_rep(), self.spaces.bar_rep()),
        ];
        Self::sum(self.settled(Self::PROJECTION_SETTLED, 8), active)
    }

    fn sum(settled: impl Iterator<Item = Atom>, active: impl IntoIterator<Item = Atom>) -> Atom {
        let active = active
            .into_iter()
            .enumerate()
            .map(|(i, term)| Self::weight("w", i) * term);
        Atom::sum(settled.chain(active).collect::<Vec<_>>())
    }
}

/// Colour factors beside expensive Dirac words.
///
/// Colour indices are disjoint from the Dirac and Lorentz ones, and a closed
/// colour word reduces to zero or to a short sum of scalar invariants. Every
/// operation pairs such a factor with Dirac traces whose evaluation dominates:
/// a colour-zero word removes its Dirac factor before evaluation, and the
/// invariants of a Fierz word or a weighted invariant sum stay one spectator
/// factor that neither another colour round nor a BMHV embedding distribution
/// needs to revisit. The witness expands the result, outside the timed
/// reduction, so that its canonical form does not depend on where a scheduler
/// left that factor.
struct ColourFirst;

impl ColourFirst {
    const VECTORS: usize = 4;
    /// Gammas of the Dirac trace beside a colour-zero word.
    const ZERO_GAMMAS: usize = 12;
    /// Gammas of the four-dimensional trace beside a Fierz word.
    const FIERZ_GAMMAS: usize = 12;
    /// Gammas after the gamma5 of the BMHV trace beside the invariant sum.
    const BMHV_GAMMAS: usize = 6;
    /// Weighted scalar colour invariants of the BMHV spectator.
    const INVARIANTS: [&str; 4] = [
        "cas(2,cof(3))",
        "cas(2,coad(8))",
        "idx(2,cof(3))",
        "idx(2,coad(8))",
    ];

    fn operations() -> Result<Vec<Operation>> {
        let spaces = BmhvSpaces::new(
            symbol!("idenso_sample::colour_d"),
            symbol!("idenso_sample::colour_dh"),
        )?;
        let lorentz = Minkowski {}.new_rep(symbol!("idenso_sample::colour_D"));
        let four_dimensional = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            color: Some(ColorSimplifySettings::default()),
            contract: AlgebraContraction::Dots,
            ..Default::default()
        };
        let bmhv = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
            epsilon: true,
            ..four_dimensional.clone()
        };
        let short = Self::trace(lorentz, 4, false);
        Ok(vec![
            // The colour-zero summand vanishes; the Fierz summand keeps the
            // result nonzero.
            Operation::expanded_algebra(
                "colour_zero",
                Self::colour_word(true) * Self::trace(lorentz, Self::ZERO_GAMMAS, false)
                    + Self::colour_word(false) * short,
                four_dimensional.clone(),
            ),
            Operation::expanded_algebra(
                "fierz_trace",
                Self::colour_word(false) * Self::trace(lorentz, Self::FIERZ_GAMMAS, false),
                four_dimensional,
            ),
            Operation::expanded_algebra(
                "bmhv_spectator",
                Self::spectator() * Self::trace(spaces.full_rep(), Self::BMHV_GAMMAS, true),
                bmhv,
            ),
        ])
    }

    /// A sum of weighted scalar colour invariants, as a colour reduction
    /// leaves it beside couplings.
    fn spectator() -> Atom {
        Atom::sum(
            Self::INVARIANTS
                .iter()
                .enumerate()
                .map(|(k, invariant)| {
                    Atom::var(symbol!(&format!("idenso_sample::colour_c{k}")))
                        * parse!(invariant, default_namespace = "spenso")
                })
                .collect::<Vec<_>>(),
        )
    }

    /// Four generators on closed fundamental lines: the colour-zero product
    /// Tr(T^a) Tr(T^a T^b T^b), or the Fierz word Tr(T^a T^b T^a T^b).
    fn colour_word(zero: bool) -> Atom {
        if zero {
            color_t!([8, 98601], [3, 98611], [3, 98611])
                * color_t!([8, 98601], [3, 98612], [3, 98613])
                * color_t!([8, 98602], [3, 98613], [3, 98614])
                * color_t!([8, 98602], [3, 98614], [3, 98612])
        } else {
            color_t!([8, 98601], [3, 98611], [3, 98612])
                * color_t!([8, 98602], [3, 98612], [3, 98613])
                * color_t!([8, 98601], [3, 98613], [3, 98614])
                * color_t!([8, 98602], [3, 98614], [3, 98611])
        }
    }

    /// A closed Dirac word of `length` gammas in `space`, led by gamma5 when
    /// `axial`, with every Lorentz index contracted into one of four vectors.
    fn trace(space: Representation<Minkowski>, length: usize, axial: bool) -> Atom {
        let slots = (0..length)
            .map(|index| space.to_symbolic([Atom::num(98620 + index as i64)]))
            .collect::<Vec<_>>();
        let word = axial
            .then(|| gamma5!())
            .into_iter()
            .chain(slots.iter().map(|slot| gamma!(slot)))
            .collect::<Vec<_>>();
        slots.iter().enumerate().fold(
            trace!(bis!(4); word),
            |product, (index, slot)| {
                let name = format!("idenso_sample::colour_p{}", index % Self::VECTORS);
                product
                    * FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&name))
                        .add_arg(slot)
                        .finish()
            },
        )
    }
}

/// Open chains of ordinary gammas whose repeated Lorentz letters all contract.
///
/// Each chain is reduced by Clifford identities alone, one after another or in
/// one pass: a four-dimensional Chisholm sandwich whose slashes repeat outside
/// it, two interleaved summed pairs in `D` dimensions, and the residual words
/// that a `D`-dimensional trace leaves when its metrics contract into a chain.
/// Schedulers may factor a coefficient around the words differently, so the
/// witness expands the result outside the timed reduction.
struct OpenChains {
    lorentz: Representation<Minkowski>,
}

impl OpenChains {
    /// Momenta slashed inside the four-dimensional sandwich and again after it.
    const SANDWICHED: usize = 4;
    /// Gammas of the lone `D`-dimensional chain, of which two pairs are summed.
    const CHAIN_GAMMAS: usize = 8;
    /// Gammas of the closed trace and of the chain it contracts into.
    const TRACE_GAMMAS: usize = 8;
    const TRACED_CHAIN_GAMMAS: usize = 6;
    /// Lorentz indices summed between that trace and its chain.
    const SHARED: usize = 4;

    fn operations() -> Result<Vec<Operation>> {
        let settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            ..Default::default()
        };
        let physical = Self {
            lorentz: Minkowski {}.new_rep(4),
        };
        let generic = Self {
            lorentz: Minkowski {}.new_rep(symbol!("idenso_sample::chain_D")),
        };
        Ok(vec![
            Operation::expanded_algebra("chain_4d", physical.repeated_sandwich(), settings.clone()),
            Operation::expanded_algebra("chain_dd", generic.interleaved_chain(), settings.clone()),
            Operation::expanded_algebra("trace_chain_dd", generic.trace_chain(), settings),
        ])
    }

    /// A gamma on the summed slot `chain_mu{label}`.
    fn summed(&self, label: usize) -> Atom {
        let index = Atom::var(symbol!(&format!("idenso_sample::chain_mu{label}")));
        gamma!(self.lorentz.to_symbolic([index]))
    }

    /// The compact momentum `chain_p{label}`.
    fn momentum(&self, label: usize) -> Atom {
        let name = format!("idenso_sample::chain_p{label}");
        FunctionBuilder::new(SPENSO_TAG.rank_one_tensor_symbol(&name))
            .add_arg(self.lorentz.to_symbolic([]))
            .finish()
    }

    /// A word of `length` gammas slashed by the momenta from `first` on, with
    /// each `(position, label)` of `summed` carrying a summed slot instead.
    fn word(
        &self,
        length: usize,
        first: usize,
        summed: impl IntoIterator<Item = (usize, usize)>,
    ) -> Vec<Atom> {
        let mut word = (first..first + length)
            .map(|label| gamma!(self.momentum(label)))
            .collect::<Vec<_>>();
        for (position, label) in summed {
            word[position] = self.summed(label);
        }
        word
    }

    /// The open chain of `word` between two free spinor indices.
    fn chain(word: Vec<Atom>) -> Atom {
        let [start, end] =
            ["i", "j"].map(|label| Atom::var(symbol!(&format!("idenso_sample::chain_{label}"))));
        chain!(bis!(4, &start), bis!(4, &end); word)
    }

    /// `gamma^mu S gamma_mu S` with the slashes `S` of the first momenta.
    fn repeated_sandwich(&self) -> Atom {
        let slashes = self.word(Self::SANDWICHED, 0, []);
        let end = [self.summed(0)];
        Self::chain([&end[..], &slashes, &end, &slashes].concat())
    }

    /// `gamma^mu p1 gamma^nu p3 gamma_mu p5 gamma_nu p7` with slashed momenta.
    fn interleaved_chain(&self) -> Atom {
        let quarter = Self::CHAIN_GAMMAS / 4;
        Self::chain(self.word(Self::CHAIN_GAMMAS, 0, (0..4).map(|k| (k * quarter, k % 2))))
    }

    /// A word of `length` gammas that carries the summed slots `labels` spread
    /// evenly over it, and the slashed momenta from `first` on elsewhere.
    fn spread_word(
        &self,
        length: usize,
        first: usize,
        labels: impl ExactSizeIterator<Item = usize>,
    ) -> Vec<Atom> {
        let shared = labels.len();
        let positions = (0..shared).map(|k| k * length / shared);
        self.word(length, first, positions.zip(labels))
    }

    /// A closed trace times an open chain that carries the summed indices of the
    /// trace in reverse order, both spread evenly over their words.
    fn trace_chain(&self) -> Atom {
        let closed = self.spread_word(Self::TRACE_GAMMAS, 0, 0..Self::SHARED);
        let open = self.spread_word(
            Self::TRACED_CHAIN_GAMMAS,
            Self::TRACE_GAMMAS,
            (0..Self::SHARED).rev(),
        );
        trace!(bis!(4); closed) * Self::chain(open)
    }
}

/// Four-dimensional traces coupled to another word through summed indices.
///
/// Each product pairs a closed trace with a second trace or an open chain that
/// carries its summed Lorentz indices in reverse order, so evaluating the words
/// apart multiplies two pairing polynomials before the shared indices contract.
/// At most eight momenta enter a closed product and four an open chain, too few
/// for a dimension-dependent relation between the surviving invariants or
/// canonically ordered words. The expanded witness is then the same for every
/// order of the Dirac identities.
struct CoupledWords {
    words: OpenChains,
}

impl CoupledWords {
    /// Gammas, besides any gamma5, of two equally long traces and the number of
    /// indices that they share.
    const TRACES: [usize; 2] = [8, 4];
    /// Gammas of a trace and of the open chain that shares `TRACED` indices.
    const TRACE_CHAIN: [usize; 2] = [8, 8];
    const TRACED: usize = 6;

    fn operations() -> Result<Vec<Operation>> {
        let case = Self {
            words: OpenChains {
                lorentz: Minkowski {}.new_rep(4),
            },
        };
        let settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical()),
            epsilon: true,
            ..Default::default()
        };
        Ok(vec![
            Operation::expanded_algebra(
                "coupled_4d_8x8_shared4",
                case.traces(None),
                settings.clone(),
            ),
            Operation::expanded_algebra(
                "coupled_4d_axial_8x8_shared4",
                case.traces(Some(gamma5!())),
                settings.clone(),
            ),
            Operation::expanded_algebra(
                "trace_chain_4d_tr8_chain8_shared6",
                case.trace_chain(),
                settings,
            ),
        ])
    }

    /// The gammas of two words of the given lengths. The first carries the
    /// summed slots from zero on, and the second the same slots reversed.
    fn coupled(&self, [first, second]: [usize; 2], shared: usize) -> [Vec<Atom>; 2] {
        [
            self.words.spread_word(first, 0, 0..shared),
            self.words.spread_word(second, first, (0..shared).rev()),
        ]
    }

    /// The two equally long traces, each after the matrix `lead` if given.
    fn traces(&self, lead: Option<Atom>) -> Atom {
        let [length, shared] = Self::TRACES;
        Atom::product(
            self.coupled([length; 2], shared)
                .map(|word| trace!(bis!(4); lead.iter().cloned().chain(word))),
        )
    }

    fn trace_chain(&self) -> Atom {
        let [closed, open] = self.coupled(Self::TRACE_CHAIN, Self::TRACED);
        trace!(bis!(4); closed) * OpenChains::chain(open)
    }
}

/// The timings and canonical witness of one operation.
struct Measurement {
    operation: &'static str,
    admit: Vec<Duration>,
    reduce: Vec<Duration>,
    witness: Witness,
}

impl Operation {
    /// A complete `simplify_algebra` reduction whose witness is expanded, so that
    /// it does not depend on where a scheduler left a factor.
    fn expanded_algebra(name: &'static str, input: Atom, settings: AlgebraSettings) -> Self {
        Self {
            name,
            input,
            reduce: Box::new(move |tensor| {
                let reduced = tensor.simplify_algebra(&settings)?;
                ensure!(
                    reduced.reduction_status() == ReductionStatus::Complete,
                    "{name} did not reach a fixed point"
                );
                Ok(reduced)
            }),
            canonicalize: Some(Box::new(|reduced| Ok(reduced.expanded(None, false)?))),
        }
    }

    /// Reduce a freshly admitted tensor in every iteration, so completion
    /// records and reduction caches of an earlier result cannot shorten it. One
    /// untimed warmup supplies the witness that every iteration must reproduce.
    fn measure(&self, iterations: NonZeroUsize) -> Result<Measurement> {
        let iterations = iterations.get();
        let expected = self.witness(&(self.reduce)(&Tensor::infer(self.input.clone())?)?)?;
        let mut measurement = Measurement {
            operation: self.name,
            admit: Vec::with_capacity(iterations),
            reduce: Vec::with_capacity(iterations),
            witness: expected,
        };
        for _ in 0..iterations {
            let input = self.input.clone();
            let started = Instant::now();
            let tensor = Tensor::infer(input)?;
            measurement.admit.push(started.elapsed());
            let started = Instant::now();
            let reduced = hint::black_box((self.reduce)(hint::black_box(&tensor))?);
            measurement.reduce.push(started.elapsed());
            ensure!(
                self.witness(&reduced)? == measurement.witness,
                "a timed {} result differs from its warmup",
                self.name
            );
        }
        Ok(measurement)
    }

    /// The witness of `reduced`, after the untimed canonicalization.
    fn witness(&self, reduced: &Tensor) -> Result<Witness> {
        match &self.canonicalize {
            Some(canonicalize) => Witness::of(&canonicalize(reduced)?),
            None => Witness::of(reduced),
        }
    }
}

/// The exact canonical result of a reduction.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Witness {
    expression: Atom,
    canonical: String,
    digest: Digest,
    /// The ordered tensor interface, which the expression does not determine.
    slots: Vec<String>,
    slots_digest: Digest,
    terms: usize,
}

impl Witness {
    fn of(tensor: &Tensor) -> Result<Self> {
        let tensor = tensor.canonize()?;
        let expression = tensor.expression().clone();
        let terms = match expression.as_view() {
            AtomView::Add(sum) => sum.get_nargs(),
            _ if expression.is_zero() => 0,
            _ => 1,
        };
        let slots = tensor
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| match slot.aind {
                PartialIndex::Explicit(index) => slot
                    .rep()
                    .slot::<AbstractIndex, _>(index)
                    .to_atom()
                    .to_canonical_string(),
                PartialIndex::Open(_) => slot.to_string(),
            })
            .collect::<Vec<_>>();
        let canonical = expression.to_canonical_string();
        Ok(Self {
            digest: Digest::sha256(canonical.as_bytes()),
            expression,
            canonical,
            slots_digest: Digest::ordered(&slots),
            slots,
            terms,
        })
    }
}

/// A SHA-256 digest (FIPS 180-4), kept as the eight words that a numeric gate
/// can compare. Implemented here because `idenso` has no SHA-2 dependency.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Digest([u32; 8]);

impl Digest {
    const INITIAL: [u32; 8] = [
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
        0x5be0cd19,
    ];
    const ROUNDS: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];

    fn sha256(message: &[u8]) -> Self {
        let mut padded = message.to_vec();
        padded.push(0x80);
        padded.resize(padded.len().next_multiple_of(64), 0);
        if padded.len() - message.len() < 9 {
            padded.resize(padded.len() + 64, 0);
        }
        let length = padded.len() - 8;
        padded[length..].copy_from_slice(&(message.len() as u64 * 8).to_be_bytes());
        Self(
            padded
                .as_chunks()
                .0
                .iter()
                .fold(Self::INITIAL, Self::compress),
        )
    }

    /// The digest of a sequence of strings, each preceded by its byte length as a
    /// big-endian `u64`, so order and boundaries both matter.
    fn ordered(strings: &[String]) -> Self {
        let message = strings
            .iter()
            .flat_map(|string| {
                (string.len() as u64)
                    .to_be_bytes()
                    .into_iter()
                    .chain(string.bytes())
            })
            .collect::<Vec<_>>();
        Self::sha256(&message)
    }

    fn compress(state: [u32; 8], block: &[u8; 64]) -> [u32; 8] {
        let mut schedule = [0_u32; 64];
        for (word, bytes) in schedule.iter_mut().zip(block.as_chunks().0) {
            *word = u32::from_be_bytes(*bytes);
        }
        for i in 16..64 {
            let (a, b) = (schedule[i - 15], schedule[i - 2]);
            schedule[i] = schedule[i - 16]
                .wrapping_add(a.rotate_right(7) ^ a.rotate_right(18) ^ a >> 3)
                .wrapping_add(schedule[i - 7])
                .wrapping_add(b.rotate_right(17) ^ b.rotate_right(19) ^ b >> 10);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = state;
        for (constant, word) in Self::ROUNDS.iter().zip(schedule) {
            let first = h
                .wrapping_add(e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25))
                .wrapping_add(e & f ^ !e & g)
                .wrapping_add(*constant)
                .wrapping_add(word);
            let second = (a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22))
                .wrapping_add(a & b ^ a & c ^ b & c);
            (h, g, f, e) = (g, f, e, d.wrapping_add(first));
            (d, c, b, a) = (c, b, a, first.wrapping_add(second));
        }
        let mixed = [a, b, c, d, e, f, g, h];
        array::from_fn(|i| state[i].wrapping_add(mixed[i]))
    }
}

impl Display for Digest {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        self.0
            .iter()
            .try_for_each(|word| write!(formatter, "{word:08x}"))
    }
}

/// The few JSON forms of the report; `idenso` has no serializer dependency.
struct Json;

impl Json {
    fn string(value: &str) -> String {
        let mut quoted = String::from("\"");
        for character in value.chars() {
            match character {
                '"' | '\\' => quoted.extend(['\\', character]),
                control if control < ' ' => {
                    quoted.push_str(&format!("\\u{:04x}", u32::from(control)));
                }
                other => quoted.push(other),
            }
        }
        quoted.push('"');
        quoted
    }

    fn array(values: impl IntoIterator<Item = impl Display>) -> String {
        let values = values
            .into_iter()
            .map(|value| value.to_string())
            .collect::<Vec<_>>();
        format!("[{}]", values.join(", "))
    }

    fn object(fields: impl IntoIterator<Item = (&'static str, String)>) -> String {
        let fields = fields
            .into_iter()
            .map(|(name, value)| format!("{}: {value}", Self::string(name)))
            .collect::<Vec<_>>();
        format!("{{{}}}", fields.join(", "))
    }
}

impl Measurement {
    fn mean(samples: &[Duration]) -> f64 {
        samples.iter().sum::<Duration>().as_secs_f64() / samples.len() as f64
    }

    fn json(&self) -> String {
        let Witness {
            digest,
            slots,
            slots_digest,
            terms,
            ..
        } = &self.witness;
        Json::object([
            ("name", Json::string(self.operation)),
            ("seconds_per_sample", Self::mean(&self.reduce).to_string()),
            (
                "admit_seconds_per_sample",
                Self::mean(&self.admit).to_string(),
            ),
            (
                "sample_seconds",
                Json::array(self.reduce.iter().map(Duration::as_secs_f64)),
            ),
            // `Operation::measure` fails instead of reporting a disagreement.
            ("warmup_agrees", true.to_string()),
            ("canonical_sha256_words", Json::array(digest.0)),
            ("canonical_terms", terms.to_string()),
            ("slot_count", slots.len().to_string()),
            ("canonical_sha256", Json::string(&digest.to_string())),
            ("canonical_slots_sha256_words", Json::array(slots_digest.0)),
            (
                "canonical_slots",
                Json::array(slots.iter().map(|slot| Json::string(slot))),
            ),
        ])
    }
}

fn main() -> Result<()> {
    let arguments = env::args().skip(1).collect::<Vec<_>>();
    let [name, iterations, output] = arguments.as_slice() else {
        bail!("usage: idenso_sample CASE ITERATIONS OUTPUT_JSON");
    };
    let iterations: NonZeroUsize = iterations
        .parse()
        .wrap_err("ITERATIONS must be a positive integer")?;
    let output = PathBuf::from(output);
    ensure!(!output.exists(), "refusing to overwrite a measurement");
    let case = Case::named(name)?;
    // The Nix build pins the revision; a local Cargo build can supply it later.
    let commit = option_env!("PERFORMANCE_REVISION")
        .map(str::to_owned)
        .or_else(|| env::var("PERFORMANCE_REVISION").ok())
        .context("PERFORMANCE_REVISION does not identify the measured source")?;
    let measurements = case.measure(iterations)?;
    let report = Json::object([
        ("commit", Json::string(&commit)),
        ("case", Json::string(case.name)),
        ("warmup_iterations", 1.to_string()),
        ("timed_iterations", iterations.to_string()),
        (
            "operations",
            Json::array(measurements.iter().map(Measurement::json)),
        ),
    ]);
    fs::write(output, report + "\n")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::color::CS;
    use idenso::dirac::AGS;
    use idenso::epsilon::EPSILON_SYMBOL;
    use spenso::network::parsing::AtomStructureExt;

    #[test]
    fn digest_matches_the_nist_vectors_and_padding_boundaries() {
        for (message, expected) in [
            (
                String::new(),
                "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            ),
            (
                "abc".to_owned(),
                "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            ),
            (
                "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq".to_owned(),
                "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
            ),
            (
                "a".repeat(1_000_000),
                "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0",
            ),
        ] {
            assert_eq!(Digest::sha256(message.as_bytes()).to_string(), expected);
        }
    }

    #[test]
    fn ordered_digest_depends_on_order_and_boundaries() {
        let digest = |strings: &[&str]| {
            Digest::ordered(
                &strings
                    .iter()
                    .copied()
                    .map(str::to_owned)
                    .collect::<Vec<_>>(),
            )
        };
        // Computed independently from the documented length-prefixed encoding.
        assert_eq!(
            digest(&["mu", "nu"]).to_string(),
            "dcf38ab8bf4677ed07e0dfd9248553f6be49235b86345c29311d31588c041e01",
        );
        for other in [&["nu", "mu"][..], &["mun", "u"], &["munu"], &["mu"]] {
            assert_ne!(digest(other), digest(&["mu", "nu"]));
        }
    }

    // The Nix build has no license and skips `licensed_` tests; it installs this
    // test binary for the invoking user to run them.
    #[test]
    fn licensed_settled_summands_have_deterministic_canonical_results() {
        let case = Case::named("bmhv-settled-summands").unwrap();
        representations::initialize();
        let operations = (case.operations)().unwrap();
        assert_eq!(
            operations
                .iter()
                .map(|operation| operation.name)
                .collect::<Vec<_>>(),
            ["simplify", "projection"]
        );
        for (operation, (inputs, survivors)) in operations.iter().zip([
            (
                SettledSummands::SIMPLIFY_SETTLED + 5,
                SettledSummands::SIMPLIFY_SETTLED,
            ),
            // The hatted invariants of one summand in eight project to zero.
            (
                SettledSummands::PROJECTION_SETTLED + 4,
                SettledSummands::PROJECTION_SETTLED * 7 / 8,
            ),
        ]) {
            let AtomView::Add(sum) = operation.input.as_view() else {
                panic!("the input must be a top-level sum");
            };
            assert_eq!(sum.get_nargs(), inputs, "summands must be distinct");
            let first = operation.measure(NonZeroUsize::MIN).unwrap().witness;
            assert_eq!(operation.measure(NonZeroUsize::MIN).unwrap().witness, first);
            assert_eq!(first.slots.len(), 2, "both free indices must survive");
            let expanded = first.expression.expand();
            let AtomView::Add(sum) = expanded.as_view() else {
                panic!("the settled summands must survive");
            };
            assert!(sum.get_nargs() > survivors, "a settled summand is lost");
            assert!(!first.canonical.contains("long_"), "a cycle is left");
            // An embedding on a free full index can only leave with the projection.
            assert_eq!(
                first.expression.contains_symbol(ETS.proj),
                operation.name == "simplify"
            );
            assert_eq!(first.digest, Digest::sha256(first.canonical.as_bytes()));
            assert_eq!(first.slots_digest, Digest::ordered(&first.slots));
        }
        assert!(Case::named("absent").is_err());
    }

    #[test]
    fn licensed_colour_first_cases_reduce_every_word_deterministically() {
        let case = Case::named("colour-first-scheduling").unwrap();
        representations::initialize();
        let operations = (case.operations)().unwrap();
        assert_eq!(
            operations
                .iter()
                .map(|operation| operation.name)
                .collect::<Vec<_>>(),
            ["colour_zero", "fierz_trace", "bmhv_spectator"]
        );
        let mut witnesses = Vec::new();
        for operation in &operations {
            let first = operation.measure(NonZeroUsize::MIN).unwrap().witness;
            assert_eq!(operation.measure(NonZeroUsize::MIN).unwrap().witness, first);
            assert!(first.terms > 0, "{}", operation.name);
            assert!(first.slots.is_empty(), "{} is no closed scalar", operation.name);
            // Every colour line and Dirac word is evaluated.
            for head in [SPENSO_TAG.trace, SPENSO_TAG.chain, CS.t, AGS.gamma, AGS.gamma5] {
                assert!(!first.expression.contains_symbol(head), "{}", operation.name);
            }
            assert_eq!(first.digest, Digest::sha256(first.canonical.as_bytes()));
            witnesses.push(first);
        }
        // The colour-zero summand vanishes and leaves the Fierz summand alone.
        let settings = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            color: Some(ColorSimplifySettings::default()),
            contract: AlgebraContraction::Dots,
            ..Default::default()
        };
        let lorentz = Minkowski {}.new_rep(symbol!("idenso_sample::colour_D"));
        let fierz = Operation::expanded_algebra(
            "colour_zero",
            ColourFirst::colour_word(false) * ColourFirst::trace(lorentz, 4, false),
            settings,
        );
        assert_eq!(
            fierz.measure(NonZeroUsize::MIN).unwrap().witness,
            witnesses[0]
        );
    }

    #[test]
    fn licensed_open_chains_contract_every_repeated_letter_deterministically() {
        let case = Case::named("dirac-open-chain-kernel").unwrap();
        representations::initialize();
        let operations = (case.operations)().unwrap();
        assert_eq!(
            operations
                .iter()
                .map(|operation| operation.name)
                .collect::<Vec<_>>(),
            ["chain_4d", "chain_dd", "trace_chain_dd"]
        );
        let mut witnesses = Vec::new();
        for operation in &operations {
            let first = operation.measure(NonZeroUsize::MIN).unwrap().witness;
            assert_eq!(operation.measure(NonZeroUsize::MIN).unwrap().witness, first);
            assert!(first.terms > 0, "{}", operation.name);
            assert_eq!(first.slots.len(), 2, "both spinor indices must survive");
            assert!(!first.expression.contains_symbol(SPENSO_TAG.trace));
            // Only slashed gammas are left: no summed slot survives.
            assert!(!first.canonical.contains("chain_mu"), "{}", operation.name);
            assert_eq!(first.digest, Digest::sha256(first.canonical.as_bytes()));
            witnesses.push(first);
        }
        // The Chisholm identity of four slashes in four dimensions:
        // gamma^mu a b c d gamma_mu = 2 (c b a d + d a b c).
        let physical = OpenChains {
            lorentz: Minkowski {}.new_rep(4),
        };
        let slashed = |labels: [usize; 8]| {
            OpenChains::chain(
                labels
                    .map(|label| gamma!(physical.momentum(label)))
                    .to_vec(),
            )
        };
        let sandwich = Operation::expanded_algebra(
            "chain_4d",
            Atom::num(2) * (slashed([2, 1, 0, 3, 0, 1, 2, 3]) + slashed([3, 0, 1, 2, 0, 1, 2, 3])),
            AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                ..Default::default()
            },
        );
        assert_eq!(
            sandwich.measure(NonZeroUsize::MIN).unwrap().witness,
            witnesses[0]
        );
    }

    #[test]
    fn licensed_coupled_words_contract_every_shared_index_deterministically() {
        let case = Case::named("dirac-4d-chisholm-merging").unwrap();
        representations::initialize();
        let operations = (case.operations)().unwrap();
        assert_eq!(
            operations
                .iter()
                .map(|operation| operation.name)
                .collect::<Vec<_>>(),
            [
                "coupled_4d_8x8_shared4",
                "coupled_4d_axial_8x8_shared4",
                "trace_chain_4d_tr8_chain8_shared6",
            ]
        );
        let mut witnesses = Vec::new();
        for (operation, slots) in operations.iter().zip([0, 0, 2]) {
            let first = operation.measure(NonZeroUsize::MIN).unwrap().witness;
            assert_eq!(operation.measure(NonZeroUsize::MIN).unwrap().witness, first);
            assert!(first.terms > 0, "{}", operation.name);
            assert_eq!(first.slots.len(), slots, "{}", operation.name);
            for head in [SPENSO_TAG.trace, AGS.gamma5, *EPSILON_SYMBOL] {
                assert!(
                    !first.expression.contains_symbol(head),
                    "{}",
                    operation.name
                );
            }
            // The reduction contracts every summed slot of the input. The
            // witness cannot show it: canonicalization writes each scalar
            // product of momenta with a summed slot of its own.
            assert!(operation.input.has_repeated_explicit_indices());
            let input = Tensor::infer(operation.input.clone()).unwrap();
            let reduced = (operation.reduce)(&input).unwrap();
            assert!(
                !reduced.expression().has_repeated_explicit_indices(),
                "{}",
                operation.name
            );
            assert_eq!(first.digest, Digest::sha256(first.canonical.as_bytes()));
            witnesses.push(first);
        }
        // The four-dimensional identity Tr(gamma^mu S) gamma_mu = 2 (S + S^rev)
        // for the slot that leads the trace and the word between the gammas
        // before and after its partner in the chain.
        let coupled = CoupledWords {
            words: OpenChains {
                lorentz: Minkowski {}.new_rep(4),
            },
        };
        let [closed, open] = coupled.coupled(CoupledWords::TRACE_CHAIN, CoupledWords::TRACED);
        let partner = open.iter().position(|gamma| *gamma == closed[0]).unwrap();
        let word = closed[1..].to_vec();
        let reversed = word.iter().rev().cloned().collect::<Vec<_>>();
        let merged = [word, reversed].map(|middle| {
            OpenChains::chain([&open[..partner], &middle, &open[partner + 1..]].concat())
        });
        let merged = Operation::expanded_algebra(
            "trace_chain_4d_tr8_chain8_shared6",
            Atom::num(2) * Atom::sum(merged),
            AlgebraSettings {
                gamma: Some(GammaSimplifySettings::canonical()),
                epsilon: true,
                ..Default::default()
            },
        );
        assert_eq!(
            merged.measure(NonZeroUsize::MIN).unwrap().witness,
            witnesses[2]
        );
    }
}
