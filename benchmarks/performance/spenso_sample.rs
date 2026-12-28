//! Shared performance producer for `spenso` operations outside the GammaLoop CLI.
//!
//! `spenso_sample CASE ITERATIONS OUTPUT_JSON` is compiled unchanged against each
//! measured revision, so it uses only public APIs and dependencies that `spenso`
//! already has. A new benchmark adds a [`Case`] to [`Case::ALL`] and a workload of the
//! `spenso` family to `suite.toml`, which also declares the timed iterations; the
//! timing, canonical witness and JSON stay shared. No alternate contraction or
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
use serde_json::{Value, json};
use spenso::contraction::Contract;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::representation::{Euclidean, LibrarySlot, RepName};
use spenso::structure::slot::IsAbstractSlot;
use spenso::structure::{Canonicalized, HasStructure, OrderedStructure, TensorStructure};
use spenso::symbolic_parallelism::{SymbolicParallelism, set_symbolica_rayon_enabled};
use spenso::tensors::data::{DataTensor, DenseTensor};
use spenso::tensors::parametric::ParamTensor;
use symbolica::prelude::*;

type Slot = LibrarySlot<AbstractIndex>;
type Data = DataTensor<Atom, OrderedStructure>;
type Tensor = ParamTensor<OrderedStructure>;

/// One independently timed contraction of a case.
struct Operation {
    /// The gate reads the metric `<name>_seconds_per_sample`.
    name: &'static str,
    left: Data,
    right: Data,
    /// Contractions per timed sample, so that each sample lasts milliseconds.
    repetitions: NonZeroUsize,
}

/// One entry of the benchmark table.
struct Case {
    name: &'static str,
    operations: fn() -> Vec<Operation>,
}

impl Case {
    const ALL: &[Self] = &[Self {
        name: "param-contraction",
        operations: ParamContraction::operations,
    }];

    fn named(name: &str) -> Result<&'static Self> {
        Self::ALL
            .iter()
            .find(|case| case.name == name)
            .with_context(|| format!("unknown spenso case {name}"))
    }

    fn measure(&self, iterations: NonZeroUsize) -> Result<Vec<Measurement>> {
        // Timings must not depend on the host's cores or on the license.
        set_symbolica_rayon_enabled(SymbolicParallelism::Serial);
        (self.operations)()
            .iter()
            .map(|operation| operation.measure(iterations))
            .collect()
    }
}

/// Single-slot contractions of composite symbolic tensors, which
/// `ParamTensor::contract` may route to a grouped or a selector kernel.
///
/// Every component is a distinct sum, so each output component sums many
/// distinct products, or copies one target component up to its sign.
struct ParamContraction;

impl ParamContraction {
    /// The contracted dimensions of the grouped operations. Adding each
    /// product to a partial sum takes quadratic time in them.
    const GROUPED_DIM: usize = 1024;
    const INTERLEAVED_DIM: usize = 512;
    const SELECTOR_DIM: usize = 32;
    /// A selector contraction only copies target components, so a sample
    /// repeats it to last a few milliseconds.
    const SELECTOR_DENSE_REPETITIONS: NonZeroUsize = NonZeroUsize::new(8).unwrap();
    const SELECTOR_SPARSE_REPETITIONS: NonZeroUsize = NonZeroUsize::new(32).unwrap();

    fn operations() -> Vec<Operation> {
        let selector = Self::signed_permutation();
        let target = [
            Self::slot(Self::SELECTOR_DIM, 5),
            Self::slot(8, 7),
            Self::slot(8, 9),
        ];
        // The shapes below list each operand's slots in the order written. Spenso
        // canonicalizes Euclidean slots by dimension before the components are
        // initialized, so the right-hand dense storage of the first product is
        // `[7, 1024]` and both selector targets are stored as `[8, 8, 32]`.
        vec![
            // `[6, 1024] × [1024, 7]`: the free slots of each operand stay together.
            Operation {
                name: "grouped_single_dense",
                left: Self::dense(&[Self::slot(6, 0), Self::slot(Self::GROUPED_DIM, 5)], 0),
                right: Self::dense(&[Self::slot(Self::GROUPED_DIM, 5), Self::slot(7, 9)], 1),
                repetitions: NonZeroUsize::MIN,
            },
            // `[4, 4, 512] × [4, 512]`: the free slots of the operands interleave.
            Operation {
                name: "grouped_interleaved_dense",
                left: Self::dense(
                    &[
                        Self::slot(4, 0),
                        Self::slot(4, 9),
                        Self::slot(Self::INTERLEAVED_DIM, 5),
                    ],
                    2,
                ),
                right: Self::dense(&[Self::slot(4, 7), Self::slot(Self::INTERLEAVED_DIM, 5)], 3),
                repetitions: NonZeroUsize::MIN,
            },
            // `[32, 32] × [32, 8, 8]`: a signed permutation relabels the target.
            Operation {
                name: "selector_dense",
                left: selector.clone(),
                right: Self::dense(&target, 4),
                repetitions: Self::SELECTOR_DENSE_REPETITIONS,
            },
            // The same contraction with a target that stores one component in four.
            Operation {
                name: "selector_sparse",
                left: selector,
                right: Self::sparse(&target, 5),
                repetitions: Self::SELECTOR_SPARSE_REPETITIONS,
            },
        ]
    }

    fn slot(dim: usize, label: usize) -> Slot {
        Euclidean {}.new_slot(dim, label).to_lib()
    }

    fn structure(slots: &[Slot]) -> OrderedStructure {
        Canonicalized::from_iter(slots.iter().copied()).into_canonical()
    }

    /// The distinct sum `x f(seed, flat) + flat + 1`.
    fn component(seed: usize, flat: usize) -> Atom {
        let tag = function!(
            symbol!("spenso_sample::f"),
            Atom::num(seed as i64),
            Atom::num(flat as i64)
        );
        Atom::var(symbol!("spenso_sample::x")) * tag + Atom::num(flat as i64 + 1)
    }

    fn dense_storage(slots: &[Slot], seed: usize) -> DenseTensor<Atom, OrderedStructure> {
        let structure = Self::structure(slots);
        let size = structure
            .size()
            .expect("benchmark tensors have finite sizes");
        DenseTensor {
            data: (0..size).map(|flat| Self::component(seed, flat)).collect(),
            structure,
        }
    }

    fn dense(slots: &[Slot], seed: usize) -> Data {
        DataTensor::Dense(Self::dense_storage(slots, seed))
    }

    /// Sparse storage of every fourth component.
    fn sparse(slots: &[Slot], seed: usize) -> Data {
        let mut dense = Self::dense_storage(slots, seed);
        for (flat, value) in dense.data.iter_mut().enumerate() {
            if flat % 4 != 0 {
                *value = Atom::Zero;
            }
        }
        DataTensor::Sparse(dense.to_sparse())
    }

    /// The dense matrix that maps coordinate `c` of the contracted slot to
    /// `±(5c + 3) mod 32` of the free slot, negated for every third `c`.
    fn signed_permutation() -> Data {
        let dim = Self::SELECTOR_DIM;
        let contracted = Self::slot(dim, 5);
        let structure = Self::structure(&[contracted, Self::slot(dim, 30)]);
        let contracted_first = structure.external_structure()[0] == contracted;
        let mut data = vec![Atom::Zero; dim * dim];
        for coordinate in 0..dim {
            let image = (coordinate * 5 + 3) % dim;
            let flat = if contracted_first {
                coordinate * dim + image
            } else {
                image * dim + coordinate
            };
            data[flat] = Atom::num(if coordinate % 3 == 0 { -1 } else { 1 });
        }
        DataTensor::Dense(DenseTensor { data, structure })
    }
}

/// The timings and canonical witness of one operation.
struct Measurement {
    operation: &'static str,
    repetitions: NonZeroUsize,
    admit: Vec<Duration>,
    contract: Vec<Duration>,
    witness: Witness,
}

impl Operation {
    fn admit(&self) -> (Tensor, Tensor) {
        (
            ParamTensor::composite(self.left.clone()),
            ParamTensor::composite(self.right.clone()),
        )
    }

    /// Contract freshly admitted operands in every iteration. One untimed warmup
    /// supplies the result that every timed contraction must reproduce exactly.
    fn measure(&self, iterations: NonZeroUsize) -> Result<Measurement> {
        let iterations = iterations.get();
        let (left, right) = self.admit();
        let expected = left.contract(&right)?.tensor;
        let mut measurement = Measurement {
            operation: self.name,
            repetitions: self.repetitions,
            admit: Vec::with_capacity(iterations),
            contract: Vec::with_capacity(iterations),
            witness: Witness::of(&expected)?,
        };
        for _ in 0..iterations {
            let started = Instant::now();
            let operands = (0..self.repetitions.get())
                .map(|_| self.admit())
                .collect::<Vec<_>>();
            measurement.admit.push(started.elapsed());
            let started = Instant::now();
            let results = operands
                .iter()
                .map(|(left, right)| hint::black_box(left).contract(hint::black_box(right)))
                .collect::<Result<Vec<_>, _>>()?;
            measurement.contract.push(started.elapsed());
            ensure!(
                results.iter().all(|result| result.tensor == expected),
                "a timed {} result differs from its warmup",
                self.name
            );
        }
        Ok(measurement)
    }
}

/// Storage of a contraction result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Storage {
    Dense,
    Sparse,
}

impl Storage {
    fn name(self) -> &'static str {
        match self {
            Self::Dense => "dense",
            Self::Sparse => "sparse",
        }
    }
}

/// The exact canonical result of a contraction, independent of how each
/// revision groups or orders the products of a component.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Witness {
    storage: Storage,
    /// The ordered tensor interface.
    slots: Vec<String>,
    slots_digest: Digest,
    /// The expanded canonical string of every component in flat-index order,
    /// absent sparse components included.
    components: Vec<String>,
    digest: Digest,
    nonzero_components: usize,
    /// Terms of all expanded components.
    terms: usize,
}

impl Witness {
    fn of(tensor: &Data) -> Result<Self> {
        let structure = tensor.structure();
        let size = structure.size()?;
        let (storage, values) = match tensor {
            DataTensor::Dense(dense) => {
                ensure!(dense.data.len() == size, "dense result has a wrong size");
                (Storage::Dense, dense.data.iter().collect::<Vec<_>>())
            }
            DataTensor::Sparse(sparse) => {
                ensure!(
                    sparse.elements.keys().all(|flat| usize::from(*flat) < size),
                    "sparse result stores a component outside its structure"
                );
                let values = (0..size)
                    .map(|flat| sparse.elements.get(&flat.into()).unwrap_or(&sparse.zero))
                    .collect();
                (Storage::Sparse, values)
            }
        };
        let (mut nonzero_components, mut terms) = (0, 0);
        let components = values
            .into_iter()
            .map(|value| {
                let expanded = value.expand();
                if !expanded.is_zero() {
                    nonzero_components += 1;
                }
                terms += match expanded.as_view() {
                    AtomView::Add(sum) => sum.get_nargs(),
                    _ if expanded.is_zero() => 0,
                    _ => 1,
                };
                expanded.to_canonical_string()
            })
            .collect::<Vec<_>>();
        let slots = structure
            .external_structure()
            .iter()
            .map(|slot| slot.to_atom().to_canonical_string())
            .collect::<Vec<_>>();
        Ok(Self {
            storage,
            slots_digest: Digest::ordered(&slots),
            slots,
            digest: Digest::ordered(&components),
            components,
            nonzero_components,
            terms,
        })
    }
}

/// A SHA-256 digest (FIPS 180-4), kept as the eight words that a numeric gate
/// can compare. Implemented here because `spenso` has no SHA-2 dependency.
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

impl Measurement {
    fn mean(samples: &[Duration]) -> f64 {
        samples.iter().sum::<Duration>().as_secs_f64() / samples.len() as f64
    }

    fn json(&self) -> Value {
        let Witness {
            storage,
            slots,
            slots_digest,
            components,
            digest,
            nonzero_components,
            terms,
        } = &self.witness;
        json!({
            "name": self.operation,
            "repetitions": self.repetitions,
            "seconds_per_sample": Self::mean(&self.contract),
            "admit_seconds_per_sample": Self::mean(&self.admit),
            "sample_seconds": self.contract.iter().map(Duration::as_secs_f64).collect::<Vec<_>>(),
            // `Operation::measure` fails instead of reporting a disagreement.
            "warmup_agrees": true,
            "canonical_sha256_words": digest.0,
            "canonical_terms": terms,
            "slot_count": slots.len(),
            "storage": storage.name(),
            "components": components.len(),
            "nonzero_components": nonzero_components,
            "canonical_sha256": digest.to_string(),
            "canonical_slots_sha256_words": slots_digest.0,
            "canonical_slots": slots,
        })
    }
}

fn main() -> Result<()> {
    // The output path may be any operating-system path; only the case name
    // and the iteration count must be text.
    let arguments = env::args_os().skip(1).collect::<Vec<_>>();
    let [name, iterations, output] = arguments.as_slice() else {
        bail!("usage: spenso_sample CASE ITERATIONS OUTPUT_JSON");
    };
    let name = name.to_str().context("CASE must be valid UTF-8")?;
    let iterations: NonZeroUsize = iterations
        .to_str()
        .context("ITERATIONS must be valid UTF-8")?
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
    let report = json!({
        "commit": commit,
        "case": case.name,
        "warmup_iterations": 1,
        "timed_iterations": iterations,
        "operations": measurements.iter().map(Measurement::json).collect::<Vec<_>>(),
    });
    fs::write(output, report.to_string() + "\n")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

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

    #[test]
    fn cases_are_found_by_name() {
        assert_eq!(
            Case::named("param-contraction").unwrap().name,
            "param-contraction"
        );
        assert!(Case::named("absent").is_err());
    }

    // The Nix build has no license and skips `licensed_` tests; it installs this
    // test binary for the invoking user to run them.
    #[test]
    fn licensed_param_contractions_match_the_generic_dense_contraction() {
        set_symbolica_rayon_enabled(SymbolicParallelism::Serial);
        let operations = (Case::named("param-contraction").unwrap().operations)();
        assert_eq!(
            operations
                .iter()
                .map(|operation| operation.name)
                .collect::<Vec<_>>(),
            [
                "grouped_single_dense",
                "grouped_interleaved_dense",
                "selector_dense",
                "selector_sparse",
            ]
        );
        // Euclidean slots are stored by dimension, whatever order lists them.
        let stored_dims = |tensor: &Data| {
            tensor
                .structure()
                .shape()
                .into_iter()
                .map(|dim| usize::try_from(dim).unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(stored_dims(&operations[0].right), [7, 1024]);
        for selector in &operations[2..] {
            assert_eq!(stored_dims(&selector.right), [8, 8, 32]);
        }
        let densified = |tensor: &Data| match tensor {
            DataTensor::Dense(dense) => DataTensor::Dense(dense.clone()),
            DataTensor::Sparse(sparse) => DataTensor::Dense(sparse.to_dense()),
        };
        for (operation, (slots, nonzero)) in operations.iter().zip([
            (2, 6 * 7),
            (3, 4 * 4 * 4),
            (3, 32 * 8 * 8),
            (3, 32 * 8 * 8 / 4),
        ]) {
            let first = operation.measure(NonZeroUsize::MIN).unwrap().witness;
            assert_eq!(operation.measure(NonZeroUsize::MIN).unwrap().witness, first);
            // A mixed contraction stores its result densely, like the generic one.
            assert_eq!(first.storage, Storage::Dense, "{}", operation.name);
            assert_eq!(first.slots.len(), slots, "{}", operation.name);
            assert_eq!(first.nonzero_components, nonzero, "{}", operation.name);
            assert_eq!(first.digest, Digest::ordered(&first.components));
            assert_eq!(first.slots_digest, Digest::ordered(&first.slots));
            // The data-tensor contraction of dense operands takes the generic path.
            let generic = densified(&operation.left)
                .contract(&densified(&operation.right))
                .unwrap();
            assert_eq!(Witness::of(&generic).unwrap(), first, "{}", operation.name);
        }
    }
}
