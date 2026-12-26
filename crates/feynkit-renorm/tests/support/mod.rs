//! Shared support of the integration tests of `spec`, `fields`, `groups` and
//! `exact`: reading the exported fixtures of the frozen Python oracle and a
//! deterministic stream of sample words.
#![allow(dead_code)]

use std::{fs, io::Read, path::PathBuf};

use feynkit_renorm::exact::{PrimeField, parse_rational};
use flate2::read::GzDecoder;
use serde_json::Value;
use symbolica::domains::rational::Rational;

/// The directory of the exported fixtures (`tests/fixtures`, provenance in
/// `tests/fixtures/provenance.json`).
pub fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A fixture as JSON (`.gz` files are decompressed).
pub fn json(name: &str) -> Value {
    let raw = fs::read(fixtures().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    let bytes = if name.ends_with(".gz") {
        let mut out = Vec::new();
        GzDecoder::new(raw.as_slice())
            .read_to_end(&mut out)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        out
    } else {
        raw
    };
    serde_json::from_slice(&bytes).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// A rational number written by the oracle as text (`"3/2"`) or as an integer.
pub fn rational(value: &Value) -> Rational {
    match value {
        Value::String(s) => parse_rational(s).unwrap_or_else(|e| panic!("{e}")),
        Value::Number(n) => Rational::from(n.as_i64().expect("an integer")),
        other => panic!("not a rational: {other}"),
    }
}

/// An optional string of the oracle's JSON.
pub fn opt_str(value: &Value) -> Option<&str> {
    value.as_str()
}

/// A deterministic stream of 64-bit words (SplitMix64).
pub struct Words(u64);

impl Words {
    pub fn new(seed: u64) -> Self {
        Self(seed ^ 0x5DEE_CE66_D1CE_4E5B)
    }

    pub fn next_word(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A number in `0..n`.
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_word() % n
    }

    /// An element of the field (any residue).
    pub fn element(&mut self, field: &PrimeField) -> u64 {
        self.next_word() % field.p()
    }
}

/// Textbook SU(3) tables (cited): the non-zero structure constants
/// `f_123 = 1`, `f_147 = f_246 = f_257 = f_345 = 1/2`, `f_156 = f_367 = -1/2`,
/// `f_458 = f_678 = sqrt(3)/2`, and the non-zero `d` symbols
/// `d_118 = d_228 = d_338 = -d_888 = 1/sqrt(3)`,
/// `d_146 = d_157 = d_256 = d_344 = d_355 = 1/2`, `d_247 = d_366 = d_377 = -1/2`,
/// `d_448 = d_558 = d_668 = d_778 = -1/(2 sqrt(3))` (M. Gell-Mann, Phys. Rev.
/// 125 (1962) 1067, table I; H. Georgi, Lie Algebras in Particle Physics, 2nd
/// ed., section 7.1; normalisation `Tr(T^a T^b) = delta/2`,
/// `[T^a, T^b] = i f^{abc} T^c`, `{T^a, T^b} = delta/3 + d^{abc} T^c`). The
/// image of `sqrt(3)` is the one the generators fix:
/// `T^8 = diag(1, 1, -2)/sqrt(12)` with the field's root of 12.
pub mod textbook {
    use feynkit_renorm::exact::{FieldArray, PrimeField};

    /// `sqrt(3) = sqrt(12)/2` in the field.
    pub fn sqrt3(f: &PrimeField) -> u64 {
        f.mul(f.sqrt(12).unwrap(), f.inv(2).unwrap())
    }

    /// A totally (anti)symmetric tensor from its listed independent entries
    /// (1-based labels), extended by permutations.
    pub fn from_table(
        f: &PrimeField,
        n: usize,
        entries: &[([usize; 3], u64)],
        antisymmetric: bool,
    ) -> FieldArray {
        let mut out = FieldArray::zeros(&[n, n, n]);
        let perms: [([usize; 3], bool); 6] = [
            ([0, 1, 2], false),
            ([1, 2, 0], false),
            ([2, 0, 1], false),
            ([1, 0, 2], true),
            ([0, 2, 1], true),
            ([2, 1, 0], true),
        ];
        for &(abc, value) in entries {
            for (p, odd) in perms {
                let idx = [abc[p[0]] - 1, abc[p[1]] - 1, abc[p[2]] - 1];
                let v = if antisymmetric && odd {
                    f.neg(value)
                } else {
                    value
                };
                out.set(&idx, v);
            }
        }
        out
    }

    /// The SU(3) structure constants of the table above.
    pub fn su3_f(f: &PrimeField) -> FieldArray {
        let half = f.inv(2).unwrap();
        let s3 = sqrt3(f);
        from_table(
            f,
            8,
            &[
                ([1, 2, 3], 1),
                ([1, 4, 7], half),
                ([2, 4, 6], half),
                ([2, 5, 7], half),
                ([3, 4, 5], half),
                ([1, 5, 6], f.neg(half)),
                ([3, 6, 7], f.neg(half)),
                ([4, 5, 8], f.mul(s3, half)),
                ([6, 7, 8], f.mul(s3, half)),
            ],
            true,
        )
    }

    /// The SU(3) `d` symbols of the table above.
    pub fn su3_d(f: &PrimeField) -> FieldArray {
        let half = f.inv(2).unwrap();
        let r3 = f.inv(sqrt3(f)).unwrap();
        let m = f.neg(f.mul(half, r3));
        from_table(
            f,
            8,
            &[
                ([1, 1, 8], r3),
                ([2, 2, 8], r3),
                ([3, 3, 8], r3),
                ([8, 8, 8], f.neg(r3)),
                ([1, 4, 6], half),
                ([1, 5, 7], half),
                ([2, 5, 6], half),
                ([3, 4, 4], half),
                ([3, 5, 5], half),
                ([2, 4, 7], f.neg(half)),
                ([3, 6, 6], f.neg(half)),
                ([3, 7, 7], f.neg(half)),
                ([4, 4, 8], m),
                ([5, 5, 8], m),
                ([6, 6, 8], m),
                ([7, 7, 8], m),
            ],
            false,
        )
    }
}
