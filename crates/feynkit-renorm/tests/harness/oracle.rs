//! A test-only evaluator of the Python package's functionals on explicit
//! samples over `GF(p)`.
//!
//! It follows the conventions documented in `hepkit_renorm` (`fingerprint.py`,
//! `functional.py`, `tensors.py`) and shares with the package the rule for closed
//! spinor cycles; it was written after reading that code, so it is a second
//! implementation, not a blind one. It differs in the route: it contracts every
//! monomial directly with the polarisations, where the package first builds a
//! symbolic vertex function, and it builds the Dirac matrices itself. The group
//! tables and the image of `i` are read from the exported samples and are
//! therefore not checked here. It is slow, knows nothing about bases or classes,
//! and is not the production engine.

use std::{collections::HashMap, rc::Rc};

use serde_json::Value;
use symbolica::{
    atom::{Atom, AtomView},
    coefficient::CoefficientView,
    parser::ParseSettings,
};

/// Parses a canonical string of the package.
pub fn parse(text: &str) -> Result<Atom, String> {
    Atom::parse(text, "feynkit_renorm_oracle", ParseSettings::symbolica())
}

/// Arithmetic in `GF(p)`, `p < 2^31`.
#[derive(Clone, Copy, Debug)]
pub struct Field {
    pub p: u64,
}

impl Field {
    pub fn add(self, a: u64, b: u64) -> u64 {
        (a + b) % self.p
    }

    pub fn mul(self, a: u64, b: u64) -> u64 {
        a * b % self.p
    }

    pub fn neg(self, a: u64) -> u64 {
        (self.p - a) % self.p
    }

    pub fn pow(self, mut base: u64, mut exponent: u64) -> u64 {
        let mut value = 1;
        base %= self.p;
        while exponent > 0 {
            if exponent & 1 == 1 {
                value = self.mul(value, base);
            }
            base = self.mul(base, base);
            exponent >>= 1;
        }
        value
    }

    pub fn inv(self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "inverse of zero");
        self.pow(a, self.p - 2)
    }

    fn decimal(self, text: &str) -> u64 {
        let (negative, digits) = match text.strip_prefix('-') {
            Some(rest) => (true, rest),
            None => (false, text),
        };
        let value = digits.bytes().fold(0, |value, digit| {
            assert!(digit.is_ascii_digit(), "integer {text}");
            (value * 10 + u64::from(digit - b'0')) % self.p
        });
        if negative { self.neg(value) } else { value }
    }

    /// The image of a rational `n/d` given as text.
    pub fn rational(self, text: &str) -> u64 {
        match text.split_once('/') {
            Some((n, d)) => self.mul(self.decimal(n), self.inv(self.decimal(d))),
            None => self.decimal(text),
        }
    }
}

/// A dense tensor over `GF(p)`, row-major.
#[derive(Clone, Debug)]
pub struct Tensor {
    pub shape: Vec<usize>,
    pub data: Vec<u64>,
}

impl Tensor {
    pub fn zeros(shape: &[usize]) -> Self {
        Self {
            shape: shape.to_vec(),
            data: vec![0; shape.iter().product()],
        }
    }

    pub fn from_json(value: &Value) -> Self {
        Self {
            shape: value["shape"]
                .as_array()
                .expect("shape")
                .iter()
                .map(|n| n.as_u64().expect("shape") as usize)
                .collect(),
            data: value["data"]
                .as_array()
                .expect("data")
                .iter()
                .map(|n| n.as_u64().expect("data"))
                .collect(),
        }
    }

    /// The sub-tensor at index `k` of the first axis.
    pub fn slice(&self, k: usize) -> Self {
        let size: usize = self.shape[1..].iter().product();
        Self {
            shape: self.shape[1..].to_vec(),
            data: self.data[k * size..(k + 1) * size].to_vec(),
        }
    }

    fn strides(&self) -> Vec<usize> {
        let mut strides = vec![1; self.shape.len()];
        for k in (0..self.shape.len().saturating_sub(1)).rev() {
            strides[k] = strides[k + 1] * self.shape[k + 1];
        }
        strides
    }
}

/// A tensor with a label on every axis; `lorentz` labels carry the metric weight of their contraction.
#[derive(Clone)]
struct Operand {
    tensor: Rc<Tensor>,
    labels: Vec<usize>,
}

/// The explicit tensors of one dimension `D` over one prime.
pub struct Representation {
    pub field: Field,
    pub dimension: usize,
    pub i: u64,
    pub spinor: usize,
    trace_norm: u64,
    metric: Vec<u64>,
    constants: HashMap<String, Rc<Tensor>>,
    generations: usize,
    groups: HashMap<String, GroupTables>,
}

struct GroupTables {
    n: usize,
    dim_adjoint: usize,
    generators: Rc<Tensor>,
    structure: Rc<Tensor>,
    symmetric: Rc<Tensor>,
    epsilon: Rc<Tensor>,
}

fn kronecker(f: Field, a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let (ra, ca, rb, cb) = (a.len(), a[0].len(), b.len(), b[0].len());
    (0..ra * rb)
        .map(|r| {
            (0..ca * cb)
                .map(|c| f.mul(a[r / rb][c / cb], b[r % rb][c % cb]))
                .collect()
        })
        .collect()
}

fn product(f: Field, a: &[Vec<u64>], b: &[Vec<u64>]) -> Vec<Vec<u64>> {
    (0..a.len())
        .map(|r| {
            (0..b[0].len())
                .map(|c| {
                    a[r].iter()
                        .enumerate()
                        .fold(0, |sum, (k, x)| f.add(sum, f.mul(*x, b[k][c])))
                })
                .collect()
        })
        .collect()
}

fn scaled(f: Field, c: u64, a: &[Vec<u64>]) -> Vec<Vec<u64>> {
    a.iter()
        .map(|row| row.iter().map(|x| f.mul(c, *x)).collect())
        .collect()
}

pub fn sign_of(permutation: &[usize]) -> bool {
    let mut odd = false;
    for (k, x) in permutation.iter().enumerate() {
        for y in &permutation[k + 1..] {
            odd ^= x > y;
        }
    }
    odd
}

fn permutations(items: &[usize]) -> Vec<Vec<usize>> {
    if items.is_empty() {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for (k, x) in items.iter().enumerate() {
        let mut rest = items.to_vec();
        rest.remove(k);
        for mut tail in permutations(&rest) {
            tail.insert(0, *x);
            out.push(tail);
        }
    }
    out
}

fn epsilon_tensor(f: Field, dimension: usize, rank: usize) -> Tensor {
    let mut tensor = Tensor::zeros(&vec![dimension; rank]);
    let strides = tensor.strides();
    for permutation in permutations(&(0..rank).collect::<Vec<_>>()) {
        let position: usize = permutation.iter().zip(&strides).map(|(k, s)| k * s).sum();
        tensor.data[position] = if sign_of(&permutation) { f.p - 1 } else { 1 };
    }
    tensor
}

impl Representation {
    /// The representation of one dimension, from the exported samples document (`samples/<model>.json.gz`).
    pub fn new(document: &Value, generations: usize) -> Self {
        let field = Field {
            p: document["prime"].as_u64().expect("prime"),
        };
        let dimension = document["dimension"].as_u64().expect("dimension") as usize;
        let i = document["i"].as_u64().expect("i");
        assert_eq!(field.mul(i, i), field.p - 1, "i^2 = -1");
        let k = (dimension - 4) / 2;
        let spinor = 4 << k;
        let metric: Vec<u64> = (0..dimension)
            .map(|mu| if mu == 0 { 1 } else { field.p - 1 })
            .collect();
        let mut this = Self {
            field,
            dimension,
            i,
            spinor,
            trace_norm: field.inv(1 << k),
            metric,
            constants: HashMap::new(),
            generations,
            groups: HashMap::new(),
        };
        this.dirac(k);
        this.lorentz();
        for (name, group) in document["groups"].as_object().expect("groups") {
            let n = group["n"].as_u64().expect("n") as usize;
            this.groups.insert(
                name.clone(),
                GroupTables {
                    n,
                    dim_adjoint: group["dim_adjoint"].as_u64().expect("dim_adjoint") as usize,
                    generators: Rc::new(Tensor::from_json(&group["generators"])),
                    structure: Rc::new(Tensor::from_json(&group["structure_constants"])),
                    symmetric: Rc::new(Tensor::from_json(&group["d_tensor"])),
                    epsilon: Rc::new(epsilon_tensor(field, n, n)),
                },
            );
        }
        this
    }

    fn matrices(&mut self, name: &str, matrices: &[Vec<Vec<u64>>]) {
        let n = self.spinor;
        let mut tensor = Tensor::zeros(&[matrices.len(), n, n]);
        for (mu, m) in matrices.iter().enumerate() {
            for (s, row) in m.iter().enumerate() {
                for (t, value) in row.iter().enumerate() {
                    tensor.data[(mu * n + s) * n + t] = *value;
                }
            }
        }
        self.constants.insert(name.to_owned(), Rc::new(tensor));
    }

    /// The Dirac representation, extended to `4 + 2k` dimensions by `Gamma^(4+j) = gamma5 x i E_j`.
    fn dirac(&mut self, k: usize) {
        let f = self.field;
        let (one, zero, minus, i, mi) = (1, 0, f.p - 1, self.i, f.neg(self.i));
        let sigma = [
            vec![vec![zero, one], vec![one, zero]],
            vec![vec![zero, mi], vec![i, zero]],
            vec![vec![one, zero], vec![zero, minus]],
        ];
        let identity2 = vec![vec![one, zero], vec![zero, one]];
        let mut gamma4 = vec![{
            let mut m = vec![vec![0; 4]; 4];
            for (s, value) in [one, one, minus, minus].into_iter().enumerate() {
                m[s][s] = value;
            }
            m
        }];
        for pauli in &sigma {
            let mut m = vec![vec![0; 4]; 4];
            for s in 0..2 {
                for t in 0..2 {
                    m[s][t + 2] = pauli[s][t];
                    m[s + 2][t] = f.neg(pauli[s][t]);
                }
            }
            gamma4.push(m);
        }
        let mut gamma5 = gamma4[0].clone();
        for m in &gamma4[1..] {
            gamma5 = product(f, &gamma5, m);
        }
        let gamma5 = scaled(f, i, &gamma5);
        let size = 1 << k;
        let unit: Vec<Vec<u64>> = (0..size)
            .map(|r| (0..size).map(|c| u64::from(r == c)).collect())
            .collect();
        let mut euclidean = Vec::new();
        for m in 0..k {
            for pauli in [&sigma[0], &sigma[1]] {
                let mut e = vec![vec![1]];
                for _ in 0..m {
                    e = kronecker(f, &e, &sigma[2]);
                }
                e = kronecker(f, &e, pauli);
                for _ in m + 1..k {
                    e = kronecker(f, &e, &identity2);
                }
                euclidean.push(e);
            }
        }
        let mut gammas: Vec<_> = gamma4.iter().map(|m| kronecker(f, m, &unit)).collect();
        for e in &euclidean {
            gammas.push(kronecker(f, &gamma5, &scaled(f, i, e)));
        }
        assert_eq!(gammas.len(), self.dimension);
        let zero_matrix = vec![vec![0; self.spinor]; self.spinor];
        let bar: Vec<_> = (0..self.dimension)
            .map(|mu| {
                if mu < 4 {
                    gammas[mu].clone()
                } else {
                    zero_matrix.clone()
                }
            })
            .collect();
        let hat: Vec<_> = (0..self.dimension)
            .map(|mu| {
                if mu < 4 {
                    zero_matrix.clone()
                } else {
                    gammas[mu].clone()
                }
            })
            .collect();
        self.matrices("gamma", &gammas);
        self.matrices("gammabar", &bar);
        self.matrices("gammahat", &hat);
        let chiral = kronecker(f, &gamma5, &unit);
        let half = f.inv(2);
        let projector = |sign: u64| -> Vec<Vec<u64>> {
            chiral
                .iter()
                .enumerate()
                .map(|(s, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(t, x)| f.mul(half, f.add(u64::from(s == t), f.mul(sign, *x))))
                        .collect()
                })
                .collect()
        };
        let (left, right) = (projector(minus), projector(one));
        for (name, matrix) in [("gamma5", chiral.clone()), ("PL", left), ("PR", right)] {
            let n = self.spinor;
            let tensor = Tensor {
                shape: vec![n, n],
                data: matrix.into_iter().flatten().collect(),
            };
            self.constants.insert(name.to_owned(), Rc::new(tensor));
        }
    }

    fn lorentz(&mut self) {
        let (f, n) = (self.field, self.dimension);
        for (name, keep) in [("g", 0..n), ("gbar", 0..4), ("ghat", 4..n)] {
            let mut tensor = Tensor::zeros(&[n, n]);
            for mu in keep {
                tensor.data[mu * n + mu] = self.metric[mu];
            }
            self.constants.insert(name.to_owned(), Rc::new(tensor));
        }
        let mut eps = Tensor::zeros(&[n; 4]);
        for permutation in permutations(&[0, 1, 2, 3]) {
            let position = permutation.iter().fold(0, |position, mu| position * n + mu);
            eps.data[position] = if sign_of(&permutation) { f.p - 1 } else { 1 };
        }
        self.constants.insert("eps".to_owned(), Rc::new(eps));
    }

    fn identity(n: usize) -> Rc<Tensor> {
        let mut tensor = Tensor::zeros(&[n, n]);
        for k in 0..n {
            tensor.data[k * n + k] = 1;
        }
        Rc::new(tensor)
    }
}

/// The samples of one class in one dimension.
pub struct ClassSamples {
    pub legs: Vec<String>,
    momenta: Tensor,
    polarisations: Vec<Tensor>,
    parameters: HashMap<String, Tensor>,
}

/// A deterministic random stream (SplitMix64). It needs no relation to the oracle's generator: the samples it draws
/// are written out as explicit numbers.
pub struct Stream(u64);

impl Stream {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn below(&mut self, bound: u64) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        (z ^ (z >> 31)) % bound
    }
}

impl ClassSamples {
    /// Fresh samples of the same class and shapes (conserved momenta, uniform polarisations) from another stream.
    pub fn redrawn(&self, stream: &mut Stream, field: Field) -> Self {
        let mut this = Self {
            legs: self.legs.clone(),
            momenta: self.momenta.clone(),
            polarisations: self.polarisations.clone(),
            parameters: self.parameters.clone(),
        };
        for polarisation in &mut this.polarisations {
            for value in &mut polarisation.data {
                *value = stream.below(field.p);
            }
        }
        let shape = this.momenta.shape.clone();
        let (samples, legs, dimension) = (shape[0], shape[1], shape[2]);
        for k in 0..samples {
            let mut total = vec![0; dimension];
            for leg in 0..legs {
                for (mu, sum) in total.iter_mut().enumerate() {
                    let value = if leg + 1 < legs {
                        stream.below(field.p)
                    } else {
                        field.neg(*sum)
                    };
                    this.momenta.data[(k * legs + leg) * dimension + mu] = value;
                    *sum = field.add(*sum, value);
                }
            }
        }
        this
    }

    /// The number of samples.
    pub fn count(&self) -> usize {
        self.momenta.shape[0]
    }

    /// The explicit numbers of the samples.
    pub fn document(&self) -> Value {
        let array = |t: &Tensor| serde_json::json!({"shape": t.shape, "data": t.data});
        serde_json::json!({
            "momenta": self.momenta.data,
            "polarisations": self.polarisations.iter().map(array).collect::<Vec<_>>(),
        })
    }

    fn new(value: &Value) -> Self {
        let momenta = Tensor::from_json(&value["momenta"]);
        Self {
            legs: value["legs"]
                .as_array()
                .expect("legs")
                .iter()
                .map(|x| x.as_str().expect("leg").to_owned())
                .collect(),
            momenta,
            polarisations: value["polarisations"]
                .as_array()
                .expect("polarisations")
                .iter()
                .map(Tensor::from_json)
                .collect(),
            parameters: value["parameters"]
                .as_object()
                .expect("parameters")
                .iter()
                .map(|(key, tensor)| (key.clone(), Tensor::from_json(tensor)))
                .collect(),
        }
    }
}

/// One explicit space of samples: a dimension, its representation, its scalar
/// parameter values and the samples of every class.
pub struct Space {
    pub representation: Representation,
    scalars: HashMap<String, u64>,
    pub classes: HashMap<String, ClassSamples>,
}

/// The samples document of one model.
pub struct Samples {
    pub spaces: HashMap<usize, Space>,
    pub odd: HashMap<String, bool>,
}

impl Samples {
    pub fn new(document: &Value) -> Self {
        let generations = document["generations"].as_u64().expect("generations") as usize;
        let spaces = document["dimensions"]
            .as_object()
            .expect("dimensions")
            .iter()
            .map(|(dimension, data)| {
                let space = Space {
                    representation: Representation::new(data, generations),
                    scalars: data["scalars"]
                        .as_object()
                        .expect("scalars")
                        .iter()
                        .map(|(name, value)| (name.clone(), value.as_u64().expect("scalar")))
                        .collect(),
                    classes: data["classes"]
                        .as_object()
                        .expect("classes")
                        .iter()
                        .map(|(name, value)| (name.clone(), ClassSamples::new(value)))
                        .collect(),
                };
                (dimension.parse().expect("dimension"), space)
            })
            .collect();
        Self {
            spaces,
            odd: document["odd"]
                .as_object()
                .expect("odd")
                .iter()
                .map(|(name, odd)| (name.clone(), odd.as_bool().expect("odd")))
                .collect(),
        }
    }
}

impl Samples {
    /// Another value of a scalar parameter, in every space; `name` must have a value already.
    pub fn set_scalar(&mut self, name: &str, value: u64) {
        for space in self.spaces.values_mut() {
            *space
                .scalars
                .get_mut(name)
                .unwrap_or_else(|| panic!("no scalar {name}")) = value;
        }
    }
}

/// One tensor factor of a monomial.
#[derive(Clone, Debug, PartialEq)]
pub enum Head {
    /// A head of the package vocabulary.
    Tensor(String),
    /// A flavour matrix (or its conjugate): the value key of the samples.
    Matrix(String),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Factor {
    pub head: Head,
    pub labels: Vec<String>,
}

/// One field occurrence: its slot labels and the labels of its derivatives.
#[derive(Clone, Debug, PartialEq)]
pub struct Occurrence {
    pub field: String,
    pub slots: Vec<String>,
    pub derivatives: Vec<String>,
}

/// A deliberate error in the reading of a functional: the negative controls of the comparison.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mutation {
    /// The Grassmann signs of the leg assignments dropped.
    GrassmannSigns,
    /// The sign of the Levi-Civita symbol.
    LeviCivita,
    /// `+i p` instead of `-i p` per derivative.
    Derivatives,
    /// `PL` and `PR` exchanged.
    Chirality,
    /// The sign of the hatted gamma matrices.
    HattedGammas,
    /// The sign of the structure constants.
    StructureConstants,
}

/// One monomial of a functional.
#[derive(Clone, Debug, PartialEq)]
pub struct Term {
    /// Set by [`Functional::mutated`] with [`Mutation::GrassmannSigns`].
    ignore_odd: bool,
    /// Numeric coefficient as exact `(re, im)` rationals.
    pub number: (String, String),
    /// Scalar parameters with their powers (value keys).
    pub scalars: Vec<(String, i64)>,
    pub factors: Vec<Factor>,
    pub occurrences: Vec<Occurrence>,
}

/// A functional read from a canonical string of the package.
#[derive(Clone, Debug, PartialEq)]
pub struct Functional {
    pub terms: Vec<Term>,
}

const CONJ: &str = "symbolica::conj";
const VOCABULARY: &str = "hepkit_renorm::";
const FIELD: &str = "hepkit_renorm_field::";

fn symbol_name(view: AtomView) -> String {
    match view {
        AtomView::Var(var) => var.get_symbol().get_name().to_owned(),
        AtomView::Fun(fun) => fun.get_symbol().get_name().to_owned(),
        other => panic!("no symbol: {other}"),
    }
}

fn arguments(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Fun(fun) => fun.iter().collect(),
        other => panic!("not a function: {other}"),
    }
}

fn text(view: AtomView) -> String {
    use symbolica::atom::AtomCore;
    view.to_canonical_string()
}

fn rational_text(numerator: i64, denominator: i64) -> String {
    format!("{numerator}/{denominator}")
}

fn number(view: AtomView) -> (String, String) {
    let AtomView::Num(num) = view else {
        panic!("not a number: {view}")
    };
    match num.get_coeff_view() {
        CoefficientView::Natural(a, b, c, d) => (rational_text(a, b), rational_text(c, d)),
        CoefficientView::Large(re, im) => (re.to_rat().to_string(), im.to_rat().to_string()),
        other => panic!("coefficient {other:?}"),
    }
}

/// The space of an index label: its kind and, for group spaces, the gauge factor.
pub fn label_space(label: &str) -> (String, String) {
    let atom = parse(label).expect("label");
    let name = symbol_name(atom.as_view());
    let kind = name
        .strip_prefix(VOCABULARY)
        .expect("label head")
        .to_owned();
    let factor = match kind.as_str() {
        "adj" | "fund" => symbol_name(arguments(atom.as_view())[0])
            .rsplit("::")
            .next()
            .expect("factor")
            .to_owned(),
        _ => String::new(),
    };
    (kind, factor)
}

/// An exact `(re, im)` rational as a Symbolica number.
pub fn rational_atom(number: &(String, String)) -> Atom {
    let parse = |text: &str| crate::oracle::parse(text).expect("number");
    parse(&number.0) + parse(&number.1) * Atom::i()
}

impl Functional {
    /// Reads the sum of monomials `number * scalars * tensors * occ(..) * dv(..)`.
    pub fn parse(text: &str) -> Self {
        let atom = parse(text).unwrap_or_else(|error| panic!("{error}"));
        Self::of(&atom)
    }

    pub fn of(atom: &Atom) -> Self {
        let view = atom.as_view();
        let terms = match view {
            AtomView::Add(sum) => sum.iter().map(Self::term).collect(),
            AtomView::Num(num) if num.is_zero() => Vec::new(),
            other => vec![Self::term(other)],
        };
        Self { terms }
    }

    fn term(view: AtomView) -> Term {
        let mut term = Term {
            ignore_odd: false,
            number: ("1".to_owned(), "0".to_owned()),
            scalars: Vec::new(),
            factors: Vec::new(),
            occurrences: Vec::new(),
        };
        let mut occurrences: Vec<(usize, Occurrence)> = Vec::new();
        let mut derivatives: Vec<(usize, String)> = Vec::new();
        let factors: Vec<AtomView> = match view {
            AtomView::Mul(product) => product.iter().collect(),
            other => vec![other],
        };
        for factor in factors {
            let (base, power) = match factor {
                AtomView::Pow(pow) => {
                    let (base, exponent) = pow.get_base_exp();
                    let (n, d) = number(exponent);
                    assert!(d == "0/1" && n.ends_with("/1"), "exponent {exponent}");
                    (
                        base,
                        n.trim_end_matches("/1").parse::<i64>().expect("exponent"),
                    )
                }
                other => (other, 1),
            };
            match base {
                AtomView::Num(_) => {
                    assert_eq!(power, 1, "power of a number");
                    term.number = number(base);
                }
                AtomView::Var(_) => term.scalars.push((symbol_name(base), power)),
                AtomView::Fun(_) => {
                    let name = symbol_name(base);
                    let args = arguments(base);
                    let short = name.strip_prefix(VOCABULARY);
                    if name == CONJ && matches!(args[0], AtomView::Var(_)) {
                        term.scalars
                            .push((format!("{CONJ}:{}", symbol_name(args[0])), power));
                        continue;
                    }
                    let count = usize::try_from(power).expect("negative power of a tensor");
                    match short {
                        Some("occ") => {
                            assert_eq!(count, 1, "repeated occurrence");
                            let position = number(args[0]).0;
                            let position: usize =
                                position.trim_end_matches("/1").parse().expect("position");
                            let field = symbol_name(args[1])
                                .strip_prefix(FIELD)
                                .expect("field symbol")
                                .to_owned();
                            occurrences.push((
                                position,
                                Occurrence {
                                    field,
                                    slots: args[2..].iter().map(|a| text(*a)).collect(),
                                    derivatives: Vec::new(),
                                },
                            ));
                        }
                        Some("dv") => {
                            let position = number(args[0]).0;
                            let position: usize =
                                position.trim_end_matches("/1").parse().expect("position");
                            for _ in 0..count {
                                derivatives.push((position, text(args[1])));
                            }
                        }
                        _ => {
                            let (head, labels) = if name == CONJ {
                                let inner = args[0];
                                (
                                    Head::Matrix(format!("{CONJ}:{}", symbol_name(inner))),
                                    arguments(inner),
                                )
                            } else if let Some(short) = short {
                                (Head::Tensor(short.to_owned()), args)
                            } else {
                                (Head::Matrix(name.clone()), args)
                            };
                            for _ in 0..count {
                                term.factors.push(Factor {
                                    head: head.clone(),
                                    labels: labels.iter().map(|a| text(*a)).collect(),
                                });
                            }
                        }
                    }
                }
                other => panic!("factor {other} of {view}"),
            }
        }
        occurrences.sort_by_key(|(position, _)| *position);
        for (n, (position, _)) in occurrences.iter().enumerate() {
            assert_eq!(n, *position, "occurrence positions");
        }
        term.occurrences = occurrences.into_iter().map(|(_, o)| o).collect();
        for (position, label) in derivatives {
            term.occurrences[position].derivatives.push(label);
        }
        term
    }

    /// The functional read with a deliberate error.
    pub fn mutated(&self, mutation: Mutation) -> Self {
        let mut this = self.clone();
        for term in &mut this.terms {
            let heads = term.factors.iter().map(|factor| match &factor.head {
                Head::Tensor(name) => name.as_str(),
                Head::Matrix(_) => "",
            });
            let negative = match mutation {
                Mutation::GrassmannSigns => {
                    term.ignore_odd = true;
                    false
                }
                Mutation::LeviCivita => heads.filter(|head| *head == "eps").count() % 2 == 1,
                Mutation::Derivatives => {
                    term.occurrences
                        .iter()
                        .map(|o| o.derivatives.len())
                        .sum::<usize>()
                        % 2
                        == 1
                }
                Mutation::HattedGammas => heads.filter(|head| *head == "gammahat").count() % 2 == 1,
                Mutation::StructureConstants => heads.filter(|head| *head == "f").count() % 2 == 1,
                Mutation::Chirality => {
                    for factor in &mut term.factors {
                        if let Head::Tensor(name) = &mut factor.head {
                            *name = match name.as_str() {
                                "PL" => "PR".to_owned(),
                                "PR" => "PL".to_owned(),
                                other => other.to_owned(),
                            };
                        }
                    }
                    false
                }
            };
            if negative {
                let flip = |text: &str| match text.strip_prefix('-') {
                    Some(rest) => rest.to_owned(),
                    None => format!("-{text}"),
                };
                term.number = (flip(&term.number.0), flip(&term.number.1));
            }
        }
        this
    }

    /// The value of the vertex function of the class on sample `k`.
    pub fn value(&self, samples: &Samples, dimension: usize, class: &str, k: usize) -> u64 {
        let space = &samples.spaces[&dimension];
        let data = &space.classes[class];
        let f = space.representation.field;
        let mut legs = data.legs.clone();
        legs.sort();
        let mut total = 0;
        for term in &self.terms {
            let mut fields: Vec<_> = term.occurrences.iter().map(|o| o.field.clone()).collect();
            fields.sort();
            if fields == legs {
                total = f.add(total, term.value(samples, space, data, k));
            }
        }
        total
    }
}

impl Term {
    /// Every way to give the occurrences the legs of a class: for every occurrence, the number of its leg (the legs of
    /// one field are permuted among its occurrences).
    pub fn assignments(&self, legs: &[String]) -> Vec<Vec<usize>> {
        let mut groups: Vec<(&str, Vec<usize>, Vec<usize>)> = Vec::new();
        for (n, leg) in legs.iter().enumerate() {
            match groups.iter_mut().find(|(field, _, _)| *field == leg) {
                Some((_, _, legs)) => legs.push(n),
                None => groups.push((leg, Vec::new(), vec![n])),
            }
        }
        for (n, occurrence) in self.occurrences.iter().enumerate() {
            groups
                .iter_mut()
                .find(|(field, _, _)| *field == occurrence.field)
                .expect("field of the class")
                .1
                .push(n);
        }
        let mut assignments = vec![vec![0; self.occurrences.len()]];
        for (_, occurrences, legs) in &groups {
            let mut next = Vec::new();
            for base in &assignments {
                for permutation in permutations(legs) {
                    let mut extended = base.clone();
                    for (occurrence, leg) in occurrences.iter().zip(permutation) {
                        extended[*occurrence] = leg;
                    }
                    next.push(extended);
                }
            }
            assignments = next;
        }
        assignments
    }

    /// Every label of the term: of the heads, of the field slots and of the derivatives.
    pub fn labels(&self) -> Vec<String> {
        let heads = self.factors.iter().flat_map(|factor| factor.labels.iter());
        let fields = self
            .occurrences
            .iter()
            .flat_map(|o| o.slots.iter().chain(&o.derivatives));
        heads.chain(fields).cloned().collect()
    }

    fn value(&self, samples: &Samples, space: &Space, data: &ClassSamples, k: usize) -> u64 {
        let r = &space.representation;
        let f = r.field;
        let mut coefficient = f.add(
            f.rational(&self.number.0),
            f.mul(f.rational(&self.number.1), r.i),
        );
        for (name, power) in &self.scalars {
            let value = *space
                .scalars
                .get(name)
                .unwrap_or_else(|| panic!("no value for the scalar {name}"));
            let exponent = power.unsigned_abs();
            let value = f.pow(value, exponent);
            coefficient = f.mul(coefficient, if *power < 0 { f.inv(value) } else { value });
        }
        // (-i) per derivative, p^mu contravariant of the incoming momentum
        let minus_i = f.neg(r.i);
        let derivatives: usize = self.occurrences.iter().map(|o| o.derivatives.len()).sum();
        coefficient = f.mul(coefficient, f.pow(minus_i, derivatives as u64));
        let assignments = self.assignments(&data.legs);
        let mut total = 0;
        for assignment in assignments {
            let leg_of = assignment;
            let odd: Vec<usize> = self
                .occurrences
                .iter()
                .zip(&leg_of)
                .filter(|(o, _)| samples.odd[&o.field])
                .map(|(_, leg)| *leg)
                .collect();
            let value = self.contract(space, data, &leg_of, k);
            let flip = sign_of(&odd) && !self.ignore_odd;
            total = f.add(total, if flip { f.neg(value) } else { value });
        }
        f.mul(coefficient, total)
    }

    fn contract(&self, space: &Space, data: &ClassSamples, leg_of: &[usize], k: usize) -> u64 {
        let r = &space.representation;
        let f = r.field;
        let mut labels: Vec<String> = Vec::new();
        let mut index = |name: &str| -> usize {
            labels.iter().position(|x| x == name).unwrap_or_else(|| {
                labels.push(name.to_owned());
                labels.len() - 1
            })
        };
        let mut operands: Vec<Operand> = Vec::new();
        let mut chain: Vec<Vec<usize>> = Vec::new();
        let mut open: Vec<usize> = Vec::new();
        for factor in &self.factors {
            let tensor = match &factor.head {
                Head::Matrix(key) => Rc::new(
                    data.parameters
                        .get(key)
                        .unwrap_or_else(|| panic!("no flavour matrix {key}"))
                        .slice(k),
                ),
                Head::Tensor(head) => r.tensor(head, &factor.labels),
            };
            let ids: Vec<usize> = factor.labels.iter().map(|x| index(x)).collect();
            chain.push(ids.clone());
            operands.push(Operand {
                tensor,
                labels: ids,
            });
        }
        for (occurrence, leg) in self.occurrences.iter().zip(leg_of) {
            let ids: Vec<usize> = occurrence.slots.iter().map(|x| index(x)).collect();
            open.extend(ids.iter().copied());
            operands.push(Operand {
                tensor: Rc::new(data.polarisations[*leg].slice(k)),
                labels: ids,
            });
            for label in &occurrence.derivatives {
                let id = index(label);
                let momentum = data.momenta.slice(k).slice(*leg);
                operands.push(Operand {
                    tensor: Rc::new(momentum),
                    labels: vec![id],
                });
            }
        }
        let spaces: Vec<(String, String)> = labels.iter().map(|x| label_space(x)).collect();
        let mut counts = vec![0; labels.len()];
        for operand in &operands {
            for id in &operand.labels {
                counts[*id] += 1;
            }
        }
        for (id, count) in counts.iter().enumerate() {
            assert_eq!(*count, 2, "label {} occurs {count} times", labels[id]);
        }
        // closed spinor cycles (traces): connected components of spinor labels that touch no polarisation
        let mut parent: Vec<usize> = (0..labels.len()).collect();
        fn root(parent: &mut [usize], mut x: usize) -> usize {
            while parent[x] != x {
                parent[x] = parent[parent[x]];
                x = parent[x];
            }
            x
        }
        for ids in &chain {
            let spin: Vec<usize> = ids
                .iter()
                .copied()
                .filter(|x| spaces[*x].0 == "spin")
                .collect();
            for pair in spin.windows(2) {
                let (a, b) = (root(&mut parent, pair[0]), root(&mut parent, pair[1]));
                parent[a] = b;
            }
        }
        let mut closed: Vec<usize> = Vec::new();
        for (id, (kind, _)) in spaces.iter().enumerate() {
            if kind == "spin" {
                closed.push(root(&mut parent, id));
            }
        }
        let open_roots: Vec<usize> = open
            .iter()
            .filter(|id| spaces[**id].0 == "spin")
            .map(|id| root(&mut parent, *id))
            .collect();
        closed.sort_unstable();
        closed.dedup();
        closed.retain(|x| !open_roots.contains(x));
        let norm = f.pow(r.trace_norm, closed.len() as u64);
        let weights: Vec<Option<&[u64]>> = spaces
            .iter()
            .map(|(kind, _)| (kind == "lor").then_some(r.metric.as_slice()))
            .collect();
        f.mul(norm, contract_all(f, operands, &weights))
    }
}

impl Representation {
    /// The explicit tensor of a head of the vocabulary.
    fn tensor(&self, head: &str, labels: &[String]) -> Rc<Tensor> {
        if let Some(tensor) = self.constants.get(head) {
            return tensor.clone();
        }
        match head {
            "delta" => {
                let (kind, factor) = label_space(&labels[0]);
                Self::identity(match kind.as_str() {
                    "lor" => self.dimension,
                    "spin" => self.spinor,
                    "flav" => self.generations,
                    "adj" => self.groups[&factor].dim_adjoint,
                    "fund" => self.groups[&factor].n,
                    other => panic!("label kind {other}"),
                })
            }
            "T" | "f" | "dsym" | "epsf" => {
                let (_, factor) = label_space(&labels[0]);
                let group = &self.groups[&factor];
                match head {
                    "T" => group.generators.clone(),
                    "f" => group.structure.clone(),
                    "dsym" => group.symmetric.clone(),
                    _ => group.epsilon.clone(),
                }
            }
            other => panic!("the head {other} has no explicit tensor"),
        }
    }
}

/// `sum over shared labels of a * b` (with the metric weight for Lorentz labels).
fn contract_pair(f: Field, a: &Operand, b: &Operand, weights: &[Option<&[u64]>]) -> Operand {
    let shared: Vec<usize> = a
        .labels
        .iter()
        .copied()
        .filter(|x| b.labels.contains(x))
        .collect();
    let free_a: Vec<usize> = a
        .labels
        .iter()
        .copied()
        .filter(|x| !shared.contains(x))
        .collect();
    let free_b: Vec<usize> = b
        .labels
        .iter()
        .copied()
        .filter(|x| !shared.contains(x))
        .collect();
    let (sa, sb) = (a.tensor.strides(), b.tensor.strides());
    let stride_a = |label: usize| sa[a.labels.iter().position(|x| *x == label).unwrap()];
    let stride_b = |label: usize| sb[b.labels.iter().position(|x| *x == label).unwrap()];
    let size_a = |label: usize| a.tensor.shape[a.labels.iter().position(|x| *x == label).unwrap()];
    let size_b = |label: usize| b.tensor.shape[b.labels.iter().position(|x| *x == label).unwrap()];
    // every label of the pair with its stride in a and in b
    let mut axes: Vec<(usize, usize, usize, Option<&[u64]>)> = Vec::new(); // (size, stride a, stride b, weight)
    let mut out_shape = Vec::new();
    for label in &free_a {
        axes.push((size_a(*label), stride_a(*label), 0, None));
        out_shape.push(size_a(*label));
    }
    for label in &free_b {
        axes.push((size_b(*label), 0, stride_b(*label), None));
        out_shape.push(size_b(*label));
    }
    let free = axes.len();
    for label in &shared {
        axes.push((
            size_a(*label),
            stride_a(*label),
            stride_b(*label),
            weights[*label],
        ));
    }
    let out_size: usize = out_shape.iter().product();
    let mut result = Tensor::zeros(&out_shape);
    let total: usize = axes.iter().map(|x| x.0).product();
    let mut counter = vec![0; axes.len()];
    let (mut pa, mut pb) = (0, 0);
    let mut weight = vec![1u64; axes.len() + 1];
    let out_strides: Vec<usize> = {
        let mut s = vec![1; free];
        for k in (0..free.saturating_sub(1)).rev() {
            s[k] = s[k + 1] * out_shape[k + 1];
        }
        s
    };
    let mut po = 0;
    for _ in 0..total {
        // weight of the shared Lorentz indices (recomputed: the loops are short)
        for (position, (_, _, _, w)) in axes.iter().enumerate() {
            weight[position + 1] = match w {
                Some(w) => f.mul(weight[position], w[counter[position]]),
                None => weight[position],
            };
        }
        let x = a.tensor.data[pa];
        if x != 0 {
            let y = b.tensor.data[pb];
            if y != 0 {
                let value = f.mul(f.mul(x, y), weight[axes.len()]);
                result.data[po] = f.add(result.data[po], value);
            }
        }
        // odometer
        for position in (0..axes.len()).rev() {
            let (size, stride_x, stride_y, _) = axes[position];
            counter[position] += 1;
            pa += stride_x;
            pb += stride_y;
            if position < free {
                po += out_strides[position];
            }
            if counter[position] < size {
                break;
            }
            pa -= size * stride_x;
            pb -= size * stride_y;
            if position < free {
                po -= size * out_strides[position];
            }
            counter[position] = 0;
        }
    }
    assert_eq!(out_size, result.data.len());
    Operand {
        tensor: Rc::new(result),
        labels: free_a.into_iter().chain(free_b).collect(),
    }
}

fn trace(f: Field, a: &Operand, weights: &[Option<&[u64]>]) -> Operand {
    // sums the axes of a repeated label
    for (k, label) in a.labels.iter().enumerate() {
        if let Some(other) = a.labels.iter().skip(k + 1).position(|x| x == label) {
            let other = k + 1 + other;
            let strides = a.tensor.strides();
            let (size, sk, so) = (a.tensor.shape[k], strides[k], strides[other]);
            let labels: Vec<usize> = a
                .labels
                .iter()
                .enumerate()
                .filter(|(n, _)| *n != k && *n != other)
                .map(|(_, x)| *x)
                .collect();
            let shape: Vec<usize> = a
                .tensor
                .shape
                .iter()
                .enumerate()
                .filter(|(n, _)| *n != k && *n != other)
                .map(|(_, x)| *x)
                .collect();
            let keep: Vec<usize> = (0..a.labels.len())
                .filter(|n| *n != k && *n != other)
                .collect();
            let mut tensor = Tensor::zeros(&shape);
            let size_out: usize = shape.iter().product();
            for out in 0..size_out {
                let mut position = 0;
                let mut rest = out;
                for n in keep.iter().rev() {
                    let extent = a.tensor.shape[*n];
                    position += (rest % extent) * strides[*n];
                    rest /= extent;
                }
                let mut sum = 0;
                for x in 0..size {
                    let w = match weights[*label] {
                        Some(w) => w[x],
                        None => 1,
                    };
                    sum = f.add(sum, f.mul(w, a.tensor.data[position + x * (sk + so)]));
                }
                tensor.data[out] = sum;
            }
            return trace(
                f,
                &Operand {
                    tensor: Rc::new(tensor),
                    labels,
                },
                weights,
            );
        }
    }
    a.clone()
}

/// Contracts a closed network completely.
fn contract_all(f: Field, operands: Vec<Operand>, weights: &[Option<&[u64]>]) -> u64 {
    let mut operands: Vec<Operand> = operands.iter().map(|x| trace(f, x, weights)).collect();
    while operands.len() > 1 {
        let mut best: Option<(u64, usize, usize)> = None;
        for a in 0..operands.len() {
            for b in a + 1..operands.len() {
                let (x, y) = (&operands[a], &operands[b]);
                let shared = x.labels.iter().filter(|l| y.labels.contains(l)).count();
                let size: u64 = x
                    .labels
                    .iter()
                    .zip(&x.tensor.shape)
                    .chain(y.labels.iter().zip(&y.tensor.shape))
                    .filter(|(l, _)| !(x.labels.contains(l) && y.labels.contains(l)))
                    .map(|(_, n)| *n as u64)
                    .product();
                // a disconnected product is a last resort
                let key = if shared == 0 {
                    size.saturating_mul(1 << 40)
                } else {
                    size
                };
                if best.is_none_or(|(s, _, _)| key < s) {
                    best = Some((key, a, b));
                }
            }
        }
        let (_, a, b) = best.expect("two operands");
        let y = operands.remove(b);
        let x = operands.remove(a);
        operands.push(contract_pair(f, &x, &y, weights));
    }
    match operands.pop() {
        Some(operand) => {
            assert!(operand.labels.is_empty(), "open labels");
            operand.tensor.data[0]
        }
        None => 1,
    }
}
