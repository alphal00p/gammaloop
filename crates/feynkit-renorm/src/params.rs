//! Exact dependence on the parameters of the model (couplings, masses):
//! parameter gradings, parametric fingerprints and graded reconstruction.
//!
//! Every linear decision of the Slavnov-Taylor layer is taken over `GF(p)` at a
//! point of parameter space ([`crate::fingerprint`]). The counterterms written
//! into a model need their coefficients as exact polynomials in the
//! parameters. This module provides the two pieces that make that cheap and
//! exact for any model:
//!
//! * **Parametric fingerprints** ([`parametric_rows`]). A local functional `F`
//!   is a polynomial in the parameter symbols, `F = sum_e p^e F_e` with
//!   parameter-free `F_e` ([`ParameterSpace::expand`]). The fingerprints of the
//!   `F_e` are taken once; the fingerprint of `F` at any parameter point is then
//!   the polynomial `sum_e point^e fp(F_e)` ([`ParametricMatrix`]). The samples
//!   of a fingerprinter do not depend on the parameter values, so all points
//!   share the same rows.
//! * **Graded reconstruction** ([`reconstruct`]). The outputs of an exact
//!   computation are evaluated at random points of `GF(p)^n` and interpolated on
//!   an exact monomial support; the rational coefficients are recovered over
//!   several primes ([`PrimeSequence::reconstruct_rationals`]: Chinese
//!   remaindering, confirmed by one more prime; never a single-prime
//!   reconstruction). Complex coefficients are split into real and imaginary
//!   parts with the two embeddings of `i`.
//!
//! # Gradings (derived from `S_0`)
//!
//! * the *loop weight* `w_p`: every monomial of `S_0` with `n` legs has
//!   parameter weight `n - 2` (couplings of three-point vertices weight 1, of
//!   four-point vertices weight 2, masses weight 0); a diagram of order `l` with
//!   `n` external legs then has weight `n - 2 + 2 l`;
//! * the *mass dimension* `dim_p`: every monomial of `S_0` has dimension
//!   `4 + g dim s` at ghost number `g`, shared between fields, derivatives and
//!   parameters (`dim s` from the BRST sources: `4 - dim X^* - dim X`,
//!   [`crate::fields::FieldTable::brst_dimension`]).
//!
//! The `grade` of a monomial is its parameter weight minus `n - 2`; the
//! `excess` its required parameter dimension minus the dimension of its
//! parameters. At order `l` every counterterm and breaking functional has grade
//! `2 l` and excess 0, so the coefficient of a basis element of grade `g_E` and
//! excess `x_E` is a polynomial of weight `2 l - g_E` and dimension `x_E`
//! ([`ParameterSpace::support`]). Both systems of equations are solved exactly;
//! a model without such gradings is refused ([`ParamsError::Grading`]).
//!
//! Parameters may be *fixed* to rational values (the gauge-fixing parameter in
//! Feynman gauge, or all of them): fixed parameters are substituted before the
//! expansion and are not variables of the reconstruction. A complex scalar
//! parameter `y` gives two variables, `y` and `conj(y)` (name `"conj:y"`).
//! Flavour matrices are not variables: their dependence is carried by the
//! flavour structures of the basis elements and their values are sample data
//! of the fingerprints; they enter the gradings through `matrix_weights` and
//! `matrix_dimensions`, and they cannot be fixed.
//!
//! A SYMBOLIC multiplicity `N_g` ([`crate::spec::Multiplicity`]) is a real
//! variable outside `S_0`: loop weight 0, mass dimension 0 (it arises from
//! closed generation cycles without a matrix, one per loop at most), so its
//! exponent is not bounded by the gradings. It gets a BOUNDED axis instead,
//! `N_g^0 .. N_g^l`, the bound derived from the loop order `l` declared with
//! [`ParameterSpace::with_loop_order`] (never typed in); without it the support
//! is refused by name ([`ParamsError::MultiplicityBound`]). Every other free
//! parameter of weight and dimension zero is still refused. `N_g` can be fixed
//! like any scalar parameter (the comparisons at `N_g = 1` and `N_g = 3`).

use std::collections::BTreeMap;

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
};
use thiserror::Error;

use crate::{
    exact::{
        ExactError, FieldMatrix, PrimeField, PrimeSequence, SampleStream,
        reconstruct_rationals_over,
    },
    fingerprint::{FingerprintError, Fingerprinter, ISign, Samples, Value},
    functional::{Density, FunctionalError, LocalFunctional, factors, parameter, terms},
    spec::Model,
};

/// Errors of the parametric layer.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::params::{ParameterSpace, ParamsError};
/// use feynkit_renorm::functional::LocalFunctional;
/// use symbolica::domains::rational::Rational;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let refused = ParameterSpace::new(&model, &LocalFunctional::default(), &[("nothing", Rational::from(1))]);
/// assert!(matches!(refused, Err(ParamsError::UnknownParameter(_))));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Error)]
pub enum ParamsError {
    /// The tree-level action admits no loop-weight or dimension grading, or a
    /// functional has several grades.
    #[error("grading: {0}")]
    Grading(String),
    /// An unknown parameter name.
    #[error("unknown parameter {0}")]
    UnknownParameter(String),
    /// A flavour matrix cannot be fixed.
    #[error("flavour matrices cannot be fixed: {0}")]
    FixedMatrix(String),
    /// Outputs that are not polynomials on their supports (the indices of the outputs).
    #[error("outputs {0:?} are not polynomials on their supports")]
    Inconsistent(Vec<usize>),
    /// A free symbolic multiplicity without the loop order that bounds its
    /// exponent ([`ParameterSpace::with_loop_order`]).
    #[error(
        "MultiplicityBound: the exponent of the symbolic multiplicity {0} is bounded by the loop order, and none is declared"
    )]
    MultiplicityBound(String),
    /// Exact arithmetic.
    #[error(transparent)]
    Exact(#[from] ExactError),
    /// The fingerprint engine.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// The functional algebra.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// A prime offset outside [`crate::certificate::ADMITTED_PRIME_OFFSETS`], refused before any window is built.
    #[error("{0}")]
    PrimeOffset(String),
}

/// Exponents of the free parameters (one per variable of a [`ParameterSpace`]).
///
/// # Examples
///
/// ```
/// let e: feynkit_renorm::params::Exponents = vec![1, 0, 2];
/// assert_eq!(e.iter().sum::<i64>(), 3);
/// ```
pub type Exponents = Vec<i64>;

/// A Gaussian rational `re + i im`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::params::GaussianRational;
/// use symbolica::domains::rational::Rational;
///
/// let z = GaussianRational::real(Rational::new(1, 2));
/// assert!(z.im.is_zero() && !z.is_zero());
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct GaussianRational {
    /// The real part.
    pub re: Rational,
    /// The imaginary part.
    pub im: Rational,
}

impl GaussianRational {
    /// A real number.
    ///
    /// # Examples
    ///
    /// See [`GaussianRational`].
    ///
    /// ```
    /// use feynkit_renorm::params::GaussianRational;
    /// use symbolica::domains::rational::Rational;
    ///
    /// assert_eq!(GaussianRational::real(Rational::from(3)).re, Rational::from(3));
    /// ```
    pub fn real(re: Rational) -> Self {
        Self {
            re,
            im: Rational::zero(),
        }
    }

    /// Whether both parts vanish.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::params::GaussianRational;
    /// use symbolica::domains::rational::Rational;
    ///
    /// assert!(GaussianRational::real(Rational::zero()).is_zero());
    /// ```
    pub fn is_zero(&self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }
}

/// A polynomial in the free parameters: `{exponents: coefficient}`, zero
/// coefficients omitted.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::params::{GaussianRational, Polynomial};
/// use symbolica::domains::rational::Rational;
///
/// let p: Polynomial = [(vec![2, 0], GaussianRational::real(Rational::new(4, 3)))].into_iter().collect();
/// assert_eq!(p.len(), 1);
/// ```
pub type Polynomial = BTreeMap<Exponents, GaussianRational>;

/// The free parameters of a computation, the fixed ones and the derived
/// gradings (module documentation).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{functional::LocalFunctional, params::ParameterSpace};
/// use symbolica::domains::rational::Rational;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let text = "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::H,hepkit_renorm::{real}::fund(hepkit_renorm_factor::{real}::W,0))\
///     *hepkit_renorm::{}::occ(1,hepkit_renorm_field::{}::Hdag,hepkit_renorm::{real}::fund(hepkit_renorm_factor::{real}::W,0))\
///     *hepkit_renorm_param::{real}::m2";
/// let mass = LocalFunctional::from_oracle(model.fields(), text)?;
/// // an action with only a mass term fixes the dimension of m2 (2) but not the weight of the couplings
/// assert!(ParameterSpace::new(&model, &mass, &[]).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct ParameterSpace<'m> {
    model: &'m Model,
    fixed: BTreeMap<String, Rational>,
    names: Vec<String>,
    symbols: Vec<Atom>,
    matrices: Vec<String>,
    matrix_heads: Vec<Symbol>,
    fixed_symbols: Vec<(Atom, Atom)>,
    weights: Vec<Rational>,
    dimensions: Vec<Rational>,
    matrix_weights: BTreeMap<String, Rational>,
    matrix_dimensions: BTreeMap<String, Rational>,
    /// the index of a free symbolic multiplicity among the variables
    multiplicity: Option<usize>,
    /// the loop order that bounds its exponent
    loop_order: Option<u32>,
    /// the parameter expansions of functionals ([`ParameterSpace::expanded`]), shared by the clones of the
    /// space (symbolic work that no prime field, embedding of `i` or dimension changes)
    expansions: Expansions,
}

/// One part of a parameter expansion: the exponents, the part, its leg classes (fields sorted).
pub type ExpandedPart = (Exponents, LocalFunctional, Vec<Vec<String>>);

/// The cache of [`ParameterSpace::expanded`]: functional -> its parts.
type Expansions = std::sync::Arc<std::sync::Mutex<std::collections::HashMap<Atom, std::sync::Arc<Vec<ExpandedPart>>>>>;

fn rational_atom(q: &Rational) -> Atom {
    Atom::num(q.numerator().clone()) / Atom::num(q.denominator().clone())
}

impl<'m> ParameterSpace<'m> {
    /// The parameter space of a model with gradings derived from `action`
    /// (`S_0`) and the `fixed` parameters (specification names).
    ///
    /// # Examples
    ///
    /// See [`ParameterSpace`].
    ///
    /// ```
    /// use feynkit_renorm::{functional::LocalFunctional, params::ParameterSpace};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm")?;
    /// // flavour matrices are not variables and cannot be fixed
    /// assert!(ParameterSpace::new(&model, &LocalFunctional::default(), &[("y_u", Rational::from(1))]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(
        model: &'m Model,
        action: &LocalFunctional,
        fixed: &[(&str, Rational)],
    ) -> Result<Self, ParamsError> {
        let mut every: Vec<String> = model
            .group()
            .factors()
            .iter()
            .map(|f| f.coupling().to_owned())
            .collect();
        every.extend(model.spec().parameters.iter().map(|p| p.name.clone()));
        let multiplicity = model.multiplicity().symbol().map(str::to_owned);
        every.extend(multiplicity.clone());
        let fixed: BTreeMap<String, Rational> = fixed
            .iter()
            .map(|(k, v)| ((*k).to_owned(), v.clone()))
            .collect();
        for name in fixed.keys() {
            if !every.contains(name) {
                return Err(ParamsError::UnknownParameter(name.clone()));
            }
            if model.is_matrix(name) {
                return Err(ParamsError::FixedMatrix(name.clone()));
            }
        }
        let matrices: Vec<String> = model
            .flavour_matrices()
            .iter()
            .map(|m| m.name.clone())
            .collect();
        let mut names = Vec::new();
        let mut symbols = Vec::new();
        let mut fixed_symbols = Vec::new();
        for name in &every {
            let symbol = parameter(model, name)?;
            if let Some(v) = fixed.get(name) {
                fixed_symbols.push((Atom::var(symbol), rational_atom(v)));
                if !symbol.is_real() {
                    fixed_symbols.push((Atom::var(symbol).conj(), rational_atom(v)));
                }
                continue;
            }
            if model.is_matrix(name) || multiplicity.as_ref() == Some(name) {
                continue;
            }
            names.push(name.clone());
            symbols.push(Atom::var(symbol));
            if !symbol.is_real() {
                names.push(format!("conj:{name}"));
                symbols.push(Atom::var(symbol).conj());
            }
        }
        let matrix_heads = matrices
            .iter()
            .map(|n| parameter(model, n))
            .collect::<Result<_, _>>()?;
        let mut space = Self {
            model,
            fixed,
            names,
            symbols,
            matrices,
            matrix_heads,
            fixed_symbols,
            weights: Vec::new(),
            dimensions: Vec::new(),
            matrix_weights: BTreeMap::new(),
            matrix_dimensions: BTreeMap::new(),
            multiplicity: None,
            loop_order: None,
            expansions: Expansions::default(),
        };
        let (w, d) = space.gradings(action)?;
        let k = space.names.len();
        space.weights = w[..k].to_vec();
        space.dimensions = d[..k].to_vec();
        for (j, name) in space.matrices.iter().enumerate() {
            space.matrix_weights.insert(name.clone(), w[k + j].clone());
            space
                .matrix_dimensions
                .insert(name.clone(), d[k + j].clone());
        }
        // a free symbolic multiplicity: the last variable, outside S_0 (weight 0, dimension 0)
        if let Some(name) = multiplicity.filter(|n| !space.fixed.contains_key(n)) {
            space.multiplicity = Some(space.names.len());
            space.symbols.push(Atom::var(parameter(model, &name)?));
            space.names.push(name);
            space.weights.push(Rational::zero());
            space.dimensions.push(Rational::zero());
        }
        Ok(space)
    }

    /// The loop order `l` of the computation: it bounds the exponent of a free
    /// symbolic multiplicity, `N_g^0 .. N_g^l` (one closed generation cycle per
    /// loop at most). Without a free symbolic multiplicity it changes nothing.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{brst::Brst, params::{ParameterSpace, ParamsError}, spec::{Model, SamplingSize}};
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
    /// let brst = Brst::new(&model);
    /// let space = ParameterSpace::new(&model, brst.action()?, &[("xi", Rational::from(1))])?;
    /// assert_eq!(space.names().last().map(String::as_str), Some("N_g"));
    /// let (w, d) = (Rational::from(0), Rational::from(0));
    /// assert!(matches!(space.support(&w, &d), Err(ParamsError::MultiplicityBound(_))));
    /// let support = space.clone().with_loop_order(2).support(&w, &d)?;
    /// assert_eq!(support.iter().map(|e| e[e.len() - 1]).collect::<Vec<_>>(), vec![0, 1, 2]);
    /// // another free parameter of weight and dimension 0 (xi) is still refused
    /// let space = ParameterSpace::new(&model, brst.action()?, &[])?.with_loop_order(2);
    /// assert!(matches!(space.support(&w, &d), Err(ParamsError::Grading(_))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_loop_order(mut self, order: u32) -> Self {
        self.loop_order = Some(order);
        self
    }

    /// The index among the variables of a free symbolic multiplicity (`N_g`),
    /// and the loop order that bounds its exponent; `None` without one.
    pub fn multiplicity_axis(&self) -> Option<(usize, Option<u32>)> {
        self.multiplicity.map(|m| (m, self.loop_order))
    }

    /// The number of variables.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert_eq!(space.len(), 2); // g and m2; the others are fixed
    /// // nothing grades the parameters of an empty action
    /// assert!(ParameterSpace::new(&model, &LocalFunctional::default(), &[]).is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Whether there are no variables.
    ///
    /// # Examples
    ///
    /// See [`ParameterSpace::len`].
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert!(!space.is_empty() && space.len() == 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// The names of the variables (`"conj:<name>"` for a conjugate).
    ///
    /// # Examples
    ///
    /// See [`ParameterSpace::len`].
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert_eq!(space.names(), &["g", "m2"]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The model of the space.
    pub fn model(&self) -> &'m Model {
        self.model
    }

    /// The symbols of the variables (`conj(y)` for a conjugate).
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert_eq!(space.symbols(), &[g.clone(), m2.clone()]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn symbols(&self) -> &[Atom] {
        &self.symbols
    }

    /// The loop weights of the variables.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// // a three-point coupling has weight 1, a mass weight 0
    /// assert_eq!(space.weights(), &[Rational::from(1), Rational::from(0)]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn weights(&self) -> &[Rational] {
        &self.weights
    }

    /// The mass dimensions of the variables.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert_eq!(space.dimensions(), &[Rational::from(0), Rational::from(2)]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn dimensions(&self) -> &[Rational] {
        &self.dimensions
    }

    /// The loop weights of the flavour matrices.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert!(space.matrix_weights().is_empty()); // one generation: no flavour matrix
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn matrix_weights(&self) -> &BTreeMap<String, Rational> {
        &self.matrix_weights
    }

    /// The mass dimensions of the flavour matrices.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert!(space.matrix_dimensions().is_empty());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn matrix_dimensions(&self) -> &BTreeMap<String, Rational> {
        &self.matrix_dimensions
    }

    /// `expr` with the fixed parameters replaced by their values.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let lambda = Atom::var(parameter(&model, "lambda")?);
    /// assert_eq!(space.substitute(&(&lambda * &g)), g.clone()); // lambda is fixed to 1
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn substitute(&self, expr: &Atom) -> Atom {
        let mut out = expr.clone();
        for (symbol, value) in &self.fixed_symbols {
            out = out.replace(symbol.to_pattern()).with(value.to_pattern());
        }
        out
    }

    /// `F = sum_e p^e F_e` with parameter-free `F_e` (fixed parameters substituted).
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let parts = space.expand(&action)?;
    /// assert_eq!(parts.keys().cloned().collect::<Vec<_>>(), vec![vec![0, 1], vec![1, 0]]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn expand(
        &self,
        functional: &LocalFunctional,
    ) -> Result<BTreeMap<Exponents, LocalFunctional>, ParamsError> {
        let fields = self.model.fields();
        let mut out: BTreeMap<Exponents, LocalFunctional> = BTreeMap::new();
        if functional.is_zero() {
            return Ok(out);
        }
        let expr = self.substitute(functional.density().expression()).expand();
        let pairs: Vec<(Atom, Atom)> = if self.symbols.is_empty() {
            vec![(Atom::num(1), expr)]
        } else {
            expr.coefficient_list::<u16>(&self.symbols)
        };
        for (key, coefficient) in pairs {
            let e = self.monomial_exponents(key.as_view())?;
            let part = LocalFunctional::integrate(Density::from_expression(fields, &coefficient)?)?;
            if part.is_zero() {
                continue;
            }
            match out.get_mut(&e) {
                Some(existing) => {
                    *existing = LocalFunctional::integrate(existing.density() + part.density())?;
                }
                None => {
                    out.insert(e, part);
                }
            }
        }
        Ok(out)
    }

    /// [`Self::expand`] of `functional` with the leg classes of every part (fields sorted), computed once
    /// per functional and shared by every user of this space and its clones: the expansion is symbolic and
    /// does not depend on the prime field, the embedding of `i` or the dimension of a fingerprinter.
    ///
    /// # Errors
    ///
    /// As [`Self::expand`]; the leg classes of a part.
    pub fn expanded(
        &self,
        functional: &LocalFunctional,
    ) -> Result<std::sync::Arc<Vec<ExpandedPart>>, ParamsError> {
        let key = functional.density().expression();
        if let Some(hit) = self.expansions.lock().expect("expansions").get(key) {
            return Ok(hit.clone());
        }
        let mut parts = Vec::new();
        for (e, part) in self.expand(functional)? {
            let classes: Vec<Vec<String>> = part
                .leg_classes(self.model.fields())?
                .into_iter()
                .map(|mut c| {
                    c.sort();
                    c
                })
                .collect();
            parts.push((e, part, classes));
        }
        let parts = std::sync::Arc::new(parts);
        self.expansions
            .lock()
            .expect("expansions")
            .insert(key.clone(), parts.clone());
        Ok(parts)
    }

    fn monomial_exponents(&self, key: AtomView) -> Result<Exponents, ParamsError> {
        let mut out = vec![0i64; self.symbols.len()];
        if let AtomView::Num(_) = key {
            return Ok(out);
        }
        for f in factors(key) {
            let (base, n) = match f {
                AtomView::Pow(pow) => {
                    let (b, e) = pow.get_base_exp();
                    let n = crate::functional::small_integer(e)
                        .ok_or_else(|| ParamsError::Grading(format!("power {f}")))?;
                    (b, n)
                }
                other => (other, 1),
            };
            let k = self
                .symbols
                .iter()
                .position(|s| s.as_view() == base)
                .ok_or_else(|| ParamsError::Grading(format!("not a variable: {base}")))?;
            out[k] += n;
        }
        Ok(out)
    }

    /// Number of factors `y(..)` or `conj(y(..))` per flavour matrix in a product term.
    fn matrix_counts(&self, coefficient: AtomView) -> Vec<i64> {
        let mut out = vec![0i64; self.matrix_heads.len()];
        for f in factors(coefficient) {
            let (mut base, n) = match f {
                AtomView::Pow(pow) => {
                    let (b, e) = pow.get_base_exp();
                    (b, crate::functional::small_integer(e).unwrap_or(1))
                }
                other => (other, 1),
            };
            if let AtomView::Fun(fun) = base
                && fun.get_symbol() == Symbol::CONJ
                && let Some(inner) = fun.iter().next()
            {
                base = inner;
            }
            if let AtomView::Fun(fun) = base
                && let Some(k) = self
                    .matrix_heads
                    .iter()
                    .position(|h| *h == fun.get_symbol())
            {
                out[k] += n;
            }
        }
        out
    }

    /// `(exponents with matrix counts, legs, required dimension)` of every monomial.
    fn legs_and_dimension(
        &self,
        functional: &LocalFunctional,
    ) -> Result<Vec<(Vec<i64>, i64, Rational)>, ParamsError> {
        let fields = self.model.fields();
        let ds = self
            .model
            .fields()
            .brst_dimension()
            .map_err(FunctionalError::from)?;
        let mut out = Vec::new();
        for (e, part) in self.expand(functional)? {
            for m in part.density().monomials()? {
                let mut ghost = 0i64;
                let mut dim = Rational::zero();
                let mut derivatives = 0i64;
                for o in &m.occurrences {
                    let info = fields.field(&o.field).map_err(FunctionalError::from)?;
                    ghost += i64::from(info.ghost_number);
                    dim = &dim + &info.dimension;
                    derivatives += o.derivatives.len() as i64;
                }
                let required = Rational::from(4) + Rational::from(ghost) * &ds
                    - dim
                    - Rational::from(derivatives);
                let mut key = e.clone();
                let coefficient = m.coefficient.expand();
                let counts = match terms(&coefficient).first() {
                    Some(t) => self.matrix_counts(*t),
                    None => vec![0; self.matrix_heads.len()],
                };
                key.extend(counts);
                out.push((key, m.occurrences.len() as i64, required));
            }
        }
        Ok(out)
    }

    fn gradings(
        &self,
        action: &LocalFunctional,
    ) -> Result<(Vec<Rational>, Vec<Rational>), ParamsError> {
        let mut rows: Vec<(Vec<i64>, i64, Rational)> = Vec::new();
        for row in self.legs_and_dimension(action)? {
            if !rows.contains(&row) {
                rows.push(row);
            }
        }
        let k = self.names.len() + self.matrices.len();
        if k == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let weight_rhs: Vec<Rational> =
            rows.iter().map(|(_, n, _)| Rational::from(n - 2)).collect();
        let dimension_rhs: Vec<Rational> = rows.iter().map(|(_, _, d)| d.clone()).collect();
        let a: Vec<Vec<i64>> = rows.into_iter().map(|(e, _, _)| e).collect();
        Ok((
            solve_grading(&a, &weight_rhs, k, "loop weight")?,
            solve_grading(&a, &dimension_rhs, k, "dimension")?,
        ))
    }

    /// `(grade, excess)` of a functional (module documentation); refuses a
    /// functional whose monomials do not share them.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// assert_eq!(space.grade(&action)?, (Rational::from(0), Rational::from(0)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn grade(&self, functional: &LocalFunctional) -> Result<(Rational, Rational), ParamsError> {
        let mut weights = self.weights.clone();
        let mut dimensions = self.dimensions.clone();
        for name in &self.matrices {
            weights.push(self.matrix_weights[name].clone());
            dimensions.push(self.matrix_dimensions[name].clone());
        }
        let mut found: Vec<(Rational, Rational)> = Vec::new();
        for (e, n, required) in self.legs_and_dimension(functional)? {
            let w = e
                .iter()
                .zip(&weights)
                .fold(Rational::zero(), |acc, (x, y)| acc + Rational::from(*x) * y);
            let d = e
                .iter()
                .zip(&dimensions)
                .fold(Rational::zero(), |acc, (x, y)| acc + Rational::from(*x) * y);
            let pair = (w - Rational::from(n - 2), required - d);
            if !found.contains(&pair) {
                found.push(pair);
            }
        }
        match found.len() {
            1 => Ok(found.pop().expect("one")),
            _ => Err(ParamsError::Grading(format!(
                "a functional with {} (grade, excess) values",
                found.len()
            ))),
        }
    }

    /// All exponent vectors (non-negative) of the variables with loop weight
    /// `weight` and dimension `dimension`, in a deterministic order (total
    /// degree, then lexicographically decreasing). Refuses an infinite set (a
    /// variable of weight and dimension zero) and negative gradings.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// // weight 2 and dimension 2: g^2 m2
    /// assert_eq!(space.support(&Rational::from(2), &Rational::from(2))?, vec![vec![2, 1]]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn support(
        &self,
        weight: &Rational,
        dimension: &Rational,
    ) -> Result<Vec<Exponents>, ParamsError> {
        let k = self.names.len();
        if k == 0 {
            return Ok(vec![Vec::new()]);
        }
        if let Some(m) = self.multiplicity
            && self.loop_order.is_none()
        {
            return Err(ParamsError::MultiplicityBound(self.names[m].clone()));
        }
        for (i, (w, d)) in self.weights.iter().zip(&self.dimensions).enumerate() {
            if Some(i) == self.multiplicity {
                // the bounded axis of the symbolic multiplicity
                continue;
            }
            if w.is_negative() || d.is_negative() {
                return Err(ParamsError::Grading(
                    "negative parameter weights or dimensions".into(),
                ));
            }
            if w.is_zero() && d.is_zero() {
                return Err(ParamsError::Grading(
                    "a free parameter of weight and dimension zero: the support is not finite"
                        .into(),
                ));
            }
        }
        let mut out = Vec::new();
        fn rec(
            i: usize,
            w: Rational,
            d: Rational,
            cur: &mut Vec<i64>,
            space: &ParameterSpace,
            out: &mut Vec<Exponents>,
        ) {
            if i == space.weights.len() {
                if w.is_zero() && d.is_zero() {
                    out.push(cur.clone());
                }
                return;
            }
            if Some(i) == space.multiplicity {
                // N_g^0 .. N_g^l (weight and dimension 0)
                let l = i64::from(space.loop_order.unwrap_or(0));
                for n in 0..=l {
                    cur.push(n);
                    rec(i + 1, w.clone(), d.clone(), cur, space, out);
                    cur.pop();
                }
                return;
            }
            let (wi, di) = (&space.weights[i], &space.dimensions[i]);
            let mut n = 0i64;
            loop {
                let rw = &w - &(Rational::from(n) * wi);
                let rd = &d - &(Rational::from(n) * di);
                if rw.is_negative() || rd.is_negative() {
                    break;
                }
                cur.push(n);
                rec(i + 1, rw, rd, cur, space, out);
                cur.pop();
                n += 1;
            }
        }
        if !weight.is_negative() && !dimension.is_negative() {
            rec(
                0,
                weight.clone(),
                dimension.clone(),
                &mut Vec::new(),
                self,
                &mut out,
            );
        }
        out.sort_by_key(|e| {
            (
                e.iter().sum::<i64>(),
                e.iter().map(|x| -x).collect::<Vec<_>>(),
            )
        });
        Ok(out)
    }

    /// Fingerprinter values ([`Fingerprinter::with_values`]) for a point of the
    /// variables (field elements) together with the fixed values (a fixed
    /// complex parameter also fixes its conjugate).
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let values = space.values(&[3, 5]);
    /// assert!(values.iter().any(|(n, v)| n == "m2" && *v == feynkit_renorm::fingerprint::Value::Scalar(Rational::from(5))));
    /// assert_eq!(values.len(), 7 + 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn values(&self, point: &[u64]) -> Vec<(String, Value)> {
        let mut out: Vec<(String, Value)> = Vec::new();
        for (name, v) in &self.fixed {
            out.push((name.clone(), Value::Scalar(v.clone())));
            if let Ok(symbol) = parameter(self.model, name)
                && !symbol.is_real()
            {
                out.push((format!("conj:{name}"), Value::Scalar(v.clone())));
            }
        }
        for (name, x) in self.names.iter().zip(point) {
            out.push((name.clone(), Value::Scalar(Rational::from(*x))));
        }
        out
    }

    /// The complex conjugate of a polynomial in the variables: `y <-> conj(y)`
    /// (exponents swapped) and the coefficients conjugated. A polynomial is
    /// real iff it equals its conjugate.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let p: Polynomial = [(vec![1, 0], GaussianRational { re: Rational::from(1), im: Rational::from(2) })].into_iter().collect();
    /// assert_eq!(space.conjugate(&p)[&vec![1, 0]].im, Rational::from(-2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn conjugate(&self, poly: &Polynomial) -> Polynomial {
        let mut perm: Vec<usize> = (0..self.names.len()).collect();
        for (k, n) in self.names.iter().enumerate() {
            if let Some(base) = n.strip_prefix("conj:")
                && let Some(j) = self.names.iter().position(|x| x == base)
            {
                perm[k] = j;
                perm[j] = k;
            }
        }
        poly.iter()
            .map(|(e, c)| {
                (
                    (0..e.len()).map(|k| e[perm[k]]).collect(),
                    GaussianRational {
                        re: c.re.clone(),
                        im: -c.im.clone(),
                    },
                )
            })
            .collect()
    }

    /// `n` deterministic random points with non-zero coordinates.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let field = feynkit_renorm::exact::PrimeField::standard();
    /// let points = space.random_points(&field, 3, 0);
    /// assert!(points.len() == 3 && points.iter().all(|pt| pt.len() == 2 && pt.iter().all(|x| *x != 0)));
    /// assert_eq!(points, space.random_points(&field, 3, 0));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn random_points(&self, field: &PrimeField, n: usize, seed: u64) -> Vec<Vec<u64>> {
        let mut stream = SampleStream::new(&[
            0x504f_494e_5453,
            seed,
            field.p(),
            self.names.len() as u64,
            7,
        ]);
        (0..n)
            .map(|_| {
                (0..self.names.len())
                    .map(|_| stream.nonzero(field))
                    .collect()
            })
            .collect()
    }

    /// The polynomial as a Symbolica expression in the variables' symbols.
    ///
    /// # Examples
    ///
    /// ```
    /// # use feynkit_renorm::{fields::Space, functional::*, params::*};
    /// # use symbolica::{atom::Atom, domains::rational::Rational};
    /// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// # let f = model.fields();
    /// # let h = heads();
    /// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
    /// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
    /// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// # let g = Atom::var(coupling(&model, "W")?);
    /// # let m2 = Atom::var(parameter(&model, "m2")?);
    /// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
    /// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
    /// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
    /// # let mass = Density::monomial(f, m2.clone(),
    /// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
    /// # let action = LocalFunctional::integrate(&current + &mass)?;
    /// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
    /// #     .iter().map(|n| (*n, Rational::from(1))).collect();
    /// # let space = ParameterSpace::new(&model, &action, &fixed)?;
    /// let p: Polynomial = [(vec![2, 1], GaussianRational::real(Rational::new(1, 2)))].into_iter().collect();
    /// assert_eq!(space.expression(&p), (&g * &g * &m2 / Atom::num(2)).expand());
    /// # use symbolica::atom::AtomCore;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn expression(&self, poly: &Polynomial) -> Atom {
        let mut out = Vec::new();
        for (e, c) in poly {
            let mut term = rational_atom(&c.re) + Atom::i() * rational_atom(&c.im);
            for (symbol, k) in self.symbols.iter().zip(e) {
                term *= symbol.pow(Atom::num(*k));
            }
            out.push(term);
        }
        Atom::add_many(out.iter()).expand()
    }
}

fn solve_grading(
    a: &[Vec<i64>],
    rhs: &[Rational],
    k: usize,
    what: &str,
) -> Result<Vec<Rational>, ParamsError> {
    let result = PrimeSequence::standard().reconstruct_rationals(6, |field| {
        let rows: Vec<Vec<u64>> = a
            .iter()
            .map(|r| r.iter().map(|x| field.int(*x)).collect())
            .collect();
        let b: Vec<Vec<u64>> = rhs
            .iter()
            .map(|q| field.rational(q).map(|x| vec![x]))
            .collect::<Result<_, _>>()?;
        if rows.is_empty() {
            return Err(ExactError::InconsistentSystem(vec![]));
        }
        let am = field.matrix(&rows)?;
        let bm = field.matrix(&b)?;
        let x = am.solve_unique(&bm)?;
        Ok(field.entries(&x).into_iter().flatten().collect())
    });
    match result {
        Ok(v) if v.len() == k => Ok(v),
        Ok(_) | Err(_) => Err(ParamsError::Grading(format!(
            "S_0 fixes no unique {what} grading of the parameters"
        ))),
    }
}

// --------------------------------------------------------------------------------- parametric matrices

/// A matrix over `GF(p)` that is a polynomial in the free parameters:
/// `M(point) = sum_e point^e terms[e]` (exponents may be negative: the
/// parameters are non-zero at every point). Matrices are row-major.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
/// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
///
/// let f = PrimeField::standard();
/// let a = ParametricMatrix::new(f.clone(), (2, 2), BTreeMap::from([
///     (vec![1, 0], vec![1, 2, 3, 4]), (vec![0, 2], vec![1, 0, 0, 1])]));
/// assert_eq!(a.at(&[3, 7]), vec![vec![3 + 49, 6], vec![9, 12 + 49]]);
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParametricMatrix {
    field: PrimeField,
    shape: (usize, usize),
    terms: BTreeMap<Exponents, Vec<u64>>,
}

fn power_point(f: &PrimeField, point: &[u64], e: &[i64]) -> Result<u64, ExactError> {
    let mut c = 1;
    for (x, k) in point.iter().zip(e) {
        let v = f.pow(*x, k.unsigned_abs());
        c = f.mul(c, if *k < 0 { f.inv(v)? } else { v });
    }
    Ok(c)
}

impl ParametricMatrix {
    /// A matrix from its terms (each a row-major `rows x columns` array).
    ///
    /// # Examples
    ///
    /// See [`ParametricMatrix`].
    ///
    /// ```
    /// use std::collections::BTreeMap;
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::new(PrimeField::standard(), (1, 2), BTreeMap::from([(vec![1], vec![2, 3])]));
    /// assert_eq!(m.at(&[5]), vec![vec![10, 15]]);
    /// ```
    pub fn new(
        field: PrimeField,
        shape: (usize, usize),
        terms: BTreeMap<Exponents, Vec<u64>>,
    ) -> Self {
        Self {
            field,
            shape,
            terms,
        }
    }

    /// A constant matrix (no parameter dependence).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::from_values(PrimeField::standard(), &[vec![5], vec![6]]);
    /// assert!(m.is_constant() && m.at(&[]) == vec![vec![5], vec![6]]);
    /// ```
    pub fn from_values(field: PrimeField, values: &[Vec<u64>]) -> Self {
        let rows = values.len();
        let cols = values.first().map_or(0, Vec::len);
        let p = field.p();
        let data: Vec<u64> = values.iter().flatten().map(|x| x % p).collect();
        let mut terms = BTreeMap::new();
        if !data.is_empty() {
            terms.insert(Vec::new(), data);
        }
        Self {
            field,
            shape: (rows, cols),
            terms,
        }
    }

    /// `(rows, columns)`.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// assert_eq!(ParametricMatrix::from_values(PrimeField::standard(), &[vec![1, 2]]).shape(), (1, 2));
    /// ```
    pub fn shape(&self) -> (usize, usize) {
        self.shape
    }

    /// The terms by exponent.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// assert_eq!(ParametricMatrix::from_values(PrimeField::standard(), &[vec![1]]).terms().len(), 1);
    /// ```
    pub fn terms(&self) -> &BTreeMap<Exponents, Vec<u64>> {
        &self.terms
    }

    /// The matrix at a point (rows of field elements).
    ///
    /// # Examples
    ///
    /// See [`ParametricMatrix`].
    ///
    /// ```
    /// use std::collections::BTreeMap;
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let f = PrimeField::standard();
    /// let m = ParametricMatrix::new(f.clone(), (1, 1), BTreeMap::from([(vec![-1], vec![1])]));
    /// assert_eq!(f.mul(m.at(&[4])[0][0], 4), 1); // a negative exponent: the inverse
    /// ```
    pub fn at(&self, point: &[u64]) -> Vec<Vec<u64>> {
        let f = &self.field;
        let (r, c) = self.shape;
        let mut out = vec![0u64; r * c];
        let p = f.p();
        for (e, m) in &self.terms {
            let coefficient = power_point(f, point, e).expect("non-zero parameters at every point");
            if coefficient == 0 {
                continue;
            }
            if coefficient == 1 {
                for (o, &x) in out.iter_mut().zip(m) {
                    if x != 0 {
                        let x = if x < p { x } else { x % p };
                        *o = f.add(*o, x);
                    }
                }
            } else {
                let cm = f.to_mont(coefficient);
                for (o, &x) in out.iter_mut().zip(m) {
                    if x != 0 {
                        let x = if x < p { x } else { x % p };
                        *o = f.add(*o, f.mont_mul(x, cm));
                    }
                }
            }
        }
        out.chunks(c.max(1))
            .take(r)
            .map(|row| row.to_vec())
            .collect()
    }

    /// Column 0 of the matrix at `point` (flat `Vec<u64>` of length `rows`),
    /// avoiding per-row `Vec` allocations for single-column right-hand sides.
    pub fn at_col0(&self, point: &[u64]) -> Vec<u64> {
        let f = &self.field;
        let (r, c) = self.shape;
        let mut out = vec![0u64; r];
        if r == 0 || c == 0 {
            return out;
        }
        let p = f.p();
        for (e, m) in &self.terms {
            let coefficient = power_point(f, point, e).expect("non-zero parameters at every point");
            if coefficient == 0 {
                continue;
            }
            if c == 1 {
                if coefficient == 1 {
                    for (o, &x) in out.iter_mut().zip(m) {
                        if x != 0 {
                            let x = if x < p { x } else { x % p };
                            *o = f.add(*o, x);
                        }
                    }
                } else {
                    let cm = f.to_mont(coefficient);
                    for (o, &x) in out.iter_mut().zip(m) {
                        if x != 0 {
                            let x = if x < p { x } else { x % p };
                            *o = f.add(*o, f.mont_mul(x, cm));
                        }
                    }
                }
            } else {
                let cm = f.to_mont(coefficient);
                for (i, o) in out.iter_mut().enumerate() {
                    let x = m[i * c];
                    if x != 0 {
                        let x = if x < p { x } else { x % p };
                        *o = f.add(*o, f.mont_mul(x, cm));
                    }
                }
            }
        }
        out
    }

    /// Whether the matrix does not depend on the parameters.
    ///
    /// # Examples
    ///
    /// See [`ParametricMatrix::from_values`].
    ///
    /// ```
    /// use std::collections::BTreeMap;
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::new(PrimeField::standard(), (1, 1), BTreeMap::from([(vec![0, 1], vec![1])]));
    /// assert!(!m.is_constant());
    /// ```
    pub fn is_constant(&self) -> bool {
        self.terms.keys().all(|e| e.iter().all(|x| *x == 0))
    }

    /// The selected columns.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::from_values(PrimeField::standard(), &[vec![1, 2, 3]]);
    /// assert_eq!(m.columns(&[2, 0]).at(&[]), vec![vec![3, 1]]);
    /// ```
    pub fn columns(&self, cols: &[usize]) -> ParametricMatrix {
        let (r, c) = self.shape;
        let terms = self
            .terms
            .iter()
            .map(|(e, m)| {
                (
                    e.clone(),
                    (0..r)
                        .flat_map(|i| cols.iter().map(move |&j| m[i * c + j]))
                        .collect(),
                )
            })
            .collect();
        ParametricMatrix {
            field: self.field.clone(),
            shape: (r, cols.len()),
            terms,
        }
    }

    /// The selected rows.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::from_values(PrimeField::standard(), &[vec![1], vec![2]]);
    /// assert_eq!(m.rows(&[1]).at(&[]), vec![vec![2]]);
    /// ```
    pub fn rows(&self, rows: &[usize]) -> ParametricMatrix {
        let c = self.shape.1;
        let terms = self
            .terms
            .iter()
            .map(|(e, m)| {
                (
                    e.clone(),
                    rows.iter()
                        .flat_map(|&i| m[i * c..(i + 1) * c].to_vec())
                        .collect(),
                )
            })
            .collect();
        ParametricMatrix {
            field: self.field.clone(),
            shape: (rows.len(), c),
            terms,
        }
    }

    /// The matrix times a field element.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let f = PrimeField::standard();
    /// let m = ParametricMatrix::from_values(f.clone(), &[vec![1]]);
    /// assert_eq!(m.scale(f.int(-1)).at(&[]), vec![vec![f.p() - 1]]);
    /// ```
    pub fn scale(&self, c: u64) -> ParametricMatrix {
        let f = &self.field;
        let p = f.p();
        let cm = f.to_mont(c);
        let terms = self
            .terms
            .iter()
            .map(|(e, m)| {
                (
                    e.clone(),
                    m.iter()
                        .map(|&x| {
                            if x == 0 || c == 0 {
                                0
                            } else {
                                let x = if x < p { x } else { x % p };
                                f.mont_mul(x, cm)
                            }
                        })
                        .collect(),
                )
            })
            .collect();
        ParametricMatrix {
            field: self.field.clone(),
            shape: self.shape,
            terms,
        }
    }

    fn stack(parts: &[ParametricMatrix], horizontal: bool) -> ParametricMatrix {
        let field = parts[0].field.clone();
        let mut keys: Vec<&Exponents> = parts.iter().flat_map(|m| m.terms.keys()).collect();
        keys.sort();
        keys.dedup();
        let rows = if horizontal {
            parts[0].shape.0
        } else {
            parts.iter().map(|m| m.shape.0).sum()
        };
        let cols = if horizontal {
            parts.iter().map(|m| m.shape.1).sum()
        } else {
            parts[0].shape.1
        };
        let mut terms = BTreeMap::new();
        for e in keys {
            let mut data = vec![0u64; rows * cols];
            let mut offset = 0;
            for m in parts {
                let (r, c) = m.shape;
                if let Some(block) = m.terms.get(e) {
                    for i in 0..r {
                        for j in 0..c {
                            let (ri, cj) = if horizontal {
                                (i, offset + j)
                            } else {
                                (offset + i, j)
                            };
                            data[ri * cols + cj] = block[i * c + j];
                        }
                    }
                }
                offset += if horizontal { c } else { r };
            }
            terms.insert(e.clone(), data);
        }
        ParametricMatrix {
            field,
            shape: (rows, cols),
            terms,
        }
    }

    /// Matrices side by side (the same number of rows; at least one).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let f = PrimeField::standard();
    /// let (a, b) = (ParametricMatrix::from_values(f.clone(), &[vec![1]]), ParametricMatrix::from_values(f, &[vec![2]]));
    /// assert_eq!(ParametricMatrix::hstack(&[a, b]).at(&[]), vec![vec![1, 2]]);
    /// ```
    pub fn hstack(parts: &[ParametricMatrix]) -> ParametricMatrix {
        Self::stack(parts, true)
    }

    /// Matrices on top of each other (the same number of columns; at least one).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let f = PrimeField::standard();
    /// let (a, b) = (ParametricMatrix::from_values(f.clone(), &[vec![1]]), ParametricMatrix::from_values(f, &[vec![2]]));
    /// assert_eq!(ParametricMatrix::vstack(&[a, b]).at(&[]), vec![vec![1], vec![2]]);
    /// ```
    pub fn vstack(parts: &[ParametricMatrix]) -> ParametricMatrix {
        Self::stack(parts, false)
    }

    /// Exponent keys padded to `n_vars` entries (constant keys become all zeros).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, params::ParametricMatrix};
    ///
    /// let m = ParametricMatrix::from_values(PrimeField::standard(), &[vec![1]]).padded(2);
    /// assert!(m.terms().contains_key(&vec![0, 0]));
    /// ```
    pub fn padded(&self, n_vars: usize) -> ParametricMatrix {
        let f = &self.field;
        let mut terms: BTreeMap<Exponents, Vec<u64>> = BTreeMap::new();
        for (e, m) in &self.terms {
            let mut key = e.clone();
            key.resize(n_vars, 0);
            match terms.get_mut(&key) {
                Some(existing) => existing
                    .iter_mut()
                    .zip(m)
                    .for_each(|(a, b)| *a = f.add(*a, *b)),
                None => {
                    terms.insert(key, m.clone());
                }
            }
        }
        ParametricMatrix {
            field: self.field.clone(),
            shape: self.shape,
            terms,
        }
    }
}

/// The fingerprints of `functionals` (columns) on the sample blocks (rows, in
/// order) as a polynomial in the variables of `space`: every functional is
/// expanded ([`ParameterSpace::expand`]) and each parameter-free part
/// fingerprinted once; a block whose class a part does not contain is zero
/// without evaluation.
///
/// # Examples
///
/// ```
/// # use feynkit_renorm::{fields::Space, functional::*, params::*};
/// # use symbolica::{atom::Atom, domains::rational::Rational};
/// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// # let f = model.fields();
/// # let h = heads();
/// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
/// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
/// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
/// # let g = Atom::var(coupling(&model, "W")?);
/// # let m2 = Atom::var(parameter(&model, "m2")?);
/// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
/// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
/// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
/// # let mass = Density::monomial(f, m2.clone(),
/// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
/// # let action = LocalFunctional::integrate(&current + &mass)?;
/// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
/// #     .iter().map(|n| (*n, Rational::from(1))).collect();
/// # let space = ParameterSpace::new(&model, &action, &fixed)?;
/// let fp = feynkit_renorm::fingerprint::Fingerprinter::new(&model, feynkit_renorm::exact::PrimeField::standard(), 4)?;
/// let blocks = vec![fp.samples(&["Hdag", "H"], 2, 0)?, fp.samples(&["Hdag", "W", "H"], 2, 0)?];
/// let m = parametric_rows(&fp, &space, &[action.clone()], &blocks)?;
/// // the rows of the mass term go with m2, those of the current with g
/// assert_eq!(m.terms().keys().cloned().collect::<Vec<_>>(), vec![vec![0, 1], vec![1, 0]]);
/// let at = m.at(&[3, 5]);
/// let direct = fp.with_values(space.values(&[3, 5]).iter().map(|(n, v)| (n.as_str(), v.clone())))?;
/// assert_eq!(at[0][0], direct.functional(&action, &blocks[0])?[0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn parametric_rows(
    fp: &Fingerprinter,
    space: &ParameterSpace,
    functionals: &[LocalFunctional],
    blocks: &[Samples],
) -> Result<ParametricMatrix, ParamsError> {
    let f = fp.field();
    let n_rows: usize = blocks.iter().map(Samples::n).sum();
    let cols = functionals.len();
    let k = space.len();
    let mut terms: BTreeMap<Exponents, Vec<u64>> = BTreeMap::new();
    for (j, functional) in functionals.iter().enumerate() {
        // the expansion and its classes, computed once per functional for every fingerprinter
        let expanded = space.expanded(functional)?;
        for (e, part, classes) in expanded.iter() {
            let mut column = Vec::with_capacity(n_rows);
            for samples in blocks {
                let mut key: Vec<String> = samples.legs().iter().map(|l| l.field.clone()).collect();
                key.sort();
                if classes.contains(&key) {
                    column.extend(fp.functional(part, samples)?);
                } else {
                    column.extend(std::iter::repeat_n(0, samples.n()));
                }
            }
            if column.iter().all(|x| *x == 0) {
                continue;
            }
            let mut key = e.clone();
            key.resize(k, 0);
            let block = terms.entry(key).or_insert_with(|| vec![0; n_rows * cols]);
            for (r, v) in column.into_iter().enumerate() {
                block[r * cols + j] = f.add(block[r * cols + j], v);
            }
        }
    }
    Ok(ParametricMatrix::new(f.clone(), (n_rows, cols), terms))
}

/// The images over one prime of the coefficients of outputs that are
/// polynomials on `supports`: `evaluate` at `max(len(support)) + extra_points`
/// deterministic random points, the interpolation systems solved exactly (the
/// flat result lists the coefficients of output `j` on `supports[j]` in order).
/// Refuses outputs that are not polynomials on their supports.
///
/// # Examples
///
/// ```
/// # use feynkit_renorm::{fields::Space, functional::*, params::*};
/// # use symbolica::{atom::Atom, domains::rational::Rational};
/// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// # let f = model.fields();
/// # let h = heads();
/// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
/// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
/// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
/// # let g = Atom::var(coupling(&model, "W")?);
/// # let m2 = Atom::var(parameter(&model, "m2")?);
/// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
/// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
/// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
/// # let mass = Density::monomial(f, m2.clone(),
/// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
/// # let action = LocalFunctional::integrate(&current + &mass)?;
/// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
/// #     .iter().map(|n| (*n, Rational::from(1))).collect();
/// # let space = ParameterSpace::new(&model, &action, &fixed)?;
/// let field = feynkit_renorm::exact::PrimeField::standard();
/// // one output: 3 g^2 m2
/// let support = space.support(&Rational::from(2), &Rational::from(2))?;
/// let c = interpolate_outputs(|pt| Ok(vec![field.mul(3, field.mul(field.mul(pt[0], pt[0]), pt[1]))]),
///     &[support], &space, &field, 0, 2)?;
/// assert_eq!(c, vec![3]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn interpolate_outputs(
    mut evaluate: impl FnMut(&[u64]) -> Result<Vec<u64>, ParamsError>,
    supports: &[Vec<Exponents>],
    space: &ParameterSpace,
    field: &PrimeField,
    seed: u64,
    extra_points: usize,
) -> Result<Vec<u64>, ParamsError> {
    let npts = supports.iter().map(Vec::len).max().unwrap_or(0) + extra_points;
    let points = if space.is_empty() {
        vec![Vec::new()]
    } else {
        space.random_points(field, npts, seed)
    };
    let values: Vec<Vec<u64>> = points
        .iter()
        .map(|pt| evaluate(pt))
        .collect::<Result<_, _>>()?;
    let mut offsets = vec![0usize];
    for s in supports {
        offsets.push(offsets.last().expect("non-empty") + s.len());
    }
    let mut out = vec![0u64; *offsets.last().expect("non-empty")];
    let mut distinct: Vec<&Vec<Exponents>> = supports.iter().collect();
    distinct.sort();
    distinct.dedup();
    for sup in distinct {
        let idx: Vec<usize> = (0..supports.len())
            .filter(|&j| &supports[j] == sup)
            .collect();
        if sup.is_empty() {
            let bad: Vec<usize> = idx
                .iter()
                .copied()
                .filter(|&j| values.iter().any(|v| v[j] != 0))
                .collect();
            if !bad.is_empty() {
                return Err(ParamsError::Inconsistent(bad));
            }
            continue;
        }
        let a: Vec<Vec<u64>> = points
            .iter()
            .map(|pt| {
                sup.iter()
                    .map(|e| power_point(field, pt, e))
                    .collect::<Result<_, _>>()
            })
            .collect::<Result<_, _>>()?;
        let b: Vec<Vec<u64>> = values
            .iter()
            .map(|v| idx.iter().map(|&j| v[j]).collect())
            .collect();
        let am = field.matrix(&a)?;
        let bm = field.matrix(&b)?;
        let solution = match am.solve_unique(&bm) {
            Ok(x) => x,
            Err(ExactError::InconsistentSystem(cols)) => {
                return Err(ParamsError::Inconsistent(
                    cols.iter().map(|&c| idx[c]).collect(),
                ));
            }
            Err(e) => return Err(e.into()),
        };
        let entries = field.entries(&solution);
        for (col, &j) in idx.iter().enumerate() {
            for (k, row) in entries.iter().enumerate() {
                out[offsets[j] + k] = row[col];
            }
        }
    }
    Ok(out)
}

/// Polynomials with rational (or Gaussian rational) coefficients from exact
/// evaluations. `evaluate(field, i_sign, point)` computes the outputs over a
/// prime (and an embedding of `i`) at a point of the variables; output `j` is
/// a polynomial on `supports[j]`. The same `max(len(support)) + extra_points`
/// random points serve all outputs; the extra points test the supports.
/// Coefficients are reconstructed over primes until one more prime confirms
/// them ([`PrimeSequence::reconstruct_rationals`]); `complex_values` splits
/// them with the two embeddings of `i`.
///
/// # Examples
///
/// ```
/// # use feynkit_renorm::{fields::Space, functional::*, params::*};
/// # use symbolica::{atom::Atom, domains::rational::Rational};
/// # let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// # let f = model.fields();
/// # let h = heads();
/// # let w = Space::Fundamental { factor: "W".into(), dim: 2 };
/// # let (i, j, mu) = (fresh(&w), fresh(&w), fresh(&Space::Lorentz));
/// # let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
/// # let g = Atom::var(coupling(&model, "W")?);
/// # let m2 = Atom::var(parameter(&model, "m2")?);
/// # let current = Density::monomial(f, Atom::i() * &g * h.t.call((&a, &i, &j)), vec![
/// #     Occurrence::new("Hdag", vec![i.clone()]).with_derivatives(vec![mu.clone()]),
/// #     Occurrence::new("W", vec![mu.clone(), a.clone()]), Occurrence::new("H", vec![j.clone()])])?;
/// # let mass = Density::monomial(f, m2.clone(),
/// #     vec![Occurrence::new("Hdag", vec![i.clone()]), Occurrence::new("H", vec![i.clone()])])?;
/// # let action = LocalFunctional::integrate(&current + &mass)?;
/// # let fixed: Vec<(&str, Rational)> = ["g_s", "gp", "lambda", "y_u", "y_d", "y_e", "xi"]
/// #     .iter().map(|n| (*n, Rational::from(1))).collect();
/// # let space = ParameterSpace::new(&model, &action, &fixed)?;
/// // one output: g^2 m2 / 7, reconstructed over several primes
/// let support = space.support(&Rational::from(2), &Rational::from(2))?;
/// let polys = reconstruct(|field, _, pt| {
///     Ok(vec![field.mul(field.inv(7)?, field.mul(field.mul(pt[0], pt[0]), pt[1]))])
/// }, &[support], &space, false, 6, 0, 0, 2)?;
/// assert_eq!(polys[0][&vec![2, 1]], GaussianRational::real(Rational::new(1, 7)));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn reconstruct(
    mut evaluate: impl FnMut(&PrimeField, ISign, &[u64]) -> Result<Vec<u64>, ParamsError>,
    supports: &[Vec<Exponents>],
    space: &ParameterSpace,
    complex_values: bool,
    max_primes: usize,
    seed: u64,
    prime_offset: usize,
    extra_points: usize,
) -> Result<Vec<Polynomial>, ParamsError> {
    // The offset is admitted before the sequence is skipped
    let prime_offset =
        crate::certificate::admit_prime_offset(prime_offset, "the reconstruction's prime offset")
            .map_err(ParamsError::PrimeOffset)?;
    let total: usize = supports.iter().map(Vec::len).sum();
    let flat = if total == 0 {
        Vec::new()
    } else {
        reconstruct_rationals_over(
            PrimeSequence::standard().skip(prime_offset),
            max_primes,
            |field| {
                let mut run = |sign: ISign| {
                    interpolate_outputs(
                        |pt| evaluate(field, sign, pt),
                        supports,
                        space,
                        field,
                        seed,
                        extra_points,
                    )
                };
                let plus = run(ISign::Plus)?;
                if !complex_values {
                    return Ok::<_, ParamsError>(plus);
                }
                let minus = run(ISign::Minus)?;
                let mut re = Vec::with_capacity(plus.len());
                let mut im = Vec::with_capacity(plus.len());
                for (a, b) in plus.iter().zip(&minus) {
                    let (r, i) = field.split_gaussian(*a, *b)?;
                    re.push(r);
                    im.push(i);
                }
                re.extend(im);
                Ok(re)
            },
        )?
    };
    let mut out = Vec::with_capacity(supports.len());
    let mut pos = 0;
    for sup in supports {
        let mut poly = Polynomial::new();
        for e in sup {
            let c = if complex_values {
                GaussianRational {
                    re: flat[pos].clone(),
                    im: flat[total + pos].clone(),
                }
            } else {
                GaussianRational::real(flat[pos].clone())
            };
            if !c.is_zero() {
                poly.insert(e.clone(), c);
            }
            pos += 1;
        }
        out.push(poly);
    }
    Ok(out)
}

/// The image of a (real) polynomial at a point of `GF(p)`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, params::{GaussianRational, Polynomial, evaluate_polynomial}};
/// use symbolica::domains::rational::Rational;
///
/// let p: Polynomial = [(vec![2], GaussianRational::real(Rational::from(3)))].into_iter().collect();
/// assert_eq!(evaluate_polynomial(&p, &[5], &PrimeField::standard())?, 75);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn evaluate_polynomial(
    poly: &Polynomial,
    point: &[u64],
    field: &PrimeField,
) -> Result<u64, ParamsError> {
    let mut total = 0;
    for (e, c) in poly {
        let term = field.mul(field.rational(&c.re)?, power_point(field, point, e)?);
        total = field.add(total, term);
    }
    Ok(total)
}
