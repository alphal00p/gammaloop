//! Complete sets of barred Lorentz-Dirac structures per class at the top
//! order `T`, their Gram matrices, the projected tree rules of an operator
//! basis and the over-determined projected solve `M y = s` with its exact
//! residual.
//!
//! # Channels
//!
//! A class `(Phi_1, ..., Phi_n)` of weighted degree `D` (the coupling `m2` at
//! weight 2) has vertex functions that are polynomials of degree `D` in the
//! `m = n - 1` independent incoming momenta `p_1, ..., p_m` (`p_n = -sum`).
//! The coefficient of a momentum monomial of degree `k` is a tensor in the
//! legs' Lorentz and Dirac slots and in the `k` slots of the monomial (one per
//! momentum factor, symmetric between equal momenta). A *channel* is one
//! element of a complete set of Lorentz-covariant tensors on these slots,
//! built from barred objects only: `gbar`, `eps` (four-dimensional by
//! definition) and barred gamma chains `PL/PR gammabar ... PL/PR` between a
//! `Psi`-type leg and a `Psibar`-type leg, for `k = D, D - 2, ...`.
//! Group (and flavour) factors are not channels: they are labels outside the
//! forest.
//!
//! A channel is a Symbolica expression in the crate's vocabulary
//! ([`crate::functional::heads`]) whose free labels are the legs' Lorentz and
//! spinor labels ([`crate::functional::standard_legs`]) and the monomial
//! labels `lor(MONOMIAL_BASE + 64 i + l)` (slot `i` of the monomial, momentum
//! `p_l`, `1 <= l <= m`). The expression is the only source of the channel's
//! components: an own evaluator reads it and **refuses by name every head that
//! is not barred** (`g`, `gamma`, `ghat`, `gammahat`, `d`, momenta, ...;
//! [`ProjectorError::NotBarred`]). Its *mirror* (the same structure as a
//! vertex-function tensor, chains with the chiral projectors exchanged) gives
//! the Gram matrix `G_ij = <P_i, X_j>`.
//!
//! # Pairing (the contraction a caller must reproduce)
//!
//! `<P, V> = sum_{c, m} P[c, m] v[c, m]`, where `v[c, m]` is the coefficient
//! of the momentum monomial `m(p)` in the vertex function evaluated with unit
//! polarisations `e_c` (fingerprint conventions, [`crate::fingerprint`]) and
//! `P[c, m]` the contravariant components of the channel, symmetrised over
//! the monomial slots. This is the covariant contraction: Lorentz slots with
//! `g_{mu nu}`, the Dirac matrix of the chain `Pi` against the vertex
//! function's matrix `M` (row: the `Psibar`-type leg) as `tr(Pi M)`.
//!
//! # Completeness, independently of the set
//!
//! [`counting`]: (a) the number of invariants per `(class, k)` from
//! characters of `su(2) + su(2)` (Weyl integration on the torus weights),
//! split by parity with the parity-twisted character on bosonic classes;
//! (b) a second code: the kernel of the six `so(1,3)` generators (and of the
//! chirality conditions of the spinor legs) on the explicit projector space,
//! exact over a prime field, split by parity with the parity mask on bosonic
//! classes. The set is complete when every channel is annihilated by the
//! generators, its rank equals (a) and (b) per parity, and the
//! inverse-Gram reconstruction of a vertex function's projections onto (b)
//! holds by value ([`projection::reconstruction_defect`]).
//!
//! # Projections and the solve
//!
//! [`projection`]: the projections of any vertex-function evaluator (a basis
//! element's fingerprint, the data of [`crate::matching::ClassData`]) by
//! explicit unit-component samples and exact interpolation in the momenta,
//! with random group and flavour polarisations as independent rows (draws);
//! [`projection::projected_solve`] per connected component with the exact
//! residual of every row; permuted projectors for leg orbits with Fermi signs
//! ([`StructureSet::permuted`]); the channel list as JSON
//! ([`StructureSet::channel_list`]).

pub mod counting;
pub mod projection;
pub mod structures;

pub use counting::{Completeness, KCheck, character_count, character_count_even, completeness};
pub use projection::{Draws, ProjectedSolve, Projector, SolveMode, projected_solve};
pub use structures::{Channel, StructureSet};

use symbolica::atom::Atom;
use thiserror::Error;

use crate::{
    classes::{self, ClassError, Q},
    exact::ExactError,
    fields::{Chirality, FieldError, FieldKind, Space},
    fingerprint::FingerprintError,
    functional::{FunctionalError, Leg, standard_legs},
    spec::Model,
};

/// The first number of the monomial labels `lor(MONOMIAL_BASE + 64 i + l)`.
pub const MONOMIAL_BASE: u64 = 900_000;

/// Errors of the projectors.
#[derive(Debug, Error)]
pub enum ProjectorError {
    /// A head that is not a barred object in a projector (full, hatted,
    /// momenta, `d`, ...).
    #[error(
        "{head} is not a barred object (channel {channel}): a projector at T is built from gbar, eps, gammabar, gamma5, PL, PR only"
    )]
    NotBarred {
        /// The head.
        head: String,
        /// The channel.
        channel: String,
    },
    /// A projector expression this module does not read.
    #[error("unsupported projector expression ({channel}): {what}")]
    Unsupported {
        /// The channel.
        channel: String,
        /// What is wrong.
        what: String,
    },
    /// A class this module does not serve.
    #[error("class {class:?}: {what}")]
    Class {
        /// The class.
        class: Vec<String>,
        /// What is wrong.
        what: String,
    },
    /// Non-zero data at a momentum degree without channels.
    #[error(
        "class {class:?}: non-zero data at momentum degree {k} (weighted degree {degree}, channels at D, D - 2, ...)"
    )]
    Degree {
        /// The class.
        class: Vec<String>,
        /// The momentum degree.
        k: usize,
        /// The weighted degree.
        degree: usize,
    },
    /// Data that are not a polynomial of the class's degree in the momenta.
    #[error("class {class:?}: the data are not a polynomial of degree <= {degree} in the momenta")]
    Polynomial {
        /// The class.
        class: Vec<String>,
        /// The weighted degree.
        degree: usize,
    },
    /// A projected solve with a kernel.
    #[error(
        "projected solve ({what}): kernel of dimension {dimension} on {classes:?}; free elements {free:?}"
    )]
    Kernel {
        /// What was solved.
        what: String,
        /// The dimension of the kernel.
        dimension: usize,
        /// The free elements.
        free: Vec<String>,
        /// The classes of the component.
        classes: Vec<Vec<String>>,
    },
    /// Basis elements without a row in any class of a solve that must be unique.
    #[error(
        "projected solve ({what}): no row in any class for {elements:?}; add the classes (e.g. the pole identity on the ghost-number-1 classes) or ask for a partial solve"
    )]
    Unfixed {
        /// What was solved.
        what: String,
        /// The elements.
        elements: Vec<String>,
    },
    /// The inputs of a projected solve do not fit together (lengths, a class
    /// given twice, a solve of nothing, a partial solve without its reason).
    #[error("projected solve ({what}): {problem}")]
    Solve {
        /// What was solved.
        what: String,
        /// What is wrong with the inputs.
        problem: String,
    },
    /// A unique solve whose residual is not zero on every row.
    #[error(
        "projected solve ({what}): the residual s - M y is not zero on {classes:?} (the data are not in the span of the basis on these classes)"
    )]
    Residual {
        /// What was solved.
        what: String,
        /// The classes with a non-zero residual.
        classes: Vec<Vec<String>>,
    },
    /// A non-zero column of an element on a class outside its declared support.
    #[error(
        "projected solve: element {element} has non-zero rows on {class:?}, which its support does not list"
    )]
    Support {
        /// The element.
        element: String,
        /// The class.
        class: Vec<String>,
    },
    /// A structure set whose rank falls short of the invariant count.
    #[error(
        "class {class:?}: the candidates span {found} of the {expected} invariants at momentum degree {k} (structures this module does not build, e.g. two chains sharing a contracted index)"
    )]
    Incomplete {
        /// The class.
        class: Vec<String>,
        /// The momentum degree.
        k: usize,
        /// The rank of the candidates.
        found: usize,
        /// The number of invariants (characters).
        expected: u64,
    },
    /// A permutation that does not map legs to identical legs.
    #[error("class {class:?}: {perm:?} is not a permutation of identical legs")]
    Permutation {
        /// The class.
        class: Vec<String>,
        /// The permutation.
        perm: Vec<usize>,
    },
    /// The field table.
    #[error(transparent)]
    Field(#[from] FieldError),
    /// The functionals.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// The classes.
    #[error(transparent)]
    Classes(#[from] ClassError),
    /// Exact arithmetic.
    #[error(transparent)]
    Exact(#[from] ExactError),
    /// The fingerprints.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// The class data of the matching layer.
    #[error("class data: {0}")]
    Data(String),
}

/// The Lorentz-Dirac slot of a leg.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::projectors::{ClassShape, SlotKind};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let s = ClassShape::new(&model, &["Qbar", "Q", "G"])?;
/// assert!(matches!(s.kinds[0], SlotKind::Spinor { row: true, .. }));
/// assert!(matches!(s.kinds[1], SlotKind::Spinor { row: false, .. }));
/// assert_eq!(s.kinds[2], SlotKind::Vector);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SlotKind {
    /// No Lorentz or Dirac index.
    Scalar,
    /// One Lorentz index.
    Vector,
    /// One Dirac index: `row` for a `Psibar`-type slot (`Psibar`, the source
    /// of a `Psi`), with the physical chirality of the slot
    /// ([`classes::spinor_chirality`]).
    Spinor {
        /// A `Psibar`-type slot.
        row: bool,
        /// The chirality of the slot.
        chirality: Chirality,
    },
}

impl SlotKind {
    /// The number of components (four-dimensional).
    pub fn dim(&self) -> usize {
        match self {
            SlotKind::Scalar => 1,
            _ => 4,
        }
    }
}

/// A class with its legs, slots, weighted degree and momentum variables.
///
/// Variables of the momentum polynomials: `x = 4 (l - 1) + mu` for `p_l^mu`,
/// `1 <= l <= m = n - 1` (contravariant components); a monomial is the sorted
/// list of its variables.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::projectors::ClassShape;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let s = ClassShape::new(&model, &["W", "W"])?;
/// assert_eq!((s.degree, s.ks()), (2, vec![2, 0]));
/// assert_eq!(s.monomials(2).len(), 10); // p_1^mu p_1^nu, symmetric
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct ClassShape {
    /// The class (fields in the given order).
    pub class: Vec<String>,
    /// The legs (labels and momentum numbers of the fingerprints).
    pub legs: Vec<Leg>,
    /// The Lorentz-Dirac slot of every leg.
    pub kinds: Vec<SlotKind>,
    /// The position of that slot among the field's slots.
    pub ld_slot: Vec<Option<usize>>,
    /// Grassmann-odd legs.
    pub odd: Vec<bool>,
    /// The weighted degree `D` (`m2` at weight 2).
    pub degree: usize,
}

impl ClassShape {
    /// The shape of a class of `model`.
    ///
    /// # Errors
    ///
    /// Unknown fields; a field with two Lorentz-Dirac slots; a weighted degree
    /// that is negative or not an integer.
    pub fn new<S: AsRef<str>>(model: &Model, class: &[S]) -> Result<Self, ProjectorError> {
        let names: Vec<String> = class.iter().map(|s| s.as_ref().to_owned()).collect();
        Self::read(model, &names, None)
    }

    fn read(
        model: &Model,
        names: &[String],
        forced: Option<usize>,
    ) -> Result<Self, ProjectorError> {
        let names = names.to_vec();
        let fields = model.fields();
        let legs = standard_legs(fields, &names)?;
        let mut kinds = Vec::new();
        let mut ld_slot = Vec::new();
        let mut odd = Vec::new();
        let mut ghost = 0;
        let mut dimension = Q::int(0);
        for name in &names {
            let info = fields.field(name)?;
            ghost += info.ghost_number;
            dimension = dimension + Q::from_rational(&info.dimension);
            odd.push(info.odd);
            let ld: Vec<(usize, &Space)> = info
                .slots
                .iter()
                .enumerate()
                .filter(|(_, s)| matches!(s.space, Space::Lorentz | Space::Spinor))
                .map(|(k, s)| (k, &s.space))
                .collect();
            match ld.as_slice() {
                [] => {
                    kinds.push(SlotKind::Scalar);
                    ld_slot.push(None);
                }
                [(k, Space::Lorentz)] => {
                    kinds.push(SlotKind::Vector);
                    ld_slot.push(Some(*k));
                }
                [(k, Space::Spinor)] => {
                    let base = match &info.source_of {
                        Some(of) => fields.field(of)?,
                        None => info,
                    };
                    let row = match (info.source_of.is_some(), base.kind) {
                        (false, FieldKind::FermionBar) | (true, FieldKind::Fermion) => true,
                        (false, FieldKind::Fermion) | (true, FieldKind::FermionBar) => false,
                        _ => {
                            return Err(ProjectorError::Class {
                                class: names.clone(),
                                what: format!("{name}: a spinor slot of a non-fermion"),
                            });
                        }
                    };
                    let chirality = classes::spinor_chirality(model, info)?;
                    kinds.push(SlotKind::Spinor { row, chirality });
                    ld_slot.push(Some(*k));
                }
                _ => {
                    return Err(ProjectorError::Class {
                        class: names.clone(),
                        what: format!("{name} has more than one Lorentz-Dirac slot"),
                    });
                }
            }
        }
        let bound = classes::dimension_bound(model, ghost)?;
        let degree = match forced {
            Some(d) => Q::int(d as i128),
            None => bound - dimension,
        };
        if !degree.is_integer() || degree.numer() < 0 {
            return Err(ProjectorError::Class {
                class: names,
                what: format!("weighted degree {degree} is not a non-negative integer"),
            });
        }
        Ok(ClassShape {
            class: names,
            legs,
            kinds,
            ld_slot,
            odd,
            degree: degree.numer() as usize,
        })
    }

    /// The shape of a class with a given weighted degree instead of its own
    /// (synthetic shapes: higher degrees, classes of negative degree), for
    /// tests of the structure sets beyond the model's classes.
    ///
    /// # Errors
    ///
    /// As [`ClassShape::new`] apart from the degree.
    pub fn with_degree<S: AsRef<str>>(
        model: &Model,
        class: &[S],
        degree: usize,
    ) -> Result<Self, ProjectorError> {
        let names: Vec<String> = class.iter().map(|s| s.as_ref().to_owned()).collect();
        Self::read(model, &names, Some(degree))
    }

    /// The number of independent momenta `m = n - 1`.
    pub fn m(&self) -> usize {
        self.legs.len().saturating_sub(1)
    }

    /// The momentum degrees of the channels: `D, D - 2, ..., >= 0`.
    pub fn ks(&self) -> Vec<usize> {
        (0..=self.degree)
            .rev()
            .filter(|k| (self.degree - k).is_multiple_of(2))
            .collect()
    }

    /// The component dimensions of the legs' Lorentz-Dirac slots.
    pub fn ld_dims(&self) -> Vec<usize> {
        self.kinds.iter().map(SlotKind::dim).collect()
    }

    /// The number of Lorentz-Dirac components (product over the legs).
    pub fn ld_size(&self) -> usize {
        self.ld_dims().iter().product()
    }

    /// The Lorentz-Dirac components of a flat index (leg 0 most significant).
    pub fn ld_components(&self, mut index: usize) -> Vec<usize> {
        let dims = self.ld_dims();
        let mut out = vec![0; dims.len()];
        for (j, d) in dims.iter().enumerate().rev() {
            out[j] = index % d;
            index /= d;
        }
        out
    }

    /// The flat index of Lorentz-Dirac components.
    pub fn ld_index(&self, comps: &[usize]) -> usize {
        self.ld_dims()
            .iter()
            .zip(comps)
            .fold(0, |acc, (d, c)| acc * d + c)
    }

    /// The monomials of degree `k` in the `4 m` momentum variables (sorted
    /// lists of variables, in lexicographic order).
    pub fn monomials(&self, k: usize) -> Vec<Vec<usize>> {
        let nvars = 4 * self.m();
        let mut out = Vec::new();
        let mut cur = Vec::new();
        fn rec(
            start: usize,
            left: usize,
            nvars: usize,
            cur: &mut Vec<usize>,
            out: &mut Vec<Vec<usize>>,
        ) {
            if left == 0 {
                out.push(cur.clone());
                return;
            }
            for x in start..nvars {
                cur.push(x);
                rec(x, left - 1, nvars, cur, out);
                cur.pop();
            }
        }
        rec(0, k, nvars, &mut cur, &mut out);
        out
    }

    /// Whether every leg is bosonic (parity is a symmetry of the slots).
    pub fn bosonic(&self) -> bool {
        self.kinds
            .iter()
            .all(|k| !matches!(k, SlotKind::Spinor { .. }))
    }

    /// The Lorentz or spinor label of leg `j`.
    pub fn ld_label(&self, j: usize) -> Option<&Atom> {
        self.ld_slot[j].map(|s| &self.legs[j].labels[s])
    }
}

/// `prod_x e_x! / k!` of a monomial (the weight of a symmetrised component).
pub(crate) fn multiplicity_weight(
    f: &crate::exact::PrimeField,
    mono: &[usize],
) -> Result<u64, ProjectorError> {
    let mut num = 1u64;
    let mut run = 0u64;
    for (i, x) in mono.iter().enumerate() {
        if i > 0 && mono[i - 1] == *x {
            run += 1;
        } else {
            run = 1;
        }
        num = f.mul(num, run);
    }
    let mut den = 1u64;
    for i in 1..=mono.len() as u64 {
        den = f.mul(den, i);
    }
    Ok(f.div(num, den)?)
}
