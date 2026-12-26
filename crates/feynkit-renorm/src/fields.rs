//! The field registry: statistics, quantum numbers, index slots and
//! conjugation of every field and BRST source of a model.
//!
//! A [`FieldTable`] is derived by [`crate::spec::Model`] from a specification;
//! nothing in it is typed by hand. Names of the derived fields (`F` a gauge
//! factor, `f` a fermion multiplet, `phi` a scalar):
//!
//! | name | field |
//! |---|---|
//! | `F` | gauge field `A^a_mu` of factor `F` (slots: Lorentz, adjoint) |
//! | `gh_F`, `agh_F`, `b_F` | ghost `w^a`, antighost `wbar^a`, auxiliary `b^a` |
//! | `f`, `fbar` | Dirac field `Psi_f = psi_f + chi_f` and `Psibar_f` (slots: spinor, group, flavour) |
//! | `phi`, `phidag` | scalar and, when complex, its conjugate |
//! | `src_X` | BRST source `X^*` of the field `X`: `src_F` = rho, `src_gh_F` = zeta, `src_f` = Rbar_f, `src_fbar` = R_f, `src_H` = sigma^dagger, `src_Hdag` = sigma |
//!
//! Index slots of dimension one are dropped: a U(1) gauge field has no adjoint
//! slot, a singlet no group slot, and with one generation there is no flavour
//! slot.
//!
//! Conjugation (`(X_1 ... X_n)^dagger = X_n^dagger ... X_1^dagger`):
//! `X^dagger = conj_sign * conjugate`. Gauge fields, ghosts and `b` are real
//! (+1), the antighost is imaginary (-1), `Psi^dagger` is represented by
//! `Psibar` (the `gamma0` factors are absorbed by the Dirac adjoint of the
//! coefficient), the source of a real field is imaginary (-1) and the sources of
//! a complex pair are conjugate to each other (+1).
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::spec::Model;
//!
//! let model = Model::builtin("sm_one_family")?;
//! let fields = model.fields();
//! let agh = fields.get("agh_W").unwrap();
//! assert_eq!((agh.odd, agh.ghost_number, agh.conj_sign), (true, -1, -1));
//! assert_eq!(fields.get("src_Q").unwrap().source_of.as_deref(), Some("Q"));
//! # Ok::<(), feynkit_renorm::spec::SpecError>(())
//! ```

use std::{
    collections::{BTreeMap, HashMap},
    fmt,
};

use symbolica::domains::rational::Rational;
use thiserror::Error;

use crate::groups::Rep;

/// Errors of the field registry.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::{FieldError, FieldTable};
///
/// assert!(matches!(FieldTable::new(vec![]).unwrap().field("X"), Err(FieldError::UnknownField(_))));
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum FieldError {
    /// Two fields have the same name.
    #[error("duplicate field name {0}")]
    DuplicateField(String),
    /// The conjugate of a field is not a field of the table.
    #[error("conjugate {conjugate} of {field} is not a field")]
    MissingConjugate {
        /// The field.
        field: String,
        /// Its conjugate.
        conjugate: String,
    },
    /// No field of this name.
    #[error("unknown field {0}")]
    UnknownField(String),
    /// `4 - dim X^* - dim X` is not the same for every BRST source (the
    /// distinct values found; empty when the table has no source).
    #[error("inconsistent dimensions of the BRST sources: dim s in {0:?}")]
    BrstDimension(Vec<String>),
}

/// The kind of a field.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::FieldKind;
///
/// assert_eq!(FieldKind::ScalarConj.to_string(), "scalar_conj");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum FieldKind {
    /// A gauge field.
    Gauge,
    /// A Faddeev-Popov ghost.
    Ghost,
    /// An antighost.
    Antighost,
    /// The auxiliary (Nakanishi-Lautrup) field `b`.
    Auxiliary,
    /// A Dirac fermion `Psi`.
    Fermion,
    /// A barred fermion `Psibar`.
    FermionBar,
    /// A scalar.
    Scalar,
    /// The conjugate of a complex scalar.
    ScalarConj,
    /// A BRST source.
    Source,
}

impl FieldKind {
    /// The name of the kind as the Python oracle writes it.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::fields::FieldKind::FermionBar.as_str(), "fermion_bar");
    /// ```
    pub fn as_str(&self) -> &'static str {
        match self {
            FieldKind::Gauge => "gauge",
            FieldKind::Ghost => "ghost",
            FieldKind::Antighost => "antighost",
            FieldKind::Auxiliary => "auxiliary",
            FieldKind::Fermion => "fermion",
            FieldKind::FermionBar => "fermion_bar",
            FieldKind::Scalar => "scalar",
            FieldKind::ScalarConj => "scalar_conj",
            FieldKind::Source => "source",
        }
    }
}

impl fmt::Display for FieldKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// The physical chirality of a fermion multiplet: the chirality that couples to
/// the gauge fields (its sterile partner has the other one).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::Chirality;
///
/// assert_eq!(Chirality::Left.opposite(), Chirality::Right);
/// assert_eq!(Chirality::Right.to_string(), "R");
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Chirality {
    /// Left-handed, projector `P_L`.
    Left,
    /// Right-handed, projector `P_R`.
    Right,
}

impl Chirality {
    /// The other chirality.
    ///
    /// # Examples
    ///
    /// See [`Chirality`].
    ///
    /// ```
    /// use feynkit_renorm::fields::Chirality;
    ///
    /// assert_eq!(Chirality::Right.opposite(), Chirality::Left);
    /// ```
    pub fn opposite(self) -> Self {
        match self {
            Chirality::Left => Chirality::Right,
            Chirality::Right => Chirality::Left,
        }
    }

    /// The name of the projector onto this chirality, `PL` or `PR`.
    ///
    /// # Examples
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::fields::Chirality::Left.projector(), "PL");
    /// ```
    pub fn projector(self) -> &'static str {
        match self {
            Chirality::Left => "PL",
            Chirality::Right => "PR",
        }
    }
}

impl fmt::Display for Chirality {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Chirality::Left => "L",
            Chirality::Right => "R",
        })
    }
}

/// The index space of a slot.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::fields::Space;
///
/// let colour = Space::Fundamental { factor: "G".into(), dim: 3 };
/// assert_eq!((colour.key(), colour.dim()), ("fund:G".to_owned(), Some(3)));
/// assert_eq!(Space::Lorentz.dim(), None);
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Space {
    /// A Lorentz index (`d` dimensions).
    Lorentz,
    /// A Dirac spinor index.
    Spinor,
    /// The adjoint index of a gauge factor.
    Adjoint {
        /// The factor.
        factor: String,
        /// `N^2 - 1`.
        dim: usize,
    },
    /// The fundamental index of a gauge factor (also carried by `Fbar` slots).
    Fundamental {
        /// The factor.
        factor: String,
        /// `N`.
        dim: usize,
    },
    /// The flavour index (the number of generations).
    Flavour {
        /// The number of generations.
        dim: usize,
    },
}

impl Space {
    /// The dimension of a Dirac spinor index.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::fields::Space;
    ///
    /// assert_eq!(Space::Spinor.dim(), Some(Space::SPINOR_DIM));
    /// ```
    pub const SPINOR_DIM: usize = 4;

    /// The key of the space as the Python oracle writes it: `lorentz`,
    /// `spinor`, `adjoint:F`, `fund:F`, `flavour`.
    ///
    /// # Examples
    ///
    /// See [`Space`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::fields::Space::Flavour { dim: 3 }.key(), "flavour");
    /// ```
    pub fn key(&self) -> String {
        match self {
            Space::Lorentz => "lorentz".to_owned(),
            Space::Spinor => "spinor".to_owned(),
            Space::Adjoint { factor, .. } => format!("adjoint:{factor}"),
            Space::Fundamental { factor, .. } => format!("fund:{factor}"),
            Space::Flavour { .. } => "flavour".to_owned(),
        }
    }

    /// The dimension (`None` for the `d`-dimensional Lorentz index).
    ///
    /// # Examples
    ///
    /// See [`Space`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::fields::Space::Spinor.dim(), Some(4));
    /// ```
    pub fn dim(&self) -> Option<usize> {
        match self {
            Space::Lorentz => None,
            Space::Spinor => Some(Self::SPINOR_DIM),
            Space::Adjoint { dim, .. }
            | Space::Fundamental { dim, .. }
            | Space::Flavour { dim } => Some(*dim),
        }
    }

    /// The gauge factor of a group space.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::fields::Space;
    ///
    /// assert_eq!(Space::Adjoint { factor: "W".into(), dim: 3 }.factor(), Some("W"));
    /// assert_eq!(Space::Spinor.factor(), None);
    /// ```
    pub fn factor(&self) -> Option<&str> {
        match self {
            Space::Adjoint { factor, .. } | Space::Fundamental { factor, .. } => Some(factor),
            _ => None,
        }
    }
}

/// One index slot of a field: its space and, for group slots, the factor and
/// the representation with which the field transforms under that factor.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::Model;
/// use feynkit_renorm::groups::Rep;
///
/// let model = Model::builtin("sm_one_family")?;
/// let qbar = model.fields().get("Qbar").unwrap();
/// assert_eq!(qbar.slots[1].rep, Some(Rep::Antifundamental));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Slot {
    /// The index space.
    pub space: Space,
    /// The gauge factor of a group slot.
    pub factor: Option<String>,
    /// The representation of a group slot (`F`, `Fbar`, `A`).
    pub rep: Option<Rep>,
}

impl Slot {
    /// A slot without group data (Lorentz, spinor, flavour).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::fields::{Slot, Space};
    ///
    /// assert_eq!(Slot::plain(Space::Spinor).factor, None);
    /// ```
    pub fn plain(space: Space) -> Self {
        Self {
            space,
            factor: None,
            rep: None,
        }
    }
}

/// Everything the algebra needs to know about one field or source.
///
/// `odd`: Grassmann parity. `ghost_number` and `dimension` (mass dimension at
/// `d = 4`) as in report tab:quantum-numbers. `slots`: index slots in the
/// order Lorentz, spinor, group (factor order), flavour. `charges`: U(1)
/// charges, already conjugated for conjugate fields and sources.
/// `conjugate`/`conj_sign`: `X^dagger = conj_sign * conjugate`. `factor`:
/// gauge factor of gauge-sector fields. `multiplet`: matter multiplet of matter
/// fields and their sources. `chirality`: physical chirality of fermion
/// multiplets. `source_of`/`source`: the field of a source, the source of a
/// field.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::spec::Model;
/// use symbolica::domains::rational::Rational;
///
/// let model = Model::builtin("sm_one_family")?;
/// let q = model.fields().get("Q").unwrap();
/// assert_eq!(q.dimension, Rational::new(3, 2));
/// assert_eq!(q.charges["B"], Rational::new(1, 6));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldInfo {
    /// The name.
    pub name: String,
    /// The kind.
    pub kind: FieldKind,
    /// Grassmann parity.
    pub odd: bool,
    /// Ghost number.
    pub ghost_number: i32,
    /// Mass dimension at `d = 4`.
    pub dimension: Rational,
    /// Index slots.
    pub slots: Vec<Slot>,
    /// U(1) charges by factor (non-zero ones only).
    pub charges: BTreeMap<String, Rational>,
    /// The conjugate field.
    pub conjugate: String,
    /// `X^dagger = conj_sign * conjugate`.
    pub conj_sign: i32,
    /// The gauge factor of a gauge-sector field.
    pub factor: Option<String>,
    /// The matter multiplet of a matter field or source.
    pub multiplet: Option<String>,
    /// The physical chirality of a fermion multiplet.
    pub chirality: Option<Chirality>,
    /// The field of a source.
    pub source_of: Option<String>,
    /// The source of a field.
    pub source: Option<String>,
}

impl FieldInfo {
    /// Whether this is a BRST source.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(model.fields().get("src_gh_G").unwrap().is_source());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn is_source(&self) -> bool {
        self.kind == FieldKind::Source
    }

    /// The U(1) charge under a factor (0 if absent).
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let hdag = model.fields().get("Hdag").unwrap();
    /// assert_eq!((hdag.charge("B"), hdag.charge("G")), (Rational::new(-1, 2), Rational::from(0)));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn charge(&self, factor: &str) -> Rational {
        self.charges
            .get(factor)
            .cloned()
            .unwrap_or_else(|| Rational::from(0))
    }

    /// The positions of the Lorentz slots.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.fields().get("src_G").unwrap().lorentz_slots(), vec![0]);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn lorentz_slots(&self) -> Vec<usize> {
        self.slots
            .iter()
            .enumerate()
            .filter(|(_, s)| s.space == Space::Lorentz)
            .map(|(i, _)| i)
            .collect()
    }
}

/// An ordered, immutable registry `name -> FieldInfo`. The order is the
/// canonical order of field occurrences.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let fields = model.fields();
/// assert_eq!(fields.len(), 42);
/// assert_eq!(fields.order("gh_G"), Some(1));
/// assert_eq!(fields.iter().next().map(|f| f.name.as_str()), Some("G"));
/// # Ok::<(), feynkit_renorm::spec::SpecError>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldTable {
    infos: Vec<FieldInfo>,
    index: HashMap<String, usize>,
}

impl FieldTable {
    /// The table of the given fields; refuses duplicate names and conjugates
    /// that are not fields.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::fields::FieldTable;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// let mut infos: Vec<_> = model.fields().iter().cloned().collect();
    /// assert_eq!(FieldTable::new(infos.clone()).unwrap(), model.fields().clone());
    /// infos.retain(|f| f.name != "phidag");
    /// assert!(FieldTable::new(infos).is_err());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn new(infos: Vec<FieldInfo>) -> Result<Self, FieldError> {
        let mut index = HashMap::with_capacity(infos.len());
        for (k, info) in infos.iter().enumerate() {
            if index.insert(info.name.clone(), k).is_some() {
                return Err(FieldError::DuplicateField(info.name.clone()));
            }
        }
        for info in &infos {
            if !index.contains_key(&info.conjugate) {
                return Err(FieldError::MissingConjugate {
                    field: info.name.clone(),
                    conjugate: info.conjugate.clone(),
                });
            }
        }
        Ok(Self { infos, index })
    }

    /// The field of a name, if any.
    ///
    /// # Examples
    ///
    /// See [`FieldTable`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(model.fields().get("Z").is_none());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn get(&self, name: &str) -> Option<&FieldInfo> {
        self.index.get(name).map(|&k| &self.infos[k])
    }

    /// The field of a name; refuses an unknown name.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(model.fields().field("H").is_ok() && model.fields().field("Z").is_err());
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn field(&self, name: &str) -> Result<&FieldInfo, FieldError> {
        self.get(name)
            .ok_or_else(|| FieldError::UnknownField(name.to_owned()))
    }

    /// The position of a field in the canonical order.
    ///
    /// # Examples
    ///
    /// See [`FieldTable`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.fields().order("G"), Some(0));
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn order(&self, name: &str) -> Option<usize> {
        self.index.get(name).copied()
    }

    /// The fields in canonical order.
    ///
    /// # Examples
    ///
    /// See [`FieldTable`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.fields().iter().filter(|f| f.is_source()).count(), 18);
    /// # Ok::<(), feynkit_renorm::spec::SpecError>(())
    /// ```
    pub fn iter(&self) -> std::slice::Iter<'_, FieldInfo> {
        self.infos.iter()
    }

    /// The number of fields.
    ///
    /// # Examples
    ///
    /// See [`FieldTable`].
    ///
    /// ```
    /// assert_eq!(feynkit_renorm::fields::FieldTable::new(vec![])?.len(), 0);
    /// # Ok::<(), feynkit_renorm::fields::FieldError>(())
    /// ```
    pub fn len(&self) -> usize {
        self.infos.len()
    }

    /// The mass dimension of the BRST operator `s` from the source terms:
    /// `dim s = 4 - dim X^* - dim X`, which must be the same for every source
    /// `X^*` of a field `X` (checked; [`FieldError::BrstDimension`] otherwise,
    /// also for a table without sources). `1` in the report's conventions. A
    /// local functional of ghost number `g` then has dimension at most
    /// `4 + g dim s`.
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::domains::rational::Rational;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(model.fields().brst_dimension()?, Rational::from(1));
    /// assert!(feynkit_renorm::fields::FieldTable::new(vec![])?.brst_dimension().is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn brst_dimension(&self) -> Result<Rational, FieldError> {
        let mut values: Vec<Rational> = Vec::new();
        for info in self.infos.iter().filter(|f| f.is_source()) {
            let of = info
                .source_of
                .as_deref()
                .ok_or_else(|| FieldError::UnknownField(format!("the field of {}", info.name)))?;
            let value =
                Rational::from(4) - info.dimension.clone() - self.field(of)?.dimension.clone();
            if !values.contains(&value) {
                values.push(value);
            }
        }
        match values.as_slice() {
            [one] => Ok(one.clone()),
            _ => Err(FieldError::BrstDimension(
                values.iter().map(ToString::to_string).collect(),
            )),
        }
    }

    /// Whether the table is empty.
    ///
    /// # Examples
    ///
    /// ```
    /// assert!(feynkit_renorm::fields::FieldTable::new(vec![])?.is_empty());
    /// # Ok::<(), feynkit_renorm::fields::FieldError>(())
    /// ```
    pub fn is_empty(&self) -> bool {
        self.infos.is_empty()
    }
}

impl<'a> IntoIterator for &'a FieldTable {
    type Item = &'a FieldInfo;
    type IntoIter = std::slice::Iter<'a, FieldInfo>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
