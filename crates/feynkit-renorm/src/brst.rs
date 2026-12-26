//! BRST symmetry, gauge fixing, BRST sources and the Slavnov-Taylor operator,
//! derived from a model.
//!
//! Nothing here is typed per model: the BRST transformations follow from the gauge factors and the
//! representations of the slots of every field, the gauge-fixing and source terms are `s` of a
//! gauge fermion, the signs of the Slavnov-Taylor operator are read off the source terms, and the
//! linearised operators are functional derivatives of the action. The conventions, pinned in this
//! crate's tests by independent computations:
//!
//! * `s` is Grassmann odd, raises the ghost number by one and acts as a *left*
//!   graded derivation; sources are invariant. With `g_r` the coupling:
//!   `s A^a_mu = (D_mu w)^a = d_mu w^a + g f^{abc} A^b_mu w^c`,
//!   `s w^a = -1/2 g f^{abc} w^b w^c` (`s w = 0` for U(1)), `s wbar^a = b^a`,
//!   `s b^a = 0`, `s X = i w^a g T^a_R X` for every matter field, the ghost to
//!   the left (`Fbar` carries `-T^T`, so `s Psibar = i Psibar P_cbar g T^a w^a`,
//!   `s H^dag = -i H^dag g T^a w^a`); with sterile partners only the physical
//!   chirality transforms: `s Psi = i w^a g T^a P_c Psi`.
//! * Gauge fermion (odd, ghost number -1, anti-hermitian):
//!   `Psi = int sum_F wbar^a (d^mu A^a_mu + xi/2 b^a) + sum_X kappa_X X^* X`,
//!   `kappa_X = (-1)^{|X^*|}` over the primary fields (gauge, ghost, fermion,
//!   scalar) and minus the hermitian conjugate for their conjugate partners;
//!   `L_gf = s(gauge part)`, `L_ext = s(source part)`.
//! * Slavnov-Taylor operator of an even `F`:
//!   `ST(F) = int [sum_pairs sign_X (d_side F/dX^*)(dL F/dX) + sum_Y (s Y) dL F/dY]`,
//!   `Y` the fields without source with `s Y != 0` (the antighosts). The pair
//!   signs and sides are DERIVED ([`Brst::pairs`]): `dL L_ext/dX^*` compared
//!   with `s X`; a pair whose odd source would need the sign `-1` takes the right
//!   derivative with the sign `+1` (only `H^dag` in the Standard Model); a pair
//!   with `s X = 0` reads its sign off the gauge fermion.
//! * `ST(F + kappa H) = ST(F) + kappa ST_F H + O(kappa^2)`, `ST_F` the left
//!   derivation `X -> s_X dL F/dX^*`, `X^* -> s_X dL F/dX`, `Y -> s Y`;
//!   `b_d = ST_{S_0}`, `b` its four-dimensional limit.
//! * `S_q(a, b) = int sum_pairs sign_X (d_side a/dX^*)(dL b/dX)`: the source
//!   derivative from `a`, the field derivative from `b`; not symmetric.
//! * `Delta_1 = s S_0 = ST(S_0)`.
//!
//! # Stored forms
//!
//! The raw `s S_0` contains the full `gamma` of the `d`-dimensional kinetic term next to the barred
//! gauge vertex, i.e. it is "full minus barred". A stored object is written on the split basis
//! instead (barred objects barred, hatted objects hatted, inserted literally): [`stored_form`]
//! splits every full Lorentz object into barred plus hatted ([`Density::split_lorentz`]) and brings
//! every open spinor chain to the chiral normal form ([`chiral_normal_form`]: projectors moved to
//! the right end with `{gammabar, gamma5} = 0`, `[gammahat, gamma5] = 0`), so that barred parts
//! that cancel do cancel symbolically; [`prune`] drops the classes that vanish only by group
//! identities or integration by parts (certified zero test). [`Brst::breaking`] is `Delta_1 :=
//! evanescent(s S_0)` in this form: the explicit evanescent projection of the raw `s S_0` (its
//! physical part vanishes, checked by fingerprints in this crate's tests), so every monomial
//! carries `gammahat`, `ghat` or `sphat` and none a full `gamma`, `g` or `sp`.
//! [`Brst::breaking_raw`] is the raw `s S_0` (the oracle's form). The images [`Brst::bd_image`] are
//! written in [`stored_form`] (they have a physical part).
//!
//! # The loop factor
//!
//! Stored counterterms carry the loop factor `(1/(16 pi^2))^L`; the exact
//! fingerprints have no value for `pi`. Every zero test of this module
//! ([`vanishes`], hence [`prune`], [`Brst::bd_image`], [`Brst::breaking`] and
//! `rules::tree_rules`) refuses a functional with `pi` by name
//! ([`ActionError::LoopFactor`]); the one function that strips the factor is
//! [`without_loop_factor`] (`b_d`, `S_q` and the rules are (multi)linear, so the
//! factor is put back by the caller where it belongs).
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::brst::Brst;
//!
//! let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
//! let brst = Brst::new(&model);
//! let pairs = brst.pairs()?;
//! let hdag = pairs.iter().find(|p| p.field == "Hdag").unwrap();
//! assert_eq!((hdag.sign, hdag.left_sign), (1, -1)); // the right derivative of an odd source
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::{collections::BTreeMap, sync::OnceLock};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::rational::Rational,
};

use crate::{
    action::{
        ActionError, check_renormalisable, classical_action, covariant_derivative, factor,
        group_error, projector, rational, sector_field,
    },
    fields::{FieldKind, FieldTable, Space},
    functional::{
        Density, Derivation, FieldImage, LabelKind, LocalFunctional, Occurrence, Side, coupling,
        factors, fresh, heads, label_kind, parameter, terms,
    },
    groups::builders::{adjoint_space, generator_expr, slot_labels, structure_expr},
    spec::{GaugeParameter, Model},
};

/// Field kinds whose source term enters the gauge fermion as
/// `(-1)^{|X^*|} X^* X`; the conjugate kinds (`fermion_bar`, `scalar_conj`)
/// get minus the hermitian conjugate of their partner's term.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::PRIMARY_KINDS, fields::FieldKind};
///
/// assert!(PRIMARY_KINDS.contains(&FieldKind::Ghost) && !PRIMARY_KINDS.contains(&FieldKind::FermionBar));
/// ```
pub const PRIMARY_KINDS: [FieldKind; 4] = [
    FieldKind::Gauge,
    FieldKind::Ghost,
    FieldKind::Fermion,
    FieldKind::Scalar,
];

/// A pair (field `X`, source `X^*`) of the Slavnov-Taylor operator: its term is
/// `sign * (d_side F/dX^*)(dL F/dX)`; `left_sign` is the equivalent sign with
/// a left derivative on `X^*` (`s_Phi` of report eq:m-glue).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let q = brst.pairs()?.iter().find(|p| p.field == "Qbar").unwrap().clone();
/// assert_eq!((q.source.as_str(), q.sign, q.left_sign), ("src_Qbar", -1, -1));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SourcePair {
    /// The field `X`.
    pub field: String,
    /// Its source `X^*`.
    pub source: String,
    /// The sign of the term.
    pub sign: i64,
    /// The side of the derivative with respect to the source.
    pub side: Side,
    /// The sign with a left derivative on the source.
    pub left_sign: i64,
}

/// The gauge-sector fields of one gauge factor, read from the field table by
/// kind and factor.
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let w = feynkit_renorm::brst::Brst::new(&model).gauge_sector("W")?;
/// assert_eq!((w.gauge.as_str(), w.ghost.as_str(), w.antighost.as_str(), w.auxiliary.as_str()), ("W", "gh_W", "agh_W", "b_W"));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GaugeSector {
    /// The gauge field.
    pub gauge: String,
    /// The ghost.
    pub ghost: String,
    /// The antighost.
    pub antighost: String,
    /// The auxiliary field `b`.
    pub auxiliary: String,
}

/// The BRST structure of a model: `s`, the gauge fermion, `S_0`, the
/// Slavnov-Taylor operator, its linearisations and the breaking `Delta_1`.
/// Every object is computed once, on first use.
///
/// # Examples
///
/// See the module documentation.
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// // the ghost kinetic class (leg classes are in field-table order)
/// assert!(brst.action()?.leg_classes(model.fields())?.iter().any(|c| {
///     let mut c = c.clone();
///     c.sort();
///     c == ["G", "agh_G", "gh_G"]
/// }));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug)]
pub struct Brst<'m> {
    model: &'m Model,
    classical: OnceLock<LocalFunctional>,
    s: OnceLock<Derivation>,
    gauge_fermion_gf: OnceLock<LocalFunctional>,
    gauge_fermion_sources: OnceLock<LocalFunctional>,
    gauge_fixing: OnceLock<LocalFunctional>,
    external: OnceLock<LocalFunctional>,
    action: OnceLock<LocalFunctional>,
    breaking_raw: OnceLock<LocalFunctional>,
    breaking: OnceLock<LocalFunctional>,
    breaking_certified: OnceLock<CertifiedPrune>,
    pairs: OnceLock<Vec<SourcePair>>,
    b_d: OnceLock<Derivation>,
}

/// `cell.get_or_try_init(init)` on stable Rust.
fn cached<T>(
    cell: &OnceLock<T>,
    init: impl FnOnce() -> Result<T, ActionError>,
) -> Result<&T, ActionError> {
    if let Some(v) = cell.get() {
        return Ok(v);
    }
    let value = init()?;
    let _ = cell.set(value);
    Ok(cell.get().expect("set above"))
}

/// The gauge parameter `xi` as an atom.
fn xi(model: &Model) -> Result<Atom, ActionError> {
    Ok(match &model.spec().gauge_fixing {
        GaugeParameter::Parameter(name) => Atom::var(parameter(model, name)?),
        GaugeParameter::Number(q) => rational(q),
    })
}

impl<'m> Brst<'m> {
    /// The BRST structure of a model with its classical action
    /// ([`classical_action`]). The model is linear-covariant gauge fixed and
    /// BMHV-regularised by construction (the specification refuses anything
    /// else by name).
    ///
    /// # Examples
    ///
    /// See [`Brst`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("toy_flavour")?;
    /// assert!(!feynkit_renorm::brst::Brst::new(&model).action()?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(model: &'m Model) -> Self {
        match model.spec().regularisation {
            crate::spec::Regularisation::Bmhv => {}
        }
        Self {
            model,
            classical: OnceLock::new(),
            s: OnceLock::new(),
            gauge_fermion_gf: OnceLock::new(),
            gauge_fermion_sources: OnceLock::new(),
            gauge_fixing: OnceLock::new(),
            external: OnceLock::new(),
            action: OnceLock::new(),
            breaking_raw: OnceLock::new(),
            breaking: OnceLock::new(),
            breaking_certified: OnceLock::new(),
            pairs: OnceLock::new(),
            b_d: OnceLock::new(),
        }
    }

    /// The BRST structure with a classical action supplied by hand; refuses one
    /// that is not a renormalisable, even, ghost-number-zero local functional
    /// ([`check_renormalisable`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{action::classical_action, brst::Brst};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = Brst::with_classical(&model, classical_action(&model)?)?;
    /// assert_eq!(brst.classical()?, &classical_action(&model)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn with_classical(
        model: &'m Model,
        classical: LocalFunctional,
    ) -> Result<Self, ActionError> {
        check_renormalisable(model, &classical)?;
        let out = Self::new(model);
        let _ = out.classical.set(classical);
        Ok(out)
    }

    /// The model.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(feynkit_renorm::brst::Brst::new(&model).model().name(), "sm_one_family");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn model(&self) -> &'m Model {
        self.model
    }

    fn fields(&self) -> &'m FieldTable {
        self.model.fields()
    }

    /// The gauge field, ghost, antighost and auxiliary field of a factor.
    ///
    /// # Examples
    ///
    /// See [`GaugeSector`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert!(feynkit_renorm::brst::Brst::new(&model).gauge_sector("X").is_err());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_sector(&self, factor_name: &str) -> Result<GaugeSector, ActionError> {
        factor(self.model, factor_name)?;
        let f = self.fields();
        Ok(GaugeSector {
            gauge: sector_field(f, factor_name, FieldKind::Gauge)?,
            ghost: sector_field(f, factor_name, FieldKind::Ghost)?,
            antighost: sector_field(f, factor_name, FieldKind::Antighost)?,
            auxiliary: sector_field(f, factor_name, FieldKind::Auxiliary)?,
        })
    }

    // ------------------------------------------------------------------ s

    /// The BRST operator as a left graded derivation of parity 1 (images on
    /// every non-source field with a non-zero variation).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let s = brst.s()?;
    /// assert!(s.parity && s.images.contains_key("Q") && !s.images.contains_key("gh_B") && !s.images.contains_key("b_G"));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn s(&self) -> Result<&Derivation, ActionError> {
        cached(&self.s, || {
            let mut images = BTreeMap::new();
            for info in self.fields() {
                if info.is_source() {
                    continue;
                }
                let labels = slot_labels(self.fields(), &info.name)?;
                let image = self.image(&info.name, &labels)?;
                if !image.is_zero() {
                    images.insert(
                        info.name.clone(),
                        FieldImage {
                            labels,
                            density: image,
                        },
                    );
                }
            }
            Ok(Derivation {
                parity: true,
                images,
            })
        })
    }

    /// `s X` of the field `name` with the free labels `labels` (zero for
    /// sources, `b` and the U(1) ghost).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::groups::builders::slot_labels;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let labels = slot_labels(model.fields(), "agh_G")?;
    /// assert_eq!(brst.variation("agh_G", &labels)?.len(), 1); // b
    /// assert!(brst.variation("src_G", &slot_labels(model.fields(), "src_G")?)?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn variation(&self, name: &str, labels: &[Atom]) -> Result<Density, ActionError> {
        match self.s()?.images.get(name) {
            None => Ok(Density::zero()),
            Some(img) => {
                let mapping: Vec<(Atom, Atom)> = img
                    .labels
                    .iter()
                    .cloned()
                    .zip(labels.iter().cloned())
                    .collect();
                Ok(img.density.rename(self.fields(), &mapping)?)
            }
        }
    }

    fn image(&self, name: &str, labels: &[Atom]) -> Result<Density, ActionError> {
        let fields = self.fields();
        let info = fields.field(name)?;
        let m = self.model;
        match info.kind {
            FieldKind::Gauge => {
                let fac = info.factor.as_deref().unwrap_or_default();
                let ghost = sector_field(fields, fac, FieldKind::Ghost)?;
                covariant_derivative(m, &ghost, &labels[0], &labels[1..])
            }
            FieldKind::Ghost => {
                let fac = factor(m, info.factor.as_deref().unwrap_or_default())?;
                let Some(adj) = adjoint_space(fac) else {
                    return Ok(Density::zero());
                };
                let (b, c) = (fresh(&adj), fresh(&adj));
                let coeff = -Atom::var(coupling(m, fac.name())?)
                    * structure_expr(fac, &labels[0], &b, &c)
                    * Atom::num(Rational::new(1, 2));
                Ok(Density::monomial(
                    fields,
                    coeff,
                    vec![
                        Occurrence::new(name, vec![b]),
                        Occurrence::new(name, vec![c]),
                    ],
                )?)
            }
            FieldKind::Antighost => {
                let fac = info.factor.as_deref().unwrap_or_default();
                let aux = sector_field(fields, fac, FieldKind::Auxiliary)?;
                Ok(Density::monomial(
                    fields,
                    Atom::num(1),
                    vec![Occurrence::new(&aux, labels.to_vec())],
                )?)
            }
            FieldKind::Fermion
            | FieldKind::FermionBar
            | FieldKind::Scalar
            | FieldKind::ScalarConj => self.rotation(name, labels),
            FieldKind::Auxiliary | FieldKind::Source => Ok(Density::zero()),
        }
    }

    /// `i w^a (g T^a_R X)` on every group slot and U(1) charge of a matter
    /// field, with the projector on the physical chirality of a fermion (on the
    /// right of `Psibar`).
    fn rotation(&self, name: &str, labels: &[Atom]) -> Result<Density, ActionError> {
        let fields = self.fields();
        let info = fields.field(name)?;
        let m = self.model;
        let mut proj = Atom::num(1);
        let mut outer = labels.to_vec();
        if let (FieldKind::Fermion | FieldKind::FermionBar, Some(chirality)) =
            (info.kind, info.chirality)
        {
            let k = info
                .slots
                .iter()
                .position(|s| s.space == Space::Spinor)
                .ok_or_else(|| ActionError::SpinorSlot(name.to_owned()))?;
            let u = fresh(&Space::Spinor);
            if info.kind == FieldKind::Fermion {
                proj = projector(chirality, &labels[k], &u);
            } else {
                proj = projector(chirality.opposite(), &u, &labels[k]);
            }
            outer[k] = u;
        }
        let mut out = Density::zero();
        for (k, slot) in info.slots.iter().enumerate() {
            let (Some(fname), Some(rep)) = (&slot.factor, &slot.rep) else {
                continue;
            };
            let fac = factor(m, fname)?;
            let Some(adj) = adjoint_space(fac) else {
                continue;
            };
            let ghost = sector_field(fields, fname, FieldKind::Ghost)?;
            let (a, j) = (fresh(&adj), fresh(&slot.space));
            let mut inner = outer.clone();
            inner[k] = j.clone();
            let coeff = Atom::i()
                * Atom::var(coupling(m, fname)?)
                * generator_expr(fac, rep, &a, &labels[k], &j).map_err(group_error)?
                * &proj;
            out = &out
                + &Density::monomial(
                    fields,
                    coeff,
                    vec![
                        Occurrence::new(&ghost, vec![a]),
                        Occurrence::new(name, inner),
                    ],
                )?;
        }
        for (fname, q) in &info.charges {
            let ghost = sector_field(fields, fname, FieldKind::Ghost)?;
            let coeff = Atom::i() * Atom::var(coupling(m, fname)?) * rational(q) * &proj;
            out = &out
                + &Density::monomial(
                    fields,
                    coeff,
                    vec![
                        Occurrence::new(&ghost, vec![]),
                        Occurrence::new(name, outer.clone()),
                    ],
                )?;
        }
        Ok(out)
    }

    /// `s` of a functional.
    fn apply_s(&self, f: &LocalFunctional) -> Result<LocalFunctional, ActionError> {
        Ok(LocalFunctional::integrate(
            self.s()?.apply(self.fields(), f.density())?,
        )?)
    }

    // ------------------------------------------------------------------ gauge fermion, S_0

    /// `int sum_F wbar^a (d^mu A^a_mu + xi/2 b^a)`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let psi = brst.gauge_fermion_gf()?;
    /// assert_eq!(psi.density().len(), 6); // two terms per factor
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_fermion_gf(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.gauge_fermion_gf, || {
            let fields = self.fields();
            let xi = xi(self.model)?;
            let mut total = Density::zero();
            for fac in self.model.group().factors() {
                let sector = self.gauge_sector(fac.name())?;
                let mu = fresh(&Space::Lorentz);
                let adj: Vec<Atom> = adjoint_space(fac).map(|s| fresh(&s)).into_iter().collect();
                let mut slots = vec![mu.clone()];
                slots.extend(adj.iter().cloned());
                let gauge_function = &Density::monomial(
                    fields,
                    Atom::num(1),
                    vec![Occurrence::new(&sector.gauge, slots).with_derivatives(vec![mu.clone()])],
                )? + &Density::monomial(
                    fields,
                    &xi * Atom::num(Rational::new(1, 2)),
                    vec![Occurrence::new(&sector.auxiliary, adj.clone())],
                )?;
                let wbar = Density::monomial(
                    fields,
                    Atom::num(1),
                    vec![Occurrence::new(&sector.antighost, adj)],
                )?;
                total = &total + &wbar.product(fields, &gauge_function)?;
            }
            Ok(LocalFunctional::integrate(total)?)
        })
    }

    /// `int sum_X kappa_X X^* X` plus the anti-hermitian completion (module
    /// documentation).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let psi = brst.gauge_fermion_sources()?;
    /// // one class per field with a source
    /// assert_eq!(psi.leg_classes(model.fields())?.len(), 18);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_fermion_sources(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.gauge_fermion_sources, || {
            let fields = self.fields();
            let mut total = Density::zero();
            for info in fields {
                let Some(source) = &info.source else {
                    continue;
                };
                if !PRIMARY_KINDS.contains(&info.kind) {
                    continue;
                }
                let labels = slot_labels(fields, &info.name)?;
                let kappa = if fields.field(source)?.odd { -1 } else { 1 };
                let term = Density::monomial(
                    fields,
                    Atom::num(kappa),
                    vec![
                        Occurrence::new(source, labels.clone()),
                        Occurrence::new(&info.name, labels),
                    ],
                )?;
                total = &total + &term;
                if info.conjugate != info.name {
                    total = &total - &term.conjugate(fields)?;
                }
            }
            Ok(LocalFunctional::integrate(total)?)
        })
    }

    /// The complete gauge fermion `Psi` (ghost number -1): `L_gf + L_ext = s Psi`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let n = brst.gauge_fermion()?.density().len();
    /// assert_eq!(n, brst.gauge_fermion_gf()?.density().len() + brst.gauge_fermion_sources()?.density().len());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_fermion(&self) -> Result<LocalFunctional, ActionError> {
        Ok(LocalFunctional::integrate(
            self.gauge_fermion_gf()?.density() + self.gauge_fermion_sources()?.density(),
        )?)
    }

    /// `L_gf = s` of the gauge part of the gauge fermion:
    /// `b^a d.A^a + xi/2 b^a b^a - wbar^a d^mu (D_mu w)^a`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let gf = brst.gauge_fixing()?;
    /// assert!(gf.leg_classes(model.fields())?.contains(&vec!["b_B".to_owned(), "b_B".to_owned()]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_fixing(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.gauge_fixing, || {
            self.apply_s(self.gauge_fermion_gf()?)
        })
    }

    /// `L_ext = s` of the source part of the gauge fermion.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let ext = brst.external()?;
    /// assert!(ext.leg_classes(model.fields())?.contains(&vec!["gh_G".to_owned(), "gh_G".to_owned(), "src_gh_G".to_owned()]));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn external(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.external, || {
            self.apply_s(self.gauge_fermion_sources()?)
        })
    }

    /// The regularised classical action.
    ///
    /// # Examples
    ///
    /// See [`Brst::with_classical`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// assert_eq!(brst.classical()?, &feynkit_renorm::action::classical_action(&model)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn classical(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.classical, || classical_action(self.model))
    }

    /// The tree-level action `S_0 = classical + L_gf + L_ext` (report eq:L0).
    ///
    /// # Examples
    ///
    /// See [`Brst`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let s0 = feynkit_renorm::brst::Brst::new(&model).action()?.clone();
    /// assert!(!s0.density().parity(model.fields())?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn action(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.action, || {
            let sum = &(self.classical()?.density() + self.gauge_fixing()?.density())
                + self.external()?.density();
            Ok(LocalFunctional::integrate(sum)?)
        })
    }

    /// The raw `s S_0` as `s` writes it (full `gamma` of the kinetic term next
    /// to barred gauge vertices: "full minus barred"; classes that vanish only
    /// by group identities or integration by parts included). This is the form
    /// of the frozen oracle's store entry `Delta1`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let raw = feynkit_renorm::brst::Brst::new(&model).breaking_raw()?.clone();
    /// assert!(raw.density().parity(model.fields())?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn breaking_raw(&self) -> Result<&LocalFunctional, ActionError> {
        cached(&self.breaking_raw, || self.apply_s(self.action()?))
    }

    /// `Delta_1 = s S_0 = ST(S_0)` in its stored form (module documentation):
    /// the evanescent projection of the raw `s S_0` (explicit split; the physical
    /// part vanishes), chiral normal form, vanishing classes pruned. Every
    /// monomial carries a hatted object; the classes are `(w, Psibar, Psi)` of
    /// every gauge coupling of every fermion.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::functional::is_evanescent;
    /// use symbolica::atom::AtomCore;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let delta = feynkit_renorm::brst::Brst::new(&model).breaking()?.clone();
    /// assert!(delta.density().monomials()?.iter().all(|m| is_evanescent(m.coefficient.as_view())));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn breaking(&self) -> Result<&LocalFunctional, ActionError> {
        // the certified prune ([`Self::breaking_certified`]): no ordinary prune on this path
        cached(&self.breaking, || {
            Ok(self.breaking_certified()?.result.clone())
        })
    }

    /// [`Self::breaking`] with its CERTIFIED prune ([`prune_certified`]): the same functional, the
    /// verified records of every class the prune dropped and the invocation record (computed once,
    /// cached). The input derives from the model alone by exact algebra: it is bound to NO producer
    /// field (an empty declaration, not a missing one).
    ///
    /// # Errors
    ///
    /// As [`Self::breaking`]; [`ActionError::Certificate`] when the consumer's gate refuses.
    pub fn breaking_certified(&self) -> Result<&CertifiedPrune, ActionError> {
        cached(&self.breaking_certified, || {
            prune_certified(self.model, &self.breaking_unpruned()?, &[])
        })
    }

    /// The input of the prune of [`Self::breaking`]: the evanescent part of the raw breaking in
    /// chiral normal form, integrated.
    fn breaking_unpruned(&self) -> Result<LocalFunctional, ActionError> {
        let fields = self.fields();
        let hatted = self.breaking_raw()?.density().evanescent(fields)?;
        let stored = hatted.map_coefficients(fields, chiral_normal_form)?;
        Ok(LocalFunctional::integrate(stored)?)
    }

    // ------------------------------------------------------------------ the Slavnov-Taylor operator

    /// The (field, source) pairs with the signs and derivative sides derived
    /// from `L_ext` (module documentation), in field-table order.
    ///
    /// # Examples
    ///
    /// See the module documentation and [`SourcePair`].
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let pairs = feynkit_renorm::brst::Brst::new(&model).pairs()?.to_vec();
    /// assert_eq!(pairs.len(), 18);
    /// assert!(pairs.iter().all(|p| p.side == feynkit_renorm::functional::Side::Left || p.field == "Hdag"));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn pairs(&self) -> Result<&[SourcePair], ActionError> {
        cached(&self.pairs, || self.derive_pairs()).map(Vec::as_slice)
    }

    fn derive_pairs(&self) -> Result<Vec<SourcePair>, ActionError> {
        {
            let fields = self.fields();
            let mut out = Vec::new();
            for info in fields {
                let Some(source) = &info.source else {
                    continue;
                };
                let labels = slot_labels(fields, &info.name)?;
                let target = self.variation(&info.name, &labels)?;
                let left = if target.is_zero() {
                    self.source_sign(&info.name, source, &labels)?
                } else {
                    let derived = self.external()?.functional_derivative(
                        fields,
                        source,
                        &labels,
                        Side::Left,
                    )?;
                    self.relative_sign(source, &labels, &derived, &target)?
                        .ok_or_else(|| ActionError::SourceTerm(info.name.clone()))?
                };
                let source_odd = fields.field(source)?.odd;
                out.push(if left == -1 && source_odd {
                    SourcePair {
                        field: info.name.clone(),
                        source: source.clone(),
                        sign: 1,
                        side: Side::Right,
                        left_sign: -1,
                    }
                } else {
                    SourcePair {
                        field: info.name.clone(),
                        source: source.clone(),
                        sign: left,
                        side: Side::Left,
                        left_sign: left,
                    }
                });
            }
            Ok(out)
        }
    }

    /// `+1` if `derived = target`, `-1` if `derived = -target`, `None`
    /// otherwise: symbolically first, then by the certified zero test of the
    /// pairing with the source.
    fn relative_sign(
        &self,
        partner: &str,
        labels: &[Atom],
        derived: &Density,
        target: &Density,
    ) -> Result<Option<i64>, ActionError> {
        let fields = self.fields();
        let minus = (derived - target).absorbed(fields)?;
        if minus.is_zero() {
            return Ok(Some(1));
        }
        let plus = (derived + target).absorbed(fields)?;
        if plus.is_zero() {
            return Ok(Some(-1));
        }
        if vanishes(self.model, &paired(fields, partner, labels, &minus)?)? {
            return Ok(Some(1));
        }
        if vanishes(self.model, &paired(fields, partner, labels, &plus)?)? {
            return Ok(Some(-1));
        }
        Ok(None)
    }

    /// The left-derivative sign of a pair read off the gauge fermion:
    /// `dL Psi/dX^* = c X` gives `dL L_ext/dX^* = (-1)^{|X^*|} c s X`, so the
    /// sign is `(-1)^{|X^*|} c` also when `s X = 0`.
    fn source_sign(&self, name: &str, source: &str, labels: &[Atom]) -> Result<i64, ActionError> {
        let fields = self.fields();
        let derived = self.gauge_fermion_sources()?.functional_derivative(
            fields,
            source,
            labels,
            Side::Left,
        )?;
        let field = Density::monomial(
            fields,
            Atom::num(1),
            vec![Occurrence::new(name, labels.to_vec())],
        )?;
        let c = self
            .relative_sign(source, labels, &derived, &field)?
            .ok_or_else(|| ActionError::GaugeFermionTerm {
                source_name: source.to_owned(),
                field: name.to_owned(),
            })?;
        Ok(if fields.field(source)?.odd { -c } else { c })
    }

    /// The fields without a source whose `s` is not zero (their term of `ST`
    /// is `int (s Y) dL F/dY`).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// assert_eq!(feynkit_renorm::brst::Brst::new(&model).linear_fields()?, vec!["agh_G", "agh_W", "agh_B"]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn linear_fields(&self) -> Result<Vec<String>, ActionError> {
        let s = self.s()?;
        let fields = self.fields();
        Ok(fields
            .iter()
            .filter(|info| info.source.is_none() && s.images.contains_key(&info.name))
            .map(|info| info.name.clone())
            .collect())
    }

    /// `ST(F)` of a Grassmann-even functional; `pairs` overrides the derived
    /// pairs (for negative controls of the sign conventions only).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter};
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let st = brst.slavnov_taylor(brst.action()?, None)?;
    /// // ST(S_0) = Delta_1, which vanishes in four dimensions
    /// assert!(Fingerprinter::new(&model, PrimeField::standard(), 4)?.vanishes(&st, 2, 0)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn slavnov_taylor(
        &self,
        f: &LocalFunctional,
        pairs: Option<&[SourcePair]>,
    ) -> Result<LocalFunctional, ActionError> {
        let quadratic = self.quadratic_bilinear(f, f, pairs)?;
        let linear = self.linear_part(f)?;
        Ok(LocalFunctional::integrate(quadratic.density() + &linear)?)
    }

    /// `S_q(F) = S_q(F, F)`: the source-field products of `ST(F)`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let s0 = brst.action()?;
    /// assert_eq!(brst.quadratic_part(s0, None)?, brst.quadratic_bilinear(s0, s0, None)?);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn quadratic_part(
        &self,
        f: &LocalFunctional,
        pairs: Option<&[SourcePair]>,
    ) -> Result<LocalFunctional, ActionError> {
        self.quadratic_bilinear(f, f, pairs)
    }

    /// `S_q(a, b) = int sum_pairs sign_X (d_side a/dX^*)(dL b/dX)`: the source
    /// derivative from `a`, the field derivative from `b`. Both must be
    /// Grassmann even; `pairs` overrides the derived pairs (negative controls
    /// only).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// // the classical action has no source: it gives no source derivative
    /// assert!(brst.quadratic_bilinear(brst.classical()?, brst.action()?, None)?.is_zero());
    /// assert!(!brst.quadratic_bilinear(brst.action()?, brst.classical()?, None)?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn quadratic_bilinear(
        &self,
        a: &LocalFunctional,
        b: &LocalFunctional,
        pairs: Option<&[SourcePair]>,
    ) -> Result<LocalFunctional, ActionError> {
        let fields = self.fields();
        if a.density().parity(fields)? || b.density().parity(fields)? {
            return Err(ActionError::OddFunctional("S_q"));
        }
        let pairs = match pairs {
            Some(p) => p,
            None => self.pairs()?,
        };
        let mut total = Density::zero();
        for pr in pairs {
            let labels = slot_labels(fields, &pr.field)?;
            let first = a.functional_derivative(fields, &pr.source, &labels, pr.side)?;
            if first.is_zero() {
                continue;
            }
            let second = b.functional_derivative(fields, &pr.field, &labels, Side::Left)?;
            if second.is_zero() {
                continue;
            }
            total = &total
                + &first
                    .product(fields, &second)?
                    .scale(fields, &Atom::num(pr.sign))?;
        }
        Ok(LocalFunctional::integrate(total)?)
    }

    fn linear_part(&self, f: &LocalFunctional) -> Result<Density, ActionError> {
        let fields = self.fields();
        let mut total = Density::zero();
        for name in self.linear_fields()? {
            let labels = slot_labels(fields, &name)?;
            let derivative = f.functional_derivative(fields, &name, &labels, Side::Left)?;
            if derivative.is_zero() {
                continue;
            }
            total = &total
                + &self
                    .variation(&name, &labels)?
                    .product(fields, &derivative)?;
        }
        Ok(total)
    }

    /// `ST_F`: the left derivation with `ST(F + kappa H) = ST(F) + kappa ST_F H + O(kappa^2)`
    /// for an even `F` (module documentation).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let st = brst.linearised(brst.action()?)?;
    /// assert!(st.images.contains_key("src_Q") && st.images.contains_key("agh_G"));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn linearised(&self, f: &LocalFunctional) -> Result<Derivation, ActionError> {
        let fields = self.fields();
        if f.density().parity(fields)? {
            return Err(ActionError::OddFunctional("the linearisation"));
        }
        let mut images = BTreeMap::new();
        for pr in self.pairs()? {
            for (target, var) in [(&pr.field, &pr.source), (&pr.source, &pr.field)] {
                let labels = slot_labels(fields, target)?;
                let image = f
                    .functional_derivative(fields, var, &labels, Side::Left)?
                    .scale(fields, &Atom::num(pr.left_sign))?;
                if !image.is_zero() {
                    images.insert(
                        target.clone(),
                        FieldImage {
                            labels,
                            density: image,
                        },
                    );
                }
            }
        }
        let s = self.s()?;
        for name in self.linear_fields()? {
            images.insert(name.clone(), s.images[&name].clone());
        }
        Ok(Derivation {
            parity: true,
            images,
        })
    }

    /// `b_d = ST_{S_0}` in `d` dimensions: `s` on the fields, the signed
    /// equations of motion of `S_0` on the sources (the images as `S_0` writes
    /// them; [`Brst::bd_image`] gives `b_d` of a functional in stored form).
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let bd = brst.b_d()?;
    /// assert!(bd.images.contains_key("src_G") && bd.images.contains_key("Q"));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn b_d(&self) -> Result<&Derivation, ActionError> {
        cached(&self.b_d, || self.linearised(self.action()?))
    }

    /// `b_d C` of a functional in stored form ([`stored_form`]; vanishing
    /// classes pruned): the hatted part written hatted, never as "full minus
    /// barred". `C` without its loop factor ([`without_loop_factor`]); a `C`
    /// with `pi` is refused by name ([`ActionError::LoopFactor`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh, heads}};
    /// use symbolica::atom::Atom;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// // the producers' fields of the inputs, as a binary's main declares them (without: `ProducerFieldsMissing`)
    /// feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// // a bd_image runs inside a collector or a not-carried scope (with neither it refuses by name)
    /// feynkit_renorm::certificate::bd_prunes_not_carried("brst.rs:bd_image (doc test)", || {
    ///     // b_d of the gauge kinetic terms: zero (b_d = s on fields; s F^a = g f^{abc} F^b w^c, so F^a F^a is invariant)
    ///     assert!(brst.bd_image(&feynkit_renorm::action::gauge_kinetic(&model)?)?.is_zero());
    ///     // b_d of the source term zeta w w of the gluon ghost is not: b_d zeta = dS_0/dw
    ///     let ext = brst.external()?;
    ///     let zeta = LocalFunctional::integrate(ext.density().restricted(&["gh_G", "gh_G", "src_gh_G"])?)?;
    ///     assert!(!brst.bd_image(&zeta)?.is_zero());
    ///     Ok::<(), Box<dyn std::error::Error>>(())
    /// })?;
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn bd_image(&self, c: &LocalFunctional) -> Result<LocalFunctional, ActionError> {
        // the certified prune ([`Self::bd_image_certified`]): no ordinary prune on this path
        Ok(self.bd_image_certified(c)?.result)
    }

    /// [`Self::bd_image`] with its CERTIFIED prune ([`prune_certified`]): the same functional, the
    /// verified records of every class the prune dropped and the invocation record. `C`'s producers'
    /// fields are those the process declared (`crate::certificate::set_producer_fields`): without a
    /// declaration the path refuses `ProducerFieldsMissing`, also when nothing would be dropped.
    ///
    /// The call runs inside a collector ([`crate::certificate::collect_bd_prunes`], whose innermost on this thread
    /// RECEIVES the prune, bound `"fields"`) or a not-carried scope ([`crate::certificate::bd_prunes_not_carried`],
    /// nothing recorded); with neither on this thread it refuses [`crate::certificate::BD_PRUNES_NOT_COLLECTED`] as
    /// its FIRST statement, before any lock.
    ///
    /// # Errors
    ///
    /// As [`Self::bd_image`]; [`ActionError::Certificate`] when the consumer's gate refuses, with no scope on this
    /// thread, or when the collector refuses the prune (no producers' fields).
    pub fn bd_image_certified(&self, c: &LocalFunctional) -> Result<CertifiedPrune, ActionError> {
        // FIRST, before `exclusive()` and any lock or cache: a collector or a not-carried scope on THIS thread, else
        // refused (fail closed: a worker thread with no scope refuses instead of waiting on the lock its joiner
        // holds)
        if !crate::certificate::bd_scope_held() {
            return Err(ActionError::Certificate(format!(
                "{}: bd_image with no collector and no not-carried scope on this thread (refused)",
                crate::certificate::BD_PRUNES_NOT_COLLECTED
            )));
        }
        // the complete call is one invocation: the declaration read here is the one the records carry
        let _one = crate::certificate::exclusive();
        let producers = crate::certificate::producer_fields().ok_or_else(|| {
            ActionError::Certificate(
                "ProducerFieldsMissing: bd_image: the producers' fields of its input are not declared"
                    .to_owned(),
            )
        })?;
        let prune = prune_certified(self.model, &self.bd_unpruned(c)?, &producers)?;
        // The innermost collector on this thread receives the prune (none: nothing is recorded)
        crate::certificate::record_bd_prune(&prune).map_err(ActionError::Certificate)?;
        Ok(prune)
    }

    /// The input of the prune of [`Self::bd_image`]: `b_d C` in stored form, integrated.
    fn bd_unpruned(&self, c: &LocalFunctional) -> Result<LocalFunctional, ActionError> {
        if carries_pi(c.density().expression().as_view()) {
            return Err(ActionError::LoopFactor("bd_image".into()));
        }
        let fields = self.fields();
        let raw = self.b_d()?.apply(fields, c.density())?;
        Ok(LocalFunctional::integrate(stored_form(fields, &raw)?)?)
    }

    /// The four-dimensional limit `b` of [`Brst::b_d`].
    ///
    /// # Examples
    ///
    /// ```
    /// use symbolica::atom::AtomCore;
    ///
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// let b = brst.b()?;
    /// assert!(b.images.values().all(|img| img.density.monomials().unwrap().iter()
    ///     .all(|m| !feynkit_renorm::functional::is_evanescent(m.coefficient.as_view()))));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn b(&self) -> Result<Derivation, ActionError> {
        four_dimensional(self.b_d()?, self.fields())
    }

    // ------------------------------------------------------------------ linear identities

    /// `dF/db^a - (d^mu A^a_mu + xi b^a)` (report eq:linear-ids, first
    /// identity); free label `a`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// assert!(brst.gauge_condition(brst.action()?, "G")?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn gauge_condition(
        &self,
        f: &LocalFunctional,
        factor_name: &str,
    ) -> Result<Density, ActionError> {
        let fields = self.fields();
        let fac = factor(self.model, factor_name)?;
        let sector = self.gauge_sector(factor_name)?;
        let adj: Vec<Atom> = adjoint_space(fac).map(|s| fresh(&s)).into_iter().collect();
        let mu = fresh(&Space::Lorentz);
        let mut slots = vec![mu.clone()];
        slots.extend(adj.iter().cloned());
        let rhs = &Density::monomial(
            fields,
            Atom::num(1),
            vec![Occurrence::new(&sector.gauge, slots).with_derivatives(vec![mu])],
        )? + &Density::monomial(
            fields,
            xi(self.model)?,
            vec![Occurrence::new(&sector.auxiliary, adj.clone())],
        )?;
        let lhs = f.functional_derivative(fields, &sector.auxiliary, &adj, Side::Left)?;
        Ok((&lhs - &rhs).absorbed(fields)?)
    }

    /// `dF/d wbar^a + d_mu dF/d rho^mu_a` (report eq:linear-ids, second
    /// identity): zero iff `F` depends on `wbar` and `rho` only through
    /// `rho + d wbar`. Free label `a`.
    ///
    /// # Examples
    ///
    /// ```
    /// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
    /// let brst = feynkit_renorm::brst::Brst::new(&model);
    /// assert!(brst.ghost_equation(brst.action()?, "W")?.is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn ghost_equation(
        &self,
        f: &LocalFunctional,
        factor_name: &str,
    ) -> Result<Density, ActionError> {
        let fields = self.fields();
        let fac = factor(self.model, factor_name)?;
        let sector = self.gauge_sector(factor_name)?;
        let adj: Vec<Atom> = adjoint_space(fac).map(|s| fresh(&s)).into_iter().collect();
        let mu = fresh(&Space::Lorentz);
        let rho = fields.field(&sector.gauge)?.source.clone().ok_or_else(|| {
            ActionError::GaugeSector {
                factor: factor_name.to_owned(),
                problem: "the gauge field has no source".into(),
            }
        })?;
        let mut slots = vec![mu.clone()];
        slots.extend(adj.iter().cloned());
        let first = f.functional_derivative(fields, &sector.antighost, &adj, Side::Left)?;
        let second = f
            .functional_derivative(fields, &rho, &slots, Side::Left)?
            .total_derivative(fields, &mu)?;
        Ok((&first + &second).absorbed(fields)?)
    }
}

// ---------------------------------------------------------------------------------------------- helpers

/// The derivation with every image replaced by its four-dimensional limit
/// ([`Density::four_dimensional_limit`]: physical projection, then `d -> 4`).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let b = feynkit_renorm::brst::four_dimensional(brst.b_d()?, model.fields())?;
/// assert_eq!(b.images.keys().collect::<Vec<_>>(), brst.b_d()?.images.keys().collect::<Vec<_>>());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn four_dimensional(
    derivation: &Derivation,
    fields: &FieldTable,
) -> Result<Derivation, ActionError> {
    let mut images = BTreeMap::new();
    for (name, img) in &derivation.images {
        let projected = img.density.four_dimensional_limit(fields)?;
        if !projected.is_zero() {
            images.insert(
                name.clone(),
                FieldImage {
                    labels: img.labels.clone(),
                    density: projected,
                },
            );
        }
    }
    Ok(Derivation {
        parity: derivation.parity,
        images,
    })
}

/// `int partner[labels] * density`: the probe functional of a density whose
/// free labels are `labels`; it vanishes iff the density does (the partner's
/// slots must lie in the spaces of `labels`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::paired, groups::builders::slot_labels};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let labels = slot_labels(model.fields(), "Q")?;
/// let probe = paired(model.fields(), "src_Q", &labels, &brst.variation("Q", &labels)?)?;
/// assert_eq!(probe.leg_classes(model.fields())?.len(), 3); // gh_G, gh_W, gh_B with Q and src_Q
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn paired(
    fields: &FieldTable,
    partner: &str,
    labels: &[Atom],
    density: &Density,
) -> Result<LocalFunctional, ActionError> {
    let probe = Density::monomial(
        fields,
        Atom::num(1),
        vec![Occurrence::new(partner, labels.to_vec())],
    )?;
    Ok(LocalFunctional::integrate(probe.product(fields, density)?)?)
}

/// True if the functional is zero up to integration by parts: the one recorded
/// zero decision of the crate ([`crate::orders::recorded_zero_decision`]: rule 1's
/// dimensions ([`zero_test_dimensions`]) on two primes, the exact reduction
/// cross-checking); a disagreement or a refusal of that decision answers `false`
/// (not zero) and is recorded ([`crate::orders::kept_by_refusal`]). A functional that
/// carries the loop factor `pi` is refused ([`ActionError::LoopFactor`]; strip it
/// with [`without_loop_factor`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::brst::{vanishes, without_loop_factor};
/// use symbolica::atom::{Atom, AtomCore, Symbol};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// assert!(!vanishes(&model, brst.breaking()?)?);
/// // a stored counterterm with its loop factor 1/(16 pi^2) is refused by name, stripped it is tested
/// let lf = (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2))).pow(Atom::num(-1));
/// let stored = feynkit_renorm::functional::LocalFunctional::integrate(brst.breaking()?.density().scale(model.fields(), &lf)?)?;
/// assert!(matches!(vanishes(&model, &stored), Err(feynkit_renorm::action::ActionError::LoopFactor(_))));
/// assert!(!vanishes(&model, &without_loop_factor(model.fields(), &stored, 1)?)?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn vanishes(model: &Model, functional: &LocalFunctional) -> Result<bool, ActionError> {
    if carries_pi(functional.density().expression().as_view()) {
        return Err(ActionError::LoopFactor("vanishes".into()));
    }
    // the written-zero fast path for a numeric model only: a symbolic model's written zero goes
    // through the construction decision, which refuses the producing fields, keeps the object and
    // records the refusal
    if functional.is_zero() && !model.is_symbolic() {
        return Ok(true);
    }
    // the one recorded zero decision of the crate (orders::recorded_zero_decision): both rules, on
    // the step's fields (orders::step_zero_fields; a numeric model: every field of
    // exact::decision_fields); a refusal is "not zero" here, recorded (orders::kept_by_refusal),
    // except the fields disagreeing: refused
    match crate::orders::zero_in_construction_in(
        model,
        functional,
        "brst::vanishes",
        &crate::orders::step_zero_fields(model),
    ) {
        crate::orders::ConstructionZero::FieldsRefused(e) => Err(ActionError::Fields(e)),
        d => Ok(d.is_zero()),
    }
}

/// A stored functional without its loop factor: `functional * (16 pi^2)^L`.
/// Refused ([`ActionError::LoopFactor`]) when a `pi` is left (another power of
/// the factor than `L`).
///
/// # Examples
///
/// See [`vanishes`].
///
/// ```
/// use feynkit_renorm::brst::without_loop_factor;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// // S_0 has no loop factor: "stripping" one leaves a pi, refused
/// assert!(without_loop_factor(model.fields(), brst.action()?, 1).is_err());
/// assert_eq!(&without_loop_factor(model.fields(), brst.action()?, 0)?, brst.action()?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn without_loop_factor(
    fields: &FieldTable,
    functional: &LocalFunctional,
    loop_order: u32,
) -> Result<LocalFunctional, ActionError> {
    let pi = Atom::var(Symbol::PI);
    let factor = (Atom::num(16) * pi.pow(Atom::num(2))).pow(Atom::num(i64::from(loop_order)));
    let out = LocalFunctional::integrate(functional.density().scale(fields, &factor)?)?;
    if carries_pi(out.density().expression().as_view()) {
        return Err(ActionError::LoopFactor(format!(
            "without_loop_factor at loop order {loop_order}: a power of pi is left"
        )));
    }
    Ok(out)
}

/// True if `pi` occurs.
fn carries_pi(view: AtomView) -> bool {
    match view {
        AtomView::Var(v) => v.get_symbol() == Symbol::PI,
        AtomView::Fun(f) => f.iter().any(carries_pi),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            carries_pi(b) || carries_pi(e)
        }
        AtomView::Mul(m) => m.iter().any(carries_pi),
        AtomView::Add(a) => a.iter().any(carries_pi),
        AtomView::Num(_) => false,
    }
}

/// The dimensions in which [`vanishes`] and [`crate::baction::certified_zero`]
/// decide a zero: those of rule 1 of the decision rules
/// ([`crate::orders::zero_dimensions`]: from `D = 4, 6, 8` up until the
/// count of the functional as written is decided, hatted and full objects with
/// an open index in `h`, contractions, scalar products and powers of `d` in
/// `t`; `D = 4` never counts for a term with a hatted object). A chain of four
/// hatted gammas needs `D = 10`; a count that [`crate::fingerprint::MAX_DIMENSION`]
/// (`D = 14`) does not decide is refused ([`ActionError::ZeroDimensions`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::zero_test_dimensions, fields::Space, functional::{Density, LocalFunctional, Occurrence, fresh, heads}};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// let h = heads();
/// let s: Vec<Atom> = (0..5).map(|_| fresh(&Space::Spinor)).collect();
/// let mu: Vec<Atom> = (0..2).map(|_| fresh(&Space::Lorentz)).collect();
/// // Ebar gammahat^mu gammahat^nu gammahat_mu gammahat_nu E: four hatted gammas
/// let chain = h.gammahat.call((&mu[0], &s[0], &s[1])) * h.gammahat.call((&mu[1], &s[1], &s[2]))
///     * h.gammahat.call((&mu[0], &s[2], &s[3])) * h.gammahat.call((&mu[1], &s[3], &s[4]));
/// let four = LocalFunctional::integrate(Density::monomial(f, chain,
///     vec![Occurrence::new("Ebar", vec![s[0].clone()]), Occurrence::new("E", vec![s[4].clone()])])?)?;
/// assert_eq!(zero_test_dimensions(&four)?, vec![4, 6, 8, 10]);
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// assert_eq!(zero_test_dimensions(brst.breaking()?)?, vec![4, 6, 8]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn zero_test_dimensions(functional: &LocalFunctional) -> Result<Vec<usize>, ActionError> {
    // The dimensions follow the count of the object as delivered (hatted and full objects in h,
    // contractions, scalar products and powers of d in t), never a count of gamma matrices alone
    crate::orders::zero_dimensions(functional)
        .map_err(|e| ActionError::ZeroDimensions(e.to_string()))
}

/// The functional without the classes that vanish ([`vanishes`] class by
/// class: by group identities, integration by parts or any identity of the
/// explicit algebra).
///
/// # Examples
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// let raw = brst.breaking_raw()?;
/// let pruned = feynkit_renorm::brst::prune(&model, raw)?;
/// assert!(pruned.leg_classes(model.fields())?.len() < raw.leg_classes(model.fields())?.len());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn prune(model: &Model, functional: &LocalFunctional) -> Result<LocalFunctional, ActionError> {
    use crate::certificate::{Disposition, Verdict};
    if carries_pi(functional.density().expression().as_view()) {
        return Err(ActionError::LoopFactor("prune".into()));
    }
    // THE BOUNDARY (a discard; crate::certificate): every class dropped leaves a record of the
    // one writer while it records; a kept class witnesses itself in the result (prune_certified
    // verifies)
    let scope = if crate::certificate::recording() {
        prune_scope(functional)
    } else {
        String::new()
    };
    let mut kept = Density::zero();
    for (class, piece) in functional.by_class()? {
        let identity = prune_identity(&scope, &class);
        if crate::certificate::plant_skips(&identity) {
            continue; // the qualification plant of a silent discard only (never set in production)
        }
        if piece.is_zero() {
            // The exact witness carries its operand (the class's canonical text, the zero form), which
            // prune_certified replays from the input
            crate::certificate::certify_exact(
                identity,
                "the class's density vanishes",
                Disposition::Erased,
                Verdict::Holds,
                crate::certificate::recording().then(|| {
                    crate::certificate::Operand::of_text(
                        &piece.density().expression().to_canonical_string(),
                        &[],
                    )
                }),
                "the density of the class is the zero functional in canonical form",
            );
            continue;
        }
        // the one recorded zero decision, on the step's fields (orders::step_zero_fields), with its
        // evidence for the certificate; a refusal or a disagreement of the rules KEEPS the class
        // (it is not zero) and is recorded (orders::kept_by_refusal); the fields disagreeing is
        // refused. The written-zero guard above certifies a zero as written (no such piece from
        // `by_class` was found)
        let (d, evidence) = crate::orders::zero_in_construction_evidence_in(
            model,
            &piece,
            &format!("brst::prune: class {class:?}"),
            &crate::orders::step_zero_fields(model),
        );
        let operand = || {
            crate::certificate::recording().then(|| {
                crate::certificate::Operand::of_text(
                    &piece.density().expression().to_canonical_string(),
                    std::slice::from_ref(&scope),
                )
            })
        };
        match d {
            crate::orders::ConstructionZero::FieldsRefused(e) => {
                crate::certificate::certify_outcomes(
                    identity,
                    "the class's density vanishes",
                    Disposition::Kept,
                    Verdict::Refused {
                        name: crate::certificate::refusal_name_of(&e),
                        detail: e.clone(),
                    },
                    operand(),
                    &evidence.zero,
                    &evidence.dims,
                    "rule 1, 3 samples per class",
                );
                return Err(ActionError::Fields(e));
            }
            d if d.is_zero() => {
                crate::certificate::certify_outcomes(
                    identity,
                    "the class's density vanishes",
                    Disposition::Discarded,
                    Verdict::Holds,
                    operand(),
                    &evidence.zero,
                    &evidence.dims,
                    "rule 1, 3 samples per class",
                );
                continue;
            }
            _ => {}
        }
        kept = &kept + piece.density();
    }
    Ok(LocalFunctional::integrate(kept)?)
}

/// The scope of a [`prune`] call: the sha256 of its input's canonical text.
pub fn prune_scope(functional: &LocalFunctional) -> String {
    crate::certificate::sha256_hex(
        functional
            .density()
            .expression()
            .to_canonical_string()
            .as_bytes(),
    )
}

/// The prune scope ([`prune_scope`], the sha256 of the canonical text) of the input that the exact source `source`
/// names, recomputed from `model`: for `"brst_breaking"`, the input of the prune of [`Brst::breaking_certified`]
/// (`Brst::breaking_unpruned`, which stays private: this is its ONE public accessor). The sources are
/// `crate::certificate::EXACT_SOURCES`, a closed list; `PruneEvidence::check_binding` calls this, and nothing else
/// does.
///
/// # Errors
///
/// A source off `crate::certificate::EXACT_SOURCES` ([`ActionError::Certificate`]); the recomputation's errors.
pub fn exact_source_scope(model: &Model, source: &str) -> Result<String, ActionError> {
    if !crate::certificate::EXACT_SOURCES.contains(&source) {
        return Err(ActionError::Certificate(format!(
            "exact_source_scope: the source {source:?} is not on certificate::EXACT_SOURCES {:?}",
            crate::certificate::EXACT_SOURCES
        )));
    }
    match source {
        "brst_breaking" => Ok(prune_scope(&Brst::new(model).breaking_unpruned()?)),
        other => Err(ActionError::Certificate(format!(
            "exact_source_scope: the listed source {other:?} has no recomputation"
        ))),
    }
}

/// The identity of a class at the boundary of [`prune`].
pub fn prune_identity(scope: &str, class: &[String]) -> crate::certificate::Identity {
    crate::certificate::Identity::new(
        crate::certificate::Boundary::Prune,
        scope,
        "construction",
        "prune",
        class,
    )
}

/// The result of a certified prune ([`prune_certified`]): the pruned functional, the VERIFIED
/// records of the classes it dropped (`crate::certificate`; to be written beside the results or
/// joined to the caller's certificate scope), the gate's report, the scope binding them to the
/// prune's input, and the INVOCATION record (bound to the input, the survivors and the evidence;
/// present for every successful invocation, zero drops included).
#[derive(Clone, Debug)]
pub struct CertifiedPrune {
    /// The pruned functional (equal to [`prune`]'s).
    pub result: LocalFunctional,
    /// The records of the dropped classes, verified by the gate.
    pub records: Vec<crate::certificate::Certificate>,
    /// What the gate found.
    pub report: crate::certificate::GateReport,
    /// [`prune_scope`] of the prune's input.
    pub scope: String,
    /// The invocation record.
    pub invocation: crate::certificate::Invocation,
}

/// [`prune`] with its CONSUMER'S GATE (`crate::certificate::verify`): the obligations are the classes of the
/// INPUT (computed here, not by the loop that selects survivors); each is either present in the result or has a
/// record that it vanishes; anything else is refused by name. The verified records are RETURNED (and no longer
/// left in or dropped from the sink) with the invocation record. `producers`: the fields bound to the INPUT
/// (empty for an input of exact algebra); every record carries them, and the gate checks them against these. The
/// gate replays the operand of every record from the input's own class. The complete call holds the process's
/// [`crate::certificate::exclusive`] guard: concurrent calls, also on one input, are serialised.
///
/// # Errors
///
/// As [`prune`]; [`ActionError::Certificate`] naming the refusal and the class; `StrayRest`: a record of another
/// scope written inside the call.
pub fn prune_certified(
    model: &Model,
    functional: &LocalFunctional,
    producers: &[u64],
) -> Result<CertifiedPrune, ActionError> {
    let _one = crate::certificate::exclusive();
    // The call's rest refuses at its source (`finish`); the in-call plant's site
    let in_call = crate::certificate::ScopeGuard::hold_bound_at(
        crate::certificate::CallSite::PruneCertified,
        producers,
    );
    let scope = prune_scope(functional);
    let candidates = functional.by_class()?;
    let obligations: Vec<crate::certificate::Identity> = candidates
        .keys()
        .map(|c| prune_identity(&scope, c))
        .collect();
    let out = prune(model, functional)?;
    let kept: Vec<crate::certificate::Identity> = out
        .by_class()?
        .keys()
        .map(|c| prune_identity(&scope, c))
        .collect();
    let records = in_call
        .finish(&scope)
        .map_err(|e| ActionError::Certificate(e.to_string()))?;
    // the consumer's replay: the operand of a class's record is the canonical text of that class of
    // the INPUT (as `prune` writes it), recomputed here from the input
    let replay = |c: &crate::certificate::Certificate| -> Option<String> {
        use symbolica::atom::AtomCore;
        candidates.get(&c.identity.class).map(|piece| {
            crate::certificate::sha256_hex(
                piece
                    .density()
                    .expression()
                    .to_canonical_string()
                    .as_bytes(),
            )
        })
    };
    let report =
        crate::certificate::verify(&obligations, &kept, &records, producers, &replay, false)
            .map_err(|e| ActionError::Certificate(e.to_string()))?;
    let classes = |ids: &[crate::certificate::Identity]| -> Vec<Vec<String>> {
        ids.iter().map(|i| i.class.clone()).collect()
    };
    let mut producer_fields = producers.to_vec();
    producer_fields.sort_unstable();
    producer_fields.dedup();
    let invocation = crate::certificate::Invocation {
        boundary: crate::certificate::Boundary::Prune,
        input_sha256: scope.clone(),
        candidates: classes(&obligations),
        survivors: classes(&kept),
        result_sha256: prune_scope(&out),
        records: records.len(),
        records_sha256: crate::certificate::records_sha256(&records),
        producer_fields,
    };
    Ok(CertifiedPrune {
        result: out,
        records,
        report,
        scope,
        invocation,
    })
}

/// The stored form of a density (module documentation): every full Lorentz
/// object split into barred plus hatted, every open spinor chain in the chiral
/// normal form. A hatted part is then written hatted, never as "full minus
/// barred"; the value on `W` (every fingerprint) is unchanged.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::stored_form, fields::Space, functional::{Density, Occurrence, fresh, heads}};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let f = model.fields();
/// let h = heads();
/// let (mu, s, t) = (fresh(&Space::Lorentz), fresh(&Space::Spinor), fresh(&Space::Spinor));
/// // Ebar (gamma - gammabar)^mu d_mu E: full minus barred
/// let fmb = Density::monomial(f, h.gamma.call((&mu, &s, &t)) - h.gammabar.call((&mu, &s, &t)),
///     vec![Occurrence::new("Ebar", vec![s.clone()]), Occurrence::new("E", vec![t.clone()]).with_derivatives(vec![mu.clone()])])?;
/// let hat = Density::monomial(f, h.gammahat.call((&mu, &s, &t)),
///     vec![Occurrence::new("Ebar", vec![s.clone()]), Occurrence::new("E", vec![t.clone()]).with_derivatives(vec![mu.clone()])])?;
/// assert_ne!(fmb, hat);
/// assert_eq!(stored_form(f, &fmb)?, stored_form(f, &hat)?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn stored_form(fields: &FieldTable, density: &Density) -> Result<Density, ActionError> {
    let split = density.split_lorentz(fields)?;
    Ok(split.map_coefficients(fields, chiral_normal_form)?)
}

/// One link of a spinor chain.
#[derive(Clone, Debug)]
enum Link {
    Bar(Atom),
    Hat(Atom),
    G5,
    Left,
    Right,
}

/// The chiral normal form of a coefficient: every open spinor chain
/// `M_1 ... M_n` (gammabar, gammahat, `gamma5`, `PL`, `PR`) is written as
/// `c_L W PL + c_R W PR` with `W` the product of its gammas in their order and
/// numbers `c_L`, `c_R`, using `{gammabar, gamma5} = 0`, `[gammahat, gamma5] = 0`,
/// `PL = (1 - gamma5)/2`, `PR = (1 + gamma5)/2`. A chain with a full `gamma` or
/// a spinor `delta`, and every closed chain (a trace), is left as it is.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::chiral_normal_form, fields::Space, functional::{fresh, heads}};
/// use symbolica::atom::{Atom, AtomCore};
///
/// let h = heads();
/// let (mu, s, t, u) = (fresh(&Space::Lorentz), fresh(&Space::Spinor), fresh(&Space::Spinor), fresh(&Space::Spinor));
/// // PL gammabar = gammabar PR, PL gammahat = gammahat PL
/// let lhs = chiral_normal_form(&(h.pl.call((&s, &u)) * h.gammabar.call((&mu, &u, &t))));
/// let rhs = chiral_normal_form(&(h.gammabar.call((&mu, &s, &u)) * h.pr.call((&u, &t))));
/// let canon = |x: &Atom| feynkit_renorm::functional::canonical_relabel(x, &[s.clone(), t.clone(), mu.clone()]).unwrap();
/// assert_eq!(canon(&lhs), canon(&rhs));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn chiral_normal_form(expr: &Atom) -> Atom {
    let expanded = expr.expand();
    terms(&expanded)
        .into_iter()
        .map(chiral_term)
        .collect::<Vec<_>>()
        .iter()
        .sum::<Atom>()
        .expand()
}

fn is_spinor(view: AtomView) -> bool {
    label_kind(view) == Some(LabelKind::Spinor)
}

/// The chiral normal form of one product term.
fn chiral_term(term: AtomView) -> Atom {
    let h = heads();
    let mut scalar = Atom::num(1);
    // (row, column, link)
    let mut links: Vec<(Atom, Atom, Link)> = Vec::new();
    for fa in factors(term) {
        let AtomView::Fun(fun) = fa else {
            scalar *= fa.to_owned();
            continue;
        };
        let s = fun.get_symbol();
        let args: Vec<AtomView> = fun.iter().collect();
        let link = if args.len() == 3 && is_spinor(args[1]) && is_spinor(args[2]) {
            if s == h.gammabar {
                Some((1, 2, Link::Bar(args[0].to_owned())))
            } else if s == h.gammahat {
                Some((1, 2, Link::Hat(args[0].to_owned())))
            } else if s == h.gamma {
                return term.to_owned();
            } else {
                None
            }
        } else if args.len() == 2 && is_spinor(args[0]) && is_spinor(args[1]) {
            if s == h.gamma5 {
                Some((0, 1, Link::G5))
            } else if s == h.pl {
                Some((0, 1, Link::Left))
            } else if s == h.pr {
                Some((0, 1, Link::Right))
            } else if s == h.delta {
                return term.to_owned();
            } else {
                None
            }
        } else {
            None
        };
        match link {
            Some((r, c, l)) => links.push((args[r].to_owned(), args[c].to_owned(), l)),
            None => scalar *= fa.to_owned(),
        }
    }
    if links.is_empty() {
        return term.to_owned();
    }
    let mut used = vec![false; links.len()];
    let mut out = scalar;
    // open chains: start at a row that is no link's column
    for start in 0..links.len() {
        if links.iter().any(|(_, c, _)| *c == links[start].0) {
            continue;
        }
        let mut chain = vec![start];
        used[start] = true;
        let mut end = links[start].1.clone();
        while let Some(next) = (0..links.len()).find(|&j| !used[j] && links[j].0 == end) {
            used[next] = true;
            end = links[next].1.clone();
            chain.push(next);
        }
        out *= normal_chain(&links[start].0, &end, chain.iter().map(|&j| &links[j].2));
    }
    // closed chains (traces) and anything left: unchanged
    for (j, (r, c, l)) in links.iter().enumerate() {
        if used[j] {
            continue;
        }
        out *= match l {
            Link::Bar(mu) => h.gammabar.call((mu, r, c)),
            Link::Hat(mu) => h.gammahat.call((mu, r, c)),
            Link::G5 => h.gamma5.call((r, c)),
            Link::Left => h.pl.call((r, c)),
            Link::Right => h.pr.call((r, c)),
        };
    }
    out
}

/// `c_L W PL + c_R W PR` of one open chain from `row` to `col`.
fn normal_chain<'a>(row: &Atom, col: &Atom, chain: impl Iterator<Item = &'a Link>) -> Atom {
    let h = heads();
    let half = Atom::num(Rational::new(1, 2));
    // the chirality accumulated on the right: alpha + beta gamma5
    let (mut alpha, mut beta) = (Atom::num(1), Atom::num(0));
    let mut word: Vec<&Link> = Vec::new();
    for link in chain {
        match link {
            Link::Bar(_) => {
                word.push(link);
                beta = -beta;
            }
            Link::Hat(_) => word.push(link),
            Link::G5 => std::mem::swap(&mut alpha, &mut beta),
            Link::Left => {
                let a = (&alpha - &beta) * &half;
                beta = -&a;
                alpha = a;
            }
            Link::Right => {
                let a = (&alpha + &beta) * &half;
                beta = a.clone();
                alpha = a;
            }
        }
    }
    let c_left = (&alpha - &beta).expand();
    let c_right = (&alpha + &beta).expand();
    let mut out = Atom::Zero;
    for (c, proj) in [(c_left, h.pl), (c_right, h.pr)] {
        if c.is_zero() {
            continue;
        }
        let mut current = row.clone();
        let mut product = c;
        for link in &word {
            let next = fresh(&Space::Spinor);
            product *= match link {
                Link::Bar(mu) => h.gammabar.call((mu, &current, &next)),
                Link::Hat(mu) => h.gammahat.call((mu, &current, &next)),
                _ => unreachable!("only gammas in the word"),
            };
            current = next;
        }
        out += product * proj.call((&current, col));
    }
    out
}
