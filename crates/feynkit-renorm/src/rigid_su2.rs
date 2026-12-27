//! Rigid SU(2) of the component basis, as a CHECK (never a reduction).
//!
//! The model writes the non-native SU(2) factor in components (`W1 W2 W3`, the
//! doublet components of `H`, `Q`, `L`, their ghosts and sources). The
//! relations that rigid SU(2) invariance imposes between the component tuples
//! of a class are TESTED on computed records; no record is ever replaced by,
//! filled from, or skipped because of them. This module holds the parts that
//! need no engine:
//!
//! - [`Su2Table`]: the representation of every particle, read from the model
//!   file (`gauge_groups`, each particle's `representations` and `multiplet`,
//!   cross-checked against the reverse map), compared with the port's field
//!   description by [`Su2Table::check_port`]. Nothing is typed in.
//! - [`generator`]: the generators in the model's component basis
//!   (`A: (T^a)_bc = -i eps_abc`, `F: sigma^a / 2`, `Fbar: -(sigma^a / 2)^*`),
//!   their algebra checked exactly by [`check_algebra`].
//! - [`relations`]: for a class (its component tuples in class leg order), for
//!   every generator `a` and tuple `c'`, the relation `sum_j sum_c
//!   (T^a_{R_j})_{c c'_j} G[c' with c at leg j] = 0`, `R_j` the representation
//!   of the FIELD of leg `j` (a leg without SU(2) representation contributes
//!   nothing).
//! - [`premise`]: the same relations on the model's vertex rules, per
//!   operator and field class (rules relabelled into one leg order with
//!   [`crate::model_equivalence`]'s canonical form and the Grassmann sign of the
//!   reordering of odd legs), the graded symmetry in its identical legs of
//!   every rule of a group with an SU(2) leg (which makes the choice of
//!   relabelling irrelevant), and the equality of the propagators of one
//!   multiplet.
//!   A failure is reported with the scope of classes it refuses.
//!
//! Exact throughout: complex rationals for the generators; the values compared
//! by Symbolica after expansion, the imaginary unit native.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

use crate::group_graphs::Bookkeeping;
use crate::model_equivalence::{coupling_text, laurent_value, relabelled_rule_terms};

/// The format name of the check's output document.
pub const FORMAT: &str = "gamma5-twoloop-rigid-su2/1";

/// The namespace the premise parses its values in (the model comparison's).
const NAMESPACE: &str = "feynkit_renorm_model_eq";

/// A refusal of the check, by name.
#[derive(Debug, thiserror::Error)]
pub enum Su2Error {
    #[error("the model file: {0}")]
    Model(String),
    #[error("the port's field description: {0}")]
    Port(String),
    #[error("{0}")]
    Input(String),
}

type Result<T> = std::result::Result<T, Su2Error>;

fn model_err(msg: impl Into<String>) -> Su2Error {
    Su2Error::Model(msg.into())
}

// ------------------------------------------------------------ exact numbers

/// An exact rational with `i64` parts (the generators' entries are `0`,
/// `+-1`, `+-1/2`; their products stay small).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Q {
    pub num: i64,
    pub den: i64,
}

fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a.max(1)
}

impl Q {
    pub const ZERO: Q = Q { num: 0, den: 1 };

    /// `num / den` in lowest terms (`den > 0`).
    ///
    /// # Panics
    ///
    /// When `den == 0`.
    pub fn new(num: i64, den: i64) -> Q {
        assert!(den != 0, "a rational with denominator zero");
        let s = if den < 0 { -1 } else { 1 };
        let g = gcd(num, den);
        Q {
            num: s * num / g,
            den: s * den / g,
        }
    }

    pub fn int(n: i64) -> Q {
        Q { num: n, den: 1 }
    }

    pub fn is_zero(self) -> bool {
        self.num == 0
    }

    pub fn plus(self, o: Q) -> Q {
        Q::new(self.num * o.den + o.num * self.den, self.den * o.den)
    }

    pub fn times(self, o: Q) -> Q {
        Q::new(self.num * o.num, self.den * o.den)
    }

    pub fn negated(self) -> Q {
        Q {
            num: -self.num,
            den: self.den,
        }
    }

    /// `n` or `n/d`.
    pub fn text(self) -> String {
        if self.den == 1 {
            self.num.to_string()
        } else {
            format!("{}/{}", self.num, self.den)
        }
    }

    fn atom(self) -> Atom {
        Atom::num(self.num) / Atom::num(self.den)
    }
}

/// An exact complex rational `re + i im`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cq {
    pub re: Q,
    pub im: Q,
}

impl Cq {
    pub const ZERO: Cq = Cq {
        re: Q::ZERO,
        im: Q::ZERO,
    };

    pub fn new(re: Q, im: Q) -> Cq {
        Cq { re, im }
    }

    pub fn real(re: Q) -> Cq {
        Cq { re, im: Q::ZERO }
    }

    pub fn imag(im: Q) -> Cq {
        Cq { re: Q::ZERO, im }
    }

    pub fn is_zero(self) -> bool {
        self.re.is_zero() && self.im.is_zero()
    }

    pub fn plus(self, o: Cq) -> Cq {
        Cq::new(self.re.plus(o.re), self.im.plus(o.im))
    }

    pub fn times(self, o: Cq) -> Cq {
        Cq::new(
            self.re.times(o.re).plus(self.im.times(o.im).negated()),
            self.re.times(o.im).plus(self.im.times(o.re)),
        )
    }

    pub fn negated(self) -> Cq {
        Cq::new(self.re.negated(), self.im.negated())
    }

    pub fn conj(self) -> Cq {
        Cq::new(self.re, self.im.negated())
    }

    /// The value as Symbolica text with `unit` for the imaginary unit.
    pub fn text(self, unit: &str) -> String {
        format!("(({})+({})*{unit})", self.re.text(), self.im.text())
    }

    /// The value as an atom, the imaginary unit native ([`Atom::i`]).
    pub fn atom(self) -> Atom {
        self.re.atom() + self.im.atom() * Atom::i()
    }

    /// A readable text: `1/2`, `-i`, `1/2 + 1/2 i`.
    pub fn display(self) -> String {
        let im = |q: Q| match (q.num, q.den) {
            (1, 1) => "i".to_owned(),
            (-1, 1) => "-i".to_owned(),
            _ => format!("{} i", q.text()),
        };
        match (self.re.is_zero(), self.im.is_zero()) {
            (true, true) => "0".to_owned(),
            (false, true) => self.re.text(),
            (true, false) => im(self.im),
            (false, false) => format!("{} + {}", self.re.text(), im(self.im)),
        }
    }
}

// ------------------------------------------------------------ representations

/// The SU(2) representation of a field (the model file's `representations`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Su2Rep {
    /// `A`: three real components.
    Adjoint,
    /// `F`: the doublet.
    Fundamental,
    /// `Fbar`: the conjugate doublet.
    Antifundamental,
}

impl Su2Rep {
    pub fn from_text(text: &str) -> Option<Self> {
        match text {
            "A" => Some(Self::Adjoint),
            "F" => Some(Self::Fundamental),
            "Fbar" => Some(Self::Antifundamental),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Adjoint => "A",
            Self::Fundamental => "F",
            Self::Antifundamental => "Fbar",
        }
    }

    pub fn dim(self) -> usize {
        match self {
            Self::Adjoint => 3,
            Self::Fundamental | Self::Antifundamental => 2,
        }
    }

    pub fn conjugate(self) -> Self {
        match self {
            Self::Adjoint => Self::Adjoint,
            Self::Fundamental => Self::Antifundamental,
            Self::Antifundamental => Self::Fundamental,
        }
    }

    fn of_port(rep: &crate::groups::Rep) -> Option<Self> {
        match rep {
            crate::groups::Rep::Adjoint => Some(Self::Adjoint),
            crate::groups::Rep::Fundamental => Some(Self::Fundamental),
            crate::groups::Rep::Antifundamental => Some(Self::Antifundamental),
            _ => None,
        }
    }
}

/// `eps_abc` with 0-based indices.
pub fn epsilon(a: usize, b: usize, c: usize) -> i64 {
    match (a, b, c) {
        (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1,
        (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1,
        _ => 0,
    }
}

/// `sigma^a / 2` (`a` 0-based), row by row.
fn half_sigma(a: usize) -> Vec<Vec<Cq>> {
    let h = Q::new(1, 2);
    let z = Cq::ZERO;
    match a {
        0 => vec![vec![z, Cq::real(h)], vec![Cq::real(h), z]],
        1 => vec![vec![z, Cq::imag(h.negated())], vec![Cq::imag(h), z]],
        2 => vec![vec![Cq::real(h), z], vec![z, Cq::real(h.negated())]],
        _ => panic!("SU(2) has three generators"),
    }
}

/// The generator `T^a` (`a` 0-based) of `rep` in the model's component basis,
/// `[row][column]`: `A: (T^a)_bc = -i eps_abc`, `F: sigma^a / 2`,
/// `Fbar: -(sigma^a / 2)^*`. The rigid transformation is
/// `delta phi_c = i theta^a (T^a)_cd phi_d`.
///
/// # Panics
///
/// When `a > 2`.
pub fn generator(rep: Su2Rep, a: usize) -> Vec<Vec<Cq>> {
    match rep {
        Su2Rep::Adjoint => (0..3)
            .map(|b| {
                (0..3)
                    .map(|c| Cq::imag(Q::int(-epsilon(a, b, c))))
                    .collect()
            })
            .collect(),
        Su2Rep::Fundamental => half_sigma(a),
        Su2Rep::Antifundamental => half_sigma(a)
            .into_iter()
            .map(|row| row.into_iter().map(|x| x.conj().negated()).collect())
            .collect(),
    }
}

fn mat_mul(x: &[Vec<Cq>], y: &[Vec<Cq>]) -> Vec<Vec<Cq>> {
    let n = x.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| (0..n).fold(Cq::ZERO, |acc, k| acc.plus(x[i][k].times(y[k][j]))))
                .collect()
        })
        .collect()
}

/// `[T^a, T^b] = i eps_abc T^c` for every representation, exactly.
///
/// # Errors
///
/// The first violated entry, by name.
pub fn check_algebra() -> Result<usize> {
    let mut checked = 0;
    for rep in [
        Su2Rep::Adjoint,
        Su2Rep::Fundamental,
        Su2Rep::Antifundamental,
    ] {
        let t: Vec<_> = (0..3).map(|a| generator(rep, a)).collect();
        for a in 0..3 {
            for b in 0..3 {
                let ab = mat_mul(&t[a], &t[b]);
                let ba = mat_mul(&t[b], &t[a]);
                for i in 0..rep.dim() {
                    for j in 0..rep.dim() {
                        let lhs = ab[i][j].plus(ba[i][j].negated());
                        let rhs = (0..3).fold(Cq::ZERO, |acc, c| {
                            acc.plus(Cq::imag(Q::int(epsilon(a, b, c))).times(t[c][i][j]))
                        });
                        if !lhs.plus(rhs.negated()).is_zero() {
                            return Err(Su2Error::Input(format!(
                                "the generators of {} violate [T^{}, T^{}] = i eps T at ({i}, {j}): {} against {}",
                                rep.as_str(),
                                a + 1,
                                b + 1,
                                lhs.display(),
                                rhs.display()
                            )));
                        }
                        checked += 1;
                    }
                }
            }
        }
    }
    Ok(checked)
}

// ------------------------------------------------------------ the table

/// One particle of the model file as the check reads it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParticleRep {
    /// The field (`multiplet.name`): the conjugate field for an antiparticle.
    pub field: String,
    /// The SU(2) representation of the field (absent: no SU(2) index).
    pub rep: Option<Su2Rep>,
    /// The component (0-based) when `rep` is present.
    pub component: Option<usize>,
    /// The reverse map's slot of the SU(2) index in the port's field.
    pub slot: Option<usize>,
    pub antiname: String,
    pub pdg: i64,
    /// Grassmann-odd.
    pub odd: bool,
}

/// The representation table of a model file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Su2Table {
    /// The SU(2) factor (`gauge_groups`: kind `SU`, `n = 2`, not native).
    pub factor: String,
    pub particles: BTreeMap<String, ParticleRep>,
}

impl Su2Table {
    /// Reads the table from a model file's text and checks it (module
    /// documentation).
    ///
    /// # Errors
    ///
    /// A missing or inconsistent datum, by name.
    pub fn from_model_text(text: &str) -> Result<Self> {
        let doc: Value =
            serde_json::from_str(text).map_err(|e| model_err(format!("not JSON: {e}")))?;
        Self::from_model(&doc)
    }

    /// See [`Su2Table::from_model_text`].
    ///
    /// # Errors
    ///
    /// See [`Su2Table::from_model_text`].
    pub fn from_model(doc: &Value) -> Result<Self> {
        let groups = doc["gauge_groups"]
            .as_array()
            .ok_or_else(|| model_err("no gauge_groups"))?;
        let su2: Vec<&str> = groups
            .iter()
            .filter(|g| {
                g["kind"].as_str() == Some("SU")
                    && g["n"].as_i64() == Some(2)
                    && g["native"].is_null()
            })
            .filter_map(|g| g["name"].as_str())
            .collect();
        let [factor] = su2.as_slice() else {
            return Err(model_err(format!(
                "{} non-native SU(2) factors in gauge_groups (one is needed): {su2:?}",
                su2.len()
            )));
        };
        let factor = (*factor).to_owned();
        let reverse = doc
            .pointer("/extensions/hepkit_renorm/reverse_map/particles")
            .and_then(Value::as_object);
        let mut particles = BTreeMap::new();
        for p in doc["particles"]
            .as_array()
            .ok_or_else(|| model_err("no particles"))?
        {
            let name = p["name"]
                .as_str()
                .ok_or_else(|| model_err("a particle without name"))?
                .to_owned();
            let what = format!("particle {name}");
            let field = p
                .pointer("/multiplet/name")
                .and_then(Value::as_str)
                .ok_or_else(|| model_err(format!("{what}: no multiplet.name")))?
                .to_owned();
            let rep_text = p.pointer(&format!("/representations/{factor}"));
            let comp = p.pointer(&format!("/multiplet/components/{factor}"));
            let (rep, component) = match (rep_text, comp) {
                (None | Some(Value::Null), None | Some(Value::Null)) => (None, None),
                (Some(r), Some(c)) => {
                    let r = r.as_str().and_then(Su2Rep::from_text).ok_or_else(|| {
                        model_err(format!(
                            "{what}: representation {r} of {factor} is not A, F or Fbar"
                        ))
                    })?;
                    let c = c
                        .as_u64()
                        .filter(|c| *c >= 1 && *c as usize <= r.dim())
                        .ok_or_else(|| {
                            model_err(format!(
                                "{what}: component {c} of {factor} outside 1..{}",
                                r.dim()
                            ))
                        })?;
                    (Some(r), Some(c as usize - 1))
                }
                _ => {
                    return Err(model_err(format!(
                        "{what}: a representation of {factor} without a component, or the reverse"
                    )));
                }
            };
            let mut slot = None;
            if let Some(map) = reverse {
                let r = map
                    .get(&name)
                    .ok_or_else(|| model_err(format!("{what}: not in the reverse map")))?;
                if r["field"].as_str() != Some(field.as_str()) {
                    return Err(model_err(format!(
                        "{what}: the reverse map's field {} is not multiplet.name {field}",
                        r["field"]
                    )));
                }
                let comps: Vec<(u64, u64)> = r["components"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|x| Some((x.get(0)?.as_u64()?, x.get(1)?.as_u64()?)))
                    .collect();
                match (component, comps.as_slice()) {
                    (None, []) => {}
                    (Some(c), [(s, rc)]) if *rc as usize == c => slot = Some(*s as usize),
                    _ => {
                        return Err(model_err(format!(
                            "{what}: the reverse map's components {comps:?} do not give the {factor} component {component:?} \
                             alone (a field with component indices besides {factor} is not handled)"
                        )));
                    }
                }
            }
            let odd = match p["statistics"].as_str() {
                Some("fermionic") => true,
                Some("bosonic") => false,
                other => return Err(model_err(format!("{what}: statistics {other:?}"))),
            };
            particles.insert(
                name.clone(),
                ParticleRep {
                    field,
                    rep,
                    component,
                    slot,
                    antiname: p["antiname"]
                        .as_str()
                        .ok_or_else(|| model_err(format!("{what}: no antiname")))?
                        .to_owned(),
                    pdg: p["pdg_code"]
                        .as_i64()
                        .ok_or_else(|| model_err(format!("{what}: no pdg_code")))?,
                    odd,
                },
            );
        }
        let table = Self { factor, particles };
        table.check()?;
        Ok(table)
    }

    /// The consistency of the table (module documentation).
    ///
    /// # Errors
    ///
    /// The first inconsistency, by name.
    pub fn check(&self) -> Result<()> {
        let mut by_field: BTreeMap<&str, Vec<(&str, &ParticleRep)>> = BTreeMap::new();
        for (name, p) in &self.particles {
            by_field.entry(&p.field).or_default().push((name, p));
            let anti = self.particles.get(&p.antiname).ok_or_else(|| {
                model_err(format!(
                    "particle {name}: antiparticle {} is not a particle",
                    p.antiname
                ))
            })?;
            if anti.antiname != *name {
                return Err(model_err(format!(
                    "particle {name}: its antiparticle's antiparticle is {}",
                    anti.antiname
                )));
            }
            if anti.rep != p.rep.map(Su2Rep::conjugate)
                || anti.component != p.component
                || anti.odd != p.odd
            {
                return Err(model_err(format!(
                    "particle {name} ({:?}, component {:?}) and its antiparticle {} ({:?}, component {:?}) are not \
                     conjugate",
                    p.rep, p.component, p.antiname, anti.rep, anti.component
                )));
            }
        }
        for (field, members) in &by_field {
            let rep = members[0].1.rep;
            let odd = members[0].1.odd;
            if members.iter().any(|(_, p)| p.rep != rep || p.odd != odd) {
                return Err(model_err(format!(
                    "field {field}: its particles differ in representation or statistics"
                )));
            }
            if let Some(rep) = rep {
                let mut seen = vec![None; rep.dim()];
                for (name, p) in members {
                    let c = p.component.unwrap_or(usize::MAX);
                    match seen.get_mut(c) {
                        Some(slot @ None) => *slot = Some(*name),
                        Some(Some(other)) => {
                            return Err(model_err(format!(
                                "field {field}: particles {other} and {name} are both component {}",
                                c + 1
                            )));
                        }
                        None => {
                            return Err(model_err(format!(
                                "field {field}: particle {name} without component"
                            )));
                        }
                    }
                }
                if let Some(c) = seen.iter().position(Option::is_none) {
                    return Err(model_err(format!(
                        "field {field} ({}): no particle is component {}",
                        rep.as_str(),
                        c + 1
                    )));
                }
            }
        }
        Ok(())
    }

    /// Compares the table with the port's field description (`port`): every
    /// field of the table is a port field whose slots of the factor are
    /// exactly the table's representation (one slot, at the reverse map's
    /// slot index), and the conjugate fields agree.
    ///
    /// # Errors
    ///
    /// The first difference, by name.
    pub fn check_port(&self, port: &crate::spec::Model) -> Result<usize> {
        let fields = port.fields();
        let mut checked = BTreeSet::new();
        for (name, p) in &self.particles {
            let info = fields.get(&p.field).ok_or_else(|| {
                Su2Error::Port(format!("particle {name}: no port field {}", p.field))
            })?;
            let slots: Vec<(usize, Option<Su2Rep>)> = info
                .slots
                .iter()
                .enumerate()
                .filter(|(_, s)| s.factor.as_deref() == Some(self.factor.as_str()))
                .map(|(i, s)| (i, s.rep.as_ref().and_then(Su2Rep::of_port)))
                .collect();
            match (p.rep, slots.as_slice()) {
                (None, []) => {}
                (Some(r), [(i, Some(pr))]) if *pr == r && p.slot.is_none_or(|s| s == *i) => {}
                _ => {
                    return Err(Su2Error::Port(format!(
                        "particle {name}: the model gives field {} the {} representation {:?} (slot {:?}); the port's \
                         slots of {} are {slots:?}",
                        p.field, self.factor, p.rep, p.slot, self.factor
                    )));
                }
            }
            let anti = &self.particles[&p.antiname];
            // the model's antiparticle of a ghost is the antighost of the same factor (the propagating pair
            // c, cbar); every other antiparticle is the port's conjugate field
            use crate::fields::FieldKind;
            let ghost_pair = |a: &crate::fields::FieldInfo, b: &crate::fields::FieldInfo| {
                matches!(
                    (&a.kind, &b.kind),
                    (FieldKind::Ghost, FieldKind::Antighost)
                        | (FieldKind::Antighost, FieldKind::Ghost)
                ) && a.factor == b.factor
            };
            let anti_info = fields.get(&anti.field).ok_or_else(|| {
                Su2Error::Port(format!(
                    "particle {}: no port field {}",
                    p.antiname, anti.field
                ))
            })?;
            if matches!(info.kind, FieldKind::Ghost | FieldKind::Antighost) {
                if !ghost_pair(info, anti_info) {
                    return Err(Su2Error::Port(format!(
                        "particle {name}: the model's antiparticle {} of the ghost field {} has field {}, not the \
                         antighost of the same factor",
                        p.antiname, p.field, anti.field
                    )));
                }
            } else if info.conjugate != anti.field {
                return Err(Su2Error::Port(format!(
                    "particle {name}: the port's conjugate of {} is {}, the model's antiparticle {} has field {}",
                    p.field, info.conjugate, p.antiname, anti.field
                )));
            }
            checked.insert(p.field.clone());
        }
        Ok(checked.len())
    }

    /// The representation of a particle's field (`None`: no SU(2) index).
    ///
    /// # Errors
    ///
    /// An unknown particle.
    pub fn rep_of(&self, particle: &str) -> Result<Option<Su2Rep>> {
        self.particle(particle).map(|p| p.rep)
    }

    /// A particle of the table.
    ///
    /// # Errors
    ///
    /// An unknown particle.
    pub fn particle(&self, particle: &str) -> Result<&ParticleRep> {
        self.particles
            .get(particle)
            .ok_or_else(|| Su2Error::Input(format!("unknown particle {particle:?}")))
    }

    /// The particle of `field` with SU(2) component `c` (0-based).
    pub fn particle_with(&self, field: &str, c: usize) -> Option<&str> {
        self.particles
            .iter()
            .find(|(_, p)| p.field == field && p.component == Some(c))
            .map(|(n, _)| n.as_str())
    }

    /// The particles of `field`, by component when it has an SU(2) index.
    pub fn particles_of(&self, field: &str) -> Vec<String> {
        let mut v: Vec<(&String, &ParticleRep)> = self
            .particles
            .iter()
            .filter(|(_, p)| p.field == field)
            .collect();
        v.sort_by_key(|(n, p)| (p.component, (*n).clone()));
        v.into_iter().map(|(n, _)| n.clone()).collect()
    }

    /// For CONTROLS only: the table with the components `c1` and `c2` of
    /// `field` (and of its conjugate field) exchanged.
    pub fn with_components_swapped(&self, field: &str, c1: usize, c2: usize) -> Self {
        let mut out = self.clone();
        let conj: BTreeSet<String> = self
            .particles
            .values()
            .filter(|p| p.field == field)
            .map(|p| self.particles[&p.antiname].field.clone())
            .collect();
        for p in out.particles.values_mut() {
            if p.field == field || conj.contains(&p.field) {
                p.component = match p.component {
                    Some(c) if c == c1 => Some(c2),
                    Some(c) if c == c2 => Some(c1),
                    other => other,
                };
            }
        }
        out
    }

    /// The table as the output writes it.
    pub fn to_json(&self) -> Value {
        Value::Array(
            self.particles
                .iter()
                .filter(|(_, p)| p.rep.is_some())
                .map(|(n, p)| {
                    json!({"particle": n, "field": p.field, "rep": p.rep.map(Su2Rep::as_str),
                           "component": p.component.map(|c| c + 1)})
                })
                .collect(),
        )
    }
}

// ------------------------------------------------------------ relations

/// One relation `sum_t coefficient_t G[t] = 0` of a class.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Relation {
    /// The generator `a` (1-based).
    pub generator: usize,
    /// The tuple `c'`.
    pub free: Vec<String>,
    /// The tuples and their coefficients (non-zero; equal tuples merged).
    pub terms: Vec<(Vec<String>, Cq)>,
}

/// The legs of a class: per leg the field and its representation.
///
/// # Errors
///
/// Tuples of different lengths, a leg whose field differs between tuples, an
/// unknown particle.
pub fn class_legs(
    table: &Su2Table,
    tuples: &[Vec<String>],
) -> Result<Vec<(String, Option<Su2Rep>)>> {
    let first = tuples
        .first()
        .ok_or_else(|| Su2Error::Input("a class without tuples".into()))?;
    let mut legs = Vec::new();
    for p in first {
        let info = table.particle(p)?;
        legs.push((info.field.clone(), info.rep));
    }
    for t in tuples {
        if t.len() != legs.len() {
            return Err(Su2Error::Input(format!(
                "tuple {t:?}: {} legs, the class has {}",
                t.len(),
                legs.len()
            )));
        }
        for (j, p) in t.iter().enumerate() {
            if table.particle(p)?.field != legs[j].0 {
                return Err(Su2Error::Input(format!(
                    "tuple {t:?}: leg {} is not of field {}",
                    j + 1,
                    legs[j].0
                )));
            }
        }
    }
    Ok(legs)
}

/// The relations of a class from its tuples (every component tuple of the
/// class, class leg order), and the number of trivial ones (no coefficient).
///
/// # Errors
///
/// See [`class_legs`]; a term whose tuple is not among `tuples` (the list is
/// not the class's full set of component tuples).
pub fn relations(table: &Su2Table, tuples: &[Vec<String>]) -> Result<(Vec<Relation>, usize)> {
    let legs = class_legs(table, tuples)?;
    let set: BTreeSet<&Vec<String>> = tuples.iter().collect();
    let mut out = Vec::new();
    let mut trivial = 0;
    for a in 0..3 {
        for free in tuples {
            let mut acc: BTreeMap<Vec<String>, Cq> = BTreeMap::new();
            for (j, (field, rep)) in legs.iter().enumerate() {
                let Some(rep) = rep else { continue };
                let cj = table.particle(&free[j])?.component.ok_or_else(|| {
                    Su2Error::Input(format!("particle {} without component", free[j]))
                })?;
                let t = generator(*rep, a);
                for (c, row) in t.iter().enumerate() {
                    let coef = row[cj];
                    if coef.is_zero() {
                        continue;
                    }
                    let mut tuple = free.clone();
                    tuple[j] = table
                        .particle_with(field, c)
                        .ok_or_else(|| {
                            Su2Error::Input(format!("field {field}: no component {}", c + 1))
                        })?
                        .to_owned();
                    let e = acc.entry(tuple).or_insert(Cq::ZERO);
                    *e = e.plus(coef);
                }
            }
            let terms: Vec<(Vec<String>, Cq)> =
                acc.into_iter().filter(|(_, c)| !c.is_zero()).collect();
            if terms.is_empty() {
                trivial += 1;
                continue;
            }
            if let Some((t, _)) = terms.iter().find(|(t, _)| !set.contains(t)) {
                return Err(Su2Error::Input(format!(
                    "the relation of generator {} at {free:?} needs the tuple {t:?}, which is not a tuple of the class",
                    a + 1
                )));
            }
            out.push(Relation {
                generator: a + 1,
                free: free.clone(),
                terms,
            });
        }
    }
    Ok((out, trivial))
}

/// Every tuple over `fields` (one particle per leg, the table's particles of
/// each field by component).
pub fn tuples_of(table: &Su2Table, fields: &[String]) -> Vec<Vec<String>> {
    let mut tuples = vec![Vec::new()];
    for f in fields {
        let names = table.particles_of(f);
        tuples = tuples
            .into_iter()
            .flat_map(|t: Vec<String>| {
                names.iter().map(move |n| {
                    let mut next = t.clone();
                    next.push(n.clone());
                    next
                })
            })
            .collect();
    }
    tuples
}

// ------------------------------------------------------------ the premise

/// Which classes a premise failure refuses.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Scope {
    /// A rule of a bookkeeping-A operator: never inserted (the generator vetoes
    /// it); reported, refuses nothing.
    NotInserted,
    /// A `breaking` rule: the ghost-number-1 classes.
    GhostNumberOne,
    /// Every class.
    All,
}

impl Scope {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::NotInserted => "none (bookkeeping-A rule, never inserted)",
            Self::GhostNumberOne => "ghost-number-1 classes",
            Self::All => "every class",
        }
    }
}

/// One failure of the premise.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PremiseFailure {
    /// `rule_group`, `symmetry`, `propagator`.
    pub what: String,
    pub operator: String,
    pub fields: Vec<String>,
    pub rules: Vec<String>,
    pub generator: Option<usize>,
    pub tuple: Vec<String>,
    /// The canonical colour x Lorentz structure (or the propagator part).
    pub structure: String,
    /// The non-zero value.
    pub value: String,
    pub scope: Scope,
}

impl PremiseFailure {
    pub fn to_json(&self) -> Value {
        json!({"what": self.what, "operator": self.operator, "fields": self.fields, "rules": self.rules,
               "generator": self.generator, "tuple": self.tuple, "structure": self.structure,
               "value": self.value, "scope": self.scope.as_str()})
    }
}

/// The premise check of a model file.
#[derive(Clone, Debug, Default)]
pub struct Premise {
    pub algebra_entries: usize,
    pub rules: usize,
    pub groups: usize,
    pub groups_with_su2: usize,
    pub tuples: usize,
    pub relations: usize,
    pub trivial_relations: usize,
    pub structures_decided: usize,
    pub symmetry_pairs: usize,
    pub propagator_fields: usize,
    /// The failures (at most [`MAX_LISTED`] listed; `failures_total` counts all).
    pub failures: Vec<PremiseFailure>,
    pub failures_total: usize,
    /// Per scope, the number of failures.
    pub by_scope: BTreeMap<Scope, usize>,
    /// The rules of failing groups.
    pub failing_rules: BTreeSet<String>,
}

/// The number of failures listed in full.
pub const MAX_LISTED: usize = 50;

impl Premise {
    /// Whether the premise holds for the rules that are inserted.
    pub fn passed(&self) -> bool {
        self.failures_total == 0
    }

    /// Why a class of `ghost_number` is refused, if it is.
    pub fn refusal(&self, ghost_number: i64) -> Option<String> {
        let all = self.by_scope.get(&Scope::All).copied().unwrap_or(0);
        let g1 = self
            .by_scope
            .get(&Scope::GhostNumberOne)
            .copied()
            .unwrap_or(0);
        if all > 0 {
            Some(format!(
                "the premise fails on {all} inserted rule group(s) or propagator(s) that any class can contain"
            ))
        } else if g1 > 0 && ghost_number >= 1 {
            Some(format!(
                "the premise fails on {g1} breaking rule group(s) (ghost-number-1 classes)"
            ))
        } else {
            None
        }
    }

    pub fn to_json(&self) -> Value {
        json!({
            "status": if self.passed() { "pass" } else { "fail" },
            "algebra_entries": self.algebra_entries,
            "rules": self.rules, "groups": self.groups, "groups_with_su2_legs": self.groups_with_su2,
            "tuples": self.tuples, "relations": self.relations, "trivial_relations": self.trivial_relations,
            "structures_decided": self.structures_decided, "symmetry_pairs": self.symmetry_pairs,
            "propagator_fields": self.propagator_fields,
            "failures_total": self.failures_total,
            "failures_by_scope": self.by_scope.iter().map(|(s, n)| (s.as_str().to_owned(), json!(n)))
                .collect::<serde_json::Map<_, _>>(),
            "failing_rules": self.failing_rules,
            "failures": self.failures.iter().map(PremiseFailure::to_json).collect::<Vec<_>>(),
            "refuses": {"ghost_number_0": self.refusal(0), "ghost_number_1": self.refusal(1)},
        })
    }

    fn fail(&mut self, f: PremiseFailure) {
        self.failures_total += 1;
        *self.by_scope.entry(f.scope).or_default() += 1;
        self.failing_rules.extend(f.rules.iter().cloned());
        if self.failures.len() < MAX_LISTED {
            self.failures.push(f);
        }
    }
}

/// The formal imaginary unit of [`coupling_text`] written as Symbolica's own `𝑖` (the one
/// [`crate::closed_list::native_unit`], the unit's reserved spelling).
fn native_unit(text: &str) -> String {
    crate::closed_list::native_unit(text)
}

/// Parses `text` (pieces joined by `+`) in the model comparison's namespace,
/// with the formal imaginary unit made the native one, expanded.
fn value_of(pieces: &[String]) -> Result<Atom> {
    if pieces.is_empty() {
        return Ok(Atom::Zero);
    }
    let text = native_unit(&pieces.join("+"));
    Atom::parse(&text, NAMESPACE, Default::default())
        .map(|a| a.expand())
        .map_err(|e| model_err(format!("cannot read {:.300}: {e}", text)))
}

/// The coupling values the record reader substitutes (the Laurent block when
/// there is one, checked against the expression), with the coupling orders as
/// formal factors (as [`crate::model_equivalence`] reads them).
fn coupling_values(doc: &Value) -> Result<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    // The file's epsilon, read from the file; a named refusal of the declarations
    // (`ReservedSpelling`, `EpsilonDeclaration`, `DeclaredIndeterminate`) passes on, never swallowed
    let epsilon = crate::closed_list::declared(doc)
        .map_err(model_err)?
        .epsilon;
    for c in doc["couplings"]
        .as_array()
        .ok_or_else(|| model_err("no couplings"))?
    {
        let name = c["name"].as_str().unwrap_or_default();
        let expr = c["expression"]
            .as_str()
            .ok_or_else(|| model_err(format!("coupling {name} without an expression")))?;
        let read = match c.get("laurent").filter(|l| !l.is_null()) {
            None => format!("({})", coupling_text(expr)),
            Some(block) => laurent_value(block, expr, epsilon.as_deref())
                .map_err(|why| model_err(format!("coupling {name}: {why}")))?,
        };
        let mut s = format!("({read})");
        for o in c["orders"].as_array().into_iter().flatten() {
            let (Some(n), Some(k)) = (o[0].as_str(), o[1].as_i64()) else {
                return Err(model_err(format!("coupling {name}: unreadable orders {o}")));
            };
            s.push_str(&format!("*ord_{n}^({k})"));
        }
        out.insert(name.to_owned(), s);
    }
    Ok(out)
}

/// The parity sign of a sequence of distinct numbers (`+1` even).
fn parity(seq: &[usize]) -> i64 {
    let mut inv = 0;
    for i in 0..seq.len() {
        for j in i + 1..seq.len() {
            if seq[i] > seq[j] {
                inv += 1;
            }
        }
    }
    if inv % 2 == 0 { 1 } else { -1 }
}

/// One rule relabelled onto a position order: canonical key -> value pieces.
pub(crate) fn rule_on_positions(
    rule: &Value,
    lorentz: &BTreeMap<String, String>,
    couplings: &BTreeMap<String, String>,
    table: &Su2Table,
    positions: &[String],
) -> Result<BTreeMap<String, Vec<String>>> {
    let name = rule["name"].as_str().unwrap_or_default();
    let parts: Vec<&str> = rule["particles"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|p| p.as_str().unwrap_or_default())
        .collect();
    let n = parts.len();
    let mut used = vec![false; n];
    let mut to = vec![0usize; n];
    for (k, p) in parts.iter().enumerate() {
        let j = (0..n)
            .find(|j| !used[*j] && positions[*j] == *p)
            .ok_or_else(|| {
                model_err(format!(
                    "rule {name}: its particles are not the tuple {positions:?}"
                ))
            })?;
        used[j] = true;
        to[k] = j;
    }
    let odd: Vec<usize> = rule["grassmann_order"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(Value::as_u64)
        .map(|k| k as usize)
        .collect();
    let odd_set: BTreeSet<usize> = odd.iter().copied().collect();
    let by_statistics: BTreeSet<usize> = (0..n)
        .filter(|k| table.particles.get(parts[*k]).is_some_and(|p| p.odd))
        .collect();
    if odd_set != by_statistics || odd_set.len() != odd.len() {
        return Err(model_err(format!(
            "rule {name}: grassmann_order {odd:?} is not the set of its odd legs {by_statistics:?}"
        )));
    }
    let sign = parity(&odd.iter().map(|k| to[*k]).collect::<Vec<_>>());
    let relabel: Vec<usize> = to.iter().map(|j| j + 1).collect();
    let terms =
        relabelled_rule_terms(rule, lorentz, &relabel).map_err(|e| model_err(e.to_string()))?;
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (key, mult, coupling) in terms {
        let value = couplings
            .get(&coupling)
            .ok_or_else(|| model_err(format!("rule {name}: unknown coupling {coupling}")))?;
        out.entry(key)
            .or_default()
            .push(format!("({sign})*({mult})*{value}"));
    }
    Ok(out)
}

/// The premise check of a model file (module documentation).
///
/// # Errors
///
/// An unreadable model (never a failure of the premise, which is reported in
/// the result).
pub fn premise(doc: &Value, table: &Su2Table) -> Result<Premise> {
    let mut out = Premise {
        algebra_entries: check_algebra()?,
        ..Premise::default()
    };
    let lorentz: BTreeMap<String, String> = doc["lorentz_structures"]
        .as_array()
        .ok_or_else(|| model_err("no lorentz_structures"))?
        .iter()
        .map(|l| {
            (
                l["name"].as_str().unwrap_or_default().to_owned(),
                l["structure"].as_str().unwrap_or_default().to_owned(),
            )
        })
        .collect();
    let couplings = coupling_values(doc)?;
    let annotations = doc
        .pointer("/extensions/hepkit_renorm/operators")
        .and_then(Value::as_object)
        .ok_or_else(|| model_err("no extensions.hepkit_renorm.operators"))?;
    let rules = doc["vertex_rules"]
        .as_array()
        .ok_or_else(|| model_err("no vertex_rules"))?;
    out.rules = rules.len();
    // groups: (operator, sorted fields) -> rules
    let mut groups: BTreeMap<(String, Vec<String>), Vec<&Value>> = BTreeMap::new();
    for r in rules {
        let name = r["name"].as_str().unwrap_or_default();
        let op = r["operator"]
            .as_str()
            .ok_or_else(|| model_err(format!("rule {name}: no operator")))?;
        let mut fields = Vec::new();
        for p in r["particles"].as_array().into_iter().flatten() {
            let p = p.as_str().unwrap_or_default();
            fields.push(
                table
                    .particle(p)
                    .map_err(|_| model_err(format!("rule {name}: unknown particle {p}")))?
                    .field
                    .clone(),
            );
        }
        fields.sort();
        groups.entry((op.to_owned(), fields)).or_default().push(r);
    }
    out.groups = groups.len();
    for ((op, fields), members) in &groups {
        let book_a = match annotations.get(op) {
            Some(a) => {
                Bookkeeping::stated(op, a).map_err(|e| model_err(e.to_string()))? == Some(Bookkeeping::A)
            }
            None => false,
        };
        let breaking = members
            .iter()
            .any(|r| r["role"].as_str() == Some("breaking"));
        let scope = if book_a {
            Scope::NotInserted
        } else if breaking {
            Scope::GhostNumberOne
        } else {
            Scope::All
        };
        let names: Vec<String> = members
            .iter()
            .map(|r| r["name"].as_str().unwrap_or_default().to_owned())
            .collect();
        // only groups with an SU(2) leg: the relations and the graded symmetry that makes their choice of
        // relabelling irrelevant (a group without SU(2) leg is no part of the check)
        if fields.iter().all(|f| {
            table
                .particles
                .values()
                .find(|p| &p.field == f)
                .is_none_or(|p| p.rep.is_none())
        }) {
            continue;
        }
        out.groups_with_su2 += 1;
        // graded symmetry in identical legs
        for r in members {
            let name = r["name"].as_str().unwrap_or_default();
            let parts: Vec<String> = r["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|p| p.as_str().unwrap_or_default().to_owned())
                .collect();
            for k in 0..parts.len() {
                for l in k + 1..parts.len() {
                    if parts[k] != parts[l] {
                        continue;
                    }
                    out.symmetry_pairs += 1;
                    let base = rule_on_positions(r, &lorentz, &couplings, table, &parts)?;
                    let mut relabel: Vec<usize> = (1..=parts.len()).collect();
                    relabel.swap(k, l);
                    let swapped = relabelled_rule_terms(r, &lorentz, &relabel)
                        .map_err(|e| model_err(e.to_string()))?;
                    // the swap reorders two identical legs: sign -1 when they are odd
                    let s = if table.particle(&parts[k])?.odd {
                        -1
                    } else {
                        1
                    };
                    let mut diff: BTreeMap<String, Vec<String>> = base;
                    for (key, mult, coupling) in swapped {
                        let value = &couplings[&coupling];
                        diff.entry(key)
                            .or_default()
                            .push(format!("(-1)*({s})*({mult})*{value}"));
                    }
                    for (key, pieces) in &diff {
                        let v = value_of(pieces)?;
                        out.structures_decided += 1;
                        if !v.is_zero() {
                            out.fail(PremiseFailure {
                                what: "symmetry".into(),
                                operator: op.clone(),
                                fields: fields.clone(),
                                rules: vec![name.to_owned()],
                                generator: None,
                                tuple: parts.clone(),
                                structure: format!(
                                    "{key} (legs {} and {} exchanged)",
                                    k + 1,
                                    l + 1
                                ),
                                value: v.to_canonical_string(),
                                scope,
                            });
                        }
                    }
                }
            }
        }
        let tuples = tuples_of(table, fields);
        out.tuples += tuples.len();
        let mut by_multiset: BTreeMap<Vec<String>, Vec<&Value>> = BTreeMap::new();
        for r in members {
            let mut parts: Vec<String> = r["particles"]
                .as_array()
                .into_iter()
                .flatten()
                .map(|p| p.as_str().unwrap_or_default().to_owned())
                .collect();
            parts.sort();
            by_multiset.entry(parts).or_default().push(r);
        }
        let mut values: BTreeMap<Vec<String>, BTreeMap<String, Vec<String>>> = BTreeMap::new();
        for t in &tuples {
            let mut key = t.clone();
            key.sort();
            let mut v: BTreeMap<String, Vec<String>> = BTreeMap::new();
            for r in by_multiset.get(&key).into_iter().flatten() {
                for (k, pieces) in rule_on_positions(r, &lorentz, &couplings, table, t)? {
                    v.entry(k).or_default().extend(pieces);
                }
            }
            values.insert(t.clone(), v);
        }
        let (rels, trivial) = relations(table, &tuples)?;
        out.trivial_relations += trivial;
        for rel in rels {
            out.relations += 1;
            let mut per_key: BTreeMap<&str, Vec<String>> = BTreeMap::new();
            for (t, coef) in &rel.terms {
                for (k, pieces) in &values[t] {
                    let c = coef.text(crate::closed_list::RESERVED_UNIT);
                    per_key
                        .entry(k.as_str())
                        .or_default()
                        .extend(pieces.iter().map(|p| format!("{c}*({p})")));
                }
            }
            for (k, pieces) in per_key {
                let v = value_of(&pieces)?;
                out.structures_decided += 1;
                if !v.is_zero() {
                    out.fail(PremiseFailure {
                        what: "rule_group".into(),
                        operator: op.clone(),
                        fields: fields.clone(),
                        rules: names.clone(),
                        generator: Some(rel.generator),
                        tuple: rel.free.clone(),
                        structure: k.to_owned(),
                        value: v.to_canonical_string(),
                        scope,
                    });
                }
            }
        }
    }
    // the propagators of one multiplet
    let mut props: BTreeMap<String, Vec<(String, String, String)>> = BTreeMap::new();
    for p in doc["propagators"].as_array().into_iter().flatten() {
        let particle = p["particle"].as_str().unwrap_or_default();
        let Ok(info) = table.particle(particle) else {
            return Err(model_err(format!(
                "propagator of an unknown particle {particle:?}"
            )));
        };
        if info.rep.is_none() {
            continue;
        }
        props.entry(info.field.clone()).or_default().push((
            particle.to_owned(),
            p["numerator"].as_str().unwrap_or_default().to_owned(),
            p["denominator"].as_str().unwrap_or_default().to_owned(),
        ));
    }
    for (field, list) in &props {
        out.propagator_fields += 1;
        let members = table.particles_of(field);
        let listed: BTreeSet<&str> = list.iter().map(|(p, _, _)| p.as_str()).collect();
        let complete = members.iter().all(|m| listed.contains(m.as_str()));
        let (p0, n0, d0) = &list[0];
        for (p, n, d) in list.iter().skip(1) {
            for (part, a, b) in [("numerator", n0, n), ("denominator", d0, d)] {
                if a == b {
                    continue;
                }
                let v = value_of(&[format!("({})-({})", coupling_text(a), coupling_text(b))])?;
                if !v.is_zero() {
                    out.fail(PremiseFailure {
                        what: "propagator".into(),
                        operator: "propagators".into(),
                        fields: vec![field.clone()],
                        rules: vec![format!("{p0}_prop"), format!("{p}_prop")],
                        generator: None,
                        tuple: vec![p0.clone(), p.clone()],
                        structure: part.to_owned(),
                        value: v.to_canonical_string(),
                        scope: Scope::All,
                    });
                }
            }
        }
        if !complete {
            out.fail(PremiseFailure {
                what: "propagator".into(),
                operator: "propagators".into(),
                fields: vec![field.clone()],
                rules: list.iter().map(|(p, _, _)| format!("{p}_prop")).collect(),
                generator: None,
                tuple: members.clone(),
                structure: "a component of the multiplet has no propagator while another has"
                    .into(),
                value: format!("listed {listed:?}"),
                scope: Scope::All,
            });
        }
    }
    Ok(out)
}

// ------------------------------------------------------------ the port's entry points

/// The verdict of the premise as the port's admission reads it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PremiseVerdict {
    Pass,
    /// The failing rules (and propagators, as `<particle>_prop`) by name, and the number of failures.
    Fail {
        failing_rules: Vec<String>,
        failures: usize,
    },
}

impl Premise {
    /// Pass, or the failing rules by name.
    pub fn verdict(&self) -> PremiseVerdict {
        if self.passed() {
            PremiseVerdict::Pass
        } else {
            PremiseVerdict::Fail {
                failing_rules: self.failing_rules.iter().cloned().collect(),
                failures: self.failures_total,
            }
        }
    }
}

/// The premise of a model file, callable by the port (admission) and by the record check: the representation table
/// read from the model file and compared with the port's field description `port_model`, then [`premise`].
///
/// # Errors
///
/// An unreadable model, a table the model or the port contradicts (never a failure of the premise itself, which is
/// [`Premise::verdict`]).
pub fn premise_check(model_text: &str, port_model: &str) -> Result<(Su2Table, Premise)> {
    let doc: Value =
        serde_json::from_str(model_text).map_err(|e| model_err(format!("not JSON: {e}")))?;
    let table = Su2Table::from_model(&doc)?;
    let port = crate::spec::Model::builtin(port_model)
        .map_err(|e| Su2Error::Port(format!("port model {port_model}: {e}")))?;
    table.check_port(&port)?;
    let p = premise(&doc, &table)?;
    Ok((table, p))
}

// ------------------------------------------------------------ invariant tensors (exact)

/// An exact Gaussian rational `(a + i b) / d` (`d > 0`, lowest terms) with checked `i128` parts: an overflow is a
/// refusal, never a wrong number.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Gq {
    a: i128,
    b: i128,
    d: i128,
}

fn gcd128(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn overflow() -> Su2Error {
    Su2Error::Input("the invariant-tensor algebra overflows i128: refused (no answer)".into())
}

impl Gq {
    const ZERO: Gq = Gq { a: 0, b: 0, d: 1 };

    fn norm(a: i128, b: i128, d: i128) -> Result<Gq> {
        if d == 0 {
            return Err(Su2Error::Input(
                "division by zero in the invariant-tensor algebra".into(),
            ));
        }
        if a == 0 && b == 0 {
            return Ok(Gq::ZERO);
        }
        let g = gcd128(gcd128(a, b), d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Ok(Gq {
            a: s * (a / g),
            b: s * (b / g),
            d: s * (d / g),
        })
    }

    fn of(c: Cq) -> Result<Gq> {
        let (ra, rd, ia, id) = (
            i128::from(c.re.num),
            i128::from(c.re.den),
            i128::from(c.im.num),
            i128::from(c.im.den),
        );
        Gq::norm(ra * id, ia * rd, rd * id)
    }

    fn is_zero(self) -> bool {
        self.a == 0 && self.b == 0
    }

    fn plus(self, o: Gq) -> Result<Gq> {
        let m = |x: i128, y: i128| x.checked_mul(y).ok_or_else(overflow);
        let a = m(self.a, o.d)?
            .checked_add(m(o.a, self.d)?)
            .ok_or_else(overflow)?;
        let b = m(self.b, o.d)?
            .checked_add(m(o.b, self.d)?)
            .ok_or_else(overflow)?;
        Gq::norm(a, b, m(self.d, o.d)?)
    }

    fn times(self, o: Gq) -> Result<Gq> {
        let m = |x: i128, y: i128| x.checked_mul(y).ok_or_else(overflow);
        let a = m(self.a, o.a)?
            .checked_sub(m(self.b, o.b)?)
            .ok_or_else(overflow)?;
        let b = m(self.a, o.b)?
            .checked_add(m(self.b, o.a)?)
            .ok_or_else(overflow)?;
        Gq::norm(a, b, m(self.d, o.d)?)
    }

    fn negated(self) -> Gq {
        Gq {
            a: -self.a,
            b: -self.b,
            d: self.d,
        }
    }

    fn inv(self) -> Result<Gq> {
        let m = |x: i128, y: i128| x.checked_mul(y).ok_or_else(overflow);
        let n = m(self.a, self.a)?
            .checked_add(m(self.b, self.b)?)
            .ok_or_else(overflow)?;
        Gq::norm(m(self.d, self.a)?, m(self.d, -self.b)?, n)
    }

    fn text(self) -> String {
        let q = |n: i128| {
            let g = gcd128(n, self.d).max(1);
            if self.d / g == 1 {
                format!("{}", n / g)
            } else {
                format!("{}/{}", n / g, self.d / g)
            }
        };
        match (self.a == 0, self.b == 0) {
            (true, true) => "0".into(),
            (false, true) => q(self.a),
            (true, false) => format!("{} i", q(self.b)),
            (false, false) => format!("{} + {} i", q(self.a), q(self.b)),
        }
    }
}

/// The invariant tensors of a product of representations in the model's component basis: the null space of the
/// three generators acting on `R_1 x ... x R_n` (`G[c']` with `sum_j sum_c (T^a_{R_j})_{c c'_j} G[c' with c at j] = 0`
/// for every `a` and `c'`, the relation of the check), computed exactly over the Gaussian rationals.
///
/// A CERTIFICATE FOR AN EMPTY TUPLE ONLY: when no invariant tensor has a component on a tuple, the Green's function of
/// that tuple is zero by rigid SU(2) (given the premise). It never fills, replaces or skips a computed record.
#[derive(Clone, Debug)]
pub struct InvariantSpace {
    /// The representation of each leg (`None`: no SU(2) index, one component).
    pub reps: Vec<Option<Su2Rep>>,
    pub dims: Vec<usize>,
    /// A basis (reduced: each vector is 1 on its own free component, 0 on the other free components).
    basis: Vec<Vec<Gq>>,
}

impl InvariantSpace {
    /// The number of independent invariant tensors.
    pub fn dimension(&self) -> usize {
        self.basis.len()
    }

    fn index(&self, components: &[usize]) -> Result<usize> {
        if components.len() != self.dims.len() {
            return Err(Su2Error::Input(format!(
                "{} components for {} legs",
                components.len(),
                self.dims.len()
            )));
        }
        let mut idx = 0;
        for (c, d) in components.iter().zip(&self.dims) {
            if c >= d {
                return Err(Su2Error::Input(format!(
                    "component {} of a leg of dimension {d}",
                    c + 1
                )));
            }
            idx = idx * d + c;
        }
        Ok(idx)
    }

    /// Whether some invariant tensor has a non-zero component on the tuple (`components`: 0-based, `0` for a leg
    /// without SU(2) index).
    ///
    /// # Errors
    ///
    /// A tuple of the wrong length or a component out of range.
    pub fn has_component(&self, components: &[usize]) -> Result<bool> {
        let i = self.index(components)?;
        Ok(self.basis.iter().any(|v| !v[i].is_zero()))
    }

    /// The `k`-th basis tensor's component on a tuple, as text (`a + b i`, rationals).
    ///
    /// # Errors
    ///
    /// See [`InvariantSpace::has_component`]; `k` out of range.
    pub fn entry_text(&self, k: usize, components: &[usize]) -> Result<String> {
        let i = self.index(components)?;
        let v = self
            .basis
            .get(k)
            .ok_or_else(|| Su2Error::Input(format!("no basis tensor {k}")))?;
        Ok(v[i].text())
    }

    /// Whether the `k`-th basis tensor equals `lambda` times the given real integer tensor (`values` in the
    /// component order of [`InvariantSpace::has_component`], last leg fastest) for one `lambda != 0`.
    ///
    /// # Errors
    ///
    /// `k` out of range, a length that is not the space's.
    pub fn is_multiple_of(&self, k: usize, values: &[i64]) -> Result<bool> {
        let v = self
            .basis
            .get(k)
            .ok_or_else(|| Su2Error::Input(format!("no basis tensor {k}")))?;
        if values.len() != v.len() {
            return Err(Su2Error::Input(format!(
                "{} values for {} components",
                values.len(),
                v.len()
            )));
        }
        let Some(p) = values.iter().position(|x| *x != 0) else {
            return Ok(false);
        };
        let lambda = v[p].times(Gq::norm(1, 0, i128::from(values[p]))?)?;
        if lambda.is_zero() {
            return Ok(false);
        }
        for (x, y) in v.iter().zip(values) {
            if !x
                .plus(lambda.times(Gq::norm(i128::from(*y), 0, 1)?)?.negated())?
                .is_zero()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// The invariant tensors of `reps` (module documentation; [`InvariantSpace`]).
///
/// # Errors
///
/// No leg, more than 10,000 components, an overflow of the exact arithmetic (refused, never approximated).
pub fn invariant_space(reps: &[Option<Su2Rep>]) -> Result<InvariantSpace> {
    if reps.is_empty() {
        return Err(Su2Error::Input("no leg".into()));
    }
    let dims: Vec<usize> = reps.iter().map(|r| r.map_or(1, Su2Rep::dim)).collect();
    let n: usize = dims.iter().product();
    if n > 10_000 {
        return Err(Su2Error::Input(format!(
            "{n} components: refused (more than 10,000)"
        )));
    }
    let comps = |mut i: usize| -> Vec<usize> {
        let mut c = vec![0; dims.len()];
        for j in (0..dims.len()).rev() {
            c[j] = i % dims[j];
            i /= dims[j];
        }
        c
    };
    let index = |c: &[usize]| c.iter().zip(&dims).fold(0, |acc, (x, d)| acc * d + x);
    let gens: Vec<Vec<Option<Vec<Vec<Cq>>>>> = (0..3)
        .map(|a| reps.iter().map(|r| r.map(|r| generator(r, a))).collect())
        .collect();
    let mut rows: Vec<Vec<Gq>> = Vec::new();
    for gens_a in &gens {
        for free in 0..n {
            let cp = comps(free);
            let mut row = vec![Gq::ZERO; n];
            let mut any = false;
            for (j, t) in gens_a.iter().enumerate() {
                let Some(t) = t else { continue };
                for (c, trow) in t.iter().enumerate() {
                    let coef = trow[cp[j]];
                    if coef.is_zero() {
                        continue;
                    }
                    let mut tc = cp.clone();
                    tc[j] = c;
                    let k = index(&tc);
                    row[k] = row[k].plus(Gq::of(coef)?)?;
                    any = true;
                }
            }
            if any && row.iter().any(|x| !x.is_zero()) {
                rows.push(row);
            }
        }
    }
    // reduced row echelon form
    let mut pivots: Vec<usize> = Vec::new();
    let mut r = 0;
    for col in 0..n {
        let Some(p) = (r..rows.len()).find(|i| !rows[*i][col].is_zero()) else {
            continue;
        };
        rows.swap(r, p);
        let inv = rows[r][col].inv()?;
        for x in rows[r].iter_mut() {
            *x = x.times(inv)?;
        }
        let pivot_row = rows[r].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i == r || row[col].is_zero() {
                continue;
            }
            let f = row[col];
            for (x, p) in row.iter_mut().zip(&pivot_row) {
                *x = x.plus(f.times(*p)?.negated())?;
            }
        }
        pivots.push(col);
        r += 1;
        if r == rows.len() {
            break;
        }
    }
    let pivot_set: BTreeSet<usize> = pivots.iter().copied().collect();
    let mut basis = Vec::new();
    for free in (0..n).filter(|c| !pivot_set.contains(c)) {
        let mut v = vec![Gq::ZERO; n];
        v[free] = Gq { a: 1, b: 0, d: 1 };
        for (row, &p) in pivots.iter().enumerate() {
            v[p] = rows[row][free].negated();
        }
        basis.push(v);
    }
    Ok(InvariantSpace {
        reps: reps.to_vec(),
        dims,
        basis,
    })
}

/// For a component tuple of a class (particles in class leg order): whether some invariant tensor of the class's
/// legs has a component on it. `false` certifies that the tuple's Green's function is zero by rigid SU(2) (given the
/// premise): a certificate for an EMPTY tuple only.
///
/// # Errors
///
/// An unknown particle, see [`invariant_space`].
pub fn tuple_has_invariant_component(table: &Su2Table, tuple: &[String]) -> Result<bool> {
    let mut reps = Vec::new();
    let mut comps = Vec::new();
    for p in tuple {
        let info = table.particle(p)?;
        reps.push(info.rep);
        comps.push(info.component.unwrap_or(0));
    }
    invariant_space(&reps)?.has_component(&comps)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_generators_close_and_the_conjugate_is_minus_the_transpose() {
        assert_eq!(check_algebra().unwrap(), 9 * (9 + 4 + 4));
        for a in 0..3 {
            let f = generator(Su2Rep::Fundamental, a);
            let fb = generator(Su2Rep::Antifundamental, a);
            for i in 0..2 {
                for j in 0..2 {
                    assert_eq!(fb[i][j], f[j][i].negated());
                }
            }
        }
        // the adjoint: (T^1)_{32} = -i eps_{132} = i
        assert_eq!(generator(Su2Rep::Adjoint, 0)[2][1], Cq::imag(Q::int(1)));
    }

    #[test]
    fn the_imaginary_unit_is_native() {
        let x = Cq::imag(Q::int(1)).atom();
        assert!((&x * &x + Atom::num(1)).expand().is_zero());
        // The formal unit is the reserved symbol of `coupling_text`, read back as the native one
        let u = crate::closed_list::RESERVED_UNIT;
        let v = value_of(&[format!("({u})*({u})"), "1".to_owned()]).unwrap();
        assert!(v.is_zero(), "{v}");
        let v = value_of(&[format!("(1/2)*1*{u}*g*(2*{u})"), "g".to_owned()]).unwrap();
        assert!(v.is_zero(), "{v}");
        // controls: a non-zero value is not called zero, and a name holding the unit's spelling is not the unit
        assert!(
            !value_of(&[format!("({u})*({u})"), "-1".to_owned()])
                .unwrap()
                .is_zero()
        );
        assert!(
            !value_of(&[format!("g*({u})"), "g".to_owned()])
                .unwrap()
                .is_zero()
        );
        // the old plain spelling `I_` is no unit
        assert!(
            !value_of(&["(I_)*(I_)".to_owned(), "-1".to_owned()])
                .unwrap()
                .is_zero()
        );
        assert_eq!(
            native_unit(&format!("GC_1*{u}+x_{u}+{u}2")),
            format!("GC_1*{}+x_{u}+{u}2", Atom::I_STR)
        );
    }

    fn adjoint_table() -> Su2Table {
        let mut particles = BTreeMap::new();
        for c in 0..3 {
            particles.insert(
                format!("W{}", c + 1),
                ParticleRep {
                    field: "W".into(),
                    rep: Some(Su2Rep::Adjoint),
                    component: Some(c),
                    slot: None,
                    antiname: format!("W{}", c + 1),
                    pdg: 10 + c as i64,
                    odd: false,
                },
            );
        }
        Su2Table {
            factor: "W".into(),
            particles,
        }
    }

    #[test]
    fn w_w_relations_say_diagonal_equal_and_off_diagonal_zero() {
        let t = adjoint_table();
        t.check().unwrap();
        let tuples = tuples_of(&t, &["W".into(), "W".into()]);
        assert_eq!(tuples.len(), 9);
        let (rels, trivial) = relations(&t, &tuples).unwrap();
        assert_eq!(rels.len() + trivial, 27);
        // solve the relations on the 9 unknowns exactly over Q[i]: the solution space is one-dimensional,
        // spanned by G[a,b] = delta_ab
        let idx = |v: &Vec<String>| tuples.iter().position(|t| t == v).unwrap();
        let delta = |v: &Vec<String>| {
            if v[0] == v[1] {
                Cq::real(Q::int(1))
            } else {
                Cq::ZERO
            }
        };
        for r in &rels {
            let s = r
                .terms
                .iter()
                .fold(Cq::ZERO, |acc, (t, c)| acc.plus(c.times(delta(t))));
            assert!(s.is_zero(), "delta_ab violates {r:?}");
        }
        // a control: G = diag(1, 1, 2) violates some relation
        let bad = |v: &Vec<String>| match idx(v) {
            0 | 4 => Cq::real(Q::int(1)),
            8 => Cq::real(Q::int(2)),
            _ => Cq::ZERO,
        };
        assert!(rels.iter().any(|r| {
            !r.terms
                .iter()
                .fold(Cq::ZERO, |acc, (t, c)| acc.plus(c.times(bad(t))))
                .is_zero()
        }));
        // and an off-diagonal entry alone violates some relation
        let off = |v: &Vec<String>| {
            if idx(v) == 1 {
                Cq::real(Q::int(1))
            } else {
                Cq::ZERO
            }
        };
        assert!(rels.iter().any(|r| {
            !r.terms
                .iter()
                .fold(Cq::ZERO, |acc, (t, c)| acc.plus(c.times(off(t))))
                .is_zero()
        }));
    }

    #[test]
    fn three_adjoints_admit_epsilon_and_refuse_a_symmetric_tensor() {
        let t = adjoint_table();
        let tuples = tuples_of(&t, &["W".into(), "W".into(), "W".into()]);
        let (rels, _) = relations(&t, &tuples).unwrap();
        let comp = |v: &Vec<String>| -> Vec<usize> {
            v.iter()
                .map(|p| t.particles[p].component.unwrap())
                .collect()
        };
        let eps = |v: &Vec<String>| {
            let c = comp(v);
            Cq::real(Q::int(epsilon(c[0], c[1], c[2])))
        };
        for r in &rels {
            assert!(
                r.terms
                    .iter()
                    .fold(Cq::ZERO, |acc, (t, c)| acc.plus(c.times(eps(t))))
                    .is_zero()
            );
        }
        let sym = |v: &Vec<String>| {
            let c = comp(v);
            Cq::real(Q::int(epsilon(c[0], c[1], c[2]).abs()))
        };
        assert!(rels.iter().any(|r| {
            !r.terms
                .iter()
                .fold(Cq::ZERO, |acc, (t, c)| acc.plus(c.times(sym(t))))
                .is_zero()
        }));
    }

    #[test]
    fn invariant_spaces_of_small_products() {
        use Su2Rep::{Adjoint as A, Antifundamental as Fb, Fundamental as F};
        let dim = |r: &[Option<Su2Rep>]| invariant_space(r).unwrap().dimension();
        assert_eq!(dim(&[Some(A)]), 0);
        assert_eq!(dim(&[Some(F)]), 0);
        assert_eq!(dim(&[Some(A), Some(A)]), 1);
        assert_eq!(dim(&[Some(F), Some(Fb)]), 1);
        assert_eq!(dim(&[Some(F), Some(F)]), 1); // eps_ij
        assert_eq!(dim(&[Some(A), Some(F), Some(Fb)]), 1); // sigma^a
        assert_eq!(dim(&[Some(A), Some(A), Some(A), Some(A)]), 3); // the three pairings
        assert_eq!(dim(&[Some(A), None, Some(A)]), 1);
        // a leg without SU(2) index changes nothing; the adjoint pair is delta_ab
        let s = invariant_space(&[Some(A), None, Some(A)]).unwrap();
        assert!(s.has_component(&[1, 0, 1]).unwrap() && !s.has_component(&[0, 0, 1]).unwrap());
        // F x Fbar: delta_ij
        let s = invariant_space(&[Some(F), Some(Fb)]).unwrap();
        assert!(s.has_component(&[0, 0]).unwrap() && !s.has_component(&[0, 1]).unwrap());
        assert!(s.is_multiple_of(0, &[1, 0, 0, 1]).unwrap());
        assert!(!s.is_multiple_of(0, &[1, 0, 0, -1]).unwrap());
    }

    #[test]
    fn three_adjoints_have_exactly_the_antisymmetric_invariant() {
        let a = Some(Su2Rep::Adjoint);
        let s = invariant_space(&[a, a, a]).unwrap();
        assert_eq!(s.dimension(), 1);
        let eps: Vec<i64> = (0..27)
            .map(|i| epsilon(i / 9, (i / 3) % 3, i % 3))
            .collect();
        assert!(s.is_multiple_of(0, &eps).unwrap());
        // controls: the totally symmetric |eps| is not invariant, and a tuple with two equal components has nothing
        let sym: Vec<i64> = eps.iter().map(|x| x.abs()).collect();
        assert!(!s.is_multiple_of(0, &sym).unwrap());
        for c in [[0, 0, 2], [1, 1, 2], [2, 2, 2], [0, 2, 0]] {
            assert!(!s.has_component(&c).unwrap(), "{c:?}");
        }
        assert!(s.has_component(&[0, 1, 2]).unwrap() && s.has_component(&[2, 1, 0]).unwrap());
    }
}
