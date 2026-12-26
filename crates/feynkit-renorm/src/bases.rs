//! Operator bases: independent local monomials per class of external legs,
//! generated from the field content (port of the four-dimensional part of the
//! oracle's `bases.py`).
//!
//! * `Q` ([`counterterm_basis`]): ghost number 0, dimension `<= 4`,
//!   four-dimensional, hermitian with real coefficients;
//! * `N` ([`breaking_basis`]): ghost number 1, dimension `<= 5`, complex;
//! * any other ghost number through [`operator_basis`].
//!
//! # Generation (overcomplete, per class and momentum degree)
//!
//! Candidates are products of a derivative placement (none on one occurrence
//! of the integration-by-parts field: the field of largest ghost number, first
//! in canonical order; identical fields carry non-increasing numbers of
//! derivatives), a Lorentz / Dirac structure (every spinor line carries the
//! projectors of its physical chiralities and an ordered product of up to four
//! `gammabar`, with up to two internal contracted pairs between different
//! lines; the remaining labels contracted by `gbar`, or four of them by `eps`),
//! and one invariant tensor per gauge factor (adjoint slots as `T^a_ij`,
//! fundamental-type indices paired with antifundamental-type ones by `delta`,
//! `epsf` on the excess: the first fundamental theorem of SU(N)).
//!
//! # Reduction (exact) and its confirmation
//!
//! Candidates are fingerprinted in `D = 4` on samples of their class (and of
//! the conjugate class for the hermitian bases) and kept greedily when they
//! raise the rank. The number of independent structures of each class and
//! degree is known exactly from [`crate::classes::structure_counts`] (times the
//! number of independent flavour structures), so generation stops when it is
//! reached and fails by name ([`BasisError::Incomplete`]) if the candidates are
//! exhausted first. **The rank of every selected set is confirmed on a second
//! prime and an independent salt** ([`BasisError::Unconfirmed`] otherwise): a
//! rank is never decided on one sample set.
//!
//! Gauge sources enter as the shifted source `rhotilde = rho + d omegabar`
//! ([`shift_gauge_sources`]); fingerprints are taken on the classes without
//! antighost, where both coincide.
//!
//! The four-dimensional bases are fingerprinted in `D = 4` only: they contain
//! barred objects only, so no evanescent identity is decided here.
//!
//! Names: `<prefix><k>[<legs>]{<flavour structure>}` (prefix `Q`, `N`, `K`, `Y`
//! for ghost number 0, 1, 2, -1; no suffix for the trivial structure), as the
//! oracle writes them; the selected candidates can differ from the oracle's
//! (the sample streams differ), so bases are compared with the oracle **as
//! spans** ([`span_rank`]), never element by element.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::atom::{Atom, AtomCore, FunctionBuilder};
use thiserror::Error;

use crate::classes::{ClassError, LegClass, Q, conjugate_fields, dimension_bound, leg_classes};
use crate::exact::PrimeField;
use crate::fields::{Chirality, FieldKind, Space};
use crate::fingerprint::{FingerprintError, Fingerprinter, Samples};
use crate::flavour::{
    FlavourError, FlavourStructures, Role, Structure, flavour_role, independent_columns,
};
use crate::functional::{
    Density, Derivation, FieldImage, FunctionalError, LocalFunctional, Monomial, Occurrence, fresh,
    heads, is_evanescent, parameter,
};
use crate::groups::{GaugeFactor, Rep, builders::slot_labels};
use crate::spec::Model;

pub mod native;

/// Errors of the basis generation.
#[derive(Debug, Error)]
pub enum BasisError {
    /// The candidates of a class were exhausted before the exact number of
    /// structures was reached (a generator bug).
    #[error(
        "class {class:?}, degree {degree}, flavour degree {flavour_degree}: {found} of {target} structures"
    )]
    Incomplete {
        /// The class.
        class: Vec<String>,
        /// Momentum degree.
        degree: usize,
        /// Flavour degree.
        flavour_degree: usize,
        /// Found.
        found: usize,
        /// Target.
        target: usize,
    },
    /// The rank of a selected set was not confirmed on the second sample set.
    #[error(
        "class {class:?}, degree {degree}: rank {second} on the confirming sample set, {first} selected"
    )]
    Unconfirmed {
        /// The class.
        class: Vec<String>,
        /// Degree.
        degree: usize,
        /// Selected.
        first: usize,
        /// Rank on the second set.
        second: usize,
    },
    /// An all-order basis whose elements are not the counted ones ([`AllOrderBasis::check_complete`]).
    #[error(
        "the all-order basis (forms built: {forms}) has {found} element(s) of form {form:?} for {token}, degree {degree}; the exact count of structures asks for {target} (refused)"
    )]
    NotTheCount {
        /// The class token.
        token: String,
        /// The form.
        form: char,
        /// Degree.
        degree: usize,
        /// The forms built.
        forms: &'static str,
        /// Found.
        found: usize,
        /// The count.
        target: usize,
    },
    /// Two elements of an all-order basis under one name.
    #[error("the all-order basis has the name {0} twice (refused)")]
    NameTwice(String),
    /// A class that is not a leg class of the ghost number.
    #[error("not leg classes of ghost number {0}: {1:?}")]
    NotLegClasses(i32, Vec<Vec<String>>),
    /// A functional outside the span of a basis.
    #[error("functional {0} is not in the span of the basis")]
    NotInSpan(usize),
    /// Unsupported representation in a group tensor.
    #[error("unsupported representation of {0}")]
    Representation(String),
    /// From the classes.
    #[error(transparent)]
    Class(#[from] ClassError),
    /// From the flavour layer.
    #[error(transparent)]
    Flavour(#[from] FlavourError),
    /// From the functionals.
    #[error(transparent)]
    Functional(#[from] FunctionalError),
    /// From the fingerprints.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// From the field registry.
    #[error("field: {0}")]
    Field(String),
    /// An empty trace of a symbolic multiplicity (it would be written as a
    /// closed flavour delta, the multiplicity itself).
    #[error(transparent)]
    NumericFlavourTrace(#[from] crate::spec::NumericFlavourTrace),
}

/// Extra samples per class beyond the number of structures.
pub const MARGIN: usize = 4;
/// Sample salt offset per flavour degree.
const FLAVOUR_SALT: u64 = 1000;
/// Salt offset of the confirming sample set.
const CONFIRM_SALT: u64 = 0x00c0_ffee;
/// Largest number of gammas on a spinor line.
const MAX_GAMMAS: usize = 4;

/// One basis element.
#[derive(Clone, Debug)]
pub struct BasisElement {
    /// `<prefix><k>[<legs>]{<flavour>}`.
    pub name: String,
    /// The local functional (gauge sources shifted).
    pub functional: LocalFunctional,
    /// The class it was generated in.
    pub leg_class: Vec<String>,
    /// The classes it lives in.
    pub classes: Vec<Vec<String>>,
    /// Number of derivatives (`usize::MAX` for an operator with parts of
    /// several degrees, `P(K) - K`; the oracle writes `-1`).
    pub degree: usize,
    /// `monomial`, `hermitian+`, `hermitian-`.
    pub kind: String,
    /// The generating functional, readable.
    pub origin: String,
    /// The flavour structure (`None` without flavour matrices).
    pub flavour: Option<Structure>,
}

/// An independent set of local functionals of one ghost number with the
/// fingerprint layout that certifies its independence.
#[derive(Clone, Debug)]
pub struct OperatorBasis {
    /// Ghost number.
    pub ghost_number: i32,
    /// `D_g`.
    pub bound: Q,
    /// Hermitian (real) basis or complex.
    pub hermitian: bool,
    /// The elements.
    pub elements: Vec<BasisElement>,
    /// The leg classes covered.
    pub classes: Vec<LegClass>,
    /// `(class, rows)` of the fingerprint rows.
    pub layout: Vec<(Vec<String>, usize)>,
    /// The loop order that bounds the flavour structures.
    pub order: u32,
}

impl OperatorBasis {
    /// Number of elements.
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    /// True if empty.
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// The names.
    pub fn names(&self) -> Vec<String> {
        self.elements.iter().map(|e| e.name.clone()).collect()
    }

    /// The functionals.
    pub fn functionals(&self) -> Vec<LocalFunctional> {
        self.elements.iter().map(|e| e.functional.clone()).collect()
    }

    /// Number of elements per class they live in.
    pub fn counts(&self) -> std::collections::BTreeMap<Vec<String>, usize> {
        let mut out = std::collections::BTreeMap::new();
        for e in &self.elements {
            for c in &e.classes {
                *out.entry(c.clone()).or_insert(0) += 1;
            }
        }
        out
    }
}

// ------------------------------------------------------------------------------------------ fingerprints

/// The fingerprints of `functionals` on the rows `layout` (columns), at `salt`.
///
/// # Errors
///
/// From the fingerprint engine.
pub fn fingerprint_columns(
    fp: &Fingerprinter,
    functionals: &[LocalFunctional],
    layout: &[(Vec<String>, usize)],
    salt: u64,
) -> Result<Vec<Vec<u64>>, BasisError> {
    let mut cols = vec![Vec::new(); functionals.len()];
    for (cls, n) in layout {
        let samples = fp.samples(cls, *n, salt)?;
        for (k, f) in functionals.iter().enumerate() {
            cols[k].extend(fp.functional(f, &samples)?);
        }
    }
    Ok(cols)
}

/// The rank of the fingerprint matrix of `functionals` on `layout`.
///
/// # Errors
///
/// From the fingerprint engine.
pub fn span_rank(
    fp: &Fingerprinter,
    functionals: &[LocalFunctional],
    layout: &[(Vec<String>, usize)],
    salt: u64,
) -> Result<usize, BasisError> {
    let cols = fingerprint_columns(fp, functionals, layout, salt)?;
    Ok(independent_columns(fp.field(), &cols).len())
}

/// Greedy exact selection of independent columns on fixed rows.
pub struct Reducer<'a> {
    field: PrimeField,
    blocks: Vec<(&'a Fingerprinter<'a>, Samples)>,
    basis: Vec<(usize, Vec<u64>)>,
}

impl<'a> Reducer<'a> {
    /// A reducer on `(class, rows)` blocks at `salt`.
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn new(
        fp: &'a Fingerprinter<'a>,
        blocks: &[(Vec<String>, usize)],
        salt: u64,
    ) -> Result<Self, BasisError> {
        Self::multi(&[fp], blocks, salt)
    }

    /// A reducer on the rows of several fingerprinters (for example `D = 8`
    /// and `10` jointly): for every fingerprinter, every `(class, rows)` block
    /// at `salt` (the oracle's order). All fingerprinters share one prime.
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn multi(
        fps: &[&'a Fingerprinter<'a>],
        blocks: &[(Vec<String>, usize)],
        salt: u64,
    ) -> Result<Self, BasisError> {
        let mut out = Vec::new();
        for fp in fps {
            for (c, n) in blocks {
                out.push((*fp, fp.samples(c, *n, salt)?));
            }
        }
        Ok(Reducer {
            field: fps[0].field().clone(),
            blocks: out,
            basis: Vec::new(),
        })
    }

    /// The fingerprint vector of a functional.
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn vector(&self, f: &LocalFunctional) -> Result<Vec<u64>, BasisError> {
        let mut v = Vec::new();
        for (fp, s) in &self.blocks {
            v.extend(fp.functional(f, s)?);
        }
        Ok(v)
    }

    /// Keeps `f` if it raises the rank.
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn offer(&mut self, f: &LocalFunctional) -> Result<bool, BasisError> {
        let field = self.field.clone();
        let mut v = self.vector(f)?;
        for (piv, b) in &self.basis {
            if v[*piv] != 0 {
                let c = v[*piv];
                for r in 0..v.len() {
                    v[r] = field.sub(v[r], field.mul(c, b[r]));
                }
            }
        }
        let Some(piv) = v.iter().position(|x| *x != 0) else {
            return Ok(false);
        };
        let inv = field
            .inv(v[piv])
            .map_err(|e| BasisError::Field(e.to_string()))?;
        for x in &mut v {
            *x = field.mul(*x, inv);
        }
        self.basis.push((piv, v));
        Ok(true)
    }

    /// The rank so far.
    pub fn rank(&self) -> usize {
        self.basis.len()
    }
}

// ------------------------------------------------------------------------------------------ shifted sources

/// `F[rho -> rhotilde]` with `rhotilde^mu_a = rho^mu_a + d^mu omegabar_a` for the
/// gauge source of every factor that has an antighost: `exp(delta) F` with the
/// even derivation `delta rho = d omegabar` (the series terminates).
///
/// # Errors
///
/// From the functionals.
pub fn shift_gauge_sources(
    model: &Model,
    f: &LocalFunctional,
) -> Result<LocalFunctional, BasisError> {
    let fields = model.fields();
    let mut delta = Derivation::default();
    for factor in model.group().factors() {
        let name = factor.name();
        let Some(rho) = fields.get(name).and_then(|i| i.source.clone()) else {
            continue;
        };
        let agh = format!("agh_{name}");
        if fields.get(&agh).is_none() {
            continue;
        }
        let labels = slot_labels(fields, &rho).map_err(|e| BasisError::Field(e.to_string()))?;
        let (mu, adj) = (labels[0].clone(), labels[1..].to_vec());
        let image = Density::monomial(
            fields,
            Atom::num(1),
            vec![Occurrence::new(&agh, adj).with_derivatives(vec![mu])],
        )?;
        delta.images.insert(
            rho,
            FieldImage {
                labels,
                density: image,
            },
        );
    }
    if delta.images.is_empty() {
        return Ok(f.clone());
    }
    let mut total = f.density().clone();
    let mut term = f.density().clone();
    let mut k = 1i64;
    loop {
        term = delta
            .apply(fields, &term)?
            .scale(fields, &(Atom::num(1) / Atom::num(k)))?;
        if term.is_zero() {
            return Ok(LocalFunctional::integrate(total)?);
        }
        total = &total + &term;
        k += 1;
    }
}

// ------------------------------------------------------------------------------------------ group tensors

fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    fn rec(start: usize, n: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in start..n {
            cur.push(i);
            rec(i + 1, n, k, cur, out);
            cur.pop();
        }
    }
    rec(0, n, k, &mut Vec::new(), &mut out);
    out
}

/// `k`-permutations of `0..n` in lexicographic order (`itertools.permutations`).
fn permutations_k(n: usize, k: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    fn rec(
        n: usize,
        k: usize,
        used: &mut Vec<bool>,
        cur: &mut Vec<usize>,
        out: &mut Vec<Vec<usize>>,
    ) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        for i in 0..n {
            if !used[i] {
                used[i] = true;
                cur.push(i);
                rec(n, k, used, cur, out);
                cur.pop();
                used[i] = false;
            }
        }
    }
    rec(n, k, &mut vec![false; n], &mut Vec::new(), &mut out);
    out
}

fn set_partitions<T: Clone>(items: &[T], block: usize) -> Vec<Vec<Vec<T>>> {
    if items.is_empty() {
        return vec![Vec::new()];
    }
    let (first, rest) = (&items[0], &items[1..]);
    let mut out = Vec::new();
    for others in combinations(rest.len(), block - 1) {
        let mut blk = vec![first.clone()];
        blk.extend(others.iter().map(|i| rest[*i].clone()));
        let remaining: Vec<T> = rest
            .iter()
            .enumerate()
            .filter(|(i, _)| !others.contains(i))
            .map(|(_, x)| x.clone())
            .collect();
        for mut tail in set_partitions(&remaining, block) {
            tail.insert(0, blk.clone());
            out.push(tail);
        }
    }
    out
}

/// Spanning set of the invariant tensors of one SU(N) factor on the given slot
/// labels; single traces `T^a_ii` (zero) are skipped. U(1): `[1]`.
pub fn group_tensors(factor: &GaugeFactor, slots: &[(Atom, Rep)]) -> Result<Vec<Atom>, BasisError> {
    if factor.is_abelian() {
        return Ok(vec![Atom::num(1)]);
    }
    let h = heads();
    let fund = Space::Fundamental {
        factor: factor.name().to_owned(),
        dim: factor.n(),
    };
    let mut head = Atom::num(1);
    let mut up: Vec<(Atom, Option<usize>)> = Vec::new();
    let mut down: Vec<(Atom, Option<usize>)> = Vec::new();
    for (k, (lab, rep)) in slots.iter().enumerate() {
        match rep {
            Rep::Adjoint => {
                let (i, j) = (fresh(&fund), fresh(&fund));
                head = &head * &h.t.call((lab, &i, &j));
                up.push((i, Some(k)));
                down.push((j, Some(k)));
            }
            Rep::Fundamental => up.push((lab.clone(), None)),
            Rep::Antifundamental => down.push((lab.clone(), None)),
            other => {
                return Err(BasisError::Representation(format!(
                    "{} ({other})",
                    factor.name()
                )));
            }
        }
    }
    let n = factor.n();
    let excess = up.len() as i64 - down.len() as i64;
    if excess.rem_euclid(n as i64) != 0 {
        return Ok(Vec::new());
    }
    let (side, other) = if excess >= 0 {
        (&up, &down)
    } else {
        (&down, &up)
    };
    let n_eps = excess.unsigned_abs() as usize / n;
    let mut out = Vec::new();
    for chosen in combinations(side.len(), n_eps * n) {
        let eps_part: Vec<(Atom, Option<usize>)> =
            chosen.iter().map(|i| side[*i].clone()).collect();
        let rest: Vec<(Atom, Option<usize>)> = side
            .iter()
            .enumerate()
            .filter(|(i, _)| !chosen.contains(i))
            .map(|(_, x)| x.clone())
            .collect();
        for blocks in set_partitions(&eps_part, n) {
            let mut eps = Atom::num(1);
            for blk in &blocks {
                let mut b = FunctionBuilder::new(h.epsf);
                for x in blk {
                    b = b.add_arg(&x.0);
                }
                eps = &eps * &b.finish();
            }
            for perm in permutations_k(other.len(), other.len()) {
                if rest
                    .iter()
                    .zip(&perm)
                    .any(|(a, b)| a.1.is_some() && a.1 == other[*b].1)
                {
                    continue; // Tr T^a = 0
                }
                let mut deltas = Atom::num(1);
                for (a, b) in rest.iter().zip(&perm) {
                    deltas = &deltas * &h.delta.call((&a.0, &other[*b].0));
                }
                out.push(crate::functional::absorb(&(&(&head * &eps) * &deltas)));
            }
        }
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------ Lorentz structures

#[derive(Clone)]
struct Line {
    row: Atom,
    col: Atom,
    row_proj: Chirality,
    col_proj: Chirality,
}

fn projector(c: Chirality, a: &Atom, b: &Atom) -> Atom {
    let h = heads();
    match c {
        Chirality::Left => h.pl.call((a, b)),
        Chirality::Right => h.pr.call((a, b)),
    }
}

/// `(is_row, projector chirality)` of the spinor slot of a field or source.
fn spinor_side(
    model: &Model,
    name: &str,
    sterile: bool,
) -> Result<Option<(bool, Chirality)>, BasisError> {
    let fields = model.fields();
    let fi = fields
        .get(name)
        .ok_or_else(|| BasisError::Field(name.to_owned()))?;
    if !fi.slots.iter().any(|s| s.space == Space::Spinor) {
        return Ok(None);
    }
    let base = match &fi.source_of {
        Some(of) => fields
            .get(of)
            .ok_or_else(|| BasisError::Field(of.clone()))?,
        None => fi,
    };
    let c = base
        .chirality
        .ok_or_else(|| BasisError::Class(ClassError::NoChirality(base.name.clone())))?;
    let mut chir = if base.kind == FieldKind::Fermion {
        c
    } else {
        c.opposite()
    };
    if sterile {
        chir = chir.opposite();
    }
    let is_row = if fi.is_source() {
        base.kind == FieldKind::Fermion
    } else {
        fi.kind == FieldKind::FermionBar
    };
    Ok(Some((is_row, chir)))
}

fn matchings<T: Clone>(labels: &[T]) -> Vec<Vec<(T, T)>> {
    if labels.is_empty() {
        return vec![Vec::new()];
    }
    let (first, rest) = (&labels[0], &labels[1..]);
    let mut out = Vec::new();
    for k in 0..rest.len() {
        let mut others = rest[..k].to_vec();
        others.extend_from_slice(&rest[k + 1..]);
        for mut tail in matchings(&others) {
            tail.insert(0, (first.clone(), rest[k].clone()));
            out.push(tail);
        }
    }
    out
}

/// An optional `eps` on four labels and the labels left to the metrics.
type ContractionOption = (Option<Atom>, Vec<(Atom, bool)>);

/// `gbar` matchings of `rest`, and `eps` on four of them times matchings of
/// the others; with `hats` a pair of two derivative labels (`der`) may be
/// contracted by `ghat` instead (order: `gbar` first, as the oracle).
fn contractions(rest: &[(Atom, bool)], hats: bool) -> Vec<Atom> {
    if rest.len() % 2 == 1 {
        return Vec::new();
    }
    let h = heads();
    let mut options: Vec<ContractionOption> = vec![(None, rest.to_vec())];
    if rest.len() >= 4 {
        for quad in combinations(rest.len(), 4) {
            let e = h.eps.call((
                &rest[quad[0]].0,
                &rest[quad[1]].0,
                &rest[quad[2]].0,
                &rest[quad[3]].0,
            ));
            let others = rest
                .iter()
                .enumerate()
                .filter(|(i, _)| !quad.contains(i))
                .map(|(_, x)| x.clone())
                .collect();
            options.push((Some(e), others));
        }
    }
    let mut out = Vec::new();
    for (eps, others) in options {
        for m in matchings(&others) {
            let mut partial = vec![eps.clone().unwrap_or_else(|| Atom::num(1))];
            for (a, b) in &m {
                let mut metrics = vec![h.gbar.call((&a.0, &b.0))];
                if hats && a.1 && b.1 {
                    metrics.push(h.ghat.call((&a.0, &b.0)));
                }
                partial = partial
                    .iter()
                    .flat_map(|c| metrics.iter().map(move |x| c * x))
                    .collect();
            }
            out.extend(partial);
        }
    }
    out
}

/// Ordered disjoint tuples of pool indices, one per line, each of length `<= MAX_GAMMAS`.
fn strings(pool: &[usize], n_lines: usize) -> Vec<Vec<Vec<usize>>> {
    if n_lines == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for length in 0..=pool.len().min(MAX_GAMMAS) {
        for chosen in permutations_k(pool.len(), length) {
            let rest: Vec<usize> = pool
                .iter()
                .enumerate()
                .filter(|(i, _)| !chosen.contains(i))
                .map(|(_, x)| *x)
                .collect();
            for mut tail in strings(&rest, n_lines - 1) {
                tail.insert(0, chosen.iter().map(|i| pool[*i]).collect());
                out.push(tail);
            }
        }
    }
    out
}

fn lorentz_structures(pool: &[(Atom, bool)], lines: &[Line], hats: bool) -> Vec<Atom> {
    let h = heads();
    let mut out = Vec::new();
    let max_internal = if lines.len() >= 2 { 2 } else { 0 };
    for n_internal in 0..=max_internal {
        let internal: Vec<(Atom, Atom)> = (0..n_internal)
            .map(|_| (fresh(&Space::Lorentz), fresh(&Space::Lorentz)))
            .collect();
        // (label, may carry a hatted head: a derivative or, with hatted fields, a field label)
        let mut ext: Vec<(Atom, bool)> = pool.to_vec();
        for (x, y) in &internal {
            ext.push((x.clone(), false));
            ext.push((y.clone(), false));
        }
        let idx: Vec<usize> = (0..ext.len()).collect();
        for st in strings(&idx, lines.len()) {
            let line_of = |i: usize| st.iter().position(|s| s.contains(&i));
            let ok = (0..n_internal).all(|k| {
                let (x, y) = (pool.len() + 2 * k, pool.len() + 2 * k + 1);
                matches!((line_of(x), line_of(y)), (Some(a), Some(b)) if a != b)
            });
            if !ok {
                continue;
            }
            // per line: every choice of gammabar / gammahat on its labels (gammabar first)
            let mut diracs = vec![Atom::num(1)];
            for (s, line) in st.iter().zip(lines) {
                let mut variants = vec![Vec::<bool>::new()];
                for i in s {
                    let choices: &[bool] = if hats && ext[*i].1 {
                        &[false, true]
                    } else {
                        &[false]
                    };
                    variants = variants
                        .iter()
                        .flat_map(|v| {
                            choices.iter().map(move |c| {
                                let mut w = v.clone();
                                w.push(*c);
                                w
                            })
                        })
                        .collect();
                }
                let mut line_terms = Vec::new();
                for picked in variants {
                    let u: Vec<Atom> = (0..=s.len()).map(|_| fresh(&Space::Spinor)).collect();
                    let mut e = projector(line.row_proj, &line.row, &u[0]);
                    for (k, (i, hat)) in s.iter().zip(&picked).enumerate() {
                        let head = if *hat { h.gammahat } else { h.gammabar };
                        e = &e * &head.call((&ext[*i].0, &u[k], &u[k + 1]));
                    }
                    e = &e * &projector(line.col_proj, &u[s.len()], &line.col);
                    line_terms.push(e);
                }
                diracs = diracs
                    .iter()
                    .flat_map(|d| line_terms.iter().map(move |t| d * t))
                    .collect();
            }
            let used: BTreeSet<usize> = st.iter().flatten().copied().collect();
            let rest: Vec<(Atom, bool)> = (0..pool.len())
                .filter(|i| !used.contains(i))
                .map(|i| pool[i].clone())
                .collect();
            let cs = contractions(&rest, hats);
            for dirac in diracs {
                let mut coeff = dirac;
                for (x, y) in &internal {
                    coeff = &coeff * &h.gbar.call((x, y));
                }
                for c in &cs {
                    out.push(&coeff * c);
                }
            }
        }
    }
    out
}

/// The field kept free of derivatives: largest ghost number, first in canonical order.
fn ibp_field(model: &Model, legs: &[String]) -> String {
    let fields = model.fields();
    legs.iter()
        .max_by_key(|n| {
            let fi = fields.get(n).expect("a field");
            (fi.ghost_number, -(fields.order(n).unwrap_or(0) as i64))
        })
        .expect("a leg")
        .clone()
}

/// Derivatives per occurrence: non-increasing within identical fields, one
/// occurrence of `free` without.
fn derivative_counts(legs: &[String], degree: usize, free: &str) -> Vec<Vec<usize>> {
    let mut groups: Vec<(String, usize)> = Vec::new();
    for n in legs {
        match groups.last_mut() {
            Some((g, m)) if g == n => *m += 1,
            _ => groups.push((n.clone(), 1)),
        }
    }
    fn tuples(m: usize, total: usize, largest: usize) -> Vec<Vec<usize>> {
        if m == 0 {
            return if total == 0 {
                vec![Vec::new()]
            } else {
                Vec::new()
            };
        }
        let mut out = Vec::new();
        for first in (0..=total.min(largest)).rev() {
            for mut rest in tuples(m - 1, total - first, first) {
                rest.insert(0, first);
                out.push(rest);
            }
        }
        out
    }
    fn rec(groups: &[(String, usize)], free: &str, k: usize, budget: usize) -> Vec<Vec<usize>> {
        if k == groups.len() {
            return if budget == 0 {
                vec![Vec::new()]
            } else {
                Vec::new()
            };
        }
        let (name, m) = &groups[k];
        let mut out = Vec::new();
        for used in 0..=budget {
            for t in tuples(*m, used, used) {
                if name == free && *t.last().expect("a tuple") != 0 {
                    continue;
                }
                for rest in rec(groups, free, k + 1, budget - used) {
                    let mut v = t.clone();
                    v.extend(rest);
                    out.push(v);
                }
            }
        }
        out
    }
    rec(&groups, free, 0, degree)
}

/// Visits the overcomplete four-dimensional candidates of the class `legs`
/// (canonical order) with `degree` derivatives, in a deterministic order, until
/// `visit` returns `false`. `sterile`: fermion legs taken with the opposite
/// chirality. Flavour labels of the occurrences are left open.
///
/// # Errors
///
/// From the vocabulary, or the visitor's errors.
pub fn candidates(
    model: &Model,
    legs: &[String],
    degree: usize,
    sterile: &[String],
    visit: &mut dyn FnMut(Monomial) -> Result<bool, BasisError>,
) -> Result<bool, BasisError> {
    candidates_with(model, legs, degree, Hats::None, sterile, visit)
}

/// Which hatted objects the candidates may carry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hats {
    /// Four-dimensional (barred heads only).
    None,
    /// Hatted derivatives: `ghat` between two derivative labels, `gammahat` on
    /// derivative labels; only evanescent candidates (the oracle's `hats=True`).
    Derivatives,
    /// Also hatted field components (`hats=True, hatted_fields=True`): the
    /// complete d-dimensional hatted candidates.
    Fields,
}

/// [`candidates`] with hatted objects (`hats`), in the oracle's order: per
/// derivative placement, per column permutation, per Lorentz-Dirac structure
/// (gamma heads barred before hatted, metrics `gbar` before `ghat`), per group
/// tensor. With hats only evanescent structures are visited.
///
/// # Errors
///
/// From the vocabulary, or the visitor's errors.
pub fn candidates_with(
    model: &Model,
    legs: &[String],
    degree: usize,
    hats: Hats,
    sterile: &[String],
    visit: &mut dyn FnMut(Monomial) -> Result<bool, BasisError>,
) -> Result<bool, BasisError> {
    let with_hats = hats != Hats::None;
    let field_hats = hats == Hats::Fields;
    let fields = model.fields();
    let factors: Vec<GaugeFactor> = model.group().factors().to_vec();
    let free = ibp_field(model, legs);
    for counts in derivative_counts(legs, degree, &free) {
        let mut occs = Vec::new();
        let mut pool: Vec<(Atom, bool)> = Vec::new();
        let mut rows: Vec<(Atom, Chirality)> = Vec::new();
        let mut cols: Vec<(Atom, Chirality)> = Vec::new();
        let mut group_slots: Vec<Vec<(Atom, Rep)>> = vec![Vec::new(); factors.len()];
        for (name, nder) in legs.iter().zip(&counts) {
            let fi = fields
                .get(name)
                .ok_or_else(|| BasisError::Field(name.clone()))?;
            let mut slots = Vec::new();
            for s in &fi.slots {
                let lab = fresh(&s.space);
                slots.push(lab.clone());
                match &s.space {
                    Space::Lorentz => pool.push((lab, field_hats)),
                    Space::Spinor => {
                        let (is_row, chir) = spinor_side(model, name, sterile.contains(name))?
                            .expect("a spinor slot");
                        if is_row {
                            rows.push((lab, chir))
                        } else {
                            cols.push((lab, chir))
                        }
                    }
                    _ => {
                        if let (Some(f), Some(rep)) = (&s.factor, &s.rep)
                            && let Some(k) = factors.iter().position(|x| x.name() == f)
                        {
                            group_slots[k].push((lab, rep.clone()));
                        }
                    }
                }
            }
            let ders: Vec<Atom> = (0..*nder).map(|_| fresh(&Space::Lorentz)).collect();
            pool.extend(ders.iter().map(|d| (d.clone(), true)));
            occs.push(Occurrence::new(name, slots).with_derivatives(ders));
        }
        if rows.len() != cols.len() {
            continue;
        }
        let mut groups = Vec::new();
        for (k, f) in factors.iter().enumerate() {
            if !group_slots[k].is_empty() || !f.is_abelian() {
                groups.push(group_tensors(f, &group_slots[k])?);
            }
        }
        if groups.iter().any(Vec::is_empty) {
            continue;
        }
        for perm in permutations_k(cols.len(), cols.len()) {
            let lines: Vec<Line> = rows
                .iter()
                .zip(&perm)
                .map(|(r, c)| Line {
                    row: r.0.clone(),
                    col: cols[*c].0.clone(),
                    row_proj: r.1,
                    col_proj: cols[*c].1,
                })
                .collect();
            for lorentz in lorentz_structures(&pool, &lines, with_hats) {
                if with_hats && !is_evanescent(lorentz.as_view()) {
                    continue;
                }
                let mut combos: Vec<Atom> = vec![lorentz];
                for g in &groups {
                    let mut next = Vec::new();
                    for c in &combos {
                        for t in g {
                            next.push(c * t);
                        }
                    }
                    combos = next;
                }
                for coeff in combos {
                    if !visit(Monomial {
                        coefficient: coeff,
                        occurrences: occs.clone(),
                    })? {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

// ------------------------------------------------------------------------------------------ flavour attachment

/// The tensor of a flavour structure on the given open labels (`1` without flavour).
///
/// # Errors
///
/// From the vocabulary.
pub fn flavour_expression(
    model: &Model,
    structure: &Structure,
    starts: &[Atom],
    ends: &[Atom],
) -> Result<Atom, BasisError> {
    let h = heads();
    let space = Space::Flavour {
        dim: model.generations(),
    };
    let chain = |word: &[crate::flavour::Letter], a: &Atom, b: &Atom| -> Result<Atom, BasisError> {
        if word.is_empty() {
            return Ok(h.delta.call((a, b)));
        }
        let mut labels = vec![a.clone()];
        labels.extend((1..word.len()).map(|_| fresh(&space)));
        labels.push(b.clone());
        let mut out = Atom::num(1);
        for (k, l) in word.iter().enumerate() {
            let y = parameter(model, &l.name)?;
            let term = if l.dagger {
                y.call((&labels[k + 1], &labels[k])).conj()
            } else {
                y.call((&labels[k], &labels[k + 1]))
            };
            out = &out * &term;
        }
        Ok(out)
    };
    let mut out = Atom::num(1);
    for (i, w, j) in &structure.chains {
        if w.is_empty() && starts[*i] == ends[*j] {
            // an open empty chain on one label: delta(a, a), the multiplicity itself
            model.refuse_flavour_trace(
                "bases::flavour_expression",
                format!("an empty chain from {} to the same label", starts[*i]),
            )?;
        }
        out = &out * &chain(w, &starts[*i], &ends[*j])?;
    }
    for w in &structure.traces {
        if w.is_empty() {
            // Tr(1): a closed flavour delta, the multiplicity itself
            model.refuse_flavour_trace("bases::flavour_expression", "an empty trace Tr(1)")?;
        }
        let a = fresh(&space);
        out = &out * &chain(w, &a, &a)?;
    }
    Ok(out)
}

/// A flavour-free candidate times the tensor of `structure` on the flavour
/// labels of its start and end occurrences (unchanged without flavour).
///
/// # Errors
///
/// From the vocabulary.
pub fn attach(
    model: &Model,
    active: bool,
    mono: &Monomial,
    structure: &Structure,
) -> Result<Monomial, BasisError> {
    if !active {
        return Ok(mono.clone());
    }
    let mut starts = Vec::new();
    let mut ends = Vec::new();
    for o in &mono.occurrences {
        match flavour_role(model, &o.field) {
            Some(Role::Start) => starts.push(o.slots.last().expect("a flavour slot").clone()),
            Some(Role::End) => ends.push(o.slots.last().expect("a flavour slot").clone()),
            None => {}
        }
    }
    let t = flavour_expression(model, structure, &starts, &ends)?;
    Ok(Monomial {
        coefficient: &mono.coefficient * &t,
        occurrences: mono.occurrences.clone(),
    })
}

// ------------------------------------------------------------------------------------------ selection

/// `(M + M^dagger)/2` and `i (M - M^dagger)/2`.
///
/// # Errors
///
/// From the functionals.
pub fn hermitian_pair(
    model: &Model,
    f: &LocalFunctional,
) -> Result<Vec<(String, LocalFunctional)>, BasisError> {
    let fields = model.fields();
    let conj = f.density().conjugate(fields)?;
    let plus = (f.density() + &conj).scale(fields, &(Atom::num(1) / Atom::num(2)))?;
    let minus = (f.density() - &conj).scale(fields, &(Atom::i() / Atom::num(2)))?;
    Ok(vec![
        ("hermitian+".into(), LocalFunctional::integrate(plus)?),
        ("hermitian-".into(), LocalFunctional::integrate(minus)?),
    ])
}

struct Selection<'a> {
    model: &'a Model,
    fp: &'a Fingerprinter<'a>,
    active: bool,
    unit: Vec<Vec<String>>,
    degree: usize,
    hermitian: bool,
    count: usize,
    structures: Vec<(usize, Vec<Structure>)>,
    reducers: Vec<Reducer<'a>>,
    found: Vec<Vec<BasisElement>>,
    seen: BTreeSet<String>,
    sterile: Vec<String>,
}

impl<'a> Selection<'a> {
    #[allow(clippy::too_many_arguments)]
    fn new(
        model: &'a Model,
        fp: &'a Fingerprinter<'a>,
        active: bool,
        unit: Vec<Vec<String>>,
        degree: usize,
        hermitian: bool,
        count: usize,
        structures: Vec<(usize, Vec<Structure>)>,
    ) -> Result<Self, BasisError> {
        let mut reducers = Vec::new();
        for (k, ws) in &structures {
            let t = count * ws.len();
            let blocks: Vec<(Vec<String>, usize)> =
                unit.iter().map(|c| (c.clone(), t + MARGIN)).collect();
            reducers.push(Reducer::new(
                fp,
                &blocks,
                degree as u64 + FLAVOUR_SALT * *k as u64,
            )?);
        }
        let found = structures.iter().map(|_| Vec::new()).collect();
        Ok(Selection {
            model,
            fp,
            active,
            unit,
            degree,
            hermitian,
            count,
            structures,
            reducers,
            found,
            seen: BTreeSet::new(),
            sterile: Vec::new(),
        })
    }

    fn target(&self, i: usize) -> usize {
        self.count * self.structures[i].1.len()
    }

    fn complete(&self) -> bool {
        (0..self.structures.len()).all(|i| self.found[i].len() == self.target(i))
    }

    fn functional(&self, mono: &Monomial, w: &Structure) -> Result<LocalFunctional, BasisError> {
        let m = attach(self.model, self.active, mono, w)?;
        Ok(LocalFunctional::integrate(Density::from_monomials(
            self.model.fields(),
            [m],
        )?)?)
    }

    fn pieces(&self, f: &LocalFunctional) -> Result<Vec<(String, LocalFunctional)>, BasisError> {
        if self.hermitian {
            hermitian_pair(self.model, f)
        } else {
            Ok(vec![("monomial".into(), f.clone())])
        }
    }

    fn offer(&mut self, mono: &Monomial, i: usize, w: &Structure) -> Result<(), BasisError> {
        if self.found[i].len() == self.target(i) {
            return Ok(());
        }
        let f = self.functional(mono, w)?;
        if f.is_zero() {
            return Ok(());
        }
        let key = f.density().expression().to_canonical_string();
        if !self.seen.insert(key) {
            return Ok(());
        }
        self.seen
            .insert((-f.density().expression()).to_canonical_string());
        for (kind, g) in self.pieces(&f)? {
            if self.found[i].len() == self.target(i) {
                break;
            }
            if !g.is_zero() && self.reducers[i].offer(&g)? {
                self.found[i].push(BasisElement {
                    name: String::new(),
                    functional: g,
                    leg_class: self.unit[0].clone(),
                    classes: self.unit.clone(),
                    degree: self.degree,
                    kind,
                    origin: f.density().expression().to_string(),
                    flavour: self.active.then(|| w.clone()),
                });
            }
        }
        Ok(())
    }

    fn offer_all(&mut self, mono: &Monomial) -> Result<(), BasisError> {
        let structures = self.structures.clone();
        for (i, (_, ws)) in structures.iter().enumerate() {
            for w in ws {
                self.offer(mono, i, w)?;
            }
        }
        Ok(())
    }

    /// Stage 1 (with flavour): the candidates independent with a reference
    /// structure `w0` (self-conjugate if there is one), on the flavour-free rows.
    fn reference(&self, lead: &[String]) -> Result<Vec<Monomial>, BasisError> {
        let all: Vec<&Structure> = self
            .structures
            .iter()
            .flat_map(|(_, ws)| ws.iter())
            .collect();
        let w0 = all
            .iter()
            .find(|w| w.conjugate() == ***w)
            .copied()
            .unwrap_or(all[0])
            .clone();
        let blocks: Vec<(Vec<String>, usize)> = self
            .unit
            .iter()
            .map(|c| (c.clone(), self.count + MARGIN))
            .collect();
        let mut reducer = Reducer::new(self.fp, &blocks, self.degree as u64)?;
        let mut rests = Vec::new();
        let mut kept = 0;
        let mut seen = BTreeSet::new();
        candidates(self.model, lead, self.degree, &self.sterile, &mut |mono| {
            let f = self.functional(&mono, &w0)?;
            let key = f.density().expression().to_canonical_string();
            if f.is_zero() || !seen.insert(key) {
                return Ok(true);
            }
            seen.insert((-f.density().expression()).to_canonical_string());
            let mut n = 0;
            for (_, g) in self.pieces(&f)? {
                if !g.is_zero() && reducer.offer(&g)? {
                    n += 1;
                }
            }
            if n > 0 {
                rests.push(mono);
                kept += n;
                if kept >= self.count {
                    return Ok(false);
                }
            }
            Ok(true)
        })?;
        Ok(rests)
    }

    fn run(&mut self) -> Result<(), BasisError> {
        let lead = self.unit[0].clone();
        if self.active {
            for mono in self.reference(&lead)? {
                self.offer_all(&mono)?;
            }
        }
        if !self.complete() {
            let model = self.model;
            let degree = self.degree;
            let sterile = self.sterile.clone();
            candidates(model, &lead, degree, &sterile, &mut |mono| {
                self.offer_all(&mono)?;
                Ok(!self.complete())
            })?;
        }
        for i in 0..self.structures.len() {
            if self.found[i].len() != self.target(i) {
                return Err(BasisError::Incomplete {
                    class: lead,
                    degree: self.degree,
                    flavour_degree: self.structures[i].0,
                    found: self.found[i].len(),
                    target: self.target(i),
                });
            }
        }
        self.confirm()
    }

    /// The rank of every selected set on a second prime and an independent salt.
    fn confirm(&self) -> Result<(), BasisError> {
        let fp2 = self.fp.with_field(PrimeField::second())?;
        for (i, (k, ws)) in self.structures.iter().enumerate() {
            let t = self.count * ws.len();
            let blocks: Vec<(Vec<String>, usize)> =
                self.unit.iter().map(|c| (c.clone(), t + MARGIN)).collect();
            let funcs: Vec<LocalFunctional> =
                self.found[i].iter().map(|e| e.functional.clone()).collect();
            let salt = CONFIRM_SALT + self.degree as u64 + FLAVOUR_SALT * *k as u64;
            let r = span_rank(&fp2, &funcs, &blocks, salt)?;
            if r != funcs.len() {
                return Err(BasisError::Unconfirmed {
                    class: self.unit[0].clone(),
                    degree: self.degree,
                    first: funcs.len(),
                    second: r,
                });
            }
        }
        Ok(())
    }
}

fn prefix(ghost_number: i32) -> String {
    match ghost_number {
        -1 => "Y".into(),
        0 => "Q".into(),
        1 => "N".into(),
        2 => "K".into(),
        g => format!("G{g}_"),
    }
}

/// The basis of local monomials of ghost number `ghost_number` and dimension
/// `<= D_g`, four-dimensional, reduced exactly and confirmed (module
/// documentation). `hermitian` (default: ghost number 0) gives hermitian
/// monomials with real coefficients; `classes` restricts the leg classes (a
/// hermitian basis adds the conjugate classes); `order` bounds the flavour
/// structures.
///
/// # Errors
///
/// [`BasisError::Incomplete`], [`BasisError::Unconfirmed`],
/// [`BasisError::NotLegClasses`], and errors of the layers below.
pub fn operator_basis(
    model: &Model,
    ghost_number: i32,
    hermitian: Option<bool>,
    classes: Option<&[Vec<String>]>,
    fp: &Fingerprinter,
    order: u32,
) -> Result<OperatorBasis, BasisError> {
    let hermitian = hermitian.unwrap_or(ghost_number == 0);
    let bound = dimension_bound(model, ghost_number)?;
    let flavour = FlavourStructures::new(model, order)?;
    let all = leg_classes(model, ghost_number, Some(bound), true, None)?;
    let find = |c: &[String]| all.iter().find(|x| x.fields == c);
    let fields = model.fields();
    let pos = |c: &[String]| {
        c.iter()
            .map(|n| fields.order(n).unwrap_or(usize::MAX))
            .collect::<Vec<_>>()
    };
    let mut wanted: Vec<Vec<String>> = match classes {
        None => all.iter().map(|c| c.fields.clone()).collect(),
        Some(cs) => {
            let w: Vec<Vec<String>> = cs
                .iter()
                .map(|c| crate::classes::canonical(model, c))
                .collect();
            let missing: Vec<Vec<String>> =
                w.iter().filter(|c| find(c).is_none()).cloned().collect();
            if !missing.is_empty() {
                return Err(BasisError::NotLegClasses(ghost_number, missing));
            }
            w
        }
    };
    wanted.sort_by_key(|c| (c.len(), pos(c)));
    let mut units: Vec<Vec<Vec<String>>> = Vec::new();
    let mut seen: BTreeSet<Vec<String>> = BTreeSet::new();
    for c in wanted {
        if seen.contains(&c) {
            continue;
        }
        let mut unit = vec![c.clone()];
        if hermitian {
            let cbar = conjugate_fields(model, &c)?;
            if cbar != c {
                unit.push(cbar);
            }
            unit.sort_by_key(|x| pos(x));
        }
        seen.extend(unit.iter().cloned());
        units.push(unit);
    }
    let mut elements = Vec::new();
    let mut layout = Vec::new();
    let mut covered = Vec::new();
    for unit in units {
        let lead = unit[0].clone();
        let info: Vec<LegClass> = unit
            .iter()
            .map(|c| {
                find(c)
                    .cloned()
                    .ok_or_else(|| BasisError::NotLegClasses(ghost_number, vec![c.clone()]))
            })
            .collect::<Result<_, _>>()?;
        let structures = flavour.by_degree(&lead, Q::int(2 - lead.len() as i128))?;
        let multiplicity: usize = structures.iter().map(|(_, v)| v.len()).sum();
        for c in &unit {
            layout.push((
                c.clone(),
                info[0].n_structures() as usize * multiplicity * unit.len() + MARGIN,
            ));
        }
        for degree in 0..info[0].structures.len() {
            let count: u64 = if hermitian {
                info.iter().map(|c| c.structures[degree]).sum()
            } else {
                info[0].structures[degree]
            };
            if count == 0 || structures.is_empty() {
                continue;
            }
            let mut sel = Selection::new(
                model,
                fp,
                flavour.active(),
                unit.clone(),
                degree,
                hermitian,
                count as usize,
                structures.clone(),
            )?;
            sel.run()?;
            elements.extend(sel.found.into_iter().flatten());
        }
        covered.extend(info);
    }
    let p = prefix(ghost_number);
    let mut named = Vec::new();
    for (k, mut e) in elements.into_iter().enumerate() {
        e.functional = shift_gauge_sources(model, &e.functional)?;
        let suffix = match &e.flavour {
            Some(st) if st.degree() > 0 => format!("{{{st}}}"),
            _ => String::new(),
        };
        e.name = format!("{p}{}[{}]{suffix}", k + 1, e.leg_class.join(" "));
        named.push(e);
    }
    Ok(OperatorBasis {
        ghost_number,
        bound,
        hermitian,
        elements: named,
        classes: covered,
        layout,
        order,
    })
}

/// `Q`: ghost number 0, hermitian.
///
/// # Errors
///
/// As [`operator_basis`].
pub fn counterterm_basis(
    model: &Model,
    fp: &Fingerprinter,
    order: u32,
) -> Result<OperatorBasis, BasisError> {
    operator_basis(model, 0, None, None, fp, order)
}

/// `N`: ghost number 1, complex.
///
/// # Errors
///
/// As [`operator_basis`].
pub fn breaking_basis(
    model: &Model,
    fp: &Fingerprinter,
    order: u32,
) -> Result<OperatorBasis, BasisError> {
    operator_basis(model, 1, Some(false), None, fp, order)
}

/// The leg classes of a functional without antighost and auxiliary legs.
///
/// # Errors
///
/// From the functionals.
pub fn external_classes(
    model: &Model,
    f: &LocalFunctional,
) -> Result<Vec<Vec<String>>, BasisError> {
    let fields = model.fields();
    Ok(f.leg_classes(fields)?
        .into_iter()
        .filter(|c| {
            !c.iter().any(|n| {
                fields
                    .get(n)
                    .is_some_and(|i| matches!(i.kind, FieldKind::Antighost | FieldKind::Auxiliary))
            })
        })
        .collect())
}

// ------------------------------------------------------------------------------------------ continuation, singular basis

/// The d-dimensional continuation of a four-dimensional element: barred heads
/// kept in monomials with spinor lines, `gbar -> g` in bosonic monomials.
///
/// # Errors
///
/// From the vocabulary.
pub fn continuation(model: &Model, element: &BasisElement) -> Result<BasisElement, BasisError> {
    let fields = model.fields();
    let h = heads();
    let mut monos = Vec::new();
    for m in element.functional.density().monomials()? {
        let spinor = m.occurrences.iter().any(|o| {
            fields
                .get(&o.field)
                .is_some_and(|fi| fi.slots.iter().any(|s| s.space == Space::Spinor))
        });
        let coefficient = if spinor {
            m.coefficient.clone()
        } else {
            m.coefficient.replace_map(|view, _, out| {
                if let symbolica::atom::AtomView::Fun(fun) = view
                    && fun.get_symbol() == h.gbar
                    && fun.get_nargs() == 2
                {
                    let args: Vec<_> = fun.iter().collect();
                    **out = h.g.call((args[0], args[1]));
                }
            })
        };
        monos.push(Monomial {
            coefficient,
            occurrences: m.occurrences,
        });
    }
    Ok(BasisElement {
        functional: LocalFunctional::integrate(Density::from_monomials(fields, monos)?)?,
        kind: "continued".into(),
        origin: element.name.clone(),
        ..element.clone()
    })
}

/// The kinetic invariants of the classical action: `-1/4 F^2` per gauge
/// factor (`F2[<factor>]`) and the scalar kinetic term per scalar multiplet
/// (`DS2[<multiplet>]`), d-dimensional.
///
/// # Errors
///
/// From the action.
pub fn kinetic_invariants(model: &Model) -> Result<Vec<(String, LocalFunctional)>, BasisError> {
    let fields = model.fields();
    let act = |e: crate::action::ActionError| BasisError::Field(e.to_string());
    let mut out = Vec::new();
    for fac in model.group().factors() {
        let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
        let a = (!fac.is_abelian()).then(|| {
            fresh(&Space::Adjoint {
                factor: fac.name().to_owned(),
                dim: fac.dim_adjoint(),
            })
        });
        let fs =
            crate::action::field_strength(model, fac.name(), &mu, &nu, a.as_ref()).map_err(act)?;
        let k = fs
            .product(fields, &fs)?
            .scale(fields, &(Atom::num(-1) / Atom::num(4)))?;
        out.push((
            format!("F2[{}]", fac.name()),
            LocalFunctional::integrate(k)?,
        ));
    }
    let kin = crate::action::scalar_kinetic(model).map_err(act)?;
    for multiplet in &model.spec().scalars {
        let members: Vec<&str> = fields
            .iter()
            .filter(|f| f.multiplet.as_deref() == Some(multiplet.name.as_str()) && !f.is_source())
            .map(|f| f.name.as_str())
            .collect();
        let part: Vec<Monomial> = kin
            .density()
            .monomials()?
            .into_iter()
            .filter(|m| {
                m.occurrences
                    .iter()
                    .any(|o| members.contains(&o.field.as_str()))
            })
            .collect();
        let d = Density::from_monomials(fields, part)?;
        if !d.is_zero() {
            out.push((
                format!("DS2[{}]", multiplet.name),
                LocalFunctional::integrate(d)?,
            ));
        }
    }
    Ok(out)
}

/// The d-dimensional singular basis: the continuation of a four-dimensional
/// ghost-number-0 basis and the evanescent operators that can carry poles.
#[derive(Clone, Debug)]
pub struct SingularBasis {
    /// The continued elements (names of the four-dimensional basis).
    pub continued: Vec<BasisElement>,
    /// The evanescent elements `E<k>[<class>]{<flavour>}`.
    pub evanescent: Vec<BasisElement>,
}

impl SingularBasis {
    /// Continued, then evanescent elements.
    pub fn elements(&self) -> Vec<&BasisElement> {
        self.continued.iter().chain(&self.evanescent).collect()
    }
}

/// Rows per class of the singular selection: the d-dimensional element count
/// of the class (four-dimensional plus hatted split counts on the
/// one-generation form, times the flavour multiplicity) plus a margin, plus the
/// kinetic differences that may live there.
fn d_dimensional_rows(
    model: &Model,
    cls: &LegClass,
    multiplicity: usize,
) -> Result<usize, BasisError> {
    let free = one_generation(model)?;
    let degree = (cls.bound - cls.dimension).floor();
    let split = crate::classes::split_structure_counts(
        &free,
        &cls.fields,
        degree,
        &[],
        crate::classes::HATTED_RANK,
    )?;
    let n: u64 = split.iter().map(|(a, b)| a + b).sum();
    Ok(n as usize * multiplicity + 2 * MARGIN)
}

/// The one-generation form of a model (the model itself with one generation).
///
/// # Errors
///
/// From the model specification.
pub fn one_generation(model: &Model) -> Result<Model, BasisError> {
    let mut spec = model.spec().clone();
    spec.generations = crate::spec::Multiplicity::Number(1);
    Model::new(spec).map_err(|e| BasisError::Field(e.to_string()))
}

#[allow(clippy::too_many_arguments)]
fn offer_evanescent(
    model: &Model,
    flavour: &FlavourStructures,
    cls: &[String],
    degree: usize,
    origin: String,
    g: LocalFunctional,
    w: &Structure,
    reducer: &mut Reducer,
    found: &mut Vec<BasisElement>,
) -> Result<(), BasisError> {
    // stored in HATTED form: every monomial with a hatted object (equal by value,
    // `P(K) - K` would otherwise be "full minus barred")
    let g = LocalFunctional::integrate(g.density().evanescent(model.fields())?)?;
    if reducer.offer(&g)? {
        let st = flavour.active().then(|| w.clone());
        let suffix = match &st {
            Some(s) if s.degree() > 0 => format!("{{{s}}}"),
            _ => String::new(),
        };
        let classes = external_classes(model, &g)?;
        found.push(BasisElement {
            name: format!("E{}[{}]{suffix}", found.len() + 1, cls.join(" ")),
            functional: g,
            leg_class: cls.to_vec(),
            classes,
            degree,
            kind: "evanescent".into(),
            origin,
            flavour: st,
        });
    }
    Ok(())
}

/// The singular basis built on a four-dimensional ghost-number-0 basis
/// (evanescent elements stored in hatted form):
/// hatted-derivative candidates of every class of `basis` (with its flavour
/// structures, hermitian combinations for a hermitian basis), then `P(K) - K`
/// for the kinetic invariants (with trace structures); reduced by exact rank in
/// `D = 6` and `8` jointly (salt 7), in the oracle's candidate order; the rank
/// confirmed on the second prime.
///
/// # Errors
///
/// From the layers below, [`BasisError::Unconfirmed`].
pub fn singular_basis(model: &Model, basis: &OperatorBasis) -> Result<SingularBasis, BasisError> {
    let fields = model.fields();
    let continued = basis
        .elements
        .iter()
        .map(|e| continuation(model, e))
        .collect::<Result<Vec<_>, _>>()?;
    let flavour = FlavourStructures::new(model, basis.order)?;
    let fp6 = Fingerprinter::new(model, PrimeField::standard(), 6)?;
    let fp8 = Fingerprinter::new(model, PrimeField::standard(), 8)?;
    let mut layout = Vec::new();
    for c in &basis.classes {
        let mult = flavour.count(&c.fields, Q::int(2 - c.fields.len() as i128))? as usize;
        layout.push((c.fields.clone(), d_dimensional_rows(model, c, mult)?));
    }
    let mut reducer = Reducer::multi(&[&fp6, &fp8], &layout, 7)?;
    let mut found: Vec<BasisElement> = Vec::new();
    for cls in &basis.classes {
        let structures: Vec<Structure> = flavour
            .by_degree(&cls.fields, Q::int(2 - cls.fields.len() as i128))?
            .into_iter()
            .flat_map(|(_, ws)| ws)
            .collect();
        for degree in 0..cls.structures.len() {
            candidates_with(
                model,
                &cls.fields,
                degree,
                Hats::Derivatives,
                &[],
                &mut |mono| {
                    for w in &structures {
                        let m = attach(model, flavour.active(), &mono, w)?;
                        let f = LocalFunctional::integrate(Density::from_monomials(fields, [m])?)?;
                        if f.is_zero() {
                            continue;
                        }
                        let origin = f.density().expression().to_string();
                        let pieces = if basis.hermitian {
                            hermitian_pair(model, &f)?
                        } else {
                            vec![("monomial".into(), f)]
                        };
                        for (_, g) in pieces {
                            if !g.is_zero() {
                                offer_evanescent(
                                    model,
                                    &flavour,
                                    &cls.fields,
                                    degree,
                                    origin.clone(),
                                    g,
                                    w,
                                    &mut reducer,
                                    &mut found,
                                )?;
                            }
                        }
                    }
                    Ok(true)
                },
            )?;
        }
    }
    let space = if flavour.active() {
        let brst = crate::brst::Brst::new(model);
        let action = brst
            .action()
            .map_err(|e| BasisError::Field(e.to_string()))?
            .clone();
        Some(action)
    } else {
        None
    };
    for (name, k) in kinetic_invariants(model)? {
        let d = &k.density().physical(fields)? - k.density();
        let diff = LocalFunctional::integrate(d)?;
        if diff.is_zero() {
            continue;
        }
        let order = |c: &Vec<String>| {
            (
                c.len(),
                c.iter()
                    .map(|n| fields.order(n).unwrap_or(usize::MAX))
                    .collect::<Vec<_>>(),
            )
        };
        let lead = external_classes(model, &diff)?
            .into_iter()
            .map(|c| crate::classes::canonical(model, &c))
            .min_by_key(order)
            .expect("a class");
        let grade = match &space {
            Some(action) => {
                let ps = crate::params::ParameterSpace::new(model, action, &[])
                    .map_err(|e| BasisError::Field(e.to_string()))?;
                Q::from_rational(
                    &ps.grade(&diff)
                        .map_err(|e| BasisError::Field(e.to_string()))?
                        .0,
                )
            }
            None => Q::int(0),
        };
        for (_, ws) in flavour.by_degree(&lead, grade)? {
            for w in ws {
                let g = if w.degree() == 0 {
                    diff.clone()
                } else {
                    let trace = flavour_expression(model, &w, &[], &[])?;
                    LocalFunctional::integrate(diff.density().scale(fields, &trace)?)?
                };
                let origin = if w.degree() > 0 {
                    format!("P({name}) - {name} x {w}")
                } else {
                    format!("P({name}) - {name}")
                };
                offer_evanescent(
                    model,
                    &flavour,
                    &lead,
                    usize::MAX,
                    origin,
                    g,
                    &w,
                    &mut reducer,
                    &mut found,
                )?;
            }
        }
    }
    // the rank on the second prime with an independent salt
    let fp6b = fp6.with_field(PrimeField::second())?;
    let fp8b = fp8.with_field(PrimeField::second())?;
    let mut check = Reducer::multi(&[&fp6b, &fp8b], &layout, 7 + CONFIRM_SALT)?;
    let mut r = 0;
    for e in &found {
        r += usize::from(check.offer(&e.functional)?);
    }
    if r != found.len() {
        return Err(BasisError::Unconfirmed {
            class: vec!["evanescent".into()],
            degree: 0,
            first: found.len(),
            second: r,
        });
    }
    Ok(SingularBasis {
        continued,
        evanescent: found,
    })
}

// ------------------------------------------------------------------------------------------ all-order basis

/// Suffix of a sterile leg in a stable name.
pub const STERILE_MARK: &str = "~s";
/// Fingerprint dimensions of the hatted selection.
pub const ALL_ORDER_DIMENSIONS: [usize; 2] = [8, 10];

/// One element of an all-order basis (MODEL_REPRESENTATION 1.4, 2.1).
#[derive(Clone, Debug)]
pub struct AllOrderElement {
    /// `<class token>_<form><n>`.
    pub name: String,
    /// 12 hex digits: the oracle's digest when the names are pinned
    /// ([`AllOrderBasis::pin`]), else Rust's own content digest.
    pub digest: String,
    /// The operator (one-generation form, gauge sources shifted).
    pub functional: LocalFunctional,
    /// The class it was generated in.
    pub leg_class: Vec<String>,
    /// The classes of its unit.
    pub classes: Vec<Vec<String>>,
    /// Its sterile legs.
    pub sterile: Vec<String>,
    /// `b` (four-dimensional) or `e` (hatted).
    pub form: char,
    /// Momentum degree.
    pub degree: usize,
    /// `monomial`, `hermitian+`, `hermitian-`.
    pub kind: String,
    /// `self`, `pair` or `complex`.
    pub hermiticity: String,
    /// Legs with a flavour slot in the flavoured model (start legs first).
    pub flavour_legs: Vec<String>,
    /// The flavour structure (the canonical word) of an element of a flavoured
    /// basis ([`all_order_basis_at`] of a symbolic model; `1` for the trivial
    /// structure); `None` without flavour (absent from the manifest).
    pub flavour: Option<Structure>,
}

/// `<class>` of a stable name: the fields joined by `_`, sterile legs marked.
pub fn class_token(fields: &[String], sterile: &[String]) -> String {
    fields
        .iter()
        .map(|f| {
            if sterile.contains(f) {
                format!("{f}{STERILE_MARK}")
            } else {
                f.clone()
            }
        })
        .collect::<Vec<_>>()
        .join("_")
}

/// The forms of all-order elements a construction BUILDS. A form that is not built is absent from the basis; its
/// absence is no zero, and [`AllOrderBasis::targets`] says how many elements it would have.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BasisForms {
    /// Both: `b` (four-dimensional) and `e` (hatted).
    All,
    /// `b` only; the hatted elements are not built.
    Barred,
}

impl BasisForms {
    /// The spelling in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::All => "all",
            Self::Barred => "barred",
        }
    }

    /// Whether the form (`b` or `e`) is built.
    #[must_use]
    pub fn builds(self, form: char) -> bool {
        match self {
            Self::All => form == 'b' || form == 'e',
            Self::Barred => form == 'b',
        }
    }
}

/// The all-order basis of one ghost number.
#[derive(Clone, Debug)]
pub struct AllOrderBasis {
    /// Ghost number.
    pub ghost_number: i32,
    /// Hermitian (ghost number 0).
    pub hermitian: bool,
    /// The elements in the canonical order.
    pub elements: Vec<AllOrderElement>,
    /// True if names and digests are the oracle's ([`AllOrderBasis::pin`]).
    pub pinned: bool,
    /// The forms built ([`BasisForms`]).
    pub forms: BasisForms,
    /// Per (class token, form, degree) the number of elements the exact count of structures asks for
    /// ([`crate::classes::split_structure_counts`] times the flavour structures), of BOTH forms, whether built or not
    /// ([`AllOrderBasis::check_complete`]). Empty for a basis put together by hand.
    pub targets: BTreeMap<(String, char, usize), usize>,
}

/// The salt and samples of Rust's own content digest (D = 10, standard prime).
const DIGEST_SALT: u64 = 9091;
const DIGEST_SAMPLES: usize = 3;

fn class_key(model: &Model, c: &[String]) -> (usize, Vec<usize>) {
    (
        c.len(),
        c.iter()
            .map(|n| model.fields().order(n).unwrap_or(usize::MAX))
            .collect(),
    )
}

/// Exact values of a functional on fixed Rust samples of every class it lives
/// in (classes in canonical order), in the given fingerprinters: the key by
/// which elements are identified across implementations and the content of
/// Rust's digest.
///
/// # Errors
///
/// From the fingerprint engine.
pub fn value_key(
    model: &Model,
    fps: &[&Fingerprinter],
    f: &LocalFunctional,
    salt: u64,
) -> Result<Vec<u64>, BasisError> {
    let mut classes: Vec<Vec<String>> = external_classes(model, f)?
        .into_iter()
        .map(|c| crate::classes::canonical(model, &c))
        .collect();
    classes.sort_by_key(|c| class_key(model, c));
    let mut out = Vec::new();
    for c in &classes {
        out.push(u64::MAX - c.len() as u64);
        for n in c {
            out.push(model.fields().order(n).unwrap_or(usize::MAX) as u64);
        }
        for fp in fps {
            let s = fp.samples(c, DIGEST_SAMPLES, salt)?;
            out.extend(fp.functional(f, &s)?);
        }
    }
    Ok(out)
}

/// A stable 128-bit content hash (two FNV-1a streams), hex: Rust's own
/// digest (the oracle's sha256 digest hashes its numpy samples and is carried
/// over by [`AllOrderBasis::pin`], never recomputed).
fn content_hex(bytes: &[u8]) -> String {
    let mut a: u64 = 0xcbf2_9ce4_8422_2325;
    let mut b: u64 = 0x6c62_272e_07bb_0142;
    for x in bytes {
        a = (a ^ u64::from(*x)).wrapping_mul(0x0000_0100_0000_01b3);
        b = (b ^ u64::from(*x))
            .wrapping_mul(0x0000_0100_0000_01b3)
            .rotate_left(5);
    }
    format!("{a:016x}{b:016x}")
}

fn json_str(s: &str) -> String {
    let mut out = String::from("\"");
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if (c as u32) < 0x20 || (c as u32) > 0x7e => {
                out.push_str(&format!("\\u{:04x}", c as u32))
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_list(v: &[String]) -> String {
    format!(
        "[{}]",
        v.iter().map(|s| json_str(s)).collect::<Vec<_>>().join(",")
    )
}

impl AllOrderBasis {
    /// Number of elements.
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    /// True if empty.
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// The names in order.
    pub fn names(&self) -> Vec<String> {
        self.elements.iter().map(|e| e.name.clone()).collect()
    }

    /// The number of elements of a form by the exact count of structures ([`AllOrderBasis::targets`]), whether the
    /// form is built or not.
    #[must_use]
    pub fn counted(&self, form: char) -> usize {
        self.targets
            .iter()
            .filter(|((_, f, _), _)| *f == form)
            .map(|(_, n)| n)
            .sum()
    }

    /// The elements against the exact count of structures: every form that is built has exactly the counted number of
    /// elements per class token and degree, under names used once; no element has a form that is not built.
    ///
    /// # Errors
    ///
    /// [`BasisError::NotTheCount`]; [`BasisError::NameTwice`].
    pub fn check_complete(&self) -> Result<(), BasisError> {
        let mut have: BTreeMap<(String, char, usize), usize> = BTreeMap::new();
        let mut names: BTreeSet<&str> = BTreeSet::new();
        for e in &self.elements {
            *have
                .entry((class_token(&e.leg_class, &e.sterile), e.form, e.degree))
                .or_insert(0) += 1;
            if !names.insert(&e.name) {
                return Err(BasisError::NameTwice(e.name.clone()));
            }
        }
        let keys: BTreeSet<&(String, char, usize)> = have.keys().chain(self.targets.keys()).collect();
        for k in keys {
            let found = have.get(k).copied().unwrap_or(0);
            let target = if self.forms.builds(k.1) {
                self.targets.get(k).copied().unwrap_or(0)
            } else {
                0
            };
            if found != target {
                return Err(BasisError::NotTheCount {
                    token: k.0.clone(),
                    form: k.1,
                    degree: k.2,
                    forms: self.forms.as_str(),
                    found,
                    target,
                });
            }
        }
        Ok(())
    }

    /// The text whose sha256 is the manifest hash: the records (name, digest,
    /// class, sterile, form, degree, kind, hermiticity, flavour legs) in order,
    /// as the oracle writes them (`json.dumps(sort_keys=True,
    /// separators=(",", ":"))`); an element of a flavoured basis adds its
    /// structure (`"flavour"`, the print form of the word), absent otherwise.
    pub fn manifest_text(&self) -> String {
        let records: Vec<String> = self
            .elements
            .iter()
            .map(|e| {
                let flavour = match &e.flavour {
                    Some(s) => format!("\"flavour\":{},", json_str(&s.to_string())),
                    None => String::new(),
                };
                format!(
                    "{{\"class\":{},\"degree\":{},\"digest\":{},{flavour}\"flavour_legs\":{},\"form\":{},\"hermiticity\":{},\"kind\":{},\"name\":{},\"sterile\":{}}}",
                    json_list(&e.leg_class),
                    e.degree,
                    json_str(&e.digest),
                    json_list(&e.flavour_legs),
                    json_str(&e.form.to_string()),
                    json_str(&e.hermiticity),
                    json_str(&e.kind),
                    json_str(&e.name),
                    json_list(&e.sterile)
                )
            })
            .collect();
        format!("[{}]", records.join(","))
    }

    fn sort(&mut self, model: &Model) {
        let n_of = |e: &AllOrderElement| -> usize {
            e.name
                .rsplit_once('_')
                .and_then(|(_, t)| t[1..].parse().ok())
                .unwrap_or(0)
        };
        self.elements.sort_by_key(|e| {
            (
                class_key(model, &e.leg_class),
                class_key(model, &e.sterile),
                e.degree,
                usize::from(e.form == 'e'),
                n_of(e),
            )
        });
    }

    /// Re-pins names and digests to the oracle's: every element is identified
    /// with the oracle element of equal value (exact fingerprints on fixed
    /// samples in `D = 6, 8, 10` on two primes), takes its name and digest, and
    /// the elements are put in the canonical order. Refuses an element without
    /// an equal oracle element, or a name of another class or form.
    ///
    /// # Errors
    ///
    /// [`BasisError::NotInSpan`] with the index of the first element without a match.
    pub fn pin(
        &mut self,
        model: &Model,
        oracle: &[(String, String, LocalFunctional)],
    ) -> Result<(), BasisError> {
        let mut table: std::collections::HashMap<Vec<u64>, usize> =
            std::collections::HashMap::new();
        let primes = [PrimeField::standard(), PrimeField::second()];
        let fps: Vec<Fingerprinter> = primes
            .iter()
            .flat_map(|p| [6, 8, 10].map(|d| Fingerprinter::new(model, p.clone(), d)))
            .collect::<Result<_, _>>()?;
        let refs: Vec<&Fingerprinter> = fps.iter().collect();
        for (k, (_, _, f)) in oracle.iter().enumerate() {
            table.insert(value_key(model, &refs, f, 0x9192)?, k);
        }
        for (i, e) in self.elements.iter_mut().enumerate() {
            let key = value_key(model, &refs, &e.functional, 0x9192)?;
            let k = *table.get(&key).ok_or(BasisError::NotInSpan(i))?;
            let (name, digest, _) = &oracle[k];
            let token = format!("{}_{}", class_token(&e.leg_class, &e.sterile), e.form);
            if !name.starts_with(&token) || !name[token.len()..].chars().all(|c| c.is_ascii_digit())
            {
                return Err(BasisError::NotInSpan(i));
            }
            e.name = name.clone();
            e.digest = digest.clone();
        }
        self.sort(model);
        self.pinned = true;
        Ok(())
    }
}

/// The all-order basis `B_g` (MODEL_REPRESENTATION 1): per unit of classes (a
/// class and, at ghost number 0, its conjugate), per sterile variant (ghost
/// number 1: physical, then one per fermion leg) and per degree, the
/// four-dimensional elements (form `b`: the selection of [`operator_basis`],
/// same candidates, rows and salts, `D = 4`) and the hatted ones (form `e`:
/// candidates with hatted derivatives and field components and the sterile
/// legs, reduced in `D = 8` and `10` jointly, salt `degree + 101`), each
/// selection stopping at the split count and refusing by name if the
/// candidates are exhausted first; the hatted rank confirmed on the second
/// prime. Operators on the one-generation form of the model. Names
/// `<class>_<form><n>` with `n` the rank in (class token, form) under (degree,
/// Rust's content digest); [`AllOrderBasis::pin`] replaces them by the oracle's.
///
/// For a model with a SYMBOLIC multiplicity the flavoured basis of a loop order
/// is [`all_order_basis_at`]; this function keeps the one-generation form.
///
/// # Errors
///
/// [`BasisError::Incomplete`], [`BasisError::Unconfirmed`] and the layers below.
pub fn all_order_basis(model: &Model, ghost_number: i32) -> Result<AllOrderBasis, BasisError> {
    let free = one_generation(model)?;
    all_order_core(&free, model, ghost_number, None, None, BasisForms::All)
}

/// The all-order basis of ghost number `ghost_number` at loop order `order`.
///
/// * A model with a numeric multiplicity: [`all_order_basis`] (the order has no
///   effect without flavour; the one-family basis is unchanged byte for byte).
/// * A model with a SYMBOLIC multiplicity (`sm_ng`, sampled at `M`): the native
///   flavoured all-order basis, on the model's OWN field table (the flavour
///   slot last on every flavoured field) and its own class enumeration: per
///   unit, sterile variant and degree, every candidate monomial (fresh flavour
///   slots, unprojected) times the tensor of every flavour structure
///   ([`crate::flavour::FlavourStructures::by_degree`] of the unit's lead class
///   at loop order `order`, grade `2 - n`; a structure is a canonical flavour
///   word: chains and traces), then BOTH hermitian pieces (ghost number 0),
///   EACH offered to the exact rank reducer of its flavour degree (barred: the
///   selection of [`operator_basis`] in `D = 4`; hatted: `D = 8, 10` jointly,
///   salt `degree + 101 + 1000 k`), each stopping at the one-generation split
///   count of the unit times the number of structures of the flavour degree,
///   refusing by name ([`BasisError::Incomplete`]) when the candidates are
///   exhausted first and confirming every rank on the second prime and an
///   independent salt; THEN the gauge-source shift ([`shift_gauge_sources`])
///   once per kept element. Every element records its structure
///   ([`AllOrderElement::flavour`]). Names `<class>_<form><n>` as above.
///
/// # Errors
///
/// As [`all_order_basis`]; the flavour layer's refusals (a structure the
/// sampling size does not separate, a rank deficit of the structures).
pub fn all_order_basis_at(
    model: &Model,
    ghost_number: i32,
    order: u32,
) -> Result<AllOrderBasis, BasisError> {
    all_order_basis_on(model, ghost_number, order, None)
}

/// [`all_order_basis_at`] restricted to the units of the given classes (a unit
/// is kept when one of its classes is listed; fields in any order). A
/// restricted basis is a PART of the basis (for tests and cost measurements):
/// its elements are those of the full basis on these units, named within the
/// part. `None`: every unit.
///
/// # Errors
///
/// As [`all_order_basis_at`].
pub fn all_order_basis_on(
    model: &Model,
    ghost_number: i32,
    order: u32,
    only: Option<&[Vec<String>]>,
) -> Result<AllOrderBasis, BasisError> {
    all_order_basis_forms(model, ghost_number, order, only, BasisForms::All)
}

/// [`all_order_basis_on`] with the forms to build ([`BasisForms`]). The barred elements of `Barred` are those of
/// `All`, with the same names, digests and functionals: their candidates, rows and salts use nothing of the hatted
/// ones, and names are given per class token and form.
///
/// # Errors
///
/// As [`all_order_basis_at`].
pub fn all_order_basis_forms(
    model: &Model,
    ghost_number: i32,
    order: u32,
    only: Option<&[Vec<String>]>,
    forms: BasisForms,
) -> Result<AllOrderBasis, BasisError> {
    if !model.is_symbolic() {
        let free = one_generation(model)?;
        return all_order_core(&free, model, ghost_number, None, only, forms);
    }
    let flavour = FlavourStructures::new(model, order)?;
    all_order_core(model, model, ghost_number, Some(&flavour), only, forms)
}

/// The construction of the all-order basis on the field table of `table`
/// (the one-generation form, or a symbolic model itself), the flavour legs
/// read from `roles`, with the flavour structures of `flavour` (`None`: no
/// flavour, the trivial structure only; then every step is the one-generation
/// construction of [`all_order_basis`]), building the `forms` asked for.
fn all_order_core(
    table: &Model,
    roles: &Model,
    ghost_number: i32,
    flavour: Option<&FlavourStructures>,
    only: Option<&[Vec<String>]>,
    forms: BasisForms,
) -> Result<AllOrderBasis, BasisError> {
    let fields = table.fields();
    let active = flavour.is_some_and(FlavourStructures::active);
    // the one-generation form counts the structures of a class (times the flavour structures)
    let counted = if flavour.is_some() {
        one_generation(table)?
    } else {
        table.clone()
    };
    let hermitian = ghost_number == 0;
    let bound = dimension_bound(table, ghost_number)?;
    let mut variants: Vec<(Vec<String>, Vec<Vec<String>>)> = Vec::new();
    for (c, v) in crate::classes::all_order_classes(table, ghost_number)? {
        match variants.iter_mut().find(|(x, _)| *x == c) {
            Some((_, vs)) => vs.push(v),
            None => variants.push((c, vec![v])),
        }
    }
    let pos = |c: &[String]| {
        c.iter()
            .map(|n| fields.order(n).unwrap_or(usize::MAX))
            .collect::<Vec<_>>()
    };
    let wanted: Option<BTreeSet<Vec<String>>> = only.map(|cs| {
        cs.iter()
            .map(|c| crate::classes::canonical(table, c))
            .collect()
    });
    let mut units: Vec<Vec<Vec<String>>> = Vec::new();
    let mut seen: BTreeSet<Vec<String>> = BTreeSet::new();
    for (c, _) in &variants {
        if seen.contains(c) {
            continue;
        }
        let mut unit = vec![c.clone()];
        if hermitian {
            let cbar = conjugate_fields(table, c)?;
            if cbar != *c {
                unit.push(cbar);
            }
            unit.sort_by_key(|x| pos(x));
        }
        seen.extend(unit.iter().cloned());
        if let Some(w) = &wanted
            && !unit
                .iter()
                .any(|c| w.contains(&crate::classes::canonical(table, c)))
        {
            continue;
        }
        units.push(unit);
    }
    let fp4 = Fingerprinter::new(table, PrimeField::standard(), 4)?;
    let fpd: Vec<Fingerprinter> = ALL_ORDER_DIMENSIONS
        .iter()
        .map(|d| Fingerprinter::new(table, PrimeField::standard(), *d))
        .collect::<Result<_, _>>()?;
    let fpd2: Vec<Fingerprinter> = fpd
        .iter()
        .map(|f| f.with_field(PrimeField::second()))
        .collect::<Result<_, _>>()?;
    let refs: Vec<&Fingerprinter> = fpd.iter().collect();
    let refs2: Vec<&Fingerprinter> = fpd2.iter().collect();
    let trivial = vec![(0usize, vec![Structure::default()])];
    let hatted = forms.builds('e');
    let mut targets: BTreeMap<(String, char, usize), usize> = BTreeMap::new();
    let mut raw: Vec<AllOrderElement> = Vec::new();
    for unit in &units {
        let lead = unit[0].clone();
        let dim_lead = lead.iter().fold(Q::int(0), |acc, n| {
            acc + Q::from_rational(&fields.get(n).expect("a field").dimension)
        });
        let max_degree = (bound - dim_lead).floor();
        let kinds = if !hermitian {
            "complex"
        } else if unit.len() == 1 {
            "self"
        } else {
            "pair"
        };
        let flegs = {
            let roles: Vec<(Option<Role>, &String)> =
                lead.iter().map(|n| (flavour_role(roles, n), n)).collect();
            let mut v: Vec<String> = roles
                .iter()
                .filter(|(r, _)| *r == Some(Role::Start))
                .map(|(_, n)| (*n).clone())
                .collect();
            v.extend(
                roles
                    .iter()
                    .filter(|(r, _)| *r == Some(Role::End))
                    .map(|(_, n)| (*n).clone()),
            );
            v
        };
        // the flavour structures of the unit (the conjugate class carries the conjugate
        // structures, which the hermitian pieces of each candidate reach)
        let structures: Vec<(usize, Vec<Structure>)> = match flavour {
            Some(fs) => fs.by_degree(&lead, Q::int(2 - lead.len() as i128))?,
            None => trivial.clone(),
        };
        if structures.is_empty() {
            // no flavour structure of the unit within the order's weight bound: no element
            continue;
        }
        let vs: Vec<Vec<String>> = variants
            .iter()
            .find(|(c, _)| *c == lead)
            .map(|(_, v)| v.clone())
            .unwrap_or_else(|| vec![Vec::new()]);
        for degree in 0..=(max_degree.max(-1)) {
            let degree = degree as usize;
            let mut counts: Vec<(Vec<String>, u64, u64)> = Vec::new();
            for v in &vs {
                let (mut n4, mut nh) = (0, 0);
                for c in unit {
                    let split = crate::classes::split_structure_counts(
                        &counted,
                        c,
                        max_degree,
                        v,
                        crate::classes::HATTED_RANK,
                    )?;
                    n4 += split[degree].0;
                    nh += split[degree].1;
                }
                counts.push((v.clone(), n4, nh));
            }
            // the counted elements of BOTH forms, whether built or not
            let words: usize = structures.iter().map(|(_, ws)| ws.len()).sum();
            for (v, n4, nh) in &counts {
                for (form, n) in [('b', *n4), ('e', *nh)] {
                    if n > 0 {
                        *targets
                            .entry((class_token(&lead, v), form, degree))
                            .or_insert(0) += n as usize * words;
                    }
                }
            }
            let total_e: u64 = if hatted {
                counts.iter().map(|c| c.2).sum()
            } else {
                0
            };
            // one hatted reducer per flavour degree (one without flavour: the salt `degree + 101`)
            let mut reducers: Vec<Option<Reducer>> = Vec::new();
            for (k, ws) in &structures {
                let blocks: Vec<(Vec<String>, usize)> = unit
                    .iter()
                    .map(|c| (c.clone(), total_e as usize * ws.len() + MARGIN))
                    .collect();
                reducers.push(if total_e > 0 {
                    Some(Reducer::multi(
                        &refs,
                        &blocks,
                        degree as u64 + 101 + FLAVOUR_SALT * *k as u64,
                    )?)
                } else {
                    None
                });
            }
            for (v, n4, nh) in counts {
                if n4 > 0 {
                    let mut sel = Selection::new(
                        table,
                        &fp4,
                        active,
                        unit.clone(),
                        degree,
                        hermitian,
                        n4 as usize,
                        structures.clone(),
                    )?;
                    sel.sterile = v.clone();
                    sel.run()?;
                    for e in sel.found.into_iter().flatten() {
                        raw.push(AllOrderElement {
                            name: String::new(),
                            digest: String::new(),
                            functional: e.functional,
                            leg_class: lead.clone(),
                            classes: unit.clone(),
                            sterile: v.clone(),
                            form: 'b',
                            degree,
                            kind: e.kind,
                            hermiticity: kinds.into(),
                            flavour_legs: flegs.clone(),
                            flavour: e.flavour,
                        });
                    }
                }
                if hatted && nh > 0 {
                    for ((k, ws), red) in structures.iter().zip(reducers.iter_mut()) {
                        let red = red.as_mut().expect("a reducer");
                        let mut found: Vec<AllOrderElement> = Vec::new();
                        let target = nh as usize * ws.len();
                        candidates_with(table, &lead, degree, Hats::Fields, &v, &mut |mono| {
                            for w in ws {
                                if found.len() >= target {
                                    break;
                                }
                                let m = attach(table, active, &mono, w)?;
                                let f = LocalFunctional::integrate(Density::from_monomials(
                                    fields,
                                    [m],
                                )?)?;
                                if f.is_zero() {
                                    continue;
                                }
                                let pieces = if hermitian {
                                    hermitian_pair(table, &f)?
                                } else {
                                    vec![("monomial".into(), f)]
                                };
                                for (kind, g) in pieces {
                                    if found.len() < target && !g.is_zero() && red.offer(&g)? {
                                        found.push(AllOrderElement {
                                            name: String::new(),
                                            digest: String::new(),
                                            functional: g,
                                            leg_class: lead.clone(),
                                            classes: unit.clone(),
                                            sterile: v.clone(),
                                            form: 'e',
                                            degree,
                                            kind,
                                            hermiticity: kinds.into(),
                                            flavour_legs: flegs.clone(),
                                            flavour: active.then(|| w.clone()),
                                        });
                                    }
                                }
                            }
                            Ok(found.len() < target)
                        })?;
                        if found.len() != target {
                            return Err(BasisError::Incomplete {
                                class: lead.clone(),
                                degree,
                                flavour_degree: *k,
                                found: found.len(),
                                target,
                            });
                        }
                        // the hatted rank on the second prime, independent salt
                        let blocks2: Vec<(Vec<String>, usize)> = unit
                            .iter()
                            .map(|c| (c.clone(), target + MARGIN))
                            .collect();
                        let mut check = Reducer::multi(
                            &refs2,
                            &blocks2,
                            degree as u64 + 303 + FLAVOUR_SALT * *k as u64,
                        )?;
                        let mut r = 0;
                        for e in &found {
                            r += usize::from(check.offer(&e.functional)?);
                        }
                        if r != target {
                            return Err(BasisError::Unconfirmed {
                                class: lead.clone(),
                                degree,
                                first: target,
                                second: r,
                            });
                        }
                        raw.extend(found);
                    }
                }
            }
        }
    }
    // shift the sources (once per kept element), Rust digests, names by (degree, digest)
    // within (token, form)
    let fp10 = Fingerprinter::new(table, PrimeField::standard(), 10)?;
    let mut items = Vec::new();
    for mut e in raw {
        e.functional = shift_gauge_sources(table, &e.functional)?;
        let key = value_key(table, &[&fp10], &e.functional, DIGEST_SALT)?;
        let bytes: Vec<u8> = key.iter().flat_map(|x| x.to_le_bytes()).collect();
        e.digest = content_hex(&bytes)[..12].to_owned();
        items.push(e);
    }
    let mut groups: Vec<((String, char), Vec<AllOrderElement>)> = Vec::new();
    for e in items {
        let k = (class_token(&e.leg_class, &e.sterile), e.form);
        match groups.iter_mut().find(|(x, _)| *x == k) {
            Some((_, v)) => v.push(e),
            None => groups.push((k, vec![e])),
        }
    }
    let mut elements = Vec::new();
    for ((token, form), mut v) in groups {
        v.sort_by(|a, b| (a.degree, &a.digest).cmp(&(b.degree, &b.digest)));
        for (n, mut e) in v.into_iter().enumerate() {
            e.name = format!("{token}_{form}{}", n + 1);
            elements.push(e);
        }
    }
    let mut basis = AllOrderBasis {
        ghost_number,
        hermitian,
        elements,
        pinned: false,
        forms,
        targets,
    };
    basis.sort(table);
    Ok(basis)
}
