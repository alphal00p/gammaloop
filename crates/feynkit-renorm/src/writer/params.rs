//! The internal-parameter form of the writer (port of the oracle's
//! `_ParameterForm`, `output.py`; MODEL_REPRESENTATION 2).
//!
//! Every counterterm and insertion entry of loop order `l >= 1` is written on the all-order operator basis:
//! per key `(r, e)` (after `d = 4 - 2 eps` is re-expanded, in loop-factor units, the writer's substitutions
//! applied) its exact coordinates on the basis of its ghost number are internal parameters, one per
//! (element, piece, monomial of the input couplings), named by the one naming function
//! [`super::model_names`] (`deltaS2__B_B_b2__pole1__gp2_yu2`), with the sum over the monomials and, per
//! coupling-order class with several monomials, the class sum; the entry is replaced by `(16 pi^2)^-l
//! sum_pivots P_pivot (Q_pivot + sum R Q)` (the minimal form with named parameters as couplings,
//! [`ParamForm`]'s `functional`) restricted to its own classes; every parameter's meaning is written in
//! `extensions.hepkit_renorm.parameters`. `b_d` entries have no parameters of their own: they are `b_d` of
//! the parametrised source (checked to be `b_d` of the stored source, key by key). The coordinates are exact
//! (Gaussian rationals reconstructed over several primes) and the identity "coefficient = sum of its
//! coordinates times the elements" is checked by the exact zero test in `D = 4, 6, 8, 10`.
//!
//! Not ported: several generations (flavour coefficient matrices and flavour
//! invariants: refused by name), `basis_rules = "complete"`, named constants,
//! the oracle's stable printing of the basis definitions (written as this
//! crate's canonical density strings in the oracle's namespaces; `origin` not
//! written: the Rust basis has none).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Arc;

use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::domains::rational::Rational;
use symbolica::symbol;

use super::{
    SymKind, SymRecord, WriterError, WriterOptions, entry_error, factors_of, laurent, orders_of,
    scalar_string, substitute, terms_of,
};
use crate::{
    bases::{AllOrderBasis, AllOrderElement, all_order_basis, external_classes},
    brst::Brst,
    exact::{ExactError, PrimeField, PrimeSequence, reconstruct_rationals_over},
    fields::{Chirality, FieldKind, Space},
    fingerprint::{FingerprintError, Fingerprinter, ISign},
    functional::{Density, LocalFunctional, Monomial, Occurrence, heads, label},
    spec::Model,
    store::{Bookkeeping, LaurentKey, OrderStore, Role, StoreEntry, json::Json, to_oracle_text},
};

/// The dimensions of the exact zero test of a decomposition.
const CHECK_DIMENSIONS: [usize; 4] = [4, 6, 8, 10];

/// What the parameter form needs of the writer.
pub(super) struct Ctx<'a> {
    pub model: &'a Model,
    pub store: &'a OrderStore,
    pub table: &'a HashMap<Symbol, SymRecord>,
    pub subs: &'a [(Atom, Atom)],
}

/// A coupling-order class: sorted `(order, power)`.
type Kappa = Vec<(String, i64)>;

/// A monomial of the input couplings: (UFO name, power), in the order of
/// [`super::model_names::MONOMIAL_ORDER`].
type MonoKey = Vec<(String, i64)>;

/// Coordinates of one key: `(alpha, monomial) -> (exact number, monomial)`.
type Parts = BTreeMap<(String, MonoKey), (Atom, Atom)>;

/// The monomial key of a scalar (a product of powers of parameter symbols).
fn mono_key(scalar: AtomView, table: &HashMap<Symbol, SymRecord>) -> MonoKey {
    let mut out: BTreeMap<String, i64> = BTreeMap::new();
    for fa in factors_of(scalar) {
        let (base, n) = match fa {
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                (b, e.to_canonical_string().parse::<i64>().unwrap_or(1))
            }
            v => (v, 1),
        };
        if let AtomView::Var(v) = base {
            let name = table.get(&v.get_symbol()).map_or_else(
                || v.get_symbol().get_stripped_name().to_owned(),
                |r| r.ufo.clone(),
            );
            *out.entry(name).or_insert(0) += n;
        }
    }
    let rank = |n: &str| {
        super::model_names::MONOMIAL_ORDER
            .iter()
            .position(|(m, _)| *m == n)
            .unwrap_or(usize::MAX)
    };
    let mut v: MonoKey = out.into_iter().filter(|(_, p)| *p != 0).collect();
    v.sort_by(|a, b| rank(&a.0).cmp(&rank(&b.0)).then(a.0.cmp(&b.0)));
    v
}

/// The writer's group-zero decision of a value over its open group labels, as [`ParamForm::living`]
/// receives it (in every field of [`crate::exact::decision_fields`]).
pub(super) type GroupZero<'a> = dyn Fn(&str, &Atom, &[Atom]) -> Result<bool, WriterError> + 'a;

/// Registers a part (its key: the coefficient parameter's name; its value) as a candidate BEFORE any part is decided
/// (the writer's certificate).
pub(super) type Register<'a> = dyn Fn(&str, &Atom) + 'a;

/// The parameter form of one writer run.
pub(super) struct ParamForm {
    bases: BTreeMap<i32, Arc<AllOrderBasis>>,
    /// Records of the declared parameters, in declaration order.
    pub records: Vec<Json>,
    names: BTreeSet<String>,
    /// Reverse-map entries `(name, (kind, reference))`.
    pub reverse: Vec<(String, (String, String))>,
    /// Writer symbols of the parameters (added to the writer's table).
    pub symbols: Vec<(Symbol, SymRecord)>,
    alpha: HashMap<Symbol, String>,
    values: Vec<(Symbol, i64)>,
    value_of: HashMap<Symbol, Atom>,
    uses: BTreeMap<String, Vec<String>>,
    /// The meaning table `extensions.hepkit_renorm.parameters` (name -> record), in
    /// declaration order.
    pub meanings: Vec<(String, Json)>,
    /// The sum parameters of the simple poles of `deltaS<l>`: (loop order, element, name).
    simple_poles: Vec<(u32, String, String)>,
    /// The object of every parametrised entry (`C`, `E`, `hD`, `Sq`, `bd`).
    pub objects: HashMap<String, String>,
    ghosts: BTreeSet<i32>,
    done: HashMap<String, Option<StoreEntry>>,
    expanded: HashMap<String, BTreeMap<LaurentKey, LocalFunctional>>,
}

fn ns(name: &str) -> Symbol {
    symbol!(format!("feynkit_renorm_writer::{name}"))
}

fn key_token(key: LaurentKey) -> String {
    let (r, e) = key;
    let eps = if e == 0 {
        "e0".to_owned()
    } else if e < 0 {
        format!("em{}", -e)
    } else {
        format!("ep{e}")
    };
    if r > 0 { format!("t{r}{eps}") } else { eps }
}

fn random_value(name: &str) -> i64 {
    let d = Sha256::digest(name.as_bytes());
    2 + i64::from(u32::from_le_bytes([d[0], d[1], d[2], 0]))
}

fn sorted_class(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

/// The loop factor `(16 pi^2)^power`.
fn loop_factor(power: i64) -> Atom {
    (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2))).pow(Atom::num(power))
}

/// `{(r, e): C}` with `d = 4 - 2 eps` re-expanded into the keys (the oracle's
/// `_reexpanded`); vanishing keys dropped.
fn reexpanded(
    model: &Model,
    laurent_in: &BTreeMap<LaurentKey, LocalFunctional>,
) -> Result<BTreeMap<LaurentKey, LocalFunctional>, WriterError> {
    let h = heads();
    let e = super::eps();
    let mut acc: BTreeMap<LaurentKey, Atom> = BTreeMap::new();
    for (&(r, k0), f) in laurent_in {
        let expr = f.density().expression();
        let parts: BTreeMap<i64, Atom> = if expr.contains_symbol(h.d) {
            let rep = expr
                .replace(Atom::var(h.d).to_pattern())
                .with((Atom::num(4) - Atom::num(2) * Atom::var(e)).to_pattern());
            laurent(&rep)
        } else {
            BTreeMap::from([(0, expr.clone())])
        };
        for (k, c) in parts {
            let key = (r, k0 + k as i32);
            let slot = acc.entry(key).or_default();
            *slot = &*slot + &c;
        }
    }
    let mut out = BTreeMap::new();
    for (key, expr) in acc {
        let f =
            LocalFunctional::integrate(Density::from_expression(model.fields(), &expr.expand())?)?;
        if !f.is_zero() {
            out.insert(key, f);
        }
    }
    Ok(out)
}

/// A functional times a scalar, the writer's substitutions applied.
fn scaled(
    model: &Model,
    f: &LocalFunctional,
    scale: &Atom,
    subs: &[(Atom, Atom)],
) -> Result<LocalFunctional, WriterError> {
    let expr = substitute(&(f.density().expression() * scale), subs);
    Ok(LocalFunctional::integrate(Density::from_expression(
        model.fields(),
        &expr,
    )?)?)
}

/// The monomials of `f` whose field multiset is one of `classes`.
fn on_classes(
    model: &Model,
    f: &LocalFunctional,
    classes: &BTreeSet<Vec<String>>,
) -> Result<LocalFunctional, WriterError> {
    let keep: Vec<Monomial> = f
        .density()
        .monomials()?
        .into_iter()
        .filter(|m| {
            let mut fs: Vec<String> = m.occurrences.iter().map(|o| o.field.clone()).collect();
            fs.sort();
            classes.contains(&fs)
        })
        .collect();
    Ok(LocalFunctional::integrate(Density::from_monomials(
        model.fields(),
        keep,
    )?)?)
}

fn class_set(model: &Model, f: &LocalFunctional) -> Result<BTreeSet<Vec<String>>, WriterError> {
    Ok(f.leg_classes(model.fields())?
        .iter()
        .map(|c| sorted_class(c))
        .collect())
}

impl ParamForm {
    pub(super) fn new(model: &Model, options: &WriterOptions) -> Result<Self, WriterError> {
        model.refuse_flavour_trace(
            "writer::params (the internal-parameter form)",
            "coefficient parameters per generation component",
        )?;
        if !model.flavour_matrices().is_empty() || model.generations() > 1 {
            return Err(WriterError::Unsupported(
                "the internal-parameter form of a model with several generations (flavour coefficient matrices); \
                 write it with coefficient_parameters = false"
                    .into(),
            ));
        }
        Ok(Self {
            bases: options.bases.clone().unwrap_or_default(),
            records: Vec::new(),
            names: BTreeSet::new(),
            reverse: Vec::new(),
            symbols: Vec::new(),
            alpha: HashMap::new(),
            values: Vec::new(),
            value_of: HashMap::new(),
            uses: BTreeMap::new(),
            meanings: Vec::new(),
            simple_poles: Vec::new(),
            objects: HashMap::new(),
            ghosts: BTreeSet::from([0]),
            done: HashMap::new(),
            expanded: HashMap::new(),
        })
    }

    fn basis(&mut self, model: &Model, ghost: i32) -> Result<Arc<AllOrderBasis>, WriterError> {
        if let std::collections::btree_map::Entry::Vacant(slot) = self.bases.entry(ghost) {
            let b = all_order_basis(model, ghost).map_err(|e| {
                WriterError::Unsupported(format!(
                    "the all-order basis of ghost number {ghost}: {e}"
                ))
            })?;
            slot.insert(Arc::new(b));
        }
        Ok(self.bases[&ghost].clone())
    }

    fn object_of(ctx: &Ctx, entry: &StoreEntry) -> Result<&'static str, WriterError> {
        let names: BTreeSet<&str> = ctx
            .store
            .entries()
            .iter()
            .map(|e| e.name.as_str())
            .collect();
        Ok(match (entry.role, entry.bookkeeping) {
            (Role::Breaking, _)
                if entry.name.starts_with("bd_") && names.contains(&entry.name[3..]) =>
            {
                "bd"
            }
            (Role::CtSingular | Role::CtFinite, Bookkeeping::Common) => "C",
            (Role::CtFinite, Bookkeeping::B) => "E",
            (Role::Breaking, Bookkeeping::B) => "hD",
            (Role::Breaking, Bookkeeping::A) if entry.name.starts_with("Sq") => "Sq",
            _ => {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "no parameter object for role {}, bookkeeping {:?} (the internal-parameter form writes C, E, hD, Sq and b_d entries)",
                        entry.role.as_str(),
                        entry.bookkeeping.as_str()
                    ),
                ));
            }
        })
    }

    /// The entries to write: tree entries unchanged, every other one on parameter symbols.
    pub(super) fn entries(
        &mut self,
        ctx: &Ctx,
        entries: Vec<StoreEntry>,
    ) -> Result<Vec<StoreEntry>, WriterError> {
        let mut out = Vec::new();
        for e in entries {
            if e.role == Role::Tree || e.loop_order == 0 {
                out.push(e);
                continue;
            }
            if let Some(p) = self.parametrised(ctx, &e)? {
                out.push(p);
            }
        }
        Ok(out)
    }

    /// The coefficients in loop-factor units with `d` re-expanded.
    fn expanded(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
    ) -> Result<BTreeMap<LaurentKey, LocalFunctional>, WriterError> {
        if !self.expanded.contains_key(&entry.name) {
            let scale = loop_factor(i64::from(entry.loop_order));
            let mut units = BTreeMap::new();
            for (k, f) in &entry.laurent {
                units.insert(*k, scaled(ctx.model, f, &scale, ctx.subs)?);
            }
            let ex = reexpanded(ctx.model, &units)?;
            self.expanded.insert(entry.name.clone(), ex);
        }
        Ok(self.expanded[&entry.name].clone())
    }

    fn parametrised(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
    ) -> Result<Option<StoreEntry>, WriterError> {
        if let Some(done) = self.done.get(&entry.name) {
            return Ok(done.clone());
        }
        let obj = Self::object_of(ctx, entry)?;
        self.objects.insert(entry.name.clone(), obj.to_owned());
        let out = if obj == "bd" {
            let source = ctx
                .store
                .entry(&entry.name[3..])
                .ok_or_else(|| entry_error(&entry.name, "no source entry"))?
                .clone();
            let src = self.parametrised(ctx, &source)?;
            let target = self.check_bd(ctx, entry, &source)?;
            let mut images = BTreeMap::new();
            if let Some(src) = &src {
                for (k, f) in &src.laurent {
                    let img = self.bd(ctx.model, f)?;
                    images.insert(*k, img);
                }
            }
            let images = reexpanded(ctx.model, &images)?;
            let missing: Vec<&LaurentKey> =
                target.keys().filter(|k| !images.contains_key(k)).collect();
            if !missing.is_empty() {
                return Err(entry_error(
                    &entry.name,
                    format!("keys {missing:?} have no counterpart in {}", source.name),
                ));
            }
            let mut laurent_out = BTreeMap::new();
            for (k, img) in images {
                if let Some(t) = target.get(&k) {
                    laurent_out.insert(k, on_classes(ctx.model, &img, &class_set(ctx.model, t)?)?);
                }
            }
            entry_like(entry, laurent_out)?
        } else {
            let ghost = i32::from(entry.role == Role::Breaking);
            self.ghosts.insert(ghost);
            self.check_keys(ctx, entry, obj)?;
            if ghost == 0 {
                self.check_hermitian(ctx, entry)?;
            }
            let coords = self.decompose(ctx, entry, ghost)?;
            // a remainder part eta^n with n >= 1 is not written: how eta reaches a coupling is not decided
            // (the engine refuses a coupling with eta by name). Refused by name here; a part that is
            // exactly zero (the SM at order 1) is no part.
            if let Some((key, _)) = coords.iter().find(|(k, p)| k.0 >= 1 && !p.is_empty()) {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "key {key:?}: a part eta^{} of a remainder is not written in the parameter form (the coupling form of eta is pending: S/eta_coupling; refused)",
                        key.0
                    ),
                ));
            }
            self.check_stored(entry, &coords)?;
            let mut classes = BTreeSet::new();
            for f in entry.laurent.values() {
                classes.extend(class_set(ctx.model, f)?);
            }
            let mut laurent_out = BTreeMap::new();
            for (key, parts) in &coords {
                let f = self.functional(ctx, entry, obj, ghost, *key, parts)?;
                laurent_out.insert(*key, on_classes(ctx.model, &f, &classes)?);
            }
            entry_like(entry, laurent_out)?
        };
        self.done.insert(entry.name.clone(), out.clone());
        Ok(out)
    }

    fn bd(&mut self, model: &Model, f: &LocalFunctional) -> Result<LocalFunctional, WriterError> {
        let brst = Brst::new(model);
        let der = brst
            .b_d()
            .map_err(|e| WriterError::Unsupported(format!("b_d: {e}")))?;
        let image = der.apply(model.fields(), f.density())?;
        Ok(LocalFunctional::integrate(image)?)
    }

    /// The `b_d` entry is `b_d` of its source key by key (`d` re-expanded in
    /// both, loop-factor units); returns the re-expanded entry.
    fn check_bd(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
        source: &StoreEntry,
    ) -> Result<BTreeMap<LaurentKey, LocalFunctional>, WriterError> {
        let target = self.expanded(ctx, entry)?;
        let scale = loop_factor(i64::from(entry.loop_order));
        let mut image = BTreeMap::new();
        for (k, f) in &source.laurent {
            let b = self.bd(ctx.model, f)?;
            image.insert(*k, scaled(ctx.model, &b, &scale, ctx.subs)?);
        }
        let image = reexpanded(ctx.model, &image)?;
        let keys: BTreeSet<&LaurentKey> = target.keys().chain(image.keys()).collect();
        let zero = LocalFunctional::default();
        for k in keys {
            let diff = LocalFunctional::integrate(
                target.get(k).unwrap_or(&zero).density() - image.get(k).unwrap_or(&zero).density(),
            )?;
            if !self.is_zero(ctx, &diff, &[6, 8])? {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "the coefficient of eta^{} eps^{} (d = 4 - 2 eps re-expanded) is not that of b_d {}; it cannot be written through the parameters of {}",
                        k.0, k.1, source.name, source.name
                    ),
                ));
            }
        }
        Ok(target)
    }

    fn check_keys(&mut self, ctx: &Ctx, entry: &StoreEntry, obj: &str) -> Result<(), WriterError> {
        if obj != "C" {
            return Ok(());
        }
        let singular = entry.role == Role::CtSingular;
        let bad: Vec<LaurentKey> = self
            .expanded(ctx, entry)?
            .keys()
            .filter(|k| (k.1 >= 0) == singular)
            .copied()
            .collect();
        if !bad.is_empty() {
            return Err(entry_error(
                &entry.name,
                format!(
                    "keys {bad:?} after d = 4 - 2 eps is re-expanded; the internal-parameter form writes the {} entry of loop order {} with {}",
                    entry.role.as_str(),
                    entry.loop_order,
                    if singular {
                        "poles only (e < 0)"
                    } else {
                        "no pole (e >= 0)"
                    }
                ),
            ));
        }
        Ok(())
    }

    /// A ghost-number-0 entry is hermitian key by key.
    fn check_hermitian(&mut self, ctx: &Ctx, entry: &StoreEntry) -> Result<(), WriterError> {
        for (k, f) in &entry.laurent {
            let c = self.numeric(f.density().expression());
            let c = Density::from_expression(ctx.model.fields(), &c)?;
            let diff = LocalFunctional::integrate(&c - &c.conjugate(ctx.model.fields())?)?;
            if !self.is_zero(ctx, &diff, &[6, 8])? {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "key {k:?}: the coefficient is not hermitian; a ghost-number-0 entry has real coordinates"
                    ),
                ));
            }
        }
        Ok(())
    }

    fn check_stored(
        &self,
        entry: &StoreEntry,
        coords: &BTreeMap<LaurentKey, Parts>,
    ) -> Result<(), WriterError> {
        let Some(stored) = &entry.coefficients else {
            return Ok(());
        };
        let sk: BTreeSet<&LaurentKey> = stored.keys().collect();
        let ck: BTreeSet<&LaurentKey> = coords.keys().collect();
        if sk != ck {
            return Err(entry_error(
                &entry.name,
                format!("stored decomposition keys {sk:?} differ from the computed {ck:?}"),
            ));
        }
        for (key, parts) in coords {
            let mut mine: BTreeMap<&String, Atom> = BTreeMap::new();
            for ((alpha, _), (n, s)) in parts {
                let slot = mine.entry(alpha).or_default();
                *slot = &*slot + &(n * s);
            }
            let theirs = &stored[key];
            let names: BTreeSet<&String> = mine.keys().copied().chain(theirs.keys()).collect();
            for alpha in names {
                let s = match theirs.get(alpha) {
                    Some(t) => crate::store::parse_oracle_atom(t)?,
                    None => Atom::Zero,
                };
                let m = mine.get(alpha).cloned().unwrap_or_default();
                if !(m - s).expand().is_zero() {
                    return Err(entry_error(
                        &entry.name,
                        format!(
                            "key {key:?}: the stored coordinate of {alpha} differs from the writer's"
                        ),
                    ));
                }
            }
        }
        Ok(())
    }

    /// The exact zero test with every symbol that the fingerprints do not know
    /// replaced by a fixed integer.
    fn is_zero(&self, ctx: &Ctx, f: &LocalFunctional, dims: &[usize]) -> Result<bool, WriterError> {
        let expr = self.numeric(f.density().expression());
        let g = LocalFunctional::integrate(Density::from_expression(ctx.model.fields(), &expr)?)?;
        // the one recorded zero decision of the crate: rule 1's dimensions with `dims` added, two
        // primes, the exact reduction cross-checking; a decision the dimensions took alone is
        // refused
        crate::orders::zero_in_check(ctx.model, &g, dims, "the writer's decomposition check")
            .map_err(|e| WriterError::Form(e.to_string()))
    }

    /// `{key: {(alpha, kappa): coefficient}}`: exact coordinates per key.
    fn decompose(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
        ghost: i32,
    ) -> Result<BTreeMap<LaurentKey, Parts>, WriterError> {
        let expanded = self.expanded(ctx, entry)?;
        self.decompose_expanded(ctx, entry, ghost, expanded)
    }

    /// [`Self::decompose`] of given coefficients (loop-factor units, `d`
    /// re-expanded) of `entry`.
    fn decompose_expanded(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
        ghost: i32,
        expanded: BTreeMap<LaurentKey, LocalFunctional>,
    ) -> Result<BTreeMap<LaurentKey, Parts>, WriterError> {
        if entry.bookkeeping == Bookkeeping::B && entry.vertex && expanded.keys().any(|k| k.1 != 0)
        {
            return Err(entry_error(
                &entry.name,
                "a bookkeeping-B* remainder has keys (n, 0) only after d = 4 - 2 eps is re-expanded",
            ));
        }
        let mut out = BTreeMap::new();
        for (key, f) in expanded {
            let mut parts: Parts = BTreeMap::new();
            for (alpha, terms) in self.solve(ctx, entry, key, &f, ghost)? {
                for (scalar, number) in terms {
                    let mono = mono_key(scalar.as_view(), ctx.table);
                    let slot = parts
                        .entry((alpha.clone(), mono))
                        .or_insert_with(|| (Atom::Zero, scalar.clone()));
                    slot.0 = (&slot.0 + &number).expand();
                }
            }
            let parts = parts.into_iter().filter(|(_, v)| !v.0.is_zero()).collect();
            out.insert(key, parts);
        }
        Ok(out)
    }

    /// `{alpha: [(parameter monomial, exact number)]}` with
    /// `functional = sum_alpha sum number * monomial * Q_alpha`.
    #[allow(clippy::type_complexity)]
    fn solve(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
        key: LaurentKey,
        functional: &LocalFunctional,
        ghost: i32,
    ) -> Result<Vec<(String, Vec<(Atom, Atom)>)>, WriterError> {
        let model = ctx.model;
        let basis = self.basis(model, ghost)?;
        // group the terms by their monomial in the parameters
        let mut groups: Vec<(Atom, Atom)> = Vec::new();
        let forbidden = [
            super::eps(),
            crate::store::evanescent_tag(),
            heads().d,
            Symbol::PI,
        ];
        for term in terms_of(functional.density().expression().as_view()) {
            let mut scalar = Atom::num(1);
            let mut rest = Atom::num(1);
            for fa in factors_of(term) {
                let is_var = match fa {
                    AtomView::Var(_) => true,
                    AtomView::Pow(p) => matches!(p.get_base_exp().0, AtomView::Var(_)),
                    _ => false,
                };
                if is_var {
                    scalar *= fa.to_owned();
                } else {
                    rest *= fa.to_owned();
                }
            }
            if forbidden.iter().any(|s| scalar.contains_symbol(*s)) {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "key {key:?}: a coefficient contains eps, eta, d or pi after the loop factor is taken out"
                    ),
                ));
            }
            match groups.iter_mut().find(|(s, _)| *s == scalar) {
                Some((_, r)) => *r += rest,
                None => groups.push((scalar, rest)),
            }
        }
        if groups.is_empty() {
            return Ok(Vec::new());
        }
        let targets: Vec<LocalFunctional> = groups
            .iter()
            .map(|(_, r)| {
                Ok(LocalFunctional::integrate(Density::from_expression(
                    model.fields(),
                    r,
                )?)?)
            })
            .collect::<Result<_, WriterError>>()?;
        let classes: BTreeSet<Vec<String>> = external_classes(model, functional)
            .map_err(|e| WriterError::Unsupported(format!("classes: {e}")))?
            .iter()
            .map(|c| sorted_class(c))
            .collect();
        let sub: Vec<&AllOrderElement> = basis
            .elements
            .iter()
            .filter(|el| {
                el.classes
                    .iter()
                    .any(|c| classes.contains(&sorted_class(c)))
            })
            .collect();
        let not_in_span = || {
            entry_error(
                &entry.name,
                format!(
                    "key {key:?}: the coefficient is not in the span of the all-order basis of ghost number {ghost} on its classes {classes:?}"
                ),
            )
        };
        if sub.is_empty() {
            return Err(not_in_span());
        }
        let numbers = exact_coordinates(model, &sub, &targets).map_err(|e| match e {
            WriterError::Entry { .. } => not_in_span(),
            other => other,
        })?;
        let mut coords: Vec<(String, Vec<(Atom, Atom)>)> = Vec::new();
        let mut total = Atom::Zero;
        let remainder = entry.bookkeeping == Bookkeeping::B && entry.vertex;
        for (g, (scalar, _)) in groups.iter().enumerate() {
            for (a, el) in sub.iter().enumerate() {
                let (re, im) = &numbers[g][a];
                if re.is_zero() && im.is_zero() {
                    continue;
                }
                if remainder
                    && el
                        .functional
                        .density()
                        .expression()
                        .contains_symbol(heads().d)
                {
                    return Err(entry_error(
                        &entry.name,
                        format!(
                            "the basis operator {} has an explicit d (an untagged eps in a bookkeeping-B* coupling)",
                            el.name
                        ),
                    ));
                }
                let number = Atom::num(re.clone()) + Atom::i() * Atom::num(im.clone());
                total += el.functional.density().expression() * &number * scalar;
                match coords.iter_mut().find(|(n, _)| *n == el.name) {
                    Some((_, v)) => v.push((scalar.clone(), number)),
                    None => coords.push((el.name.clone(), vec![(scalar.clone(), number)])),
                }
            }
        }
        let total = Density::from_expression(model.fields(), &total.expand())?;
        let diff = LocalFunctional::integrate(functional.density() - &total)?;
        if !self.is_zero(ctx, &diff, &CHECK_DIMENSIONS)? {
            return Err(entry_error(
                &entry.name,
                format!(
                    "key {key:?}: the coordinates on the all-order basis do not reproduce the coefficient (zero test of the difference failed)"
                ),
            ));
        }
        Ok(coords)
    }

    /// Declares an internal parameter; its symbol.
    #[allow(clippy::too_many_arguments)]
    fn declare(
        &mut self,
        ctx: &Ctx,
        name: &str,
        expr: Option<&Atom>,
        ptype: &str,
        kind: &str,
        reference: &str,
        orders: Vec<(String, i64)>,
        text: Option<String>,
    ) -> Result<Symbol, WriterError> {
        if !self.names.insert(name.to_owned()) {
            return Err(WriterError::Options(format!(
                "the parameter name {name} of {reference} is not unique"
            )));
        }
        if ctx.table.values().any(|s| s.ufo == name) {
            return Err(WriterError::Options(format!(
                "the parameter name {name} of {reference} names a parameter of the model"
            )));
        }
        let sym = ns(name);
        if matches!(
            kind,
            "coefficient" | "coefficient_total" | "coefficient_class"
        ) {
            self.symbols.push((
                sym,
                SymRecord {
                    ufo: name.to_owned(),
                    kind: SymKind::Flavour,
                    reference: reference.to_owned(),
                    order: None,
                    orders: orders.clone(),
                },
            ));
        }
        let text = match (text, expr) {
            (Some(t), _) => Some(t),
            (None, Some(e)) => Some(scalar_string(e.as_view(), ctx.table)?),
            (None, None) => None,
        };
        if matches!(kind, "coefficient" | "coefficient_class")
            && let Some(e) = expr
        {
            self.value_of.insert(sym, e.clone());
        }
        self.records.push(Json::Object(vec![
            ("name".into(), Json::str(name)),
            ("lhablock".into(), Json::Null),
            ("lhacode".into(), Json::Null),
            ("nature".into(), Json::str("internal")),
            ("parameter_type".into(), Json::str(ptype)),
            ("value".into(), Json::Null),
            ("expression".into(), text.map_or(Json::Null, Json::Str)),
        ]));
        self.reverse
            .push((name.to_owned(), (kind.to_owned(), reference.to_owned())));
        Ok(sym)
    }

    /// The coefficient of `key` on parameter symbols; declares the parameters:
    /// one parameter per (element, monomial) whose expression is the exact
    /// number times the monomial, the sum over the monomials of each element,
    /// and per coupling-order class the minimal form with named parameters as
    /// couplings: the elements whose rows (numbers per monomial of the class)
    /// are a basis of the row space are the pivots, every other element's
    /// coefficient is an exact combination of the pivots', and the functional
    /// is `sum_pivots P_pivot (Q_pivot + sum R Q)` with `P_pivot` the pivot's
    /// parameter of the class (its monomial parameter when the class holds one
    /// monomial, else the class sum).
    fn functional(
        &mut self,
        ctx: &Ctx,
        entry: &StoreEntry,
        obj: &str,
        ghost: i32,
        key: LaurentKey,
        parts: &Parts,
    ) -> Result<LocalFunctional, WriterError> {
        use super::model_names as names;
        let order = entry.loop_order;
        let basis = self.basis(ctx.model, ghost)?;
        let pos = |alpha: &str| -> Result<usize, WriterError> {
            basis
                .elements
                .iter()
                .position(|e| e.name == alpha)
                .ok_or_else(|| WriterError::Unsupported(format!("no basis element {alpha}")))
        };
        let ptype = if ghost != 0 { "complex" } else { "real" };
        // element (basis order) -> [(monomial, number, monomial atom, class)]
        type Row<'p> = Vec<(&'p MonoKey, &'p Atom, &'p Atom, Kappa)>;
        let mut by_el: BTreeMap<usize, Row> = BTreeMap::new();
        for ((alpha, mono), (n, s)) in parts {
            let kappa: Kappa = orders_of(s.as_view(), ctx.table)
                .into_iter()
                .filter(|(_, m)| *m != 0)
                .collect();
            by_el
                .entry(pos(alpha)?)
                .or_default()
                .push((mono, n, s, kappa));
        }
        let mut mono_sym: BTreeMap<(usize, MonoKey), Symbol> = BTreeMap::new();
        // (the leg-class unit of the element, coupling-order class) -> monomials: the pivots are
        // chosen per unit and class, so that a rule of one class names an element of its own class
        type Unit = Vec<Vec<String>>;
        let unit_of = |i: usize| -> Unit {
            let mut u: Unit = basis.elements[i]
                .classes
                .iter()
                .map(|c| sorted_class(c))
                .collect();
            u.sort();
            u
        };
        let mut classes: BTreeMap<(Unit, Kappa), BTreeSet<MonoKey>> = BTreeMap::new();
        for (i, row) in &by_el {
            let el = &basis.elements[*i];
            let alpha = el.name.clone();
            let el_meaning = element_meaning(el)?;
            let mut members = Vec::new();
            for (mono, n, s, kappa) in row {
                let name = names::parameter(obj, order, &alpha, key, &names::monomial(mono));
                let value = (*n * *s).expand();
                let reference = format!(
                    "{obj}{order}:{alpha}:{}:{}",
                    names::piece(obj, key),
                    names::monomial(mono)
                );
                let sym = self.declare(
                    ctx,
                    &name,
                    Some(&value),
                    ptype,
                    "coefficient",
                    &reference,
                    kappa.clone(),
                    None,
                )?;
                self.alpha.insert(sym, alpha.clone());
                self.values.push((sym, random_value(&name)));
                self.uses
                    .entry(alpha.clone())
                    .or_default()
                    .push(name.clone());
                self.meanings.push((
                    name.clone(),
                    Json::Object(vec![
                        (
                            "meaning".into(),
                            Json::Str(names::meaning(
                                obj,
                                order,
                                &el_meaning,
                                key,
                                Some(&names::monomial_text(mono)),
                            )),
                        ),
                        ("object".into(), Json::Str(names::object(obj, key))),
                        ("loop_order".into(), Json::Int(order.into())),
                        ("element".into(), Json::str(&alpha)),
                        ("piece".into(), Json::Str(names::piece(obj, key))),
                        ("monomial".into(), Json::Str(names::monomial_text(mono))),
                        (
                            "coefficient".into(),
                            Json::Str(scalar_string(n.as_view(), ctx.table)?),
                        ),
                    ]),
                ));
                mono_sym.insert((*i, (*mono).clone()), sym);
                classes
                    .entry((unit_of(*i), kappa.clone()))
                    .or_default()
                    .insert((*mono).clone());
                members.push(name);
            }
            // the sum over the monomials (used by no coupling)
            let sum = names::sum_parameter(obj, order, &alpha, key);
            if obj == "C" && key == (0, -1) {
                self.simple_poles.push((order, alpha.clone(), sum.clone()));
            }
            let reference = format!("{obj}{order}:{alpha}:{}:total", names::piece(obj, key));
            self.declare(
                ctx,
                &sum,
                None,
                ptype,
                "coefficient_total",
                &reference,
                Vec::new(),
                Some(members.join("+")),
            )?;
            self.meanings.push((
                sum.clone(),
                Json::Object(vec![
                    (
                        "meaning".into(),
                        Json::Str(names::meaning(obj, order, &el_meaning, key, None)),
                    ),
                    ("object".into(), Json::Str(names::object(obj, key))),
                    ("loop_order".into(), Json::Int(order.into())),
                    ("element".into(), Json::str(&alpha)),
                    ("piece".into(), Json::Str(names::piece(obj, key))),
                    ("monomial".into(), Json::str("(sum)")),
                    (
                        "terms".into(),
                        Json::Array(members.into_iter().map(Json::Str).collect()),
                    ),
                ]),
            ));
        }
        // per coupling-order class: the pivots and the structures
        let mut total = Atom::Zero;
        for ((unit, kappa), monos) in &classes {
            let monos: Vec<&MonoKey> = monos.iter().collect();
            let mut rows: Vec<(usize, Vec<Atom>)> = Vec::new();
            for (i, row) in &by_el {
                if unit_of(*i) != *unit {
                    continue;
                }
                let v: Vec<Atom> = monos
                    .iter()
                    .map(|m| {
                        row.iter()
                            .find(|(mm, ..)| *mm == *m)
                            .map_or(Atom::Zero, |(_, n, ..)| (*n).clone())
                    })
                    .collect();
                if v.iter().any(|x| !x.is_zero()) {
                    rows.push((*i, v));
                }
            }
            let (pivots, comb) = pivot_rows(
                &rows.iter().map(|(_, v)| v.clone()).collect::<Vec<_>>(),
            )
            .map_err(|e| {
                entry_error(
                    &entry.name,
                    format!("key {key:?}, class {}: {e}", names::class(kappa)),
                )
            })?;
            for (p, &pr) in pivots.iter().enumerate() {
                let i = rows[pr].0;
                let alpha = basis.elements[i].name.clone();
                let sym = if monos.len() == 1 {
                    mono_sym[&(i, monos[0].clone())]
                } else {
                    let name = names::class_parameter(obj, order, &alpha, key, kappa);
                    let parts_here: Vec<(String, Atom)> = by_el[&i]
                        .iter()
                        .filter(|(_, _, _, k)| k == kappa)
                        .map(|(m, n, s, _)| {
                            (
                                names::parameter(obj, order, &alpha, key, &names::monomial(m)),
                                (*n * *s).expand(),
                            )
                        })
                        .collect();
                    let closed = parts_here
                        .iter()
                        .fold(Atom::Zero, |a, (_, v)| a + v)
                        .expand();
                    let reference = format!(
                        "{obj}{order}:{alpha}:{}:{}",
                        names::piece(obj, key),
                        names::class(kappa)
                    );
                    let text = parts_here
                        .iter()
                        .map(|(n, _)| n.clone())
                        .collect::<Vec<_>>()
                        .join("+");
                    let sym = self.declare(
                        ctx,
                        &name,
                        Some(&closed),
                        ptype,
                        "coefficient_class",
                        &reference,
                        kappa.clone(),
                        Some(text),
                    )?;
                    self.alpha.insert(sym, alpha.clone());
                    self.values.push((sym, random_value(&name)));
                    self.uses
                        .entry(alpha.clone())
                        .or_default()
                        .push(name.clone());
                    self.meanings.push((
                        name.clone(),
                        Json::Object(vec![
                            (
                                "meaning".into(),
                                Json::Str(names::meaning(
                                    obj,
                                    order,
                                    &element_meaning(&basis.elements[i])?,
                                    key,
                                    Some(&format!("class {}", names::class(kappa))),
                                )),
                            ),
                            ("object".into(), Json::Str(names::object(obj, key))),
                            ("loop_order".into(), Json::Int(order.into())),
                            ("element".into(), Json::str(&alpha)),
                            ("piece".into(), Json::Str(names::piece(obj, key))),
                            (
                                "monomial".into(),
                                Json::Str(format!("(class {})", names::class(kappa))),
                            ),
                        ]),
                    ));
                    sym
                };
                // Q_pivot + sum over the other rows of their combination coefficient on this pivot
                let mut structure = basis.elements[i].functional.density().expression().clone();
                for (r, (j, _)) in rows.iter().enumerate() {
                    if pivots.contains(&r) {
                        continue;
                    }
                    let c = &comb[r][p];
                    if !c.is_zero() {
                        structure += basis.elements[*j].functional.density().expression() * c;
                    }
                }
                total += structure * Atom::var(sym);
            }
        }
        let total = total * loop_factor(-i64::from(order));
        Ok(LocalFunctional::integrate(Density::from_expression(
            ctx.model.fields(),
            &total.expand(),
        )?)?)
    }

    /// The marker order of an entry: `BDPOLE` on `b_d` of a pole entry,
    /// `REMB` on a B* remainder, `SQ` on `Sq<l>`.
    pub(super) fn marker<'o>(
        &self,
        entry: &StoreEntry,
        options: &'o WriterOptions,
    ) -> Option<&'o str> {
        match self.objects.get(&entry.name).map(String::as_str) {
            Some("bd") if entry.keys().iter().any(|k| k.1 < 0) => Some(&options.orders.bd_pole),
            Some("E" | "hD") => Some(&options.orders.remainder),
            Some("Sq") => Some(&options.orders.quadratic),
            _ => None,
        }
    }

    fn parameter_of(&self, term: AtomView) -> Option<Symbol> {
        for fa in factors_of(term) {
            let base = match fa {
                AtomView::Pow(p) => p.get_base_exp().0,
                v => v,
            };
            if let AtomView::Var(v) = base
                && self.alpha.contains_key(&v.get_symbol())
            {
                return Some(v.get_symbol());
            }
        }
        None
    }

    /// A rule value without the parts of the operators whose unit rule vanishes by the Lie algebra
    /// (decided by `group_zero`: the writer's decision in every field of
    /// [`crate::exact::decision_fields`], each part registered first by `register` and recorded
    /// under its parameter's name); a B* remainder whose operator has an explicit `d` is refused.
    /// The flag: a part with a coefficient parameter was decided non-zero and kept, and no part
    /// without a parameter is present (the value is then not zero: its parameters are distinct
    /// symbols; an unchecked part could cancel nothing of a checked one, but the caller's own check
    /// of it must not be skipped).
    pub(super) fn living(
        &self,
        entry: &StoreEntry,
        value: &Atom,
        group_labels: &[Atom],
        register: &Register<'_>,
        group_zero: &GroupZero<'_>,
    ) -> Result<(Atom, bool), WriterError> {
        let mut parts: Vec<(Option<Symbol>, Atom)> = Vec::new();
        for term in terms_of(value.expand().as_view()) {
            let key = self.parameter_of(term);
            match parts.iter_mut().find(|(k, _)| *k == key) {
                Some((_, v)) => *v += term.to_owned(),
                None => parts.push((key, term.to_owned())),
            }
        }
        // every part with a parameter is a candidate, registered before the first decision, keyed by its
        // parameter's own name (unique; several parameters share one basis element's name)
        let part_key = |k: Symbol| format!("{} ({})", k.get_name(), self.alpha[&k]);
        for (key, part) in &parts {
            if let Some(k) = key {
                register(&part_key(*k), part);
            }
        }
        let mut out = Atom::Zero;
        let mut kept = false;
        let mut unchecked = false;
        for (key, part) in parts {
            let Some(k) = key else {
                out += part;
                unchecked = true;
                continue;
            };
            if entry.bookkeeping == Bookkeeping::B && part.contains_symbol(heads().d) {
                return Err(entry_error(
                    &entry.name,
                    format!(
                        "the unit rule of the basis operator {} has an explicit d (an eps in a bookkeeping-B* coupling)",
                        self.alpha[&k]
                    ),
                ));
            }
            if !group_zero(&part_key(k), &part, group_labels)? {
                out += part;
                kept = true;
            }
        }
        Ok((out, skip_second_check(kept, unchecked)))
    }

    /// Every parameter symbol, `pi` and the regulators replaced by fixed integers.
    pub(super) fn numeric(&self, value: &Atom) -> Atom {
        let mut v = value.clone();
        for (s, n) in &self.values {
            v = v
                .replace(Atom::var(*s).to_pattern())
                .with(Atom::num(*n).to_pattern());
        }
        for (s, n) in [
            (Symbol::PI, 7i64),
            (super::eps(), 17),
            (crate::store::evanescent_tag(), 23),
        ] {
            v = v
                .replace(Atom::var(s).to_pattern())
                .with(Atom::num(n).to_pattern());
        }
        v.expand()
    }

    /// True if the value contains a parameter of this form.
    pub(super) fn has_parameters(&self, value: &Atom) -> bool {
        self.values.iter().any(|(s, _)| value.contains_symbol(*s))
    }

    /// A coupling with every coefficient parameter replaced by its closed form, expanded (the cell's exact
    /// value, the operand of its decision; zero exactly when the coupling vanishes at the store entry's
    /// coefficients).
    pub(super) fn closed(&self, expr: &Atom) -> Atom {
        let mut v = expr.clone();
        for (s, closed) in &self.value_of {
            if v.contains_symbol(*s) {
                v = v
                    .replace(Atom::var(*s).to_pattern())
                    .with(closed.to_pattern());
            }
        }
        v.expand()
    }

    /// The coefficient table of an auxiliary entry: `{alpha: {key: expression}}`.
    pub(super) fn table(&mut self, ctx: &Ctx, entry: &StoreEntry) -> Result<Json, WriterError> {
        let ghost = i32::from(entry.role == Role::Breaking);
        let mut expanded = self.expanded(ctx, entry)?;
        if entry.bookkeeping == Bookkeeping::B {
            // an auxiliary entry of a B* remainder (deltaS<L>_eta, Lambda<L>)
            // is, like the remainder, a functional of src_A~ = src_A + d agh
            // stored through its classes without an antighost leg, while every
            // basis element carries its antighost image: its coordinates are
            // those of the continuation (the oracle's `_Writer.continued`)
            for f in expanded.values_mut() {
                *f = crate::store::shift_gauge_sources(ctx.model, f)?;
            }
        }
        let mut out: BTreeMap<String, Vec<(String, String)>> = BTreeMap::new();
        for (key, parts) in self.decompose_expanded(ctx, entry, ghost, expanded)? {
            let mut summed: BTreeMap<&String, Atom> = BTreeMap::new();
            for ((alpha, _), (n, s)) in &parts {
                let slot = summed.entry(alpha).or_default();
                *slot = &*slot + &(n * s);
            }
            for (alpha, v) in summed {
                out.entry(alpha.clone()).or_default().push((
                    key_token(key),
                    scalar_string(v.expand().as_view(), ctx.table)?,
                ));
            }
        }
        Ok(Json::Object(
            out.into_iter()
                .map(|(a, kv)| {
                    (
                        a,
                        Json::Object(kv.into_iter().map(|(k, v)| (k, Json::Str(v))).collect()),
                    )
                })
                .collect(),
        ))
    }

    /// `basis` and `lagrangian` of `extensions.hepkit_renorm`.
    pub(super) fn extension(&mut self, ctx: &Ctx) -> Result<Vec<(String, Json)>, WriterError> {
        let (tree, untreed) = self.tree_coefficients(ctx)?;
        let mut basis = Vec::new();
        let ghosts: Vec<i32> = self.ghosts.iter().copied().collect();
        for ghost in ghosts {
            let b = self.basis(ctx.model, ghost)?;
            for el in &b.elements {
                if basis.iter().any(|(n, _): &(String, Json)| *n == el.name) {
                    return Err(WriterError::Options(format!(
                        "the basis name {} is not unique",
                        el.name
                    )));
                }
                let strings = |v: &[String]| Json::Array(v.iter().map(Json::str).collect());
                let mut rec = Json::Object(vec![
                    ("ghost_number".into(), Json::Int(ghost.into())),
                    ("form".into(), Json::Str(el.form.to_string())),
                    ("leg_class".into(), strings(&el.leg_class)),
                    (
                        "classes".into(),
                        Json::Array(el.classes.iter().map(|c| strings(c)).collect()),
                    ),
                    ("sterile".into(), strings(&el.sterile)),
                    ("flavour_legs".into(), strings(&el.flavour_legs)),
                    ("hermitian".into(), Json::str(&el.hermiticity)),
                    ("degree".into(), Json::Int(el.degree as i64)),
                    ("kind".into(), Json::str(&el.kind)),
                    (
                        "definition".into(),
                        Json::Str(to_oracle_text(
                            &el.functional.density().expression().to_canonical_string(),
                        )),
                    ),
                    ("origin".into(), Json::Null),
                    ("digest".into(), Json::str(&el.digest)),
                    (
                        "parameters".into(),
                        Json::Array({
                            let mut p = self.uses.get(&el.name).cloned().unwrap_or_default();
                            p.sort();
                            p.into_iter().map(Json::Str).collect()
                        }),
                    ),
                ]);
                if ghost == 0 {
                    rec.set(
                        "tree_coefficient",
                        tree.get(&el.name).map_or(Json::Null, Json::str),
                    );
                }
                basis.push((el.name.clone(), rec));
            }
        }
        // the parameter names carry the basis names, which depend on the basis in use: recorded per
        // ghost number
        let mut naming = Vec::new();
        for ghost in self.ghosts.iter().copied().collect::<Vec<i32>>() {
            let pinned = self.basis(ctx.model, ghost)?.pinned;
            naming.push((
                ghost.to_string(),
                Json::str(if pinned {
                    "pinned: the oracle's all-order basis (names and digests of its export)"
                } else {
                    "own: this crate's all-order basis; names differ from the oracle's, compare by the basis block's definition or digest, or pin the bases (WriterOptions::bases)"
                }),
            ));
        }
        let names = Json::Object(naming);
        let mut lagrangian = Json::Object(vec![
            (
                "formula".into(),
                Json::str(
                    "S_ren = S_0 + sum_{l >= 1} (1/(16 pi^2))^l sum_alpha [sum_j eps^-j P(deltaS<l>__<alpha>__pole<j>) + P(DeltaS<l>__<alpha>__fin)] Q_alpha; insertion model: + sum_n eta^n P(Estar<l>__<alpha>__eta<n>), P(hatDeltaStar<l>__<alpha>__eta<n>)",
                ),
            ),
            (
                "objects".into(),
                Json::Object(vec![
                    (
                        "deltaS, DeltaS".into(),
                        Json::str(
                            "deltaS<l>: the singular counterterm (pieces pole<j>); DeltaS<l>: the finite restoring counterterm (piece fin): the action",
                        ),
                    ),
                    (
                        "Estar".into(),
                        Json::str("E*^(l), bookkeeping B*, insertion model only (pieces eta<n>)"),
                    ),
                    (
                        "hatDeltaStar".into(),
                        Json::str(
                            "hatDelta*^(l), bookkeeping B*, insertion model only (pieces eta<n>)",
                        ),
                    ),
                    (
                        "Sq".into(),
                        Json::str(
                            "[S_q(C)]^(l), bookkeeping A: closed forms in the external parameters, not bilinears in the C parameters of the lower orders",
                        ),
                    ),
                ]),
            ),
            (
                "keys".into(),
                Json::str(
                    "names <object><l>__<element>__<piece>__<monomial>: piece pole<j> (eps^-j), fin (eps^0 of the action), eta<n> (B* remainders); monomial: the input couplings with their powers (table monomials: abbreviation -> parameter); without __<monomial>: the sum over the monomials; with a coupling-order class instead (GB2YUK2): the sum over that class. The meaning of every parameter: extensions.hepkit_renorm.parameters. An auxiliary table (deltaS<l>_eta, Lambda<l>) uses t<r>em<k>",
                ),
            ),
            (
                "units".into(),
                Json::str(
                    "the coefficients are in loop-factor units: the couplings carry i (1/(16 pi^2))^l and the powers of eps and eta",
                ),
            ),
            ("names".into(), names),
            (
                "parts".into(),
                Json::str(
                    "one parameter per element, piece and monomial (its expression is the exact number times the monomial; the number alone: parameters[<name>].coefficient). Vertex rules in minimal form: per coupling-order class the elements whose rows (numbers per monomial) are a basis are pivots, the couplings are the pivots' parameters of the class, and each structure is the pivot's operator plus the exact multiples of the other elements of the class; so the parameters of a non-pivot element enter no coupling, and switching a piece off is done on the pivot parameters (the class sum follows its monomial parameters)",
                ),
            ),
            (
                "flavour".into(),
                Json::str(
                    "<...>__f<i>_<j>: the component of the coefficient matrix on the flavour legs of Q_alpha (hermitian 'self': i <= j, the transposed component is its complexconjugate; 'pair': two real matrices, every i, j; ghost number 1: complex)",
                ),
            ),
            (
                "bd".into(),
                Json::str(
                    "b_d deltaS<l>, b_d DeltaS<l> (bookkeeping A) use the parameters of deltaS<l>, DeltaS<l> with the unit rules of b_d Q_alpha",
                ),
            ),
            (
                "tree".into(),
                Json::str(
                    "tree_coefficient: the coordinate of S_0 (physical chirality projected) on each ghost-number-0 operator; S_0 keeps its own couplings in the vertex rules",
                ),
            ),
        ]);
        if !untreed.is_empty() {
            lagrangian.set(
                "tree_not_in_basis",
                Json::Array(
                    untreed
                        .into_iter()
                        .map(|u| Json::Array(u.into_iter().map(Json::Str).collect()))
                        .collect(),
                ),
            );
        }
        // the naive read-offs: the relative simple pole of every operator with a tree coefficient
        let mut readoffs = Vec::new();
        let b0 = self.basis(ctx.model, 0)?;
        for (order, alpha, sum) in &self.simple_poles {
            // the four-dimensional elements only (the label says so)
            if !b0
                .elements
                .iter()
                .any(|e| e.name == *alpha && e.form == 'b')
            {
                continue;
            }
            let Some(t) = tree.get(alpha) else { continue };
            let Ok(tv) = crate::store::parse_oracle_atom(t) else {
                continue;
            };
            if tv.is_zero() {
                continue;
            }
            readoffs.push((
                super::model_names::readoff(*order, alpha, (0, -1)),
                Json::Object(vec![
                    ("expression".into(), Json::Str(format!("{sum}/({t})"))),
                    ("label".into(), Json::str(super::model_names::READOFF_LABEL)),
                    ("element".into(), Json::str(alpha)),
                    ("tree_coefficient".into(), Json::str(t)),
                    ("loop_order".into(), Json::Int((*order).into())),
                ]),
            ));
        }
        let monomials = Json::Object(
            super::model_names::MONOMIAL_ORDER
                .iter()
                .map(|(n, a)| ((*a).to_owned(), Json::str(*n)))
                .collect(),
        );
        Ok(vec![
            ("basis".into(), Json::Object(basis)),
            ("lagrangian".into(), lagrangian),
            ("parameters".into(), Json::Object(self.meanings.clone())),
            ("monomials".into(), monomials),
            ("renormalisation_constants".into(), Json::Object(readoffs)),
        ])
    }

    /// The coordinates of `S_0` on the ghost-number-0 basis, per class unit,
    /// a chiral fermion leg projected on its physical chirality; and the units
    /// whose part of `S_0` is not in the span of the basis.
    #[allow(clippy::type_complexity)]
    fn tree_coefficients(
        &mut self,
        ctx: &Ctx,
    ) -> Result<(HashMap<String, String>, Vec<Vec<String>>), WriterError> {
        let model = ctx.model;
        let tree = ctx.store.tree_action()?;
        if tree.is_zero() {
            return Ok((HashMap::new(), Vec::new()));
        }
        let basis = self.basis(model, 0)?;
        let table = model.fields();
        let known: BTreeSet<Vec<String>> = basis
            .elements
            .iter()
            .flat_map(|e| e.classes.iter().map(|c| sorted_class(c)))
            .collect();
        let mut units: Vec<(Vec<Vec<String>>, Vec<&AllOrderElement>)> = Vec::new();
        for el in &basis.elements {
            let mut key: Vec<Vec<String>> = el.classes.iter().map(|c| sorted_class(c)).collect();
            key.sort();
            match units.iter_mut().find(|(k, _)| *k == key) {
                Some((_, v)) => v.push(el),
                None => units.push((key, vec![el])),
            }
        }
        let tree = scaled(model, &tree, &Atom::num(1), ctx.subs)?;
        let unit_field = |name: &str| -> String {
            if let Some(info) = table.get(name)
                && info.kind == FieldKind::Antighost
                && let Some(f) = &info.factor
                && let Some(src) = table.get(f).and_then(|g| g.source.clone())
            {
                return src;
            }
            name.to_owned()
        };
        let mut by_class: HashMap<Vec<String>, Vec<Monomial>> = HashMap::new();
        for m in tree.density().monomials()? {
            let mut c: Vec<String> = m.occurrences.iter().map(|o| unit_field(&o.field)).collect();
            c.sort();
            by_class.entry(c).or_default().push(m);
        }
        let mut out = HashMap::new();
        let mut failed = Vec::new();
        for (unit, elements) in units {
            let monos: Vec<Monomial> = unit
                .iter()
                .flat_map(|c| by_class.get(c).cloned().unwrap_or_default())
                .collect();
            let mut coords: Vec<(String, Vec<(Atom, Atom)>)> = Vec::new();
            if !monos.is_empty() {
                let part = LocalFunctional::integrate(Density::from_monomials(
                    table,
                    physical(model, monos),
                )?)?;
                if !part.is_zero() {
                    let ext: BTreeSet<Vec<String>> = external_classes(model, &part)
                        .map_err(|e| WriterError::Unsupported(e.to_string()))?
                        .iter()
                        .map(|c| sorted_class(c))
                        .collect();
                    let s0 = StoreEntry::new("S0", 0, Role::Tree, [((0, 0), part.clone())], "")?;
                    let solved = if ext.is_subset(&known) {
                        self.solve(ctx, &s0, (0, 0), &part, 0).ok()
                    } else {
                        None
                    };
                    match solved {
                        Some(c) => coords = c,
                        None => {
                            failed.push(unit.iter().map(|c| c.join(" ")).collect());
                            continue;
                        }
                    }
                }
            }
            for el in elements {
                let mut v = Atom::Zero;
                for (s, n) in coords
                    .iter()
                    .filter(|(a, _)| *a == el.name)
                    .flat_map(|(_, t)| t)
                {
                    v += n * s;
                }
                out.insert(
                    el.name.clone(),
                    scalar_string(v.expand().as_view(), ctx.table)?,
                );
            }
        }
        Ok((out, failed))
    }
}

fn entry_like(
    entry: &StoreEntry,
    laurent: BTreeMap<LaurentKey, LocalFunctional>,
) -> Result<Option<StoreEntry>, WriterError> {
    let laurent: BTreeMap<LaurentKey, LocalFunctional> =
        laurent.into_iter().filter(|(_, f)| !f.is_zero()).collect();
    if laurent.is_empty() {
        return Ok(None);
    }
    let mut e = StoreEntry::new(
        &entry.name,
        entry.loop_order,
        entry.role,
        laurent,
        &entry.description,
    )?;
    e.bookkeeping = entry.bookkeeping;
    e.vertex = entry.vertex;
    Ok(Some(e))
}

/// Monomials with every chiral fermion leg projected on its physical chirality.
fn physical(model: &Model, monos: Vec<Monomial>) -> Vec<Monomial> {
    let h = heads();
    let table = model.fields();
    let mut out = Vec::new();
    for m in monos {
        let mut c = m.coefficient.clone();
        let mut occs = Vec::new();
        for (k, o) in m.occurrences.iter().enumerate() {
            let Some(info) = table.get(&o.field) else {
                occs.push(o.clone());
                continue;
            };
            let spin = info.slots.iter().position(|s| s.space == Space::Spinor);
            let chiral = matches!(info.kind, FieldKind::Fermion | FieldKind::FermionBar)
                && info.chirality.is_some();
            let (Some(j), true) = (spin, chiral) else {
                occs.push(o.clone());
                continue;
            };
            let old = o.slots[j].clone();
            let new = label(&Space::Spinor, 9_200_000 + k as u64);
            let left = info.chirality == Some(Chirality::Left);
            let (pl, pr) = (h.pl, h.pr);
            if info.kind == FieldKind::Fermion {
                c *= (if left { pl } else { pr }).call((&old, &new));
            } else {
                c *= (if left { pr } else { pl }).call((&new, &old));
            }
            let mut slots = o.slots.clone();
            slots[j] = new;
            occs.push(Occurrence {
                field: o.field.clone(),
                slots,
                derivatives: o.derivatives.clone(),
            });
        }
        out.push(Monomial {
            coefficient: c,
            occurrences: occs,
        });
    }
    out
}

/// Exact Gaussian-rational coordinates `x[target][element]` of the targets on
/// the elements: fingerprints on every class of the elements and targets
/// (rows per class: elements touching it + 4, `D = 8` and `10`), solved in
/// `GF(p)` in both embeddings of `i`, reconstructed over several primes.
fn exact_coordinates(
    model: &Model,
    elements: &[&AllOrderElement],
    targets: &[LocalFunctional],
) -> Result<Vec<Vec<(Rational, Rational)>>, WriterError> {
    let mut classes: BTreeMap<Vec<String>, usize> = BTreeMap::new();
    for el in elements {
        for c in &el.classes {
            *classes
                .entry(crate::classes::canonical(model, c))
                .or_insert(0) += 1;
        }
    }
    for t in targets {
        for c in t.leg_classes(model.fields())? {
            classes
                .entry(crate::classes::canonical(model, &c))
                .or_insert(0);
        }
    }
    let (k, m) = (elements.len(), targets.len());
    let compute = |field: &PrimeField| -> Result<Vec<u64>, WriterError> {
        let mut halves = Vec::new();
        for sign in [ISign::Plus, ISign::Minus] {
            let mut a: Vec<Vec<u64>> = Vec::new();
            let mut b: Vec<Vec<u64>> = Vec::new();
            for d in [8usize, 10] {
                let fp = Fingerprinter::new(model, field.clone(), d)?.with_i_sign(sign)?;
                for (cls, n) in &classes {
                    let samples = fp.samples(cls, n + 4, 0x5eed)?;
                    let cols: Vec<Vec<u64>> = elements
                        .iter()
                        .map(|e| fp.functional(&e.functional, &samples))
                        .collect::<Result<_, _>>()?;
                    let rhs: Vec<Vec<u64>> = targets
                        .iter()
                        .map(|t| fp.functional(t, &samples))
                        .collect::<Result<_, _>>()?;
                    for r in 0..samples.n() {
                        a.push(cols.iter().map(|c| c[r]).collect());
                        b.push(rhs.iter().map(|c| c[r]).collect());
                    }
                }
            }
            halves.push(solve_unique(field, &a, &b, k, m)?);
        }
        let mut out = Vec::with_capacity(2 * k * m);
        let (plus, minus) = (&halves[0], &halves[1]);
        for t in 0..m {
            for (pe, me) in plus.iter().zip(minus) {
                let (re, im) = field
                    .split_gaussian(pe[t], me[t])
                    .map_err(FingerprintError::Exact)?;
                out.push(re);
                out.push(im);
            }
        }
        Ok(out)
    };
    let values = reconstruct_rationals_over(PrimeSequence::standard(), 8, compute)?;
    let mut out = vec![Vec::with_capacity(k); m];
    let mut it = values.into_iter();
    for row in out.iter_mut() {
        for _ in 0..k {
            let re = it.next().unwrap_or_default();
            let im = it.next().unwrap_or_default();
            row.push((re, im));
        }
    }
    Ok(out)
}

impl From<ExactError> for WriterError {
    fn from(e: ExactError) -> Self {
        WriterError::Fingerprint(FingerprintError::Exact(e))
    }
}

/// `A x = B` over `GF(p)` (`A`: rows x k, `B`: rows x m): the unique solution
/// `x[k][m]`; refused (as an entry error) if `A` has a kernel or the system is
/// inconsistent.
fn solve_unique(
    f: &PrimeField,
    a: &[Vec<u64>],
    b: &[Vec<u64>],
    k: usize,
    m: usize,
) -> Result<Vec<Vec<u64>>, WriterError> {
    let refuse = |why: &str| WriterError::Entry {
        entry: "decomposition".into(),
        reason: why.into(),
    };
    let mut rows: Vec<Vec<u64>> = a
        .iter()
        .zip(b)
        .map(|(x, y)| x.iter().chain(y).copied().collect())
        .collect();
    let mut pivots = Vec::new();
    let mut r = 0;
    for c in 0..k {
        let Some(p) = (r..rows.len()).find(|&i| rows[i][c] != 0) else {
            return Err(refuse(
                "the basis columns are dependent on these rows (not unique)",
            ));
        };
        rows.swap(r, p);
        let inv = f.inv(rows[r][c]).map_err(FingerprintError::Exact)?;
        for x in rows[r].iter_mut() {
            *x = f.mul(*x, inv);
        }
        for i in 0..rows.len() {
            if i != r && rows[i][c] != 0 {
                let factor = rows[i][c];
                let pivot = rows[r].clone();
                for (x, y) in rows[i].iter_mut().zip(&pivot) {
                    *x = f.sub(*x, f.mul(factor, *y));
                }
            }
        }
        pivots.push(r);
        r += 1;
    }
    if rows[r..].iter().any(|row| row[k..].iter().any(|x| *x != 0)) {
        return Err(refuse("inconsistent: the target is not in the span"));
    }
    Ok((0..k)
        .map(|c| (0..m).map(|j| rows[pivots[c]][k + j]).collect())
        .collect())
}

/// A line for a reader: what the element is (form, legs, degree); the
/// definition itself is in the basis record.
fn element_meaning(el: &AllOrderElement) -> Result<String, WriterError> {
    let form = if el.form == 'e' {
        "the evanescent (hatted) operator"
    } else {
        "the four-dimensional operator"
    };
    Ok(format!(
        "{form} {} = {}",
        el.name,
        element_formula(el.functional.density().expression())?
    ))
}

/// A readable formula of a basis element's density: per term its number and, per field
/// occurrence, its derivatives and the field, every Lorentz label contracted by a metric
/// written as one Greek letter with the metric's space (`bar`, `hat`, or none for the full
/// metric): `(dbar^mu dbar_mu Bbar^nu) Bbar_nu`. The spaces come from the writer head table
/// ([`super::heads::WRITER_HEADS`], [`super::heads::WriterHead::space`] of the rows `bmhv::bar`
/// and `bmhv::hat`). Other factors (colour, Dirac) are printed by their head with short labels.
/// For a reader only: the definition is the density.
fn element_formula(expr: &Atom) -> Result<String, WriterError> {
    let bar = super::heads::row(super::heads::BAR)?.1.space();
    let hat = super::heads::row(super::heads::HAT)?.1.space();
    const GREEK: [&str; 12] = [
        "mu", "nu", "rho", "sigma", "alpha", "beta", "gamma", "delta", "kappa", "lambda", "tau",
        "omega",
    ];
    let short = |a: AtomView| -> String {
        let t = a.to_canonical_string();
        let t = t.rsplit("::").next().unwrap_or(&t).to_owned();
        t.replace(['(', ')', ','], "")
    };
    let mut out: Vec<String> = Vec::new();
    for term in terms_of(expr.expand().as_view()) {
        let mut number = String::new();
        let mut metrics: Vec<(String, String, String)> = Vec::new();
        let mut dvs: Vec<(String, String)> = Vec::new();
        let mut occs: Vec<(String, String, Vec<String>)> = Vec::new();
        let mut other: Vec<String> = Vec::new();
        for fa in factors_of(term) {
            match fa {
                AtomView::Num(_) => number = fa.to_canonical_string(),
                AtomView::Fun(f) => {
                    let name = f.get_symbol().get_stripped_name().to_owned();
                    let args: Vec<String> = f.iter().map(&short).collect();
                    match name.as_str() {
                        "gbar" | "ghat" | "g" if args.len() == 2 => {
                            metrics.push((name.clone(), args[0].clone(), args[1].clone()))
                        }
                        "dv" if args.len() == 2 => dvs.push((args[0].clone(), args[1].clone())),
                        "occ" if args.len() >= 2 => {
                            occs.push((args[0].clone(), args[1].clone(), args[2..].to_vec()))
                        }
                        _ => other.push(format!("{name}({})", args.join(","))),
                    }
                }
                _ => other.push(fa.to_canonical_string()),
            }
        }
        // label -> (letter, space, position: 0 upper / 1 lower)
        let mut lab: HashMap<String, (String, &str, usize)> = HashMap::new();
        for (n, (kind, a, b)) in metrics.iter().enumerate() {
            let space = match kind.as_str() {
                "gbar" => bar,
                "ghat" => hat,
                _ => "",
            };
            let letter = GREEK
                .get(n)
                .map_or_else(|| format!("i{n}"), |s| (*s).to_owned());
            lab.insert(a.clone(), (letter.clone(), space, 0));
            lab.insert(b.clone(), (letter, space, 1));
        }
        let idx = |l: &String| match lab.get(l) {
            Some((x, _, 0)) => format!("^{x}"),
            Some((x, _, _)) => format!("_{x}"),
            None => format!("[{l}]"),
        };
        let space_of = |l: &String| lab.get(l).map_or("", |v| v.1);
        occs.sort();
        let mut parts: Vec<String> = Vec::new();
        for (k, field, labels) in &occs {
            let mut s = String::new();
            for (dk, dl) in &dvs {
                if dk == k {
                    s.push_str(&format!("d{}{} ", space_of(dl), idx(dl)));
                }
            }
            let lor: Vec<&String> = labels.iter().filter(|l| l.starts_with("lor")).collect();
            let mut f = field.clone();
            for l in &lor {
                f.push_str(space_of(l));
                f.push_str(&idx(l));
            }
            s.push_str(&f);
            parts.push(if s.contains(' ') { format!("({s})") } else { s });
        }
        parts.extend(other);
        let body = parts.join(" ");
        out.push(if number.is_empty() {
            body
        } else {
            format!("{number} {body}")
        });
    }
    Ok(if out.is_empty() {
        "0".into()
    } else {
        out.join(" + ")
    })
}

/// The pivots of `rows` (exact numbers): the indices of the rows that are a
/// basis of their span, taken in order (a row is a pivot when it is not a
/// combination of the earlier pivots), and for every row its exact
/// coefficients on the pivots (`row = sum_p coeff[p] * rows[pivot p]`; a pivot
/// row has 1 on itself).
///
/// # Errors
///
/// Rows of different lengths.
fn pivot_rows(rows: &[Vec<Atom>]) -> Result<(Vec<usize>, Vec<Vec<Atom>>), String> {
    let width = rows.first().map_or(0, Vec::len);
    if rows.iter().any(|r| r.len() != width) {
        return Err("rows of different lengths".into());
    }
    // echelon rows: (vector, its pivot column, its combination over the pivots)
    let mut ech: Vec<(Vec<Atom>, usize, Vec<Atom>)> = Vec::new();
    let mut pivots: Vec<usize> = Vec::new();
    let mut comb: Vec<Vec<Atom>> = Vec::new();
    for (r, row) in rows.iter().enumerate() {
        let mut v = row.clone();
        let mut c: Vec<Atom> = vec![Atom::Zero; pivots.len()];
        for (e, col, ec) in &ech {
            if v[*col].is_zero() {
                continue;
            }
            let f = (&v[*col] / &e[*col]).expand();
            for k in 0..width {
                v[k] = (&v[k] - &(&f * &e[k])).expand();
            }
            for (p, x) in ec.iter().enumerate() {
                c[p] = (&c[p] + &(&f * x)).expand();
            }
        }
        match v.iter().position(|x| !x.is_zero()) {
            None => comb.push(c),
            Some(col) => {
                let np = pivots.len();
                pivots.push(r);
                let mut ec: Vec<Atom> = c.iter().map(|x| (Atom::num(-1) * x).expand()).collect();
                ec.push(Atom::num(1));
                ech.push((v, col, ec));
                let mut own = vec![Atom::Zero; np + 1];
                own[np] = Atom::num(1);
                comb.push(own);
            }
        }
    }
    for c in &mut comb {
        c.resize(pivots.len(), Atom::Zero);
    }
    Ok((pivots, comb))
}

#[cfg(test)]
mod pivot_tests {
    use super::*;

    #[test]
    fn pivots_and_combinations_are_exact() {
        let n = |a: i64, b: i64| Atom::num((a, b));
        // rows: r0 = (1, 2), r1 = (2, 4) = 2 r0, r2 = (0, 1), r3 = (1/2, 3) = r0/2 + 2 r2
        let rows = vec![
            vec![n(1, 1), n(2, 1)],
            vec![n(2, 1), n(4, 1)],
            vec![n(0, 1), n(1, 1)],
            vec![n(1, 2), n(3, 1)],
        ];
        let (p, c) = pivot_rows(&rows).unwrap();
        assert_eq!(p, vec![0, 2]);
        for (r, row) in rows.iter().enumerate() {
            for k in 0..2 {
                let mut s = Atom::Zero;
                for (q, &pr) in p.iter().enumerate() {
                    s += &c[r][q] * &rows[pr][k];
                }
                assert!((s - &row[k]).expand().is_zero(), "row {r} column {k}");
            }
        }
        assert!((&c[1][0] - n(2, 1)).expand().is_zero());
        assert!((&c[3][1] - n(2, 1)).expand().is_zero());
    }
}

/// The writer may skip its second group-zero decision of a rule value only when a part with a
/// coefficient parameter was kept AND no part without one is present.
fn skip_second_check(kept: bool, unchecked: bool) -> bool {
    kept && !unchecked
}

#[cfg(test)]
mod living_flag {
    use super::skip_second_check;

    #[test]
    fn an_unchecked_part_keeps_the_second_check() {
        assert!(skip_second_check(true, false));
        assert!(
            !skip_second_check(true, true),
            "an unchecked part keeps the caller's check"
        );
        assert!(!skip_second_check(false, false));
        assert!(!skip_second_check(false, true));
    }
}
