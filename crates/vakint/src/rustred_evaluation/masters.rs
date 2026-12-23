//! Runtime master coefficients, with availability checked after exact cancellation.
//!
//! Input masters are unit-mass integrals in the package's FMFT/MATAD convention.
//! The caller restores target mass powers and measure normalization exactly once.

use crate::symbols::S;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use serde::Deserialize;
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::integer::Z;
use symbolica::domains::rational::{Q, Rational};
use symbolica::id::Replacement;
use symbolica::poly::factor::Factorize;
use symbolica::poly::series::SeriesDepth;

use super::data::{FileReference, LoopData, checked_bytes, failure};
use super::experimental::timing::MathSpan;
use super::{CandidateRoutedApplicationObserver, RustRedEvaluationError, RustRedMasterMode};
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{VakintError, VakintSettings, get_integer_from_atom};

#[derive(Deserialize)]
struct CoefficientMetadata {
    epsilon_power: i64,
    symbolic: bool,
    numerical: bool,
    significant_digits: Option<u32>,
    #[serde(default)]
    absolute_error: Option<String>,
    #[serde(default)]
    error_quality: Option<String>,
}

#[derive(Deserialize)]
struct MasterMetadata {
    master_id: String,
    loop_count: usize,
    family_sha256: String,
    powers: Vec<i64>,
    parent_graph: String,
    #[serde(default)]
    exact_basis_expression: Option<String>,
    coefficients: Vec<CoefficientMetadata>,
    files: BTreeMap<String, FileReference>,
}

#[derive(Debug)]
pub(crate) struct Coefficient {
    pub(crate) exact: Option<String>,
    pub(crate) numerical: Option<String>,
    pub(crate) significant_digits: Option<u32>,
    pub(crate) absolute_error: Option<String>,
    pub(crate) error_is_bounded: bool,
}

#[derive(Debug)]
pub(crate) struct Master {
    pub(crate) identity: String,
    pub(crate) loop_count: usize,
    pub(crate) coefficients: BTreeMap<i64, Coefficient>,
    graph: String,
    pub(crate) metadata: serde_json::Value,
    pub(crate) data: Option<Arc<LoopData>>,
    parsed_basis: OnceLock<Option<Atom>>,
    parsed_names: OnceLock<Vec<Atom>>,
    /// [`Master::gamma_closed_form_check`], decided once per record.
    closed_form: OnceLock<GammaClosedForm>,
}

/// Whether the exact basis expression of a master serves as its closed form
/// past the declared rows ([`Master::gamma_closed_form`]). Decided once per
/// master record, so once per catalogue and master, the first time a request
/// needs an order past the declared rows.
#[derive(Debug)]
pub(crate) enum GammaClosedForm {
    /// No exact basis expression, or one that is not Gamma-only.
    Absent,
    /// Gamma-only, and its series reproduces all `rows` declared exact rows.
    Consistent { rows: usize },
    /// Gamma-only, but not confirmed by the declared rows: not used, and the
    /// master ends at its declared rows.
    Rejected(GammaClosedFormMismatch),
}

/// A Gamma-only exact basis expression that the declared exact rows of its
/// master do not confirm. It is logged as a warning when it is found, once
/// per catalogue and master.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct GammaClosedFormMismatch {
    /// The data identity of the master, its loop count, name and data version.
    pub(crate) master: String,
    /// The exact basis expression as the data records it.
    pub(crate) basis: String,
    /// One line per declared exact row that disagrees or cannot be read, or
    /// why no row could be compared.
    pub(crate) disagreements: Vec<String>,
}

impl std::fmt::Display for GammaClosedFormMismatch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "RustRed master {}: its Gamma-only exact basis expression {} is not confirmed by its declared exact rows, so no order past them is derived from it and the master ends at its declared rows:\n  - {}",
            self.master,
            self.basis,
            self.disagreements.join("\n  - ")
        )
    }
}

#[cfg(test)]
thread_local! {
    /// The consistency checks of Gamma closed forms run on this thread, so
    /// that tests can see that a catalogue pays for each master's check once.
    pub(crate) static GAMMA_CLOSED_FORM_CHECKS: std::cell::Cell<usize> =
        const { std::cell::Cell::new(0) };
}

impl Master {
    // Catalog records are immutable once published. Cache parser-resolved
    // metadata on that record, never across data snapshots or user settings.
    pub(crate) fn basis_expression(&self) -> Option<&Atom> {
        self.parsed_basis
            .get_or_init(|| {
                self.metadata["exact_basis_expression"]
                    .as_str()
                    .and_then(|value| vk_parse!(value).ok())
            })
            .as_ref()
    }

    pub(crate) fn names(&self) -> &[Atom] {
        self.parsed_names.get_or_init(|| {
            [
                self.identity.as_str(),
                self.metadata["name"].as_str().unwrap_or(""),
            ]
            .into_iter()
            .filter(|name| !name.is_empty())
            .filter_map(|name| vk_parse!(name).ok())
            .collect()
        })
    }

    /// The lowest Laurent order of the master: `ε^-L` for an `L`-loop
    /// vacuum master, or a lower order shipped by its data.
    fn leading_power(&self) -> Result<i64, RustRedEvaluationError> {
        let loops = -i64::try_from(self.loop_count).map_err(failure)?;
        Ok(self
            .coefficients
            .keys()
            .next()
            .map_or(loops, |lowest| loops.min(*lowest)))
    }

    /// The last order through which every Laurent coefficient from
    /// [`Self::leading_power`] on is available (`leading_power - 1` if none).
    fn known_through(&self, leading_power: i64) -> i64 {
        let mut last = leading_power - 1;
        while self.coefficients.contains_key(&(last + 1)) {
            last += 1;
        }
        last
    }

    /// The exact basis expression when it is written in Gamma functions alone:
    /// exact numbers, the regulator `ep`, integer powers and `Gam(a,b) =
    /// exp(b·ep·γ_E)·Γ(a+b·ep)` with integers `a` and `b` (not a pole of Γ),
    /// such as the one-loop tadpole `-Gam(1,1)/(ep*(ep-1))` and its products.
    /// Every Laurent coefficient of such an expression is exact: a polynomial
    /// with rational coefficients in `π²` and odd `ζ` values, without `γ_E`.
    /// Whether it is used for the master is [`Self::gamma_closed_form`].
    fn gamma_only_basis(&self) -> Option<&Atom> {
        let basis = self.basis_expression()?;
        let gam = vk_symbol!("Gam");
        let mut closed = true;
        basis.visitor(&mut |part| {
            closed &= match part {
                AtomView::Var(variable) => variable.get_symbol() == S.form_epsilon,
                AtomView::Fun(function) if function.get_symbol() == gam => {
                    let arguments: Vec<_> = function.iter().map(get_integer_from_atom).collect();
                    matches!(arguments.as_slice(), [Some(a), Some(b)] if *b != 0 || *a > 0)
                }
                AtomView::Fun(_) => false,
                AtomView::Pow(power) => get_integer_from_atom(power.get_base_exp().1).is_some(),
                AtomView::Num(number) => {
                    !matches!(number.get_coeff_view(), CoefficientView::Float(_, _))
                }
                _ => true,
            };
            closed
        });
        closed.then_some(basis)
    }

    /// The closed form of the master: its [`Self::gamma_only_basis`], when
    /// the series of that expression reproduces the declared exact rows
    /// ([`Self::gamma_closed_form_check`]). Only then are orders past the
    /// declared rows derived from it.
    fn gamma_closed_form(&self) -> Option<&Atom> {
        match self.gamma_closed_form_check() {
            GammaClosedForm::Consistent { .. } => self.basis_expression(),
            GammaClosedForm::Absent | GammaClosedForm::Rejected(_) => None,
        }
    }

    /// Whether the [`Self::gamma_only_basis`] agrees with the declared rows,
    /// checked on first use and kept on the record, so the check is paid once
    /// per catalogue and master.
    ///
    /// The series of the expression must equal every declared exact row: a
    /// row with a symbolic formula free of floating-point numbers, compared
    /// exactly after both sides are written in the same constants. Rows that
    /// are numerical only, or whose formula holds floating-point numbers, are
    /// not compared, and at least one exact row is required. A row that
    /// differs or cannot be read, no exact row, or an expression that cannot
    /// be expanded through the last exact row rejects the closed form: the
    /// master then ends at its declared rows (the truncation guard refuses a
    /// deeper request), and the mismatch is logged as a warning, once.
    pub(crate) fn gamma_closed_form_check(&self) -> &GammaClosedForm {
        self.closed_form.get_or_init(|| {
            let check = self.check_gamma_closed_form();
            match &check {
                GammaClosedForm::Absent => {}
                GammaClosedForm::Consistent { rows } => log::debug!(
                    "RustRed master {}: its Gamma closed form reproduces its {rows} declared exact rows",
                    self.description()
                ),
                GammaClosedForm::Rejected(mismatch) => log::warn!("{mismatch}"),
            }
            check
        })
    }

    /// The data identity of the master, its loop count, name and data version.
    fn description(&self) -> String {
        let data = self
            .data
            .as_ref()
            .map(|data| format!(", data {}", data.manifest.version))
            .unwrap_or_default();
        match self.metadata["name"].as_str() {
            Some(name) => format!("{} ({}-loop {name}{data})", self.identity, self.loop_count),
            None => format!("{} ({}-loop{data})", self.identity, self.loop_count),
        }
    }

    fn check_gamma_closed_form(&self) -> GammaClosedForm {
        #[cfg(test)]
        GAMMA_CLOSED_FORM_CHECKS.with(|checks| checks.set(checks.get() + 1));
        let Some(basis) = self.gamma_only_basis() else {
            return GammaClosedForm::Absent;
        };
        let mut disagreements = Vec::new();
        let mut rows = BTreeMap::new();
        for (&power, coefficient) in &self.coefficients {
            let Some(formula) = &coefficient.exact else {
                continue;
            };
            let row = match vk_parse!(formula) {
                Ok(row) if MasterCatalog::finite_precision(&row).is_some() => continue,
                Ok(row) => crate::hpl::normalize_constants(row.as_view())
                    .map_err(|error| error.to_string()),
                Err(error) => Err(error.to_string()),
            };
            match row {
                Ok(row) => {
                    rows.insert(power, row);
                }
                Err(error) => disagreements.push(format!(
                    "ε^{power}: the declared exact row cannot be read: {error}"
                )),
            }
        }
        match (rows.keys().next(), rows.keys().next_back()) {
            (Some(&first), Some(&last)) => match self.gamma_basis_orders(basis, first, last) {
                Ok(derived) => {
                    for (power, row) in &rows {
                        let value = &derived[power];
                        if !(value - row).expand().is_zero() {
                            disagreements
                                .push(format!("ε^{power}: declared {row}, closed form {value}"));
                        }
                    }
                }
                Err(error) => disagreements.push(format!(
                    "the expression cannot be expanded through ε^{last}: {error}"
                )),
            },
            _ if disagreements.is_empty() => {
                disagreements.push("no declared exact row to compare it with".into());
            }
            _ => {}
        }
        if disagreements.is_empty() {
            return GammaClosedForm::Consistent { rows: rows.len() };
        }
        GammaClosedForm::Rejected(GammaClosedFormMismatch {
            master: self.description(),
            basis: self.metadata["exact_basis_expression"]
                .as_str()
                .map_or_else(|| basis.to_string(), str::to_owned),
            disagreements,
        })
    }

    /// The Laurent coefficients `from..=through` (zeros included) derived from
    /// the [`Self::gamma_closed_form`] of the master, or `None` without one.
    fn gamma_closed_form_orders(
        &self,
        from: i64,
        through: i64,
    ) -> Result<Option<BTreeMap<i64, Atom>>, VakintError> {
        let Some(basis) = self.gamma_closed_form() else {
            return Ok(None);
        };
        self.gamma_basis_orders(basis, from, through).map(Some)
    }

    /// The Laurent coefficients `from..=through` (zeros included) of a
    /// [`Self::gamma_only_basis`], whether or not the rows confirm it.
    fn gamma_basis_orders(
        &self,
        basis: &Atom,
        from: i64,
        through: i64,
    ) -> Result<BTreeMap<i64, Atom>, VakintError> {
        // Every Gamma factor and inverted polynomial is expanded through
        // `ε^depth`; the poles of the closed form lower the orders this leaves
        // exact, so the depth grows until they reach `through`. Every depth is
        // checked before its expansion runs.
        let too_deep = || {
            failure(format!(
                "Gamma closed form needs orders beyond ε^{MAX_GAMMA_EXPANSION_DEPTH}"
            ))
        };
        let loops = i64::try_from(self.loop_count).map_err(failure)?;
        let mut depth = through
            .max(0)
            .checked_add(loops)
            .and_then(|depth| depth.checked_add(2))
            .filter(|depth| *depth <= MAX_GAMMA_EXPANSION_DEPTH)
            .ok_or_else(too_deep)?;
        let series = loop {
            let series = ExactLaurent::of(basis.as_view(), depth)?;
            if series.order.is_none_or(|order| order > through) {
                break series;
            }
            if depth >= MAX_GAMMA_EXPANSION_DEPTH {
                return Err(too_deep().into());
            }
            depth = depth.saturating_mul(2).min(MAX_GAMMA_EXPANSION_DEPTH);
        };
        (from..=through)
            .map(|power| {
                let coefficient = series.coefficient(power);
                Ok((
                    power,
                    crate::hpl::normalize_constants(coefficient.as_view())?,
                ))
            })
            .collect()
    }
}

/// `(-1)^k ζ(k)/k` for `k = 0..=depth` (zero below 2), the Taylor
/// coefficients of `log(exp(γ_E z)·Γ(1+z))`, with `ζ(2n) = (-1)^(n+1) B_(2n)
/// (2π)^(2n) / (2 (2n)!)` as the master rows write it, so that the series
/// holds rational numbers, odd `ζ(k)` and `π` only.
fn log_gamma_coefficients(depth: usize) -> Vec<Atom> {
    let pi = Atom::var(Symbol::PI);
    // Bernoulli numbers B_m = -1/(m+1) Σ_(k<m) C(m+1,k) B_k.
    let mut bernoulli = vec![Atom::num(1)];
    let mut factorial = Atom::num(1);
    let mut coefficients = vec![Atom::Zero; depth.min(1) + 1];
    for m in 1..=depth as i64 {
        let mut binomial = Atom::num(1);
        let mut sum = Atom::Zero;
        for (k, value) in (0_i64..).zip(&bernoulli) {
            sum += &binomial * value;
            binomial = binomial * Atom::num(m + 1 - k) / Atom::num(k + 1);
        }
        bernoulli.push(-sum / Atom::num(m + 1));
        factorial *= Atom::num(m);
        let zeta = match m {
            1 => continue,
            m if m % 2 == 1 => -symbolica::transcendental::zeta().call(Atom::num(m)),
            m => {
                let sign = if m % 4 == 2 { 1 } else { -1 };
                Atom::num(sign) * &bernoulli[m as usize] * (Atom::num(2) * &pi).pow(Atom::num(m))
                    / (Atom::num(2) * &factorial)
            }
        };
        coefficients.push((zeta / Atom::num(m)).expand());
    }
    coefficients
}

/// The largest power [`ExactLaurent::pow`] expands.
const MAX_CLOSED_FORM_POWER: u64 = 1024;

/// The deepest order through which [`Master::gamma_basis_orders`] expands the
/// Gamma factors of a closed form.
const MAX_GAMMA_EXPANSION_DEPTH: i64 = 1024;

/// A Laurent series in `ep` with exact coefficients: `coefficients[i]`
/// multiplies `ep^(valuation + i)`, and every order below `order` is known
/// (`None`: an exact Laurent polynomial). The arithmetic of a
/// [`Master::gamma_only_basis`], without a general series expansion.
struct ExactLaurent {
    valuation: i64,
    coefficients: Vec<Atom>,
    order: Option<i64>,
}

impl ExactLaurent {
    /// Keeps the known orders and drops leading exact zeros.
    fn new(valuation: i64, mut coefficients: Vec<Atom>, order: Option<i64>) -> Self {
        if let Some(order) = order {
            coefficients.truncate(usize::try_from(order - valuation).unwrap_or(0));
        }
        let zeros = coefficients
            .iter()
            .take_while(|value| value.is_zero())
            .count();
        coefficients.drain(..zeros);
        let valuation = if coefficients.is_empty() {
            order.unwrap_or(0)
        } else {
            valuation + zeros as i64
        };
        Self {
            valuation,
            coefficients,
            order,
        }
    }

    fn constant(value: Atom) -> Self {
        Self::new(0, vec![value], None)
    }

    /// `m + b·ε`.
    fn linear(m: i64, b: i64) -> Self {
        Self::new(0, vec![Atom::num(m), Atom::num(b)], None)
    }

    fn end(&self) -> i64 {
        self.valuation + self.coefficients.len() as i64
    }

    fn coefficient(&self, power: i64) -> Atom {
        usize::try_from(power - self.valuation)
            .ok()
            .and_then(|index| self.coefficients.get(index))
            .cloned()
            .unwrap_or(Atom::Zero)
    }

    fn min_order(left: Option<i64>, right: Option<i64>) -> Option<i64> {
        match (left, right) {
            (Some(left), Some(right)) => Some(left.min(right)),
            (order, None) | (None, order) => order,
        }
    }

    fn add(&self, other: &Self) -> Self {
        let valuation = self.valuation.min(other.valuation);
        let coefficients = (valuation..self.end().max(other.end()))
            .map(|power| (self.coefficient(power) + other.coefficient(power)).expand())
            .collect();
        Self::new(
            valuation,
            coefficients,
            Self::min_order(self.order, other.order),
        )
    }

    fn mul(&self, other: &Self) -> Self {
        let valuation = self.valuation + other.valuation;
        let order = Self::min_order(
            self.order.map(|order| order + other.valuation),
            other.order.map(|order| order + self.valuation),
        );
        let mut end = self.end() + other.end() - 1;
        if self.coefficients.is_empty() || other.coefficients.is_empty() {
            end = valuation;
        }
        if let Some(order) = order {
            end = end.min(order);
        }
        let coefficients = (valuation..end)
            .map(|power| {
                let mut sum = Atom::Zero;
                for (index, left) in (self.valuation..).zip(&self.coefficients) {
                    sum += left * other.coefficient(power - index);
                }
                sum.expand()
            })
            .collect();
        Self::new(valuation, coefficients, order)
    }

    /// The inverse; an exact polynomial is inverted through `ε^depth`.
    fn inverse(&self, depth: i64) -> Result<Self, VakintError> {
        let leading = self
            .coefficients
            .first()
            .ok_or_else(|| failure("Gamma closed form divides by a series without known terms"))?;
        let valuation = -self.valuation;
        let order = self
            .order
            .map_or(depth.max(valuation) + 1, |order| order - 2 * self.valuation);
        let inverse_leading = (Atom::num(1) / leading).expand();
        let mut coefficients: Vec<Atom> = Vec::new();
        for n in 0..usize::try_from(order - valuation).unwrap_or(0) {
            let mut sum = Atom::Zero;
            for (k, previous) in coefficients.iter().enumerate() {
                if let Some(value) = self.coefficients.get(n - k) {
                    sum += value * previous;
                }
            }
            coefficients.push(if n == 0 {
                inverse_leading.clone()
            } else {
                (-sum * &inverse_leading).expand()
            });
        }
        Ok(Self::new(valuation, coefficients, Some(order)))
    }

    /// `self^exponent` by binary exponentiation, for `|exponent|` at most
    /// [`MAX_CLOSED_FORM_POWER`].
    fn pow(&self, exponent: i64, depth: i64) -> Result<Self, VakintError> {
        if exponent.unsigned_abs() > MAX_CLOSED_FORM_POWER {
            return Err(failure(format!(
                "Gamma closed form power {exponent} exceeds {MAX_CLOSED_FORM_POWER}"
            ))
            .into());
        }
        let mut base = if exponent < 0 {
            self.inverse(depth)?
        } else {
            Self::new(self.valuation, self.coefficients.clone(), self.order)
        };
        let mut power = Self::constant(Atom::num(1));
        let mut remaining = exponent.unsigned_abs();
        while remaining > 0 {
            if remaining & 1 == 1 {
                power = power.mul(&base);
            }
            remaining >>= 1;
            if remaining > 0 {
                base = base.mul(&base);
            }
        }
        Ok(power)
    }

    /// `Gam(a,b) = R_a(z)·exp(γ_E z)Γ(1+z)` with `z = b·ε`, where
    /// `Γ(a+z) = R_a(z)·Γ(1+z)` and `R_a` is a product of factors `(m+z)` or
    /// their inverses, and `exp(γ_E z)Γ(1+z) = exp(Σ_(k≥2) (-1)^k ζ(k) z^k/k)`
    /// through `ε^depth`.
    fn gam(a: i64, b: i64, depth: i64) -> Result<Self, VakintError> {
        let depth = depth.max(0);
        let terms = usize::try_from(depth).map_err(failure)?;
        let logarithm: Vec<Atom> = log_gamma_coefficients(terms)
            .into_iter()
            .zip(0_i64..)
            .map(|(value, k)| (value * Atom::num(b).pow(Atom::num(k))).expand())
            .collect();
        // exp(Σ l_k ε^k) = Σ e_n ε^n with n·e_n = Σ_(k=1..=n) k·l_k·e_(n-k).
        let mut exponential = vec![Atom::num(1)];
        for n in 1..=terms {
            let mut sum = Atom::Zero;
            for k in 1..=n {
                sum += Atom::num(k as i64) * &logarithm[k] * &exponential[n - k];
            }
            exponential.push((sum / Atom::num(n as i64)).expand());
        }
        let mut series = Self::new(0, exponential, Some(depth + 1));
        for m in 1..a {
            series = series.mul(&Self::linear(m, b));
        }
        for m in a..=0 {
            series = series.mul(&Self::linear(m, b).inverse(depth)?);
        }
        Ok(series)
    }

    /// The series of a [`Master::gamma_only_basis`], every Gamma factor and
    /// inverted polynomial expanded through `ε^depth`.
    fn of(expression: AtomView, depth: i64) -> Result<Self, VakintError> {
        let not_closed = || failure("not a Gamma closed form");
        match expression {
            AtomView::Num(_) => Ok(Self::constant(expression.to_owned())),
            AtomView::Var(variable) if variable.get_symbol() == S.form_epsilon => {
                Ok(Self::new(1, vec![Atom::num(1)], None))
            }
            AtomView::Add(add) => add
                .iter()
                .try_fold(Self::constant(Atom::Zero), |sum, term| {
                    Ok(sum.add(&Self::of(term, depth)?))
                }),
            AtomView::Mul(mul) => mul
                .iter()
                .try_fold(Self::constant(Atom::num(1)), |product, factor| {
                    Ok(product.mul(&Self::of(factor, depth)?))
                }),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = get_integer_from_atom(exponent).ok_or_else(not_closed)?;
                Self::of(base, depth)?.pow(exponent, depth)
            }
            AtomView::Fun(function) if function.get_symbol() == vk_symbol!("Gam") => {
                let arguments: Vec<_> = function.iter().map(get_integer_from_atom).collect();
                let [Some(a), Some(b)] = arguments.as_slice() else {
                    return Err(not_closed().into());
                };
                Self::gam(*a, *b, depth)
            }
            _ => Err(not_closed().into()),
        }
    }
}

#[derive(Debug)]
pub(crate) struct MasterCatalog {
    pub(crate) version: String,
    coefficient_tag: Atom,
    pub(crate) masters: BTreeMap<Atom, Master>,
    pub(crate) constants: BTreeMap<Atom, crate::inspection::FiniteSource>,
    /// Defining integrals of `constants`, from data or the legacy fallback.
    pub(crate) constant_definitions: BTreeMap<Atom, Atom>,
    /// The constants of `constant_definitions` whose definition was rebuilt
    /// from legacy metadata (no recorded `symbolic_definition`).
    pub(crate) legacy_constant_definitions: std::collections::BTreeSet<Atom>,
    family_graphs: BTreeMap<Atom, String>,
    basis_aliases: BTreeMap<Atom, Atom>,
}

/// A declaration read from a native application's authenticated terminal inventory.
/// It supplies declarations only, never numerical coefficients or invented graphs.
#[derive(Clone, Debug)]
pub(crate) struct BareMasterDeclaration {
    pub(crate) application_path: std::path::PathBuf,
}

pub(crate) type BareMasterDeclarations = BTreeMap<Atom, BareMasterDeclaration>;

/// `Σ master · combine_exact(Σ its contributions)` for a reduction collected
/// per master symbol. Equal in value to `combine_exact` of the whole sum, but
/// never expands all masters and channels over one common denominator: every
/// consumer recombines master by master anyway
/// ([`MasterCatalog::combine_master_coefficients`]), and the whole-sum
/// expansion of a large ordered batch is what exhausts memory (tens of GB).
pub(crate) fn combine_per_master(per_master: BTreeMap<Atom, Vec<Atom>>) -> Atom {
    Atom::sum(
        per_master
            .into_iter()
            .map(|(master, contributions)| master * combine_exact(Atom::sum(contributions))),
    )
}

pub(crate) fn combine_exact(expression: Atom) -> Atom {
    let expression = expression.expand();
    // Symbolica's rational canonicalization requires exact coefficients.
    // In particular, `together` currently corrupts powers in sums with
    // floating coefficients, so numerical expressions stay expanded.
    if MasterCatalog::has_floating_coefficients(&expression) {
        expression
    } else {
        together_over_shared_remainder(&expression)
            .or_else(|| together_gaussian_laurent(&expression))
            .or_else(|| together_over_denominator_groups(&expression).ok())
            .unwrap_or_else(|| expression.together())
    }
}

/// Keep the variable order and coefficient field of the original conversion
/// while collecting terms with the same denominator. Those two choices affect
/// the signs and leading coefficients of Symbolica's canonical factors.
struct ExactDenominatorGroups {
    expression: Atom,
    variables: Arc<Vec<symbolica::poly::PolyVariable>>,
    complex: bool,
    phase: Atom,
}

impl ExactDenominatorGroups {
    fn new(expanded: &Atom) -> Result<Self, &'static str> {
        let complex = expanded.as_view().has_complex_coefficients();
        let mut seen_factors = BTreeSet::new();
        let mut factors_in_order = Vec::new();
        let mut denominators = BTreeMap::<Atom, (Atom, Atom)>::new();
        let mut groups = BTreeMap::<Atom, Vec<Atom>>::new();
        let terms = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            term => vec![term],
        };
        let term_count = terms.len();
        for term in terms {
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                factor => vec![factor],
            };
            for factor in &factors {
                if seen_factors.insert(factor.to_owned()) {
                    factors_in_order.push(factor.to_owned());
                }
            }
            let (denominator, numerator): (Vec<_>, Vec<_>) =
                factors.into_iter().partition(|factor| {
                    let AtomView::Pow(power) = factor else {
                        return false;
                    };
                    get_integer_from_atom(power.get_base_exp().1).is_some_and(|power| power < 0)
                });
            let denominator = Atom::product(denominator);
            let (key, coefficient) = match denominators.entry(denominator) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    let key = entry.key();
                    let normalized =
                        Self::canonicalize(key, None, key.as_view().has_complex_coefficients())?;
                    let factors = match normalized.as_view() {
                        AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                        factor => vec![factor],
                    };
                    let (coefficients, factors): (Vec<_>, Vec<_>) = factors
                        .into_iter()
                        .partition(|factor| matches!(factor, AtomView::Num(_)));
                    entry.insert((Atom::product(factors), Atom::product(coefficients)))
                }
            };
            groups
                .entry(key.clone())
                .or_default()
                .push(Atom::product(numerator) * &*coefficient);
        }
        if groups.len() == term_count {
            return Err("distinct_denominator_groups");
        }
        let expression = Atom::sum(
            groups
                .iter()
                .map(|(denominator, numerators)| denominator * Atom::sum(numerators)),
        );
        if expression == *expanded {
            return Err("unchanged_denominator_groups");
        }
        let phase = if complex {
            Self::common_phase(expanded)
        } else {
            Atom::num(1)
        };
        let expression = if phase.is_one() {
            expression
        } else {
            // Scale the collected numerators without expanding the groups.
            Atom::sum(groups.into_iter().map(|(denominator, numerators)| {
                denominator * Atom::sum(numerators.into_iter().map(|value| value / &phase))
            }))
        };
        let mut seen_variables = std::collections::HashSet::new();
        let mut variables = Vec::new();
        for factor in factors_in_order {
            for variable in Self::raw_variables(factor.as_view(), complex)? {
                if seen_variables.insert(variable.clone()) {
                    variables.push(variable);
                }
            }
        }
        Ok(Self {
            expression,
            variables: Arc::new(variables),
            complex,
            phase,
        })
    }

    /// Keep a native numeric phase outside real polynomial arithmetic. An exact
    /// real quotient is required even inside opaque functions and root bases.
    fn common_phase(expanded: &Atom) -> Atom {
        let mut exact = true;
        expanded.visitor(&mut |part| {
            if let AtomView::Num(number) = part {
                exact &= matches!(
                    number.get_coeff_view(),
                    CoefficientView::Natural(..) | CoefficientView::Large(..)
                );
            }
            exact
        });
        if !exact {
            return Atom::num(1);
        }
        let real_quotient = |phase: &Atom| {
            !(expanded / phase)
                .expand()
                .as_view()
                .has_complex_coefficients()
        };
        let imaginary = Atom::num(symbolica::domains::float::Complex::new(
            Rational::from(0),
            Rational::from(1),
        ));
        if real_quotient(&imaginary) {
            return imaginary;
        }
        let first = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().next().unwrap(),
            term => term,
        };
        let phase = SplitTerm::new(first).coefficient;
        if !phase.is_zero() && phase.as_view().has_complex_coefficients() && real_quotient(&phase) {
            phase
        } else {
            Atom::num(1)
        }
    }

    /// The raw converter appends variables in first-seen order and treats a
    /// function as one opaque variable. Its public wrapper additionally reduces
    /// rational-power bases; doing that per factor would change the global map.
    fn raw_variables(
        factor: AtomView<'_>,
        complex: bool,
    ) -> Result<Vec<symbolica::poly::PolyVariable>, &'static str> {
        if let AtomView::Num(number) = factor {
            let coefficient = number.get_coeff_view();
            // Native exact numbers have no variables. In particular, avoid
            // repeatedly constructing the algebraic embedding of numeric i.
            if matches!(
                coefficient,
                CoefficientView::Natural(..) | CoefficientView::Large(..)
            ) && (complex || coefficient.is_real())
            {
                return Ok(Vec::new());
            }
        }
        let empty = Arc::new(Vec::new());
        if complex {
            let field = symbolica::domains::algebraic::AlgebraicExtension::complex(Q);
            factor
                .to_factorized_rational_polynomial_impl::<_, _, u32>(&field, &field, &empty)
                .map(|polynomial| polynomial.get_variables().to_vec())
                .map_err(|_| "unsupported_group_conversion")
        } else {
            factor
                .to_factorized_rational_polynomial_impl::<_, _, u32>(&Q, &Z, &empty)
                .map(|polynomial| polynomial.get_variables().to_vec())
                .map_err(|_| "unsupported_group_conversion")
        }
    }

    fn combine(self) -> Result<Atom, &'static str> {
        let expression = if self.phase.is_one() {
            self.expression
        } else {
            let real = Self::canonicalize(&self.expression, Some(self.variables.clone()), false)?;
            self.phase * real
        };
        // Both conversions retain the original raw variable order. Restore the
        // original Q(i) field even when coefficients cancel to a real result.
        Self::canonicalize(&expression, Some(self.variables), self.complex)
    }

    fn canonicalize(
        expression: &Atom,
        variables: Option<Arc<Vec<symbolica::poly::PolyVariable>>>,
        complex: bool,
    ) -> Result<Atom, &'static str> {
        if complex {
            use symbolica::domains::{
                algebraic::{AlgebraicExtension, AlgebraicNumber},
                float::{Complex, FloatField},
                rational::RationalField,
            };

            let field = AlgebraicExtension::complex(Q);
            let polynomial = expression
                .try_to_factorized_rational_polynomial::<_, _, u32>(&field, &field, variables)
                .map_err(|_| "unsupported_group_conversion")?;
            // As in together(), restore native exact complex coefficients.
            // FloatField<Complex<Rational>> performs no floating arithmetic.
            let exact = |coefficient: &AlgebraicNumber<RationalField>| {
                Complex::new(
                    coefficient.poly().get_constant(),
                    coefficient
                        .poly()
                        .coefficient(&[1])
                        .unwrap_or(Rational::from(0)),
                )
            };
            let native = FloatField::from_rep(Complex::new(Rational::from(0), Rational::from(1)));
            let numerator = Atom::num(exact(&polynomial.numer_coeff))
                * polynomial
                    .numerator
                    .map_coeff(exact, native.clone())
                    .to_expression();
            let mut denominator = Atom::num(exact(&polynomial.denom_coeff));
            for (factor, exponent) in polynomial.denominators {
                denominator *= factor
                    .map_coeff(exact, native.clone())
                    .to_expression()
                    .pow(exponent);
            }
            Ok(numerator / denominator)
        } else {
            let polynomial = expression
                .try_to_factorized_rational_polynomial::<_, _, u32>(&Q, &Z, variables)
                .map_err(|_| "unsupported_group_conversion")?;
            let numerator =
                Atom::num(polynomial.numer_coeff) * polynomial.numerator.to_expression();
            let mut denominator = Atom::num(polynomial.denom_coeff);
            for (factor, exponent) in polynomial.denominators {
                denominator *= factor.to_expression().pow(exponent);
            }
            Ok(numerator / denominator)
        }
    }
}

fn together_over_denominator_groups(expanded: &Atom) -> Result<Atom, &'static str> {
    // Discovery and collection cost more than they save on short sums.
    if expanded.as_view().nterms() < 16 {
        return Err("small_group_sum");
    }
    ExactDenominatorGroups::new(expanded)?.combine()
}

/// `together` of an expanded Laurent polynomial with Gaussian rational
/// coefficients, assembled without converting it term by term.
///
/// `together` converts a sum into a factorized rational polynomial one term
/// at a time; every addition multiplies by the cofactors and tries to divide
/// the growing numerator by each denominator factor. For the Laurent series
/// of a five-loop result in its symbolic master coefficients (function
/// indeterminates, so Symbolica's direct polynomial conversion does not
/// apply) that is quadratic in the number of terms and takes hours.
///
/// With an imaginary coefficient, `together` works over Q(i), where its normal
/// form normalizes neither the numerator nor the overall constants, and
/// monomial denominator factors are already monic. Its result is therefore
/// `expand(e·D)/D` for the least monomial `D` that clears every negative power:
/// for each symbol of `D` some term of `e·D` is free of it, so nothing
/// cancels. The value is assembled exactly as `together` assembles its normal
/// form. Returns `None` unless the sum has an imaginary coefficient and every
/// term is a product of exact numbers, symbols and function calls raised to
/// integer powers, with negative powers on symbols only.
fn together_gaussian_laurent(expanded: &Atom) -> Option<Atom> {
    let AtomView::Add(sum) = expanded.as_view() else {
        return None;
    };
    if !expanded.as_view().has_complex_coefficients() {
        return None;
    }
    let mut clearing = BTreeMap::<Symbol, i64>::new();
    for term in sum.iter() {
        let factors: Vec<_> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            view => vec![view],
        };
        for factor in factors {
            match factor {
                AtomView::Num(number) => {
                    if !matches!(
                        number.get_coeff_view(),
                        CoefficientView::Natural(..) | CoefficientView::Large(..)
                    ) {
                        return None;
                    }
                }
                AtomView::Var(_) | AtomView::Fun(_) => {}
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    let exponent = get_integer_from_atom(exponent)?;
                    if exponent == 0 || exponent.unsigned_abs() > u64::from(u32::MAX) {
                        return None;
                    }
                    match base {
                        AtomView::Var(variable) if exponent < 0 => {
                            let power = clearing.entry(variable.get_symbol()).or_insert(0);
                            *power = (*power).max(-exponent);
                        }
                        AtomView::Var(_) | AtomView::Fun(_) if exponent > 0 => {}
                        _ => return None,
                    }
                }
                AtomView::Add(_) | AtomView::Mul(_) => return None,
            }
        }
    }
    let numerator = if clearing.is_empty() {
        expanded.clone()
    } else {
        let mut clearing_monomial = Atom::num(1);
        for (symbol, power) in &clearing {
            clearing_monomial *= Atom::var(*symbol).pow(Atom::num(*power));
        }
        Atom::sum(sum.iter().map(|term| term.to_owned() * &clearing_monomial))
    };
    // `together_into` over Q(i): numer_coeff · numerator / (denom_coeff · ∏ factor^power)
    // with both coefficients one.
    let one = || {
        Atom::num(symbolica::domains::float::Complex::new(
            Rational::from(1),
            Rational::from(0),
        ))
    };
    let num = one() * numerator;
    let mut den = one();
    for (symbol, power) in clearing {
        den *= Atom::var(symbol).pow(Atom::num(power));
    }
    Some(num / den)
}

/// `together` of an expanded sum whose terms differ only by rational multiples
/// of powers of one symbol, computed from a single term.
///
/// `together` converts every term separately and factors each polynomial
/// denominator it meets, over Q(i) when the measure contributes the imaginary
/// unit. An exact coefficient expanded in the regulator repeats one large
/// denominator in every term, which is then factored once per regulator power.
/// Here the terms are first summed into one polynomial times their common
/// remainder, whose univariate denominators are factored once over Z.
///
/// The normal form depends on the variable order only through the sign and
/// leading coefficient of multivariate numerators and denominator factors.
/// Both are order independent when the numerator is a univariate polynomial
/// times a monomial and every polynomial denominator is univariate and
/// nonzero, which is required here. Returns `None` otherwise.
fn together_over_shared_remainder(expanded: &Atom) -> Option<Atom> {
    let AtomView::Add(sum) = expanded.as_view() else {
        return None;
    };
    let terms: Vec<_> = sum.iter().map(SplitTerm::new).collect();
    // Every term must share its remainder; exactly one symbol carries the
    // varying integer powers.
    let mut varying = None;
    for term in &terms[1..] {
        if term.remainder != terms[0].remainder {
            return None;
        }
        for (symbol, _) in term.powers.iter().chain(&terms[0].powers) {
            if term.power(*symbol) != terms[0].power(*symbol) {
                match varying {
                    None => varying = Some(*symbol),
                    Some(variable) if variable == *symbol => {}
                    Some(_) => return None,
                }
            }
        }
    }
    let variable = varying?;
    let mut remainder = Vec::with_capacity(terms[0].remainder.len());
    for factor in &terms[0].remainder {
        remainder.push(univariate_denominator_factors(*factor)?);
    }
    let polynomial = Atom::sum(terms.iter().map(|term| {
        term.coefficient.to_owned() * Atom::var(variable).pow(Atom::num(term.power(variable)))
    }));
    let fixed = terms[0]
        .powers
        .iter()
        .filter(|(symbol, _)| *symbol != variable)
        .map(|(symbol, power)| Atom::var(*symbol).pow(Atom::num(*power)));
    let combined = Atom::product(std::iter::once(polynomial).chain(fixed).chain(remainder));
    Some(combined.together())
}

/// One expanded term: its rational coefficient, its integer powers of bare
/// symbols, and all remaining factors in canonical order.
struct SplitTerm<'a> {
    coefficient: Atom,
    powers: Vec<(Symbol, i64)>,
    remainder: Vec<AtomView<'a>>,
}

impl<'a> SplitTerm<'a> {
    fn new(term: AtomView<'a>) -> Self {
        let factors: Vec<_> = match term {
            AtomView::Mul(product) => product.iter().collect(),
            view => vec![view],
        };
        let mut split = Self {
            coefficient: Atom::num(1),
            powers: Vec::new(),
            remainder: Vec::new(),
        };
        for factor in factors {
            match factor {
                AtomView::Num(_) => split.coefficient *= factor.to_owned(),
                AtomView::Var(variable) => split.powers.push((variable.get_symbol(), 1)),
                AtomView::Pow(power) => match power.get_base_exp() {
                    (AtomView::Var(variable), exponent)
                        if let Some(exponent) = get_integer_from_atom(exponent) =>
                    {
                        split.powers.push((variable.get_symbol(), exponent));
                    }
                    _ => split.remainder.push(factor),
                },
                _ => split.remainder.push(factor),
            }
        }
        split
    }

    fn power(&self, symbol: Symbol) -> i64 {
        self.powers
            .iter()
            .find(|(candidate, _)| *candidate == symbol)
            .map_or(0, |(_, power)| *power)
    }
}

/// Keep a remainder factor whose conversion is a monomial or a nonzero
/// univariate polynomial denominator; the latter is replaced by its
/// factorization over Z. Returns `None` for any other polynomial factor.
fn univariate_denominator_factors(factor: AtomView) -> Option<Atom> {
    let (base, exponent) = match factor {
        AtomView::Add(_) => return None,
        AtomView::Pow(power) => match power.get_base_exp() {
            (base @ AtomView::Add(_), exponent) => (base, exponent),
            _ => return Some(factor.to_owned()),
        },
        _ => return Some(factor.to_owned()),
    };
    // A sum raised to a symbolic power becomes an independent variable.
    let Some(exponent) = get_integer_from_atom(exponent) else {
        return Some(factor.to_owned());
    };
    if exponent >= 0 {
        return None;
    }
    let polynomial = base.try_to_polynomial::<_, u32>(&Q, None).ok()?;
    if polynomial.nvars() != 1 || polynomial.is_zero() {
        return None;
    }
    // Factoring over Z leaves only small factors for an extension field.
    let Ok(polynomial) = base.try_to_polynomial::<_, u32>(&Z, None) else {
        return Some(factor.to_owned());
    };
    let factors = polynomial.factor();
    let mut product = polynomial.one();
    for (factor, multiplicity) in &factors {
        product = product * &factor.pow(*multiplicity);
    }
    if product != polynomial {
        return Some(factor.to_owned());
    }
    Some(Atom::product(factors.iter().map(
        |(factor, multiplicity)| {
            factor
                .to_expression()
                .pow(Atom::num(exponent * *multiplicity as i64))
        },
    )))
}

impl MasterCatalog {
    fn has_floating_coefficients(expression: &Atom) -> bool {
        let mut has_float = false;
        expression.visitor(&mut |part| {
            if let AtomView::Num(number) = part
                && matches!(number.get_coeff_view(), CoefficientView::Float(_, _))
            {
                has_float = true;
            }
            !has_float
        });
        has_float
    }

    #[cfg(test)]
    pub(crate) fn test_catalog(exact: Option<&str>, digits: u32) -> (Self, Atom) {
        tests::catalog(exact, digits)
    }

    pub(super) fn load(
        loops: &BTreeMap<usize, Arc<LoopData>>,
        version: &str,
    ) -> Result<Self, RustRedEvaluationError> {
        crate::Vakint::initialize_vakint_symbols();
        let mut catalog = Self {
            version: version.into(),
            coefficient_tag: Atom::Zero,
            masters: BTreeMap::new(),
            constants: BTreeMap::new(),
            constant_definitions: BTreeMap::new(),
            legacy_constant_definitions: Default::default(),
            family_graphs: BTreeMap::new(),
            basis_aliases: BTreeMap::new(),
        };
        let mut basis_expressions = Vec::new();
        let mut identity = Sha256::new();
        identity.update(version.as_bytes());
        for (&count, data) in loops {
            catalog.load_constants(data, &mut identity)?;
            let mut fingerprints = BTreeMap::new();
            let mut parent_graphs = BTreeMap::<Atom, BTreeSet<String>>::new();
            for family in &data.manifest.families {
                let fingerprint = family["fingerprint"]
                    .as_str()
                    .ok_or_else(|| failure("missing family fingerprint"))?;
                let digest = format!("{:x}", Sha256::digest(fingerprint.as_bytes()));
                if family["sha256"].as_str() != Some(digest.as_str()) {
                    return Err(failure(
                        "master family digest disagrees with its full fingerprint",
                    ));
                }
                fingerprints.insert(digest, fingerprint);
                let graph = family["graph"]
                    .as_str()
                    .ok_or_else(|| failure("missing family graph"))?;
                catalog.family_graphs.insert(
                    Self::family_symbol(fingerprint),
                    Self::graph_location(data, graph)?,
                );
            }
            for value in &data.manifest.masters {
                // A mutable local checkout can keep its version label while
                // changing precision or exactness metadata. Bind retained
                // coefficients to those capabilities as well as file hashes.
                identity.update(serde_json::to_vec(value).map_err(failure)?);
                let metadata: MasterMetadata =
                    serde_json::from_value(value.clone()).map_err(failure)?;
                if metadata.loop_count != count {
                    return Err(failure("master loop count differs from its package"));
                }
                let fingerprint = fingerprints
                    .get(&metadata.family_sha256)
                    .ok_or_else(|| failure("master references an undeclared family"))?;
                let symbol = catalog.symbol(fingerprint, &metadata.powers);
                let parsed_basis = metadata
                    .exact_basis_expression
                    .as_ref()
                    .map(|expression| vk_parse!(expression).map_err(failure))
                    .transpose()?;
                if let Some(expression) = &parsed_basis {
                    basis_expressions.push((count, symbol.clone(), expression.clone()));
                }
                let symbolic = Self::read_coefficients(data, metadata.files.get("symbolic.json"))?;
                let numerical =
                    Self::read_coefficients(data, metadata.files.get("numerical.json"))?;
                let mut coefficients = BTreeMap::new();
                for entry in metadata.coefficients {
                    let error_is_bounded = match entry.error_quality.as_deref() {
                        None | Some("estimated") => false,
                        Some("bounded") if entry.absolute_error.is_some() => true,
                        Some("bounded") => {
                            return Err(failure("bounded coefficient lacks an absolute error"));
                        }
                        Some(quality) => {
                            return Err(failure(format!(
                                "unknown coefficient error quality {quality}"
                            )));
                        }
                    };
                    if let Some(bound) = &entry.absolute_error {
                        let bound = symbolica::domains::float::Float::parse(bound, Some(64))
                            .map_err(failure)?;
                        if !bound.as_raw().is_finite()
                            || (bound.as_raw().is_sign_negative() && !bound.as_raw().is_zero())
                        {
                            return Err(failure(
                                "coefficient absolute error must be finite and nonnegative",
                            ));
                        }
                    }
                    let exact =
                        if entry.symbolic {
                            Some(symbolic.get(&entry.epsilon_power).cloned().ok_or_else(|| {
                                failure("exact coefficient has no symbolic payload")
                            })?)
                        } else {
                            None
                        };
                    let number = if entry.numerical {
                        if entry.significant_digits.is_none_or(|digits| digits == 0) {
                            return Err(failure(
                                "numerical coefficient lacks validated significant digits",
                            ));
                        }
                        Some(
                            numerical
                                .get(&entry.epsilon_power)
                                .cloned()
                                .ok_or_else(|| failure("numerical coefficient has no payload"))?,
                        )
                    } else {
                        None
                    };
                    if exact.is_none() && number.is_none() {
                        return Err(failure("available coefficient has no representation"));
                    }
                    if coefficients
                        .insert(
                            entry.epsilon_power,
                            Coefficient {
                                exact,
                                numerical: number,
                                significant_digits: entry.significant_digits,
                                absolute_error: entry.absolute_error,
                                error_is_bounded,
                            },
                        )
                        .is_some()
                    {
                        return Err(failure("duplicate master coefficient power"));
                    }
                }
                let master = Master {
                    identity: metadata.master_id,
                    loop_count: count,
                    coefficients,
                    graph: Self::graph_location(data, &metadata.parent_graph)?,
                    metadata: value.clone(),
                    data: Some(Arc::clone(data)),
                    parsed_basis: OnceLock::from(parsed_basis),
                    parsed_names: OnceLock::new(),
                    closed_form: OnceLock::new(),
                };
                parent_graphs
                    .entry(Self::family_symbol(fingerprint))
                    .or_default()
                    .insert(master.graph.clone());
                if catalog.masters.insert(symbol, master).is_some() {
                    return Err(failure("duplicate family-qualified master identity"));
                }
            }
            // A common denominator family can cover several maximal parents.
            // Prefer those authenticated references to its representative graph;
            // the family graph remains the fallback when no parents are listed.
            for (family, graphs) in parent_graphs {
                catalog
                    .family_graphs
                    .insert(family, graphs.into_iter().collect::<Vec<_>>().join("; "));
            }
        }
        if basis_expressions
            .iter()
            .any(|(_, _, basis)| catalog.constants.contains_key(basis))
        {
            return Err(failure(
                "a finite constant shadows a declared master basis identity",
            ));
        }
        let tag = format!("rustred_data_{:x}", identity.finalize());
        catalog.coefficient_tag = Atom::var(vk_symbol!(&tag));
        catalog.load_basis_aliases(basis_expressions);
        Ok(catalog)
    }

    fn load_constants(
        &mut self,
        data: &LoopData,
        identity: &mut Sha256,
    ) -> Result<(), RustRedEvaluationError> {
        #[derive(Deserialize)]
        struct Constant {
            symbol: String,
            value: String,
            significant_digits: u32,
            absolute_error: String,
            error_quality: String,
            definition: String,
            /// Defining integral in the inert heads of `inspection::definitions`.
            /// Older packs omit it; their known records use the legacy fallback.
            #[serde(default)]
            symbolic_definition: Option<String>,
            provenance: serde_json::Value,
        }
        let Some(file) = &data.manifest.constant_bindings else {
            return Ok(());
        };
        let bytes = data.read(&file.path)?;
        checked_bytes(&bytes, &file.sha256)?;
        identity.update(&bytes);
        let entries: Vec<serde_json::Value> = serde_json::from_slice(&bytes).map_err(failure)?;
        for entry in entries {
            let constant: Constant = serde_json::from_value(entry.clone()).map_err(failure)?;
            let symbol = vk_parse!(&constant.symbol).map_err(failure)?;
            let reserved_head = symbol.get_symbol().is_some_and(|head| {
                head.is_builtin()
                    || head.get_namespace() == "symbolica"
                    || head.get_evaluation_info().is_some()
                    || crate::symbols::SYMBOL_REGISTRY.contains(&head)
                    || head == S.numerical_source
                    || crate::inspection::definitions::is_definition_head(head)
                    || (head.get_namespace() == crate::NAMESPACE
                        && head.get_stripped_name().starts_with("RustRed"))
            });
            if !matches!(symbol.as_view(), AtomView::Var(_) | AtomView::Fun(_))
                || Self::finite_precision(&symbol).is_some()
                || reserved_head
                || Self::is_recorded_period(symbol.as_view())
                || crate::inspection::constants::builtin_definition(symbol.as_view())
                    .map_err(failure)?
                    .is_some()
            {
                return Err(failure(format!(
                    "invalid finite constant identity {}",
                    constant.symbol
                )));
            }
            if constant.significant_digits == 0
                || constant.definition.trim().is_empty()
                || constant
                    .provenance
                    .as_object()
                    .is_none_or(|value| value.is_empty())
            {
                return Err(failure(
                    "finite constant lacks precision, definition or provenance",
                ));
            }
            let value = symbolica::domains::float::Float::parse(&constant.value, Some(64))
                .map_err(failure)?;
            let bound = symbolica::domains::float::Float::parse(&constant.absolute_error, Some(64))
                .map_err(failure)?;
            if !value.as_raw().is_finite()
                || !bound.as_raw().is_finite()
                || (bound.as_raw().is_sign_negative() && !bound.as_raw().is_zero())
            {
                return Err(failure(
                    "finite constant value/error must be finite and error nonnegative",
                ));
            }
            let bounded = match constant.error_quality.as_str() {
                "bounded" => true,
                "estimated" => false,
                _ => return Err(failure("unknown finite constant error quality")),
            };
            let definition = Self::recorded_definition(
                &symbol,
                constant.symbolic_definition.as_deref(),
                &constant.provenance,
                data,
            )?;
            let source = crate::inspection::FiniteSource {
                value: constant.value,
                significant_digits: constant.significant_digits,
                absolute_error: Some(constant.absolute_error),
                error_is_bounded: bounded,
                identity: symbol.to_canonical_string(),
                master_id: None,
                epsilon_power: None,
                data_version: data.manifest.version.clone(),
                source_sha256: format!(
                    "{:x}",
                    Sha256::digest(serde_json::to_vec(&entry).map_err(failure)?)
                ),
            };
            if self.constants.insert(symbol.clone(), source).is_some() {
                return Err(failure(
                    "duplicate finite constant identity across loop packs",
                ));
            }
            if let Some(definition) = definition {
                if constant.symbolic_definition.is_none() {
                    self.legacy_constant_definitions.insert(symbol.clone());
                }
                self.constant_definitions.insert(symbol, definition);
            }
        }
        Ok(())
    }

    /// A recorded `symbolic_definition` must parse, bind all of its variables and
    /// agree with the definition reconstructed from legacy metadata, if any.
    fn recorded_definition(
        symbol: &Atom,
        recorded: Option<&str>,
        provenance: &serde_json::Value,
        data: &LoopData,
    ) -> Result<Option<Atom>, RustRedEvaluationError> {
        use crate::inspection::definitions;
        let name = symbol.to_canonical_string();
        let fallback = definitions::external_fallback(symbol, provenance, &data.manifest.families)
            .map_err(|detail| {
                failure(format!(
                    "finite constant {name} has inconsistent definition metadata: {detail}"
                ))
            })?;
        let Some(recorded) = recorded else {
            return Ok(fallback);
        };
        let definition = vk_parse!(recorded).map_err(|error| {
            failure(format!(
                "finite constant {name} has an unparseable symbolic definition: {error}"
            ))
        })?;
        definitions::validate(definition.as_view()).map_err(|detail| {
            failure(format!(
                "finite constant {name} has an invalid symbolic definition: {detail}"
            ))
        })?;
        if let Some(expected) = &fallback
            && !definitions::agree(&definition, expected)
        {
            return Err(failure(format!(
                "finite constant {name} symbolic definition {definition} contradicts its definition metadata {expected}"
            )));
        }
        Ok(Some(definition))
    }

    fn load_basis_aliases(&mut self, expressions: Vec<(usize, Atom, Atom)>) {
        let epsilon = Atom::var(S.form_epsilon);
        let mut identical = BTreeMap::new();
        let mut primitives = BTreeMap::new();
        for (loops, master, expression) in &expressions {
            if !self.masters[master].coefficients.is_empty()
                && Self::finite_precision(expression).is_none()
            {
                // Equality of complete exact basis expressions also certifies
                // aliases containing Gamma functions or products of periods.
                // No function evaluation or numerical comparison is needed.
                let representative = identical
                    .entry((*loops, expression.clone()))
                    .or_insert_with(|| master.clone());
                if representative != master {
                    self.basis_aliases
                        .insert(master.clone(), representative.clone());
                }
            }
            if matches!(expression.as_view(), AtomView::Var(_))
                && expression != &epsilon
                && !self.masters[master].coefficients.is_empty()
            {
                primitives
                    .entry((*loops, expression.clone()))
                    .or_insert_with(|| master.clone());
            }
        }
        for (loops, master, expression) in expressions {
            let mut exact_rational_relation = true;
            expression.visitor(&mut |part| {
                match part {
                    AtomView::Var(_) => {
                        exact_rational_relation &= part == epsilon.as_view()
                            || primitives.contains_key(&(loops, part.to_owned()));
                    }
                    AtomView::Fun(_) => exact_rational_relation = false,
                    AtomView::Num(number) => {
                        exact_rational_relation &=
                            !matches!(number.get_coeff_view(), CoefficientView::Float(_, _));
                    }
                    _ => {}
                }
                exact_rational_relation
            });
            if !exact_rational_relation {
                continue;
            }
            let replacements: Vec<_> = primitives
                .iter()
                .filter_map(|((count, primitive), target)| {
                    if *count == loops {
                        Some(Replacement::new(primitive.clone(), target.clone()))
                    } else {
                        None
                    }
                })
                .collect();
            let normalized = expression.replace_multiple(&replacements);
            if normalized != master {
                self.basis_aliases.insert(master, normalized);
            }
        }
    }

    fn read_coefficients(
        data: &LoopData,
        file: Option<&FileReference>,
    ) -> Result<BTreeMap<i64, String>, RustRedEvaluationError> {
        let Some(file) = file else {
            return Ok(BTreeMap::new());
        };
        let bytes = data.read(&file.path)?;
        checked_bytes(&bytes, &file.sha256)?;
        let rows: Vec<(i64, String)> = serde_json::from_slice(&bytes).map_err(failure)?;
        let count = rows.len();
        let result: BTreeMap<_, _> = rows.into_iter().collect();
        if count != result.len() {
            return Err(failure("duplicate coefficient in master payload"));
        }
        Ok(result)
    }

    fn graph_location(data: &LoopData, path: &str) -> Result<String, RustRedEvaluationError> {
        data.read(path)?;
        Ok(data
            .path(path)?
            .map(|path| path.display().to_string())
            .unwrap_or_else(|| {
                format!(
                    "https://github.com/alphal00p/vakint-external-data/blob/{}/{}L/{path}",
                    data.manifest.version, data.manifest.loop_count
                )
            }))
    }

    fn family_symbol(fingerprint: &str) -> Atom {
        Atom::var(vk_symbol!(format!(
            "rustred_family_{:x}",
            Sha256::digest(fingerprint.as_bytes())
        )))
    }

    pub(super) fn symbol(&self, family_fingerprint: &str, powers: &[i64]) -> Atom {
        let mut arguments = vec![Self::family_symbol(family_fingerprint)];
        arguments.extend(powers.iter().copied().map(Atom::num));
        S.rustred_master.call(&arguments)
    }

    pub(crate) fn coefficient_symbol(&self, master: &Atom, power: i64) -> Atom {
        S.rustred_coefficient
            .call((&self.coefficient_tag, master, power))
    }

    pub(crate) fn coefficient_snapshot_tag(&self) -> &Atom {
        &self.coefficient_tag
    }

    /// The exact replacement [`Self::finalize_aliased`] applies to `master`
    /// (a representative master, or a rational combination of primitive
    /// masters in `ep`), `None` for a master that is its own representative.
    /// Read by the scalar vacuum fast path (`fast_path.rs`).
    pub(super) fn basis_alias(&self, master: &Atom) -> Option<&Atom> {
        self.basis_aliases.get(master)
    }

    /// The leading epsilon power of a catalogued master, as
    /// [`Self::finalize_independent`] reads it for its order requirements.
    /// Read by the scalar vacuum fast path (`fast_path.rs`).
    pub(super) fn master_leading_power(&self, master: &Atom) -> Option<i64> {
        self.masters.get(master)?.leading_power().ok()
    }

    fn parse_exact_formula(formula: &str) -> Result<Atom, String> {
        vk_parse!(formula).map_err(|error| error.to_string())
    }

    /// Validate that an aliased source master has no corrupt exact formula or
    /// malformed leading power before alias substitution eliminates it on the
    /// scalar vacuum fast path. Missing higher orders remain valid
    /// and are served by the basis representative.
    pub(super) fn validate_aliased_source_master(&self, master: &Atom) -> Result<(), VakintError> {
        let Some(record) = self.masters.get(master) else {
            return Ok(());
        };
        let failure = |error: String| {
            VakintError::RustRedEvaluation(RustRedEvaluationError::ExternalData {
                detail: format!("invalid RustRed master coefficient expression: {error}"),
            })
        };
        let first = record.leading_power()?;
        let known_through = record.known_through(first);
        for power in first..=known_through {
            if let Some(coefficient) = record.coefficients.get(&power)
                && let Some(formula) = &coefficient.exact
            {
                let exact = Self::parse_exact_formula(formula).map_err(failure)?;
                if Self::finite_precision(&exact).is_none() {
                    let _ = crate::hpl::normalize_constants(exact.as_view())?;
                }
            }
        }
        Ok(())
    }

    fn referenced_masters(expression: &Atom) -> BTreeSet<Atom> {
        let (coefficient_head, master_head) = (S.rustred_coefficient, S.rustred_master);
        let mut result = BTreeSet::new();
        expression.visitor(&mut |part| {
            if let AtomView::Fun(function) = part {
                if function.get_symbol() == coefficient_head {
                    return false;
                }
                if function.get_symbol() == master_head {
                    result.insert(part.to_owned());
                    return false;
                }
            }
            true
        });
        result
    }

    /// `expression.expand()`, distributing the summands of the top-level sum
    /// (or of the only sum factor of a top-level product) over up to `threads`
    /// workers. Expansion distributes over that sum and the final sum of all
    /// expanded summands is normalized once, which is the same canonical
    /// expanded expression; every other shape expands on the calling thread.
    /// Floating-point coefficients would be summed in another order, so such
    /// expressions also expand on the calling thread.
    fn expand_on(expression: &Atom, threads: usize) -> Atom {
        if threads > 1 && !Self::has_floating_coefficients(expression) {
            match expression.as_view() {
                AtomView::Add(sum) => {
                    let terms = sum.iter().collect::<Vec<_>>();
                    return Atom::sum(super::parallel::map_ordered(threads, &terms, |_, term| {
                        term.expand()
                    }));
                }
                AtomView::Mul(product) => {
                    let (sums, rest): (Vec<_>, Vec<_>) = product
                        .iter()
                        .partition(|factor| matches!(factor, AtomView::Add(_)));
                    if let [AtomView::Add(sum)] = sums.as_slice() {
                        let rest = Atom::product(rest);
                        let terms = sum.iter().collect::<Vec<_>>();
                        return Atom::sum(super::parallel::map_ordered(
                            threads,
                            &terms,
                            |_, term| (term.to_owned() * &rest).expand(),
                        ));
                    }
                }
                _ => {}
            }
        }
        expression.expand()
    }

    /// `expression.coefficient_list::<i32>(masters)`, in one pass when the
    /// shape allows it ([`Self::master_coefficient_list`]).
    fn master_terms(expression: &Atom, masters: &[Atom]) -> Vec<(Atom, Atom)> {
        Self::master_coefficient_list(expression, masters)
            .unwrap_or_else(|| expression.coefficient_list::<i32>(masters))
    }

    /// `raw.coefficient_list::<i32>(masters)` of an expanded sum in one pass.
    /// Symbolica's collection adds every term to the running coefficient of
    /// its master monomial and renormalizes that growing sum at each addition,
    /// which is quadratic in the terms of one master (minutes for the large
    /// spectator sums of fermion numerators). Here the parts of each monomial
    /// are normalized once, as one sum: the same keys in the same order (the
    /// lexicographic order of the exponent vectors), the same normalized
    /// coefficients, a literal zero dropped as there. A term whose master
    /// factors are not plain positive integer powers, or with a master inside
    /// a sum or a positive power that Symbolica would expand, keeps Symbolica's
    /// collection.
    fn master_coefficient_list(raw: &Atom, masters: &[Atom]) -> Option<Vec<(Atom, Atom)>> {
        // Whether the polynomial conversion would reach a master in `factor`:
        // through sums, products and positive integer powers, not through
        // function arguments or negative powers (those are constants there).
        fn reaches_master(
            factor: AtomView<'_>,
            index: &std::collections::HashMap<AtomView<'_>, usize>,
        ) -> bool {
            match factor {
                AtomView::Num(_) | AtomView::Var(_) => false,
                AtomView::Fun(_) => index.contains_key(&factor),
                AtomView::Add(sum) => sum.iter().any(|term| reaches_master(term, index)),
                AtomView::Mul(product) => product.iter().any(|term| reaches_master(term, index)),
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    get_integer_from_atom(exponent).is_some_and(|exponent| exponent > 0)
                        && reaches_master(base, index)
                }
            }
        }
        let terms = match raw.as_view() {
            AtomView::Add(sum) => sum.iter().collect::<Vec<_>>(),
            term => vec![term],
        };
        let index = masters
            .iter()
            .enumerate()
            .map(|(position, master)| (master.as_view(), position))
            .collect::<std::collections::HashMap<_, _>>();
        // Whether the polynomial conversion would rewrite `factor`: it splits a
        // power whose exponent holds a sum (`x^(a+b)` -> `x^a*x^b`, also after
        // taking out an integer content, `x^(2*(a+b))`), inside products, sums
        // and powers alike, so the factor would not be kept as written.
        fn sum_in_exponent(factor: AtomView<'_>) -> bool {
            match factor {
                AtomView::Num(_) | AtomView::Var(_) | AtomView::Fun(_) => false,
                AtomView::Pow(power) => {
                    let (base, exponent) = power.get_base_exp();
                    let mut sum = false;
                    exponent.visitor(&mut |part| {
                        sum |= matches!(part, AtomView::Add(_));
                        !sum
                    });
                    sum || sum_in_exponent(base)
                }
                AtomView::Mul(product) => product.iter().any(sum_in_exponent),
                AtomView::Add(sum) => sum.iter().any(sum_in_exponent),
            }
        }
        let mut monomials = BTreeMap::<Vec<i32>, Vec<Atom>>::new();
        for term in terms {
            let factors = match term {
                AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
                factor => vec![factor],
            };
            let mut exponents = vec![0i32; masters.len()];
            let mut rest = Vec::with_capacity(factors.len());
            for factor in factors {
                if sum_in_exponent(factor) {
                    return None;
                }
                if let Some(position) = index.get(&factor) {
                    exponents[*position] = exponents[*position].checked_add(1)?;
                    continue;
                }
                if let AtomView::Pow(power) = factor {
                    let (base, exponent) = power.get_base_exp();
                    if let Some(position) = index.get(&base) {
                        let exponent = get_integer_from_atom(exponent)
                            .filter(|exponent| *exponent > 0)
                            .and_then(|exponent| i32::try_from(exponent).ok())?;
                        exponents[*position] = exponents[*position].checked_add(exponent)?;
                        continue;
                    }
                }
                if reaches_master(factor, &index) {
                    return None;
                }
                rest.push(factor);
            }
            monomials
                .entry(exponents)
                .or_default()
                .push(Atom::product(rest));
        }
        Some(
            monomials
                .into_iter()
                .filter_map(|(exponents, parts)| {
                    let coefficient = Atom::sum(parts);
                    (!coefficient.is_zero()).then(|| {
                        let monomial = Atom::product(
                            exponents
                                .iter()
                                .zip(masters)
                                .filter(|(exponent, _)| **exponent != 0)
                                .map(|(exponent, master)| master.pow(Atom::num(*exponent as i64))),
                        );
                        (monomial, coefficient)
                    })
                })
                .collect(),
        )
    }

    /// Combine the scalar coefficient of every master product exactly, on up
    /// to `threads` workers. Coefficients are combined independently and
    /// summed in collection order, so the result is independent of `threads`.
    pub(crate) fn combine_master_coefficients(raw: Atom, threads: usize) -> Atom {
        let raw = Self::expand_on(&raw, threads);
        // Keep the same whole-expression Float policy as combine_exact.
        if Self::has_floating_coefficients(&raw) {
            return raw;
        }
        let symbols: Vec<_> = Self::referenced_masters(&raw).into_iter().collect();
        let terms = Self::master_terms(&raw, &symbols);
        // Collection leaves opaque functions and composite denominators in the
        // coefficients. Master-dependent coefficients are not independent, so
        // their cancellations still require general rational combination.
        if terms
            .iter()
            .any(|(_, coefficient)| !Self::referenced_masters(coefficient).is_empty())
        {
            return combine_exact(raw);
        }
        // Terminal products are independent indeterminates. Combine their
        // scalar coefficients before classifying any surviving unknowns,
        // without rationalizing the whole polynomial in those terminals.
        let combined = super::parallel::map_ordered(threads, &terms, |_, (_, coefficient)| {
            combine_exact(coefficient.clone())
        });
        Atom::sum(
            terms
                .into_iter()
                .zip(combined)
                .map(|((monomial, _), coefficient)| monomial * coefficient),
        )
    }

    fn unresolved(
        &self,
        expression: &Atom,
        require_coefficients: bool,
        announced: &BareMasterDeclarations,
    ) -> Vec<String> {
        let mut issues: Vec<_> = Self::referenced_masters(expression)
            .iter()
            .filter_map(|symbol| match self.masters.get(symbol) {
                Some(master) if !require_coefficients || !master.coefficients.is_empty() => None,
                Some(master) => Some(format!(
                    "{}: declared terminal has no computed coefficients; parent graph {}",
                    master.identity, master.graph
                )),
                None if announced.contains_key(symbol) => require_coefficients.then(|| format!(
                    "{}: declared terminal has no computed coefficients; native application {}; load its matching external-data pack for master coefficients and graphs",
                    symbol.to_canonical_string(), announced[symbol].application_path.display()
                )),
                None => {
                    let graph = match symbol.as_view() {
                        AtomView::Fun(function) => function
                            .iter()
                            .next()
                            .and_then(|family| self.family_graphs.get(&family.to_owned())),
                        _ => None,
                    };
                    Some(format!(
                        "{}: undeclared residual master; candidate parent graph DOT references (no unique parent inferred): {}",
                        symbol.to_canonical_string(),
                        graph
                            .map(String::as_str)
                            .unwrap_or("not present in this data snapshot")
                    ))
                }
            })
            .collect();
        issues.sort();
        issues
    }

    /// Combine retained master coefficients exactly (see
    /// [`Self::combine_master_coefficients`]) and report unresolved masters.
    pub(super) fn retain(
        &self,
        raw: Atom,
        announced: &BareMasterDeclarations,
        mut observation: Option<&mut CandidateRoutedApplicationObserver<'_>>,
        threads: usize,
    ) -> Atom {
        let started = std::time::Instant::now();
        report_caller_phase(
            observation.as_deref_mut(),
            "retained_catalogue_exact_combination",
            raw.as_view(),
        );
        let raw = {
            let _math = MathSpan::new();
            Self::combine_master_coefficients(raw, threads)
        };
        log::debug!(target: "vakint::saved_application", "phase=retained_catalogue_exact_combination elapsed_seconds={:.6}", started.elapsed().as_secs_f64());
        let started = std::time::Instant::now();
        report_caller_phase(
            observation,
            "retained_catalogue_classification",
            raw.as_view(),
        );
        let unresolved = self.unresolved(&raw, false, announced);
        if !unresolved.is_empty() {
            log::warn!(
                "Unresolved RustRed masters (data {}):\n  - {}",
                self.version,
                unresolved.join("\n  - ")
            );
        }
        log::debug!(target: "vakint::saved_application", "phase=retained_catalogue_classification elapsed_seconds={:.6}", started.elapsed().as_secs_f64());
        raw
    }

    pub(super) fn require_coefficients(
        &self,
        expression: &Atom,
        announced: &BareMasterDeclarations,
    ) -> Result<(), VakintError> {
        let unresolved = self.unresolved(expression, true, announced);
        if unresolved.is_empty() {
            Ok(())
        } else {
            Err(RustRedEvaluationError::MasterCapability {
                detail: format!(
                    "Unresolved RustRed masters (data {}):\n  - {}",
                    self.version,
                    unresolved.join("\n  - ")
                ),
            }
            .into())
        }
    }

    pub(super) fn finalize(
        &self,
        raw: Atom,
        settings: &VakintSettings,
        loop_count: usize,
        mode: RustRedMasterMode,
    ) -> Result<Atom, VakintError> {
        // User normalization factors can introduce finite literals after the
        // frontend staged the original input. Bind those remaining literals
        // before rational algebra; an exact zero prefactor must not launch an
        // unbounded search for its first nonzero Laurent coefficient.
        let started = super::phase_start();
        let raw = if mode == RustRedMasterMode::Numerical {
            crate::precision::legacy::stage_table(
                S.rustred_input.call(loop_count as i64).as_view(),
                raw.as_view(),
                vk_symbol!(&settings.epsilon_symbol),
                "Input",
            )?
        } else {
            raw
        };
        super::log_phase("finalize_input_staging", started);
        let threads = super::postprocessing_threads(settings);
        if threads <= 1 || mode == RustRedMasterMode::Retain || self.basis_aliases.is_empty() {
            let started = super::phase_start();
            let direct = self.finalize_independent(raw.clone(), settings, loop_count, mode);
            super::log_phase("finalize_direct", started);
            if matches!(&direct, Err(error) if !Self::lacks_master_data(error))
                || mode == RustRedMasterMode::Retain
                || self.basis_aliases.is_empty()
            {
                return direct;
            }
            return match self.finalize_aliased(&raw, settings, loop_count, mode) {
                None => direct,
                Some(Err(error)) if Self::lacks_master_data(&error) => direct,
                Some(result) => result,
            };
        }
        // The direct pass and the alias pass are independent: with several
        // workers they run concurrently, and the direct result decides exactly
        // as in the sequential order above. They share the `n_cores` budget
        // (results never depend on the worker count): the alias pass, which
        // combines twice (its normalization and its catalogue pass), gets
        // about two thirds of it.
        let direct_threads = (threads / 3).max(1);
        let budget = |threads: usize| VakintSettings {
            n_cores: threads,
            ..settings.clone()
        };
        let direct_settings = budget(direct_threads);
        let aliased_settings = budget((threads - direct_threads).max(1));
        let mut outcomes = super::parallel::map_ordered(2, &[false, true], |_, aliased| {
            if *aliased {
                self.finalize_aliased(&raw, &aliased_settings, loop_count, mode)
            } else {
                let started = super::phase_start();
                let direct =
                    self.finalize_independent(raw.clone(), &direct_settings, loop_count, mode);
                super::log_phase("finalize_direct", started);
                Some(direct)
            }
        });
        let aliased = outcomes.pop().expect("alias pass");
        let direct = outcomes
            .pop()
            .flatten()
            .expect("the direct pass always runs");
        if matches!(&direct, Err(error) if !Self::lacks_master_data(error)) {
            return direct;
        }
        match aliased {
            None => direct,
            Some(Err(error)) if Self::lacks_master_data(&error) => direct,
            Some(result) => result,
        }
    }

    /// The catalogue pass after the authenticated basis aliases replaced
    /// their masters, or `None` when no alias occurs in `raw`.
    ///
    /// Prefer authenticated exact relations even when independently rounded
    /// coefficient rows are available: a large prefactor must not amplify
    /// their rounding differences in a mathematically zero combination.
    /// [`Self::finalize`] keeps direct data as a fallback when an alias has
    /// additional orders. Corruption, parsing and algebra errors are never
    /// hidden by this path.
    fn finalize_aliased(
        &self,
        raw: &Atom,
        settings: &VakintSettings,
        loop_count: usize,
        mode: RustRedMasterMode,
    ) -> Option<Result<Atom, VakintError>> {
        let epsilon = Atom::var(vk_symbol!(&settings.epsilon_symbol));
        let replacements: Vec<_> = self
            .basis_aliases
            .iter()
            .map(|(master, basis)| {
                let basis = basis
                    .replace(Atom::var(S.form_epsilon).to_pattern())
                    .with(epsilon.clone());
                Replacement::new(master.clone(), basis)
            })
            .collect();
        let started = super::phase_start();
        // Master by master, as the direct path combines; a raw expression that
        // its caller already combined this way and that holds no alias is
        // returned unchanged, so the direct result stands.
        let normalized = Self::combine_master_coefficients(
            raw.replace_multiple(&replacements),
            super::postprocessing_threads(settings),
        );
        super::log_phase("finalize_alias_normalization", started);
        if normalized == *raw {
            return None;
        }
        let started = super::phase_start();
        let aliased = self.finalize_independent(normalized, settings, loop_count, mode);
        super::log_phase("finalize_aliased", started);
        Some(aliased)
    }

    /// Missing master data, as opposed to corruption, parsing or algebra errors.
    fn lacks_master_data(error: &VakintError) -> bool {
        matches!(
            error,
            VakintError::RustRedEvaluation(RustRedEvaluationError::MasterCapability { .. })
                | VakintError::MissingMasterOrders(_)
        )
    }

    /// The backend label of missing-order reports, with this data snapshot.
    fn guard_backend(&self) -> String {
        format!("RustRed, data {}", self.version)
    }

    /// A master of a missing-order report: its data identity and terminal.
    fn describe_master(&self, master: &Atom) -> String {
        match self.masters.get(master) {
            Some(data) => format!(
                "{} ({}-loop, {})",
                data.identity,
                data.loop_count,
                crate::truncation_guard::plain_name(master)
            ),
            None => crate::truncation_guard::plain_name(master),
        }
    }

    fn finalize_independent(
        &self,
        raw: Atom,
        settings: &VakintSettings,
        loop_count: usize,
        mode: RustRedMasterMode,
    ) -> Result<Atom, VakintError> {
        if mode == RustRedMasterMode::Retain {
            return Ok(self.retain(
                raw,
                &BTreeMap::new(),
                None,
                super::postprocessing_threads(settings),
            ));
        }
        // The scalar/tensor admission boundary has already checked the source
        // representations. Their dimensions label tensor interfaces rather
        // than scalar epsilon dependence, so hold that metadata fixed during
        // both valuation and Laurent expansion, then restore it on return.
        let cooking = idenso::CookSettings::reversible().with_representation_payloads(false, true);
        let raw = cooking.try_cook(raw.as_view()).map_err(failure)?;
        let threads = super::postprocessing_threads(settings);
        let started = super::phase_start();
        let (raw, terms) = Self::independent_terms(raw, threads);
        super::log_phase("independent_combination", started);
        self.require_coefficients(&raw, &BTreeMap::new())?;
        let epsilon = vk_symbol!(&settings.epsilon_symbol);
        let target = settings
            .number_of_terms_in_epsilon_expansion
            .checked_sub(i64::try_from(loop_count).map_err(failure)?)
            .and_then(|value| value.checked_sub(1))
            .ok_or_else(|| failure("epsilon expansion depth overflow"))?;
        if !self.basis_aliases.contains_key(&raw)
            && let Some(master) = self.masters.get(&raw)
        {
            // Aliases retain their original validation order, so fallback
            // cannot hide malformed lower-order coefficient formulas.
            // A bare master needs its highest requested coefficient directly;
            // no other term or finite coefficient can cancel this dependency.
            // General expressions retain the exact combination below.
            // A Gamma closed form supplies every order past the rows.
            let first = master.leading_power()?;
            if target >= first
                && !master.coefficients.contains_key(&target)
                && master.gamma_closed_form().is_none()
            {
                let known = master.known_through(first);
                return Err(crate::truncation_guard::MissingMasterOrders {
                    backend: self.guard_backend(),
                    requested_order: Some(target),
                    masters: vec![crate::truncation_guard::MissingMasterOrder {
                        master: self.describe_master(&raw),
                        first_missing_order: known + 1,
                        last_needed_order: Some(target),
                        first_affected_result_order: known + 1,
                    }],
                }
                .into());
            }
        }
        let started = super::phase_start();
        // The leading epsilon power of every coefficient, independently on up
        // to `threads` workers; the loop below consumes them in term order, so
        // its validation order and its errors are those of a sequential pass.
        let valuations = super::parallel::map_ordered(threads, &terms, |_, (_, coefficient)| {
            (!coefficient.is_zero()).then(|| Self::epsilon_valuation(coefficient, epsilon))
        });
        let mut required = BTreeMap::<Atom, i64>::new();
        let mut known = Atom::Zero;
        for ((monomial, coefficient), valuation) in terms.into_iter().zip(valuations) {
            let Some(valuation) = valuation else {
                continue;
            };
            let mut multiplicities = BTreeMap::new();
            Self::master_multiplicities(monomial.as_view(), &mut multiplicities)?;
            let valuation = valuation?;
            let minimum = multiplicities
                .iter()
                .try_fold(0_i64, |sum, (symbol, power)| {
                    let leading = self.masters[symbol].leading_power()?;
                    sum.checked_add(
                        leading
                            .checked_mul(*power)
                            .ok_or_else(|| failure("master product order overflow"))?,
                    )
                    .ok_or_else(|| failure("master product order overflow"))
                })?;
            for symbol in multiplicities.keys() {
                let own_minimum = self.masters[symbol].leading_power()?;
                let last = target
                    .checked_sub(valuation)
                    .and_then(|value| value.checked_sub(minimum))
                    .and_then(|value| value.checked_add(own_minimum))
                    .ok_or_else(|| failure("required master epsilon order overflow"))?;
                required
                    .entry(symbol.clone())
                    .and_modify(|current| *current = (*current).max(last))
                    .or_insert(last);
            }
            known += monomial * coefficient;
        }
        super::log_phase("independent_coefficients", started);
        let started = super::phase_start();
        let mut exact_values = BTreeMap::new();
        for (symbol, last) in required {
            let master = &self.masters[&symbol];
            let first = master.leading_power()?;
            // diagnostics only (the requested master orders; no effect on the result)
            crate::census::note_required_master(first, last);
            // Substitute the available coefficients the planned depth needs
            // and an explicit unknown tail ε^k·Oep(k, master) beyond them.
            // Missing data and any misplanned depth thus survive truncation
            // as `Oep` instead of becoming zero (see `truncation_guard`).
            // A master with a closed form in Gamma functions is known exactly
            // at every order: its declared rows stand, and the orders past
            // them that the depth needs come from that closed form.
            let known_through = master.known_through(first);
            let derived = if last > known_through {
                master.gamma_closed_form_orders(known_through + 1, last)?
            } else {
                None
            };
            let through = if derived.is_some() {
                last
            } else {
                last.min(known_through)
            };
            let mut expansion = crate::truncation_guard::unknown_tail(
                epsilon,
                through
                    .checked_add(1)
                    .ok_or_else(|| failure("required master epsilon order overflow"))?,
                &symbol,
            );
            for power in first..=through {
                if !master.coefficients.contains_key(&power)
                    && let Some(value) = derived.as_ref().and_then(|orders| orders.get(&power))
                {
                    expansion += value * Atom::var(epsilon).pow(Atom::num(power));
                    continue;
                }
                let placeholder = self.coefficient_symbol(&symbol, power);
                if let Some(coefficient) = master.coefficients.get(&power)
                    && let Some(formula) = &coefficient.exact
                {
                    let exact = Self::parse_exact_formula(formula).map_err(failure)?;
                    // Keep finite embedded constants behind a named coefficient
                    // until their precision has been checked in numerical mode.
                    if Self::finite_precision(&exact).is_none() {
                        let exact = crate::hpl::normalize_constants(exact.as_view())?;
                        // Numerical evaluation needs the original coefficient
                        // identity for precision diagnostics. Exact zeros must
                        // still disappear before epsilon availability checks.
                        exact_values.insert(placeholder.clone(), exact);
                    }
                }
                expansion += placeholder * Atom::var(epsilon).pow(Atom::num(power));
            }
            known = known.replace(symbol.to_pattern()).with(expansion);
        }
        // Exact zero coefficients and exact relations must cancel before an
        // absent/high-order or low-precision coefficient can cause an error.
        for (source, value) in &exact_values {
            if mode == RustRedMasterMode::Symbolic || value.is_zero() {
                known = known.replace(source.to_pattern()).with(value.clone());
            }
        }
        super::log_phase("independent_master_substitution", started);
        let started = super::phase_start();
        let series = known
            .series(epsilon, Atom::Zero.as_view(), Rational::from(target))
            .map_err(failure)?
            .to_atom();
        super::log_phase("independent_series", started);
        let started = super::phase_start();
        let mut result = combine_exact(series);
        super::log_phase("independent_series_combination", started);
        // Keeping exact coefficient identities improves diagnostics, but an
        // unavailable order can multiply a provably zero combination of known
        // lower orders. Resolve that algebraic question before rejecting it.
        if mode == RustRedMasterMode::Numerical
            && (crate::truncation_guard::has_unknown_tail(result.as_view())
                || matches!(
                    self.check_coefficients(&result, false),
                    Err(VakintError::RustRedEvaluation(
                        RustRedEvaluationError::MasterCapability { .. }
                    ))
                ))
        {
            let replacements = exact_values
                .iter()
                .map(|(source, value)| Replacement::new(source.clone(), value.clone()))
                .collect::<Vec<_>>();
            let started = super::phase_start();
            result = combine_exact(result.replace_multiple(&replacements));
            super::log_phase("independent_exact_value_retry", started);
        }
        crate::truncation_guard::ensure_known_orders(
            &result,
            epsilon,
            Some(target),
            &self.guard_backend(),
            |master| self.describe_master(master),
        )?;
        if mode == RustRedMasterMode::Numerical {
            let started = super::phase_start();
            result =
                Self::drop_identically_vanishing_orders(result, epsilon, &exact_values, threads);
            super::log_phase("independent_exact_zero_orders", started);
        }
        self.check_coefficients(&result, mode == RustRedMasterMode::Numerical)?;
        if mode == RustRedMasterMode::Numerical {
            let started = super::phase_start();
            result = self.resolve_numerical(result, settings)?;
            super::log_phase("independent_numerical_resolution", started);
        }
        if mode == RustRedMasterMode::Symbolic {
            // An exact formula can still depend on snapshot-local finite
            // periods. Bind those leaves before returning a symbolic result,
            // so loading another release cannot silently change its value.
            result = self.bind_period_references(result)?;
        }
        Ok(cooking.uncook(result.as_view()))
    }

    /// Numerical mode keeps exact master coefficients behind their tracked
    /// placeholders (for precision diagnostics), so a Laurent order whose
    /// exact formulas cancel identically, as the Symbolic finalize shows,
    /// would be evaluated from cancelling finite approximations and refused as
    /// an uncertain zero. Remove exactly the orders whose every coefficient
    /// reference has an exact formula without finite constants and which
    /// vanish identically once those formulas are substituted. Every other
    /// order, including an exact order with a nonzero value and any order with
    /// a numerical-only or finite-precision coefficient, is kept unchanged and
    /// remains subject to the precision check; without such an order the
    /// expression itself is returned unchanged.
    fn drop_identically_vanishing_orders(
        result: Atom,
        epsilon: Symbol,
        exact_values: &BTreeMap<Atom, Atom>,
        threads: usize,
    ) -> Atom {
        if exact_values.is_empty() || result.is_zero() {
            return result;
        }
        let terms = result.coefficient_list::<i32>(&[Atom::var(epsilon)]);
        let vanishing = super::parallel::map_ordered(threads, &terms, |_, (_, coefficient)| {
            let references = Self::coefficient_references(coefficient);
            if references.is_empty()
                || coefficient.contains_symbol(epsilon)
                || !references
                    .iter()
                    .all(|reference| exact_values.contains_key(reference))
            {
                return false;
            }
            let replacements = references
                .iter()
                .map(|reference| {
                    Replacement::new(reference.clone(), exact_values[reference].clone())
                })
                .collect::<Vec<_>>();
            combine_exact(coefficient.replace_multiple(&replacements)).is_zero()
        });
        if !vanishing.iter().any(|zero| *zero) {
            return result;
        }
        // One term per epsilon order: a plain sum, which is also zero when
        // every order vanishes.
        terms
            .into_iter()
            .zip(vanishing)
            .filter(|(_, zero)| !zero)
            .fold(Atom::Zero, |sum, ((monomial, coefficient), _)| {
                sum + monomial * coefficient
            })
    }

    /// The master monomials of `raw` with their exactly combined scalar
    /// coefficients (in collection order), and `raw` itself combined.
    ///
    /// This is the coefficient list of `combine_exact(raw)` with every
    /// coefficient combined once more, computed per coefficient instead of
    /// over one common denominator of the whole sum: terminal products are
    /// independent indeterminates, so each coefficient's normal form is that
    /// of its own value (over Q(i), as at five loops, `together` normalizes
    /// neither the numerator nor the constants and keeps monic irreducible
    /// denominators). The coefficients are combined on up to `threads`
    /// workers and returned in collection order. Floating coefficients keep
    /// the expanded sum, and coefficients that still reference masters keep
    /// the whole-sum combination, as before.
    fn independent_terms(raw: Atom, threads: usize) -> (Atom, Vec<(Atom, Atom)>) {
        let expanded = Self::expand_on(&raw, threads);
        let floating = Self::has_floating_coefficients(&expanded);
        let symbols: Vec<_> = Self::referenced_masters(&expanded).into_iter().collect();
        let terms = Self::master_terms(&expanded, &symbols);
        if !floating
            && terms
                .iter()
                .any(|(_, coefficient)| !Self::referenced_masters(coefficient).is_empty())
        {
            let combined = combine_exact(expanded);
            let symbols: Vec<_> = Self::referenced_masters(&combined).into_iter().collect();
            let terms = Self::master_terms(&combined, &symbols)
                .into_iter()
                .map(|(monomial, coefficient)| (monomial, combine_exact(coefficient)))
                .collect();
            return (combined, terms);
        }
        let coefficients = super::parallel::map_ordered(threads, &terms, |_, (_, coefficient)| {
            combine_exact(coefficient.clone())
        });
        let terms: Vec<_> = terms
            .into_iter()
            .zip(coefficients)
            .map(|((monomial, _), coefficient)| (monomial, coefficient))
            .collect();
        let combined = if floating {
            expanded
        } else {
            Atom::sum(
                terms
                    .iter()
                    .map(|(monomial, coefficient)| monomial * coefficient),
            )
        };
        (combined, terms)
    }

    /// The trailing epsilon power of a nonzero reduction coefficient.
    fn epsilon_valuation(coefficient: &Atom, epsilon: Symbol) -> Result<i64, VakintError> {
        let series = coefficient
            .series(epsilon, Atom::Zero.as_view(), SeriesDepth::relative(1))
            .map_err(failure)?;
        let exponent = series.get_trailing_exponent();
        if !exponent.is_integer() {
            return Err(failure("fractional epsilon power in reduction coefficient").into());
        }
        Ok(exponent
            .numerator()
            .to_i64()
            .ok_or_else(|| failure("epsilon valuation exceeds integer range"))?)
    }

    fn master_multiplicities(
        value: AtomView,
        output: &mut BTreeMap<Atom, i64>,
    ) -> Result<(), RustRedEvaluationError> {
        match value {
            AtomView::Fun(function) if function.get_symbol() == S.rustred_master => {
                *output.entry(value.to_owned()).or_default() += 1;
            }
            AtomView::Mul(product) => {
                for factor in product.iter() {
                    Self::master_multiplicities(factor, output)?;
                }
            }
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let exponent = get_integer_from_atom(exponent)
                    .filter(|value| *value > 0)
                    .ok_or_else(|| {
                        failure("master expressions must be polynomials in terminal integrals")
                    })?;
                if !matches!(base, AtomView::Fun(function) if function.get_symbol() == S.rustred_master)
                {
                    return Err(failure("unexpected factor in master monomial"));
                }
                *output.entry(base.to_owned()).or_default() += exponent;
            }
            AtomView::Num(_) if value == Atom::num(1).as_view() => {}
            _ => {
                return Err(failure(
                    "master expressions must be polynomials in terminal integrals",
                ));
            }
        }
        Ok(())
    }

    fn coefficient_references(expression: &Atom) -> BTreeSet<Atom> {
        let coefficient_head = S.rustred_coefficient;
        let mut references = BTreeSet::new();
        expression.visitor(&mut |part| {
            if matches!(part, AtomView::Fun(function) if function.get_symbol() == coefficient_head)
            {
                references.insert(part.to_owned());
                false
            } else {
                true
            }
        });
        references
    }

    pub(crate) fn coefficient(
        &self,
        symbol: &Atom,
    ) -> Result<(&Master, &Coefficient, i64), RustRedEvaluationError> {
        let AtomView::Fun(function) = symbol.as_view() else {
            return Err(failure("malformed master coefficient"));
        };
        let arguments: Vec<_> = function.iter().collect();
        if arguments.len() != 3 || arguments[0] != self.coefficient_tag.as_view() {
            return Err(failure(format!(
                "coefficient {} belongs to another data snapshot; active version is {}",
                symbol.to_canonical_string(),
                self.version
            )));
        }
        let power = get_integer_from_atom(arguments[2])
            .ok_or_else(|| failure("malformed coefficient epsilon power"))?;
        let master = self
            .masters
            .get(&arguments[1].to_owned())
            .ok_or_else(|| failure(format!("unknown master {} in coefficient", arguments[1])))?;
        let coefficient = master.coefficients.get(&power).ok_or_else(|| RustRedEvaluationError::MasterCapability { detail: format!("master {} requires unavailable epsilon coefficient {power}; available powers {:?}; data {}", master.identity, master.coefficients.keys().collect::<Vec<_>>(), self.version) })?;
        Ok((master, coefficient, power))
    }

    pub(crate) fn finite_precision(expression: &Atom) -> Option<u32> {
        let mut bits = None;
        expression.visitor(&mut |part| {
            if let AtomView::Num(number) = part
                && let CoefficientView::Float(real, imaginary) = number.get_coeff_view()
            {
                for component in [real, imaginary] {
                    let value = component.to_float();
                    if !value.as_raw().is_zero() {
                        bits = Some(bits.map_or(value.prec(), |old: u32| old.min(value.prec())));
                    }
                }
            }
            true
        });
        bits.map(|value| (f64::from(value) * std::f64::consts::LOG10_2).floor() as u32)
    }

    fn check_coefficients(&self, expression: &Atom, numerical: bool) -> Result<(), VakintError> {
        let mut issues = Vec::new();
        for symbol in Self::coefficient_references(expression) {
            match self.coefficient(&symbol) {
                Err(RustRedEvaluationError::MasterCapability { detail }) => issues.push(detail),
                Err(error) => return Err(error.into()),
                Ok((master, coefficient, power)) if numerical => {
                    if let Some(exact) = &coefficient.exact {
                        if Self::finite_precision(&vk_parse!(exact).map_err(failure)?).is_some()
                            && coefficient
                                .significant_digits
                                .is_none_or(|digits| digits == 0)
                        {
                            return Err(failure(format!("master {} coefficient epsilon^{power} embeds a finite constant without validated significant digits; data {}", master.identity, self.version)).into());
                        }
                    } else {
                        Self::validate_decimal(
                            coefficient.numerical.as_deref().ok_or_else(|| {
                                failure("coefficient has no numerical representation")
                            })?,
                            &master.identity,
                            power,
                        )?;
                    }
                    // Source limits are reported only by tracked evaluation.
                }
                _ => {}
            }
        }
        if issues.is_empty() {
            Ok(())
        } else {
            Err(RustRedEvaluationError::MasterCapability {
                detail: issues.join("; "),
            }
            .into())
        }
    }

    /// Validate numerical intent without rounding any source before final evaluation.
    pub(crate) fn resolve_numerical(
        &self,
        expression: Atom,
        _settings: &VakintSettings,
    ) -> Result<Atom, VakintError> {
        let result = combine_exact(expression);
        let unresolved = self.unresolved(&result, true, &BTreeMap::new());
        if !unresolved.is_empty() {
            return Err(RustRedEvaluationError::MasterCapability {
                detail: format!(
                    "Cannot numerically evaluate unresolved masters (data {}):\n  - {}",
                    self.version,
                    unresolved.join("\n  - ")
                ),
            }
            .into());
        }
        let retained = Self::referenced_masters(&result);
        if !retained.is_empty() {
            return Err(failure(format!(
                "Retained masters require symbolic or numerical master expansion first: {}",
                retained
                    .iter()
                    .map(Atom::to_canonical_string)
                    .collect::<Vec<_>>()
                    .join(", ")
            ))
            .into());
        }
        self.check_coefficients(&result, true)?;
        // Values are resolved by prepare_evaluation into independently tracked
        // leaves when the complete Laurent coefficient is evaluated.
        Ok(result)
    }
}

/// Report a caller-owned postprocessing phase to an attached observer, with
/// the size of the expression it starts from (read from the encoded atom,
/// never formatted). A detached observer receives nothing.
fn report_caller_phase(
    observer: Option<&mut CandidateRoutedApplicationObserver<'_>>,
    phase: &str,
    expression: AtomView<'_>,
) {
    if let Some(observer) = observer {
        let mut event = rustred::solver::CandidateRoutedApplicationEnvelope::new(
            rustred::solver::CandidateRoutedApplicationEvent::CallerProgress,
            "",
        );
        event.activity = rustred::solver::CandidateRoutedActivity::Caller;
        event.caller_phase = Some(phase);
        event.complexity.terms = Some(expression.nterms());
        event.complexity.encoded_expression_bytes = Some(expression.get_data().len());
        observer.emit(event);
    }
}

#[cfg(test)]
#[path = "masters_acceptance_tests.rs"]
mod acceptance_tests;

#[cfg(test)]
#[path = "masters_gamma_tests.rs"]
mod gamma_tests;

#[cfg(test)]
#[path = "masters_proxy_tests.rs"]
pub(crate) mod proxy_tests;

#[cfg(test)]
#[path = "masters_grouping_tests.rs"]
mod grouping_tests;

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;
    use symbolica::domains::float::{Complex, Float, Real};

    pub(super) fn catalog(exact: Option<&str>, digits: u32) -> (MasterCatalog, Atom) {
        crate::Vakint::initialize_vakint_symbols();
        let mut catalog = MasterCatalog {
            version: "test-v1".into(),
            coefficient_tag: Atom::var(vk_symbol!("test_master_data")),
            masters: BTreeMap::new(),
            constants: BTreeMap::new(),
            constant_definitions: BTreeMap::new(),
            legacy_constant_definitions: Default::default(),
            family_graphs: BTreeMap::new(),
            basis_aliases: BTreeMap::new(),
        };
        let symbol = catalog.symbol("test-family", &[1]);
        catalog.masters.insert(
            symbol.clone(),
            Master {
                identity: "test-master".into(),
                loop_count: 1,
                graph: "test-parent.dot".into(),
                metadata: serde_json::Value::Null,
                data: None,
                coefficients: BTreeMap::from([
                    (
                        -1,
                        Coefficient {
                            exact: Some("1".into()),
                            numerical: Some("1".into()),
                            significant_digits: Some(digits),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                    (
                        0,
                        Coefficient {
                            exact: exact.map(str::to_owned),
                            numerical: Some("2.5".into()),
                            significant_digits: Some(digits),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                ]),
                parsed_basis: OnceLock::new(),
                parsed_names: OnceLock::new(),
                closed_form: OnceLock::new(),
            },
        );
        (catalog, symbol)
    }

    fn settings(digits: u32, terms: i64) -> VakintSettings {
        VakintSettings {
            epsilon_symbol: "ep".into(),
            run_time_decimal_precision: digits,
            number_of_terms_in_epsilon_expansion: terms,
            ..Default::default()
        }
    }

    /// An excessive order is refused before any Gamma factor is expanded: the
    /// basis below is not even a closed form, and its own refusal would
    /// surface if the expansion ran first.
    #[test]
    fn excessive_gamma_expansion_depths_fail_before_expanding() {
        let (catalog, symbol) = catalog(None, 30);
        let master = &catalog.masters[&symbol];
        let not_closed = vk_parse!("gamma_depth_test_x").unwrap();
        for through in [MAX_GAMMA_EXPANSION_DEPTH, 1 << 40, i64::MAX] {
            let error = master
                .gamma_basis_orders(&not_closed, 0, through)
                .unwrap_err()
                .to_string();
            assert!(error.contains("beyond ε^1024"), "{through}: {error}");
        }
        let error = master
            .gamma_basis_orders(&not_closed, 0, 2)
            .unwrap_err()
            .to_string();
        assert!(error.contains("not a Gamma closed form"), "{error}");
        let tadpole = vk_parse!("Gam(1,1)/(ep*(1-ep))").unwrap();
        assert_eq!(master.gamma_basis_orders(&tadpole, -1, 2).unwrap().len(), 4);
    }

    #[test]
    fn parsed_master_metadata_is_local_to_each_immutable_record() {
        let (mut first, first_symbol) = catalog(None, 30);
        let first_master = first.masters.get_mut(&first_symbol).unwrap();
        first_master.identity = "cache_identity_a".into();
        first_master.metadata = serde_json::json!({
            "name": "cache_public_a", "exact_basis_expression": "PR4",
        });
        let (mut second, second_symbol) = catalog(None, 30);
        let second_master = second.masters.get_mut(&second_symbol).unwrap();
        second_master.identity = "cache_identity_b".into();
        second_master.metadata = serde_json::json!({
            "name": "cache_public_b", "exact_basis_expression": "PR4d",
        });
        let first = &first.masters[&first_symbol];
        let second = &second.masters[&second_symbol];
        assert_eq!(first.basis_expression(), Some(&vk_parse!("PR4").unwrap()));
        assert_eq!(second.basis_expression(), Some(&vk_parse!("PR4d").unwrap()));
        assert_ne!(first.names(), second.names());
        assert!(
            first
                .names()
                .contains(&vk_parse!("cache_public_a").unwrap())
        );
        let basis = first.basis_expression().unwrap();
        let names = first.names();
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    for _ in 0..128 {
                        assert!(std::ptr::eq(first.basis_expression().unwrap(), basis));
                        assert!(std::ptr::eq(first.names(), names));
                        assert_ne!(first.basis_expression(), second.basis_expression());
                    }
                });
            }
        });
    }

    #[test]
    fn retained_products_combine_coefficients_before_unknown_classification() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let unknown = catalog.symbol("unannounced-product", &[2]);
        let announced = catalog.symbol("announced-product", &[1, 1]);
        let declarations = BTreeMap::from([(
            announced.clone(),
            BareMasterDeclaration {
                application_path: "native/application.json".into(),
            },
        )]);
        let product = master.pow(Atom::num(2)) * &announced;
        let coefficient = vk_parse!("(1-ep)^-1-1-ep").unwrap();
        let rational_zero =
            &coefficient * vk_parse!("ep^-2").unwrap() - vk_parse!("(1-ep)^-1").unwrap();
        let spectator = vk_parse!("mUV^-6*mursq^5*coupling^10*𝑒^(-5*𝛾*ep)*dot(p,p)").unwrap();
        let raw = &product * &spectator * coefficient
            + &product * &spectator * vk_parse!("1+ep").unwrap()
            + rational_zero * unknown.pow(Atom::num(2)) * &master;
        let retained = catalog.retain(raw, &declarations, None, 1);
        assert_eq!(
            catalog.retain(retained.clone(), &declarations, None, 1),
            retained
        );
        let symbols = vec![master, announced];
        let terms = retained.coefficient_list::<i32>(&symbols);
        assert_eq!(terms.len(), 1);
        assert_eq!(terms[0].0, product);
        assert!(combine_exact(&terms[0].1 - spectator * vk_parse!("(1-ep)^-1").unwrap()).is_zero());
        assert!(
            catalog
                .unresolved(&retained, false, &declarations)
                .is_empty()
        );
        assert!(!catalog.masters.contains_key(&symbols[1]));
    }

    #[test]
    fn retained_nonpolynomial_master_dependence_keeps_general_cancellation() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let unknown = catalog.symbol("nonpolynomial-unknown", &[2]);
        let raw = &master
            + (unknown.pow(Atom::num(2)) + Atom::num(2) * &unknown + Atom::num(1))
                / (&unknown + Atom::num(1))
            - (&unknown + Atom::num(1));
        assert_eq!(catalog.retain(raw, &BTreeMap::new(), None, 1), master);

        let opaque = vk_symbol!("opaque_master_function").call(&unknown);
        assert_eq!(
            catalog.retain(&opaque + &master, &BTreeMap::new(), None, 1),
            combine_exact(opaque + master)
        );
    }

    #[test]
    fn retained_float_input_keeps_the_complete_expanded_representation() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let unknown = catalog.symbol("float-policy-unknown", &[2]);
        let zero = vk_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap();
        let raw = vk_parse!("(0.125+ep)/(1-ep)").unwrap() * master + zero * unknown;
        let expected = raw.expand();
        assert!(MasterCatalog::has_floating_coefficients(&expected));
        let retained = catalog.retain(raw, &BTreeMap::new(), None, 1);
        assert_eq!(retained.as_view().get_data(), expected.as_view().get_data());
        assert_eq!(
            MasterCatalog::finite_precision(&retained),
            MasterCatalog::finite_precision(&expected)
        );
    }

    #[test]
    fn retained_coefficients_preserve_snapshot_and_independent_source_identities() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let coefficient = catalog.coefficient_symbol(&master, 0);
        let first = vk_parse!("NumericalSource(input_a,0,0,3/10,128)").unwrap();
        let second = vk_parse!("NumericalSource(input_b,0,0,3/10,128)").unwrap();
        let zero = vk_parse!("(1-ep)^-1-1-ep*(1-ep)^-1").unwrap();
        let raw =
            &master * (&coefficient + &first - &second) + master.pow(Atom::num(2)) * zero * &first;
        let retained = catalog.retain(raw, &BTreeMap::new(), None, 1);
        let terms = retained.coefficient_list::<i32>(std::slice::from_ref(&master));
        assert_eq!(terms.len(), 1);
        assert_eq!(terms[0].0, master);
        assert!(!terms[0].1.is_zero());
        assert!(combine_exact(&terms[0].1 - coefficient - first + second).is_zero());
        assert!(MasterCatalog::referenced_masters(&terms[0].1).is_empty());
    }

    #[test]
    fn retained_scalar_and_zero_expressions_keep_exact_combination() {
        let (catalog, _) = catalog(Some("5/2"), 30);
        for expression in [
            Atom::Zero,
            vk_parse!("(1-ep)^-1-1-ep").unwrap(),
            vk_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap(),
        ] {
            assert_eq!(
                catalog.retain(expression.clone(), &BTreeMap::new(), None, 1),
                combine_exact(expression)
            );
        }
    }

    #[test]
    fn threaded_expansion_and_combination_match_the_sequential_result() {
        crate::Vakint::initialize_vakint_symbols();
        let master = |index: i64| {
            vk_parse!(&format!("RustRedMaster(rustred_family_threads,{index})")).unwrap()
        };
        let expressions = [
            // one sum factor times prefactors, with like terms across summands
            "(x*(1+x)^2/(1-2*x)+3*x^2/(1-2*x)-x+y*(2+x))*mUV^(5*(4-2*x)/2-14)*(2*x+1)^(-3)*exp(-5*x*EulerGamma)*𝑖",
            // a plain sum and a product with two sum factors (sequential path)
            "x^2+(x+1)^3/(x-2)+y*(x+y)^2",
            "(x+1)*(x-2)/(3*x+5)",
            "(1+x)^2+(1-x)^2-2*x^2",
            // floating coefficients keep the sequential expansion bit for bit
            "(0.1*x+0.2*x^2+0.3)*(x+1/3)*0.7+0.1*x*(0.2+x)",
        ];
        for (index, expression) in expressions.into_iter().enumerate() {
            let expression = vk_parse!(expression).unwrap();
            for threads in [2, 3, 8] {
                assert_eq!(
                    MasterCatalog::expand_on(&expression, threads)
                        .as_view()
                        .get_data(),
                    expression.expand().as_view().get_data(),
                    "{expression}"
                );
            }
            // Masters in every summand go through the retained combination.
            let raw = Atom::sum((1..=4).map(|power| {
                master(power)
                    * expression.clone()
                    * vk_parse!("x").unwrap().pow(Atom::num(power - index as i64))
            })) * vk_parse!("(1+x)^(-2)*mUV^2").unwrap();
            let sequential = MasterCatalog::combine_master_coefficients(raw.clone(), 1);
            for threads in [2, 3, 8] {
                assert_eq!(
                    MasterCatalog::combine_master_coefficients(raw.clone(), threads)
                        .as_view()
                        .get_data(),
                    sequential.as_view().get_data()
                );
            }
        }
    }

    #[test]
    fn shared_remainder_combination_matches_whole_term_canonicalization() {
        crate::Vakint::initialize_vakint_symbols();
        let shared = [
            // One denominator repeated over regulator powers, with a complex
            // measure and non-polynomial scale factors in the remainder.
            "(3+2*ep+ep^2)*(1-2*ep)^-2*(3-ep)^-1*𝑖*exp(-ep*EulerGamma)*mUV^(-2*ep)*GC^10*m^2",
            "(7*ep^3-ep+5/3)*(4-2*ep)^-1*(9*ep^2-1)^-2*𝜋^(-5*ep)*(m^2)^(10-5*ep)",
            "(ep+ep^2)*(1+x^2)^-1",
            "(2+ep)*(1+ep^2)^-1*𝑖",
            "(ep-1)*(ep^2-1)^-1*x",
        ];
        let whole_term = [
            // Distinct remainders, several varying symbols or multivariate
            // denominators keep the whole-term canonicalization.
            "ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1",
            "(1-ep)^-1-1-ep*(1-ep)^-1",
            "(x+y*ep)*(1-ep)^-1",
            "(1+ep)*(x-ep)^-1",
            "(1+ep)*(1-ep)^-1+x*(1-ep)^-1",
            "(1+ep)*(1-ep)^-1+(1+ep)*(2-ep)^-1",
        ];
        for (input, combined) in shared
            .iter()
            .map(|input| (input, true))
            .chain(whole_term.iter().map(|input| (input, false)))
        {
            let expression = vk_parse!(input).unwrap();
            assert_eq!(
                together_over_shared_remainder(&expression.expand()).is_some(),
                combined,
                "{input}"
            );
            assert_eq!(
                combine_exact(expression.clone()),
                proxy_tests::reference_combine_exact(expression),
                "{input}"
            );
        }
        let floating = vk_parse!("(1/2*ep+0.5*ep^3)*(1-ep)^-1").unwrap();
        assert_eq!(
            combine_exact(floating.clone()),
            proxy_tests::reference_combine_exact(floating)
        );
    }

    #[test]
    #[ignore = "five-loop q0 proxy: complete retained combination against the previous canonicalization"]
    fn retained_q0_proxy_matches_whole_term_canonicalization() {
        // Two complete master products keep this explicit check below a minute.
        let raw = crate::utils::simplify_real(proxy_tests::five_loop_proxy_raw(2).as_view());
        assert_eq!(
            MasterCatalog::combine_master_coefficients(raw.clone(), 1),
            proxy_tests::reference_combine_master_coefficients(raw)
        );
    }

    #[test]
    #[ignore = "complete saved q0 exact-coefficient fixture; run explicitly without reductions"]
    fn retained_saved_q0_preserves_every_complete_master_product_coefficient() {
        crate::Vakint::initialize_vakint_symbols();
        let provenance = proxy_tests::q0_fixture("examples/data/five_loop_q0/provenance.json");
        checked_bytes(
            provenance,
            "941d5a2e888557e8cabd8e8ab118935e95631be0a16110bd28a41e49436db36a",
        )
        .unwrap();
        let provenance: serde_json::Value = serde_json::from_slice(provenance).unwrap();
        let archive = proxy_tests::q0_fixture("examples/data/five_loop_q0/q0-retained.atom");
        let identity = &provenance["artifacts"]["q0-retained.atom"];
        assert_eq!(archive.len() as u64, identity["bytes"].as_u64().unwrap());
        checked_bytes(archive, identity["sha256"].as_str().unwrap()).unwrap();
        // Expression.save wraps Atom::export in Brotli. The development-only
        // decoded companion keeps this test independent of codec dependencies.
        let raw_provenance =
            proxy_tests::q0_fixture("tests/resources/rustred/q0-retained.raw.provenance.json");
        checked_bytes(
            raw_provenance,
            "c24527713afb4035f2223743aec4b7700b897fd17793dce00b5260bb259ed144",
        )
        .unwrap();
        let raw_provenance: serde_json::Value = serde_json::from_slice(raw_provenance).unwrap();
        assert_eq!(&raw_provenance["source_archive_identity"], identity);
        assert_eq!(
            raw_provenance["source_provenance_sha256"].as_str(),
            Some("941d5a2e888557e8cabd8e8ab118935e95631be0a16110bd28a41e49436db36a")
        );
        let bytes = proxy_tests::q0_fixture("tests/resources/rustred/q0-retained.raw.atom");
        let raw_identity = &raw_provenance["output"];
        assert_eq!(bytes.len() as u64, raw_identity["bytes"].as_u64().unwrap());
        checked_bytes(bytes, raw_identity["sha256"].as_str().unwrap()).unwrap();
        let mut stream = bytes;
        let original = Atom::import(&mut stream, None).unwrap();
        assert!(stream.is_empty());
        assert!(!MasterCatalog::has_floating_coefficients(&original));
        let symbols: Vec<_> = MasterCatalog::referenced_masters(&original)
            .into_iter()
            .collect();
        assert_eq!(symbols.len(), 55);
        let before: BTreeMap<_, _> = original
            .coefficient_list::<i32>(&symbols)
            .into_iter()
            .collect();
        assert_eq!(before.len(), 58);
        assert!(
            before
                .values()
                .all(|coefficient| { MasterCatalog::referenced_masters(coefficient).is_empty() })
        );
        // This fixture is already globally combined. Do not run the previous
        // whole-expression rationalization or infer pre-merge speed from it.
        let combined = MasterCatalog::combine_master_coefficients(original, 1);
        assert_eq!(
            MasterCatalog::referenced_masters(&combined),
            symbols.iter().cloned().collect::<BTreeSet<_>>()
        );
        let after: BTreeMap<_, _> = combined
            .coefficient_list::<i32>(&symbols)
            .into_iter()
            .collect();
        assert!(
            after
                .values()
                .all(|coefficient| { MasterCatalog::referenced_masters(coefficient).is_empty() })
        );
        let products: BTreeSet<_> = before.keys().chain(after.keys()).cloned().collect();
        assert_eq!(products.len(), 58);
        for product in products {
            let before = before.get(&product).cloned().unwrap_or(Atom::Zero);
            let after = after.get(&product).cloned().unwrap_or(Atom::Zero);
            assert!(
                combine_exact(before - after).is_zero(),
                "complete scalar coefficient differs for {product}"
            );
        }
    }

    #[test]
    fn retained_catalogue_terminals_are_not_unknown_but_substitution_needs_coefficients() {
        let (mut catalog, terminal) = catalog(None, 30);
        catalog
            .masters
            .get_mut(&terminal)
            .unwrap()
            .coefficients
            .clear();
        assert!(
            catalog
                .unresolved(&terminal, false, &BTreeMap::new())
                .is_empty()
        );
        assert_eq!(
            catalog
                .finalize(
                    terminal.clone(),
                    &settings(16, 2),
                    1,
                    RustRedMasterMode::Retain
                )
                .unwrap(),
            terminal
        );
        for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
            let error = catalog
                .finalize(terminal.clone(), &settings(16, 2), 1, mode)
                .unwrap_err()
                .to_string();
            assert!(error.contains("test-master"), "{error}");
            assert!(
                error.contains("declared terminal has no computed coefficients"),
                "{error}"
            );
            assert!(
                error.contains("test-parent.dot") && error.contains("test-v1"),
                "{error}"
            );
            assert!(!error.contains("undeclared residual master"), "{error}");
        }
    }

    #[test]
    fn native_bare_declarations_supply_identity_without_fabricating_master_data() {
        let (catalog, _) = catalog(Some("5/2"), 30);
        let declared = catalog.symbol("bare-native-family", &[1, 1]);
        let unknown = catalog.symbol("bare-native-family", &[2, 1]);
        let announced = BTreeMap::from([(
            declared.clone(),
            BareMasterDeclaration {
                application_path: "native/application.json".into(),
            },
        )]);
        assert!(catalog.unresolved(&declared, false, &announced).is_empty());
        assert_eq!(
            catalog.retain(declared.clone(), &announced, None, 1),
            declared
        );
        let error = catalog
            .require_coefficients(&declared, &announced)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("declared terminal has no computed coefficients"),
            "{error}"
        );
        assert!(
            error.contains("native/application.json")
                && error.contains("matching external-data pack"),
            "{error}"
        );
        assert!(!error.contains("undeclared residual master"), "{error}");
        let unknown_issues = catalog.unresolved(&unknown, false, &announced);
        assert_eq!(unknown_issues.len(), 1);
        assert!(unknown_issues[0].contains("undeclared residual master"));
        // The native view is read-only; no data record, precision or graph was
        // added to the numerical registry by retaining an announced terminal.
        assert!(!catalog.masters.contains_key(&declared));
        let zero = vk_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap();
        let combined = combine_exact(zero * declared);
        assert!(catalog.require_coefficients(&combined, &announced).is_ok());
    }

    #[test]
    fn retained_postprocessing_phases_preserve_exact_cancellation_and_detachment() {
        use rustred::solver::{
            CandidateRoutedApplicationEnvelope, CandidateRoutedApplicationObserver,
            CandidateRoutedObservationOptions, CandidateRoutedObserverControl,
            CandidateRoutedObserverStatus,
        };
        let (catalog, master) = catalog(Some("5/2"), 30);
        let unknown = catalog.symbol("unannounced-phase-control", &[2]);
        let zero = vk_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap();
        let raw = &master + zero * unknown;
        for detach in [false, true] {
            let mut phases = Vec::new();
            {
                let mut callback = |event: &CandidateRoutedApplicationEnvelope<'_>| {
                    phases.push(event.caller_phase.unwrap().to_owned());
                    Ok(if detach {
                        CandidateRoutedObserverControl::Detach
                    } else {
                        CandidateRoutedObserverControl::Continue
                    })
                };
                let mut observer = CandidateRoutedApplicationObserver::new(
                    CandidateRoutedObservationOptions {
                        interval: std::time::Duration::ZERO,
                        ..Default::default()
                    },
                    &mut callback,
                );
                assert_eq!(
                    catalog.retain(raw.clone(), &BTreeMap::new(), Some(&mut observer), 1),
                    master,
                );
                assert_eq!(
                    observer.status(),
                    if detach {
                        CandidateRoutedObserverStatus::Detached
                    } else {
                        CandidateRoutedObserverStatus::Active
                    },
                );
            }
            let expected = if detach {
                vec!["retained_catalogue_exact_combination"]
            } else {
                vec![
                    "retained_catalogue_exact_combination",
                    "retained_catalogue_classification",
                ]
            };
            assert_eq!(phases, expected);
        }
    }

    #[test]
    fn residual_diagnostics_are_sorted_deduplicated_and_follow_exact_combination() {
        let (mut catalog, _) = catalog(Some("5/2"), 30);
        catalog.family_graphs.insert(
            MasterCatalog::family_symbol("test-family"),
            "test-parent.dot".into(),
        );
        let first = catalog.symbol("test-family", &[2]);
        let second = catalog.symbol("test-family", &[3]);
        let input = first.clone() + first.clone() + second.clone();
        let issues = catalog.unresolved(&input, false, &BTreeMap::new());
        assert_eq!(issues.len(), 2);
        assert!(issues.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(issues.iter().all(|issue| issue.contains("test-parent.dot")));
        for mode in [RustRedMasterMode::Symbolic, RustRedMasterMode::Numerical] {
            let error = catalog
                .finalize(input.clone(), &settings(16, 2), 1, mode)
                .unwrap_err()
                .to_string();
            assert_eq!(error.matches("undeclared residual master").count(), 2);
            assert!(
                error.contains("test-v1") && error.contains("\n  - "),
                "{error}"
            );
            // A nontrivial rational zero must be combined before classifying
            // terminals, in both substitution modes and in retained output.
            let zero = vk_parse!("ep^-2*((1-ep)^-1-1-ep)-(1-ep)^-1").unwrap();
            let cancelled = zero * input.clone();
            assert!(!cancelled.is_zero());
            assert!(
                catalog
                    .finalize(cancelled, &settings(16, 2), 1, mode)
                    .unwrap()
                    .is_zero()
            );
        }
        assert_eq!(
            catalog
                .finalize(
                    input.clone(),
                    &settings(16, 2),
                    1,
                    RustRedMasterMode::Retain
                )
                .unwrap(),
            combine_exact(input)
        );
    }

    fn evaluate(
        catalog: &MasterCatalog,
        expression: Atom,
        settings: &VakintSettings,
    ) -> crate::precision::NumericalEvaluationResult {
        crate::precision::evaluate_series(
            expression.as_view(),
            vk_symbol!("ep"),
            &HashMap::new(),
            settings,
            Some(catalog),
        )
        .unwrap()
    }

    #[test]
    fn finite_coefficients_are_checked_only_when_needed() {
        let (catalog, master) = catalog(None, 30);
        let pole = catalog
            .finalize(
                master.clone(),
                &settings(100, 1),
                1,
                RustRedMasterMode::Numerical,
            )
            .unwrap();
        let prepared = catalog.prepare_evaluation(pole).unwrap();
        assert_eq!(prepared.expression, vk_parse!("ep^-1").unwrap());
        assert!(prepared.sources.is_empty());
        let expression = catalog
            .finalize(master, &settings(31, 2), 1, RustRedMasterMode::Numerical)
            .unwrap();
        let result = evaluate(&catalog, expression, &settings(31, 2));
        assert!(result.warnings().iter().any(|warning| {
            warning.requested_decimal_precision == 31
                && warning.sources.iter().any(|source| {
                    source.master_id.as_deref() == Some("test-master")
                        && source.epsilon_power == Some(0)
                        && source.available_decimal_precision == Some(30)
                })
        }));
    }

    #[test]
    fn symbolic_laurent_expansion_keeps_open_metric_dimensions_fixed() {
        use spenso::{
            network::library::symbolic::ETS,
            structure::representation::{BaseRepName, Minkowski, initialize},
        };

        let (catalog, master) = catalog(Some("5/2"), 30);
        initialize();
        let dimension = vk_parse!("4-2*ep").unwrap();
        let slot = |index| Minkowski::selfless_symbol().call((&dimension, index));
        let metric = ETS.metric(slot(vk_symbol!("open_mu")), slot(vk_symbol!("open_nu")));
        let scalar = vk_parse!("(1+ep)/(4-2*ep)").unwrap();
        let result = catalog
            .finalize(
                master * &metric * scalar,
                &settings(30, 2),
                1,
                RustRedMasterMode::Symbolic,
            )
            .unwrap();
        // (1/ep+5/2)*(1+ep)/(4-2ep) = 1/(4ep)+1+O(ep).
        // The finite term must include scalar evanescences, with no derivatives
        // of the open metric's representation and no cooked metadata left.
        let expected = metric * vk_parse!("1/(4*ep)+1").unwrap();
        assert!(!result.contains_symbol(Symbol::DERIVATIVE));
        assert!((result - expected).expand().is_zero());
    }

    #[test]
    fn symbolic_numerical_coefficients_resolve_with_active_data() {
        let (catalog, master) = catalog(None, 30);
        let symbolic = catalog
            .finalize(master, &settings(200, 2), 1, RustRedMasterMode::Symbolic)
            .unwrap();
        assert!(symbolic.contains_symbol(vk_symbol!("RustRedCoefficient")));
        let numerical = catalog
            .resolve_numerical(symbolic, &settings(31, 2))
            .unwrap();
        assert!(numerical.contains_symbol(vk_symbol!("RustRedCoefficient")));
        let prepared = catalog.prepare_evaluation(numerical.clone()).unwrap();
        assert_eq!(prepared.sources.len(), 1);
        assert_eq!(
            prepared.sources.values().next().unwrap().significant_digits,
            30
        );
        assert!(
            !evaluate(&catalog, numerical, &settings(31, 2))
                .warnings()
                .is_empty()
        );
    }

    #[test]
    fn spurious_poles_require_deeper_master_coefficients() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let raw = master * vk_parse!("ep^-1").unwrap();
        let error = catalog
            .finalize(raw, &settings(200, 2), 1, RustRedMasterMode::Symbolic)
            .unwrap_err();
        let missing = crate::truncation_guard::expect_missing_orders(error);
        assert_eq!(missing.requested_order, Some(0));
        assert!(missing.backend.contains("test-v1"), "{missing}");
        let [missing] = missing.masters.as_slice() else {
            panic!("one master lacks orders: {missing:?}");
        };
        assert!(
            missing.master.starts_with("test-master"),
            "{}",
            missing.master
        );
        assert_eq!(missing.first_missing_order, 1);
        assert_eq!(missing.last_needed_order, Some(1));
        assert_eq!(missing.first_affected_result_order, 0);
    }

    #[test]
    fn exact_cancellation_removes_unavailable_coefficients_and_unknowns() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        let unknown = catalog.symbol("other-family", &[2]);
        let raw =
            (master.clone() - master + unknown.clone() - unknown) * vk_parse!("ep^-9").unwrap();
        assert!(
            catalog
                .finalize(raw, &settings(200, 2), 1, RustRedMasterMode::Numerical)
                .unwrap()
                .is_zero()
        );
    }

    #[test]
    fn missing_coefficients_are_not_assumed_zero() {
        let (catalog, master) = catalog(Some("5/2"), 30);
        assert!(
            catalog
                .finalize(
                    master.clone(),
                    &settings(200, 2),
                    1,
                    RustRedMasterMode::Symbolic
                )
                .is_ok()
        );
        assert!(
            catalog
                .finalize(master, &settings(200, 3), 1, RustRedMasterMode::Symbolic)
                .is_err()
        );
    }

    #[test]
    fn exact_leading_zero_avoids_unneeded_orders_in_master_products() {
        let (mut catalog, master) = catalog(Some("1"), 30);
        catalog
            .masters
            .get_mut(&master)
            .unwrap()
            .coefficients
            .get_mut(&-1)
            .unwrap()
            .exact = Some("0".into());
        let result = catalog
            .finalize(
                master.pow(Atom::num(2)),
                &settings(200, 3),
                2,
                RustRedMasterMode::Symbolic,
            )
            .unwrap();
        assert_eq!(result, Atom::num(1));
    }

    #[test]
    fn exact_lower_orders_cancel_a_missing_coefficient_in_numerical_mode() {
        let (catalog, master) = catalog(Some("5/2"), 80);
        let input = master.clone().pow(2) - Atom::num(2) * master / vk_parse!("ep").unwrap();
        let result = catalog
            .finalize(input, &settings(80, 3), 2, RustRedMasterMode::Numerical)
            .unwrap();
        let prepared = catalog.prepare_evaluation(result).unwrap();
        assert!(prepared.sources.is_empty());
        assert!(combine_exact(prepared.expression - vk_parse!("-ep^-2+25/4").unwrap()).is_zero());
    }

    #[test]
    fn numerical_only_symbols_cannot_cross_data_snapshots() {
        let (mut catalog, master) = catalog(None, 30);
        let symbolic = catalog
            .finalize(master, &settings(200, 2), 1, RustRedMasterMode::Symbolic)
            .unwrap();
        catalog.coefficient_tag = Atom::var(vk_symbol!("replacement_data"));
        let error = catalog
            .resolve_numerical(symbolic, &settings(20, 2))
            .unwrap_err()
            .to_string();
        assert!(error.contains("another data snapshot"));
    }

    #[test]
    fn symbolic_formulas_bind_finite_periods_to_their_data_snapshot() {
        let (mut catalog, master) = catalog(Some("2*K5Moment(1)"), 30);
        let period = vk_parse!("K5Moment(1)").unwrap();
        catalog.constants.insert(
            period.clone(),
            crate::inspection::FiniteSource {
                value: "1.25".into(),
                significant_digits: 30,
                absolute_error: Some("1e-31".into()),
                error_is_bounded: true,
                identity: period.to_canonical_string(),
                master_id: None,
                epsilon_power: None,
                data_version: catalog.version.clone(),
                source_sha256: "certified-test-moment".into(),
            },
        );
        let symbolic = catalog
            .finalize(master, &settings(20, 2), 1, RustRedMasterMode::Symbolic)
            .unwrap();
        assert!(symbolic.contains_symbol(vk_symbol!("RustRedConstant")));
        let prepared = catalog.prepare_evaluation(symbolic.clone()).unwrap();
        assert_eq!(prepared.sources.len(), 1);
        assert_eq!(
            evaluate(&catalog, symbolic.clone(), &settings(20, 2)).coefficients()[&0]
                .value()
                .re,
            Float::parse("2.5", Some(100)).unwrap()
        );
        catalog.coefficient_tag = Atom::var(vk_symbol!("replacement_constant_data"));
        let error = catalog
            .prepare_evaluation(symbolic)
            .unwrap_err()
            .to_string();
        assert!(error.contains("another data snapshot"));
    }

    #[test]
    fn numerical_mode_evaluates_tagged_hpl_constants() {
        let (catalog, master) = catalog(Some("HI(1,0,om1)"), 30);
        let numerical = catalog
            .finalize(master, &settings(80, 2), 1, RustRedMasterMode::Numerical)
            .unwrap();
        assert!(numerical.contains_symbol(vk_symbol!("RustRedCoefficient")));
        let numerical = evaluate(&catalog, numerical, &settings(80, 2))
            .to_atom(vk_symbol!("ep"))
            .unwrap();
        assert!(!numerical.contains_symbol(vk_symbol!("RustRedCoefficient")));
        let value = numerical
            .coefficient_list::<i32>(&[vk_parse!("ep").unwrap()])
            .into_iter()
            .find(|(power, _)| *power == Atom::num(1))
            .unwrap()
            .1;
        assert!(matches!(value.as_view(), AtomView::Num(_)));
        let number = value
            .evaluate_with_prec(&HashMap::<Atom, Complex<Float>>::new(), 256)
            .unwrap();
        assert!(number.re < Float::with_val(256, 0));
    }

    #[test]
    fn malformed_or_nonfinite_numerical_coefficients_report_the_master() {
        for literal in ["NaN", "inf", "not-a-number"] {
            let (mut catalog, master) = catalog(None, 30);
            catalog
                .masters
                .get_mut(&master)
                .unwrap()
                .coefficients
                .get_mut(&0)
                .unwrap()
                .numerical = Some(literal.into());
            let error = catalog
                .finalize(master, &settings(20, 2), 1, RustRedMasterMode::Numerical)
                .unwrap_err()
                .to_string();
            assert!(
                error.contains("test-master") && error.contains("epsilon^0"),
                "{error}"
            );
        }
    }

    #[test]
    fn embedded_float_annotations_do_not_override_validated_precision() {
        let (mut catalog, master) = catalog(Some("2.5`100"), 5);
        let expression = catalog
            .finalize(
                master.clone(),
                &settings(20, 2),
                1,
                RustRedMasterMode::Numerical,
            )
            .unwrap();
        let prepared = catalog.prepare_evaluation(expression.clone()).unwrap();
        assert_eq!(
            prepared.available_precision(),
            crate::precision::AvailablePrecision::FixedPrecision(5)
        );
        let result = evaluate(&catalog, expression, &settings(20, 2));
        assert!(result.warnings().iter().any(|warning| {
            warning
                .sources
                .iter()
                .any(|source| source.available_decimal_precision == Some(5))
        }));
        catalog
            .masters
            .get_mut(&master)
            .unwrap()
            .coefficients
            .get_mut(&0)
            .unwrap()
            .significant_digits = None;
        let error = catalog
            .finalize(master, &settings(20, 2), 1, RustRedMasterMode::Numerical)
            .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("without validated significant digits"),
            "{error}"
        );
    }

    #[test]
    fn exact_rational_and_zeta_coefficients_are_not_capped_by_numeric_metadata() {
        for formula in ["5/2", "symbolica::zeta(3)"] {
            let (catalog, master) = catalog(Some(formula), 5);
            let settings = settings(80, 2);
            let numerical = catalog
                .finalize(master, &settings, 1, RustRedMasterMode::Numerical)
                .unwrap();
            let numerical = evaluate(&catalog, numerical, &settings)
                .to_atom(vk_symbol!("ep"))
                .unwrap();
            let coefficient = numerical
                .coefficient_list::<i32>(&[vk_parse!("ep").unwrap()])
                .into_iter()
                .find(|(power, _)| *power == Atom::num(1))
                .unwrap()
                .1;
            let parameters = HashMap::<Atom, Complex<Float>>::new();
            let actual = coefficient
                .evaluate_with_prec(&parameters, settings.get_binary_precision())
                .unwrap();
            let expected = vk_parse!(formula)
                .unwrap()
                .evaluate_with_prec(&parameters, settings.get_binary_precision())
                .unwrap();
            let tolerance = Float::parse("1e-70", Some(settings.get_binary_precision())).unwrap();
            assert!((actual.re - expected.re).norm() < tolerance);
        }
    }

    #[test]
    fn finite_input_coefficients_preserve_constant_powers_and_laurent_orders() {
        let (catalog, master) = catalog(Some("2"), 80);
        let settings = settings(80, 2);
        let parameters = HashMap::<Atom, Complex<Float>>::new();
        let input = vk_parse!("1/(4608*𝜋^2)+0.0009101213175016047579806603153986/𝜋^4").unwrap();
        let expected = input.evaluate_with_prec(&parameters, 256).unwrap();
        let actual = catalog
            .resolve_numerical(input, &settings)
            .unwrap()
            .evaluate_with_prec(&parameters, 256)
            .unwrap();
        let tolerance = Float::parse("1e-60", Some(256)).unwrap();
        assert!((actual.re - expected.re).norm() < tolerance);

        let raw = vk_parse!("0.125/(1-ep)").unwrap() * &master;
        let result = catalog
            .finalize(raw, &settings, 1, RustRedMasterMode::Numerical)
            .unwrap();
        let coefficients = result.coefficient_list::<i32>(&[vk_parse!("ep").unwrap()]);
        assert_eq!(coefficients.len(), 2);
        for (power, coefficient) in coefficients {
            let expected = if power == vk_parse!("ep^-1").unwrap() {
                Float::with_val(256, 0.125)
            } else {
                assert_eq!(power, Atom::num(1));
                Float::with_val(256, 0.375)
            };
            let prepared = catalog.prepare_evaluation(coefficient).unwrap();
            let (actual, _) = crate::precision::evaluate_coefficient(
                prepared.expression.as_view(),
                &prepared.sources,
                &parameters,
                &settings,
            )
            .unwrap();
            assert!((actual.value().re.clone() - expected).norm() < tolerance);
        }
        let equivalent = catalog
            .finalize(
                vk_parse!("0.125*(1/(1-ep)-1-ep)/ep^2").unwrap() * &master,
                &settings,
                1,
                RustRedMasterMode::Numerical,
            )
            .unwrap();
        assert_eq!(equivalent, result);
        let zero = catalog
            .finalize(
                vk_parse!("0.125*(1/(ep*(ep-1))-1/(ep-1)+1/ep)").unwrap() * master,
                &settings,
                1,
                RustRedMasterMode::Numerical,
            )
            .unwrap();
        assert!(zero.is_zero());
    }

    #[test]
    fn bare_alias_missing_higher_data_does_not_hide_corrupt_lower_formula() {
        let (mut catalog, alias) = catalog(Some("2"), 80);
        let (representative_catalog, _) = self::catalog(Some("2"), 80);
        let representative = catalog.symbol("test-family", &[2]);
        let mut rich = representative_catalog.masters.into_values().next().unwrap();
        rich.identity = "valid-high-order-representative".into();
        rich.coefficients.insert(
            1,
            Coefficient {
                exact: Some("7".into()),
                numerical: Some("7".into()),
                significant_digits: Some(80),
                absolute_error: None,
                error_is_bounded: false,
            },
        );
        catalog.masters.insert(representative.clone(), rich);
        catalog
            .masters
            .get_mut(&alias)
            .unwrap()
            .coefficients
            .get_mut(&0)
            .unwrap()
            .exact = Some("(".into());
        catalog.load_basis_aliases(vec![
            (
                1,
                representative.clone(),
                vk_parse!("corruption_test_basis").unwrap(),
            ),
            (
                1,
                alias.clone(),
                vk_parse!("corruption_test_basis").unwrap(),
            ),
        ]);
        assert!(catalog.basis_aliases.contains_key(&alias));
        for n_cores in [1usize, 2, 4] {
            let mut s = settings(16, 3);
            s.n_cores = n_cores;
            assert!(
                catalog
                    .finalize(representative.clone(), &s, 1, RustRedMasterMode::Symbolic)
                    .is_ok(),
                "representative failed at n_cores={n_cores}"
            );
            let error = catalog
                .finalize(alias.clone(), &s, 1, RustRedMasterMode::Symbolic)
                .unwrap_err();
            assert!(
                matches!(
                    error,
                    VakintError::RustRedEvaluation(RustRedEvaluationError::ExternalData { .. })
                ),
                "expected ExternalData at n_cores={n_cores}, got {error:?}"
            );
        }
        // Source validation used by the scalar vacuum fast path also rejects
        // the corrupt aliased source before alias substitution.
        assert!(matches!(
            catalog.validate_aliased_source_master(&alias),
            Err(VakintError::RustRedEvaluation(
                RustRedEvaluationError::ExternalData { .. }
            ))
        ));
        assert!(
            catalog
                .validate_aliased_source_master(&representative)
                .is_ok()
        );

        // Legitimate recovery: fixing the corrupt lower-order formula allows
        // the aliased representative to supply the missing higher order at all
        // worker counts identically.
        catalog
            .masters
            .get_mut(&alias)
            .unwrap()
            .coefficients
            .get_mut(&0)
            .unwrap()
            .exact = Some("2".into());
        assert!(catalog.validate_aliased_source_master(&alias).is_ok());
        let mut results = Vec::new();
        for n_cores in [1usize, 2, 4] {
            let mut s = settings(16, 3);
            s.n_cores = n_cores;
            results.push(
                catalog
                    .finalize(alias.clone(), &s, 1, RustRedMasterMode::Symbolic)
                    .unwrap(),
            );
        }
        assert_eq!(results[0], results[1]);
        assert_eq!(results[1], results[2]);
    }

    #[test]
    fn large_laurent_request_reports_missing_data_without_a_policy_work_limit() {
        let (catalog, master) = catalog(Some("2"), 80);
        let request = settings(16, 4099);
        assert_eq!(
            catalog
                .finalize_independent(master.clone(), &request, 1, RustRedMasterMode::Retain,)
                .unwrap(),
            master
        );
        assert!(
            catalog
                .finalize_independent(&master - &master, &request, 1, RustRedMasterMode::Symbolic,)
                .unwrap()
                .is_zero()
        );
        let error = catalog
            .finalize_independent(master, &request, 1, RustRedMasterMode::Symbolic)
            .unwrap_err();
        assert!(!error.to_string().contains("work limit"));
        let missing = crate::truncation_guard::expect_missing_orders(error);
        assert!(missing.backend.contains("test-v1"), "{missing}");
        assert_eq!(missing.requested_order, Some(4097));
        let [missing] = missing.masters.as_slice() else {
            panic!("one master lacks orders: {missing:?}");
        };
        assert!(
            missing.master.starts_with("test-master"),
            "{}",
            missing.master
        );
        assert_eq!(missing.first_missing_order, 1);
        assert_eq!(missing.last_needed_order, Some(4097));
    }

    #[test]
    fn alias_and_direct_passes_agree_for_every_worker_count() {
        let (mut catalog, master) = catalog(Some("2"), 80);
        let alias = catalog.symbol("test-family", &[2]);
        catalog.masters.insert(
            alias.clone(),
            Master {
                identity: "test-alias".into(),
                loop_count: 1,
                graph: "test-parent.dot".into(),
                metadata: serde_json::Value::Null,
                data: None,
                coefficients: BTreeMap::from([
                    (
                        -1,
                        Coefficient {
                            exact: Some("3".into()),
                            numerical: Some("3".into()),
                            significant_digits: Some(80),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                    (
                        0,
                        Coefficient {
                            exact: Some("2".into()),
                            numerical: Some("2".into()),
                            significant_digits: Some(80),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                ]),
                parsed_basis: OnceLock::new(),
                parsed_names: OnceLock::new(),
                closed_form: OnceLock::new(),
            },
        );
        catalog.load_basis_aliases(vec![
            (1, master.clone(), vk_parse!("test_basis").unwrap()),
            (1, alias.clone(), vk_parse!("(3-4*ep)*test_basis").unwrap()),
        ]);
        let raws = [
            (alias.clone() - vk_parse!("3-4*ep").unwrap() * &master) / vk_parse!("ep").unwrap(),
            alias.clone() / vk_parse!("ep").unwrap(),
            alias.clone() * vk_parse!("2+ep").unwrap() + master.clone(),
            master.clone(),
            alias.clone(),
        ];
        let outcome = |raw: &Atom, mode, n_cores| {
            let request = VakintSettings {
                n_cores,
                ..settings(80, 2)
            };
            match catalog.finalize(raw.clone(), &request, 1, mode) {
                Ok(value) => format!("ok {}", value.to_canonical_string()),
                Err(error) => format!("error {error}"),
            }
        };
        for raw in &raws {
            for mode in [
                RustRedMasterMode::Retain,
                RustRedMasterMode::Symbolic,
                RustRedMasterMode::Numerical,
            ] {
                let sequential = outcome(raw, mode, 1);
                for n_cores in [2, 4] {
                    assert_eq!(outcome(raw, mode, n_cores), sequential, "{raw} {mode:?}");
                }
            }
        }
    }

    #[test]
    fn declared_basis_relations_cancel_missing_orders_without_discarding_richer_alias_data() {
        let (mut catalog, master) = catalog(Some("2"), 80);
        let alias = catalog.symbol("test-family", &[2]);
        catalog.masters.insert(
            alias.clone(),
            Master {
                identity: "test-alias".into(),
                loop_count: 1,
                graph: "test-parent.dot".into(),
                metadata: serde_json::Value::Null,
                data: None,
                coefficients: BTreeMap::from([
                    (
                        -1,
                        Coefficient {
                            exact: Some("3".into()),
                            numerical: Some("3".into()),
                            significant_digits: Some(80),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                    (
                        0,
                        Coefficient {
                            exact: Some("2".into()),
                            numerical: Some("2".into()),
                            significant_digits: Some(80),
                            absolute_error: None,
                            error_is_bounded: false,
                        },
                    ),
                ]),
                parsed_basis: OnceLock::new(),
                parsed_names: OnceLock::new(),
                closed_form: OnceLock::new(),
            },
        );
        catalog.load_basis_aliases(vec![
            (1, master.clone(), vk_parse!("test_basis").unwrap()),
            (1, alias.clone(), vk_parse!("(3-4*ep)*test_basis").unwrap()),
        ]);
        let raw =
            (alias.clone() - vk_parse!("3-4*ep").unwrap() * &master) / vk_parse!("ep").unwrap();
        let retained = catalog
            .finalize(raw.clone(), &settings(80, 2), 1, RustRedMasterMode::Retain)
            .unwrap();
        assert!(MasterCatalog::referenced_masters(&retained).contains(&alias));
        assert!(
            catalog
                .finalize(raw, &settings(80, 2), 1, RustRedMasterMode::Numerical)
                .unwrap()
                .is_zero()
        );

        // Distinct closed dummy names must not manufacture a pole requiring
        // unavailable orders before the declared basis relation can cancel.
        let left = vk_parse!("p(1,11)*p(2,11)").unwrap();
        let right = vk_parse!("p(1,12)*p(2,12)").unwrap();
        let raw = (&alias * &left - vk_parse!("3-4*ep").unwrap() * &master * &right)
            / vk_parse!("ep").unwrap();
        assert!(
            catalog
                .finalize(
                    raw.clone(),
                    &settings(80, 2),
                    1,
                    RustRedMasterMode::Numerical
                )
                .is_err()
        );
        let combined =
            crate::VakintTerm::scalar_product_form(&settings(80, 2), raw.as_view()).unwrap();
        assert!(
            catalog
                .finalize(combined, &settings(80, 2), 1, RustRedMasterMode::Numerical)
                .unwrap()
                .is_zero()
        );
        let uncancelled = &alias * &left / vk_parse!("ep").unwrap();
        let uncancelled =
            crate::VakintTerm::scalar_product_form(&settings(80, 2), uncancelled.as_view())
                .unwrap();
        assert!(
            catalog
                .finalize(
                    uncancelled,
                    &settings(80, 2),
                    1,
                    RustRedMasterMode::Numerical
                )
                .is_err()
        );

        catalog
            .masters
            .get_mut(&alias)
            .unwrap()
            .coefficients
            .insert(
                1,
                Coefficient {
                    exact: Some("9".into()),
                    numerical: Some("9".into()),
                    significant_digits: Some(80),
                    absolute_error: None,
                    error_is_bounded: false,
                },
            );
        let result = catalog
            .finalize(
                alias.clone(),
                &settings(80, 3),
                1,
                RustRedMasterMode::Symbolic,
            )
            .unwrap();
        assert!(
            (result - vk_parse!("3/ep+2+9*ep").unwrap())
                .expand()
                .is_zero()
        );
        let corrupted = catalog
            .masters
            .get_mut(&alias)
            .unwrap()
            .coefficients
            .get_mut(&0)
            .unwrap();
        corrupted.exact = None;
        corrupted.numerical = Some("NaN".into());
        let error = catalog
            .finalize(alias, &settings(80, 2), 1, RustRedMasterMode::Numerical)
            .unwrap_err();
        assert!(matches!(
            error,
            VakintError::RustRedEvaluation(RustRedEvaluationError::ExternalData { .. })
        ));
        assert!(error.to_string().contains("test-alias"));
    }

    #[test]
    fn identical_function_basis_expressions_cancel_missing_alias_orders() {
        let (mut catalog, master) = catalog(Some("2"), 80);
        let (duplicate_catalog, _) = self::catalog(Some("2"), 80);
        let duplicate = catalog.symbol("test-family", &[3]);
        catalog.masters.insert(
            duplicate.clone(),
            Master {
                identity: "duplicate-function-master".into(),
                ..duplicate_catalog.masters.into_values().next().unwrap()
            },
        );
        let basis = vk_parse!("Gam(1,1)/(ep*(1-ep))").unwrap();
        catalog.load_basis_aliases(vec![
            (1, master.clone(), basis.clone()),
            (1, duplicate.clone(), basis),
        ]);
        let result = catalog
            .finalize(
                (master - duplicate) / vk_parse!("ep").unwrap(),
                &settings(80, 2),
                1,
                RustRedMasterMode::Numerical,
            )
            .unwrap();
        assert!(result.is_zero());
    }

    #[test]
    fn vendored_fallback_graphs_keep_their_package_version() {
        let vendored = super::super::data::RustRedData::vendored().unwrap();
        let package = Arc::clone(&vendored.loops[&3]);
        let catalog = MasterCatalog::load(
            &BTreeMap::from([(3, Arc::clone(&package))]),
            "local-mixed-release",
        )
        .unwrap();
        assert_ne!(catalog.version, package.manifest.version);
        let expected = format!(
            "https://github.com/alphal00p/vakint-external-data/blob/{}/3L/",
            package.manifest.version
        );
        assert!(!catalog.family_graphs.is_empty());
        assert!(!catalog.masters.is_empty());
        assert!(
            catalog
                .family_graphs
                .values()
                .all(|graph| graph.starts_with(&expected))
        );
        assert!(
            catalog
                .masters
                .values()
                .all(|master| master.graph.starts_with(&expected))
        );
    }

    #[test]
    fn family_graph_remains_the_fallback_without_declared_parent_metadata() {
        let vendored = super::super::data::RustRedData::vendored().unwrap();
        let mut package = (*vendored.loops[&1]).clone();
        package.manifest.masters.clear();
        let package = Arc::new(package);
        let family = &package.manifest.families[0];
        let fingerprint = family["fingerprint"].as_str().unwrap();
        let expected =
            MasterCatalog::graph_location(&package, family["graph"].as_str().unwrap()).unwrap();
        let catalog = MasterCatalog::load(
            &BTreeMap::from([(1, Arc::clone(&package))]),
            "local-mixed-release",
        )
        .unwrap();
        assert!(catalog.masters.is_empty());
        assert_eq!(
            catalog.family_graphs[&MasterCatalog::family_symbol(fingerprint)],
            expected
        );
        let unknown = catalog.symbol(fingerprint, &[2]);
        let issues = catalog.unresolved(&unknown, false, &BTreeMap::new());
        assert_eq!(issues.len(), 1);
        assert!(issues[0].contains(&expected));
        assert!(issues[0].contains("no unique parent inferred"));
        assert!(expected.contains(&format!("/blob/{}/1L/", package.manifest.version)));
    }

    /// Two masters whose 1/ep coefficients have exact formulas in a finite
    /// period (30 digits) and independent 50-digit numerical values, so that
    /// tracked evaluation prefers the numerical values. The input is
    /// `2*first - second`; `second_exact` is the exact 1/ep formula of the
    /// second master (`None`: numerical only).
    fn cancelling_exact_pole(second_exact: Option<&str>) -> (MasterCatalog, Atom) {
        let (mut catalog, first) = catalog(None, 50);
        let period = vk_parse!("K5Moment(1)").unwrap();
        catalog.constants.insert(
            period.clone(),
            crate::inspection::FiniteSource {
                value: "1.25".into(),
                significant_digits: 30,
                absolute_error: Some("1e-31".into()),
                error_is_bounded: true,
                identity: period.to_canonical_string(),
                master_id: None,
                epsilon_power: None,
                data_version: catalog.version.clone(),
                source_sha256: "certified-test-moment".into(),
            },
        );
        let pole = catalog
            .masters
            .get_mut(&first)
            .unwrap()
            .coefficients
            .get_mut(&-1)
            .unwrap();
        pole.exact = Some("K5Moment(1)".into());
        pole.numerical = Some("1.25".into());
        let (duplicate, _) = self::catalog(None, 50);
        let mut second_data = duplicate.masters.into_values().next().unwrap();
        second_data.identity = "second-master".into();
        let pole = second_data.coefficients.get_mut(&-1).unwrap();
        pole.exact = second_exact.map(str::to_owned);
        pole.numerical = Some("2.5".into());
        let second = catalog.symbol("test-family", &[2]);
        catalog.masters.insert(second.clone(), second_data);
        (catalog, Atom::num(2) * first - second)
    }

    fn laurent_order(result: &Atom, power: i64) -> Option<Atom> {
        let monomial = vk_parse!("ep").unwrap().pow(Atom::num(power));
        result
            .coefficient_list::<i32>(&[vk_parse!("ep").unwrap()])
            .into_iter()
            .find(|(candidate, _)| *candidate == monomial)
            .map(|(_, coefficient)| coefficient)
    }

    #[test]
    fn identically_vanishing_exact_orders_are_exact_zeros_in_numerical_mode() {
        let (catalog, raw) = cancelling_exact_pole(Some("2*K5Moment(1)"));
        let symbolic = catalog
            .finalize(
                raw.clone(),
                &settings(40, 2),
                1,
                RustRedMasterMode::Symbolic,
            )
            .unwrap();
        assert!(laurent_order(&symbolic, -1).is_none(), "{symbolic}");
        let numerical = catalog
            .finalize(raw, &settings(40, 2), 1, RustRedMasterMode::Numerical)
            .unwrap();
        // The pole order is absent (an exact zero), not a cancelling sum of
        // independently rounded coefficient values.
        assert!(laurent_order(&numerical, -1).is_none(), "{numerical}");
        let value = evaluate(&catalog, numerical, &settings(40, 2))
            .to_atom(vk_symbol!("ep"))
            .unwrap();
        assert!(laurent_order(&value, -1).is_none(), "{value}");
        let finite = laurent_order(&value, 0)
            .unwrap()
            .evaluate_with_prec(&HashMap::<Atom, Complex<Float>>::new(), 128)
            .unwrap();
        assert!((finite.re - Float::with_val(128, 2.5)).norm() < Float::with_val(128, 1e-35));
    }

    #[test]
    fn numerical_noise_at_orders_that_are_not_identically_zero_is_still_refused() {
        // Numerical-only data, and an exact formula that does not cancel
        // (by 10^-60, far below the 50 available digits): the pole order is
        // kept and its evaluation has no reliable digit.
        for second_exact in [None, Some("2*K5Moment(1)+10^-60")] {
            let (catalog, raw) = cancelling_exact_pole(second_exact);
            let numerical = catalog
                .finalize(raw, &settings(40, 2), 1, RustRedMasterMode::Numerical)
                .unwrap();
            assert!(
                laurent_order(&numerical, -1).is_some(),
                "{second_exact:?}: {numerical}"
            );
            let error = evaluate(&catalog, numerical, &settings(40, 2))
                .to_atom(vk_symbol!("ep"))
                .unwrap_err();
            assert!(matches!(error, VakintError::NumericalPrecision(_)));
            assert!(
                error
                    .to_string()
                    .contains("no reliable significant decimal digit"),
                "{second_exact:?}: {error}"
            );
        }
    }

    #[test]
    fn exact_alias_cancellation_precedes_amplified_numerical_rounding() {
        let (mut catalog, master) = catalog(None, 50);
        catalog
            .masters
            .get_mut(&master)
            .unwrap()
            .coefficients
            .get_mut(&0)
            .unwrap()
            .numerical = Some("0.33333333333333333333333333333333333333333333333333".into());
        let (duplicate_catalog, _) = self::catalog(None, 50);
        let alias = catalog.symbol("test-family", &[4]);
        let mut alias_data = duplicate_catalog.masters.into_values().next().unwrap();
        alias_data.identity = "five-times-master".into();
        alias_data.coefficients.get_mut(&-1).unwrap().exact = Some("5".into());
        alias_data.coefficients.get_mut(&0).unwrap().numerical =
            Some("1.6666666666666666666666666666666666666666666666667".into());
        catalog.masters.insert(alias.clone(), alias_data);
        catalog.load_basis_aliases(vec![
            (1, master.clone(), vk_parse!("test_basis").unwrap()),
            (1, alias.clone(), vk_parse!("5*test_basis").unwrap()),
        ]);
        let raw = vk_parse!("10^60").unwrap() * (alias - Atom::num(5) * master);
        assert!(
            !catalog
                .finalize_independent(
                    raw.clone(),
                    &settings(32, 2),
                    1,
                    RustRedMasterMode::Numerical
                )
                .unwrap()
                .is_zero()
        );
        assert!(
            catalog
                .finalize(raw, &settings(32, 2), 1, RustRedMasterMode::Numerical)
                .unwrap()
                .is_zero()
        );
    }
    #[test]
    fn finite_period_aliases_share_identity_and_best_authenticated_precision() {
        let (mut catalog, first) = catalog(None, 5);
        let (duplicate, _) = self::catalog(None, 50);
        let second = catalog.symbol("test-family", &[2]);
        let mut second_data = duplicate.masters.into_values().next().unwrap();
        second_data.identity = "higher-precision-equivalent".into();
        second_data.loop_count = 4;
        second_data.metadata = serde_json::json!({"exact_basis_expression":"vakint::PR4"});
        catalog.masters.insert(second.clone(), second_data);
        let first_data = catalog.masters.get_mut(&first).unwrap();
        first_data.loop_count = 4;
        first_data.metadata = serde_json::json!({"exact_basis_expression":"vakint::PR4"});
        let first_coefficient = catalog.coefficient_symbol(&first, 0);
        let second_coefficient = catalog.coefficient_symbol(&second, 0);
        let prepared = catalog
            .prepare_evaluation(first_coefficient.clone())
            .unwrap();
        assert_eq!(
            prepared.available_precision(),
            crate::precision::AvailablePrecision::FixedPrecision(50)
        );
        assert_eq!(
            prepared
                .sources
                .values()
                .next()
                .unwrap()
                .master_id
                .as_deref(),
            Some("higher-precision-equivalent")
        );
        let zero = catalog
            .prepare_evaluation(
                first_coefficient + second_coefficient
                    - Atom::num(2) * vk_parse!("PR4fin").unwrap(),
            )
            .unwrap();
        assert!(zero.expression.is_zero());
        assert!(zero.sources.is_empty());
        assert!(zero.origins.is_empty());
    }

    #[test]
    fn finite_formula_leaves_preserve_their_cap_without_metadata_recursion() {
        let (catalog, master) = catalog(Some("2.5`100+symbolica::zeta(3)"), 5);
        let prepared = catalog
            .prepare_evaluation(catalog.coefficient_symbol(&master, 0))
            .unwrap();
        assert_eq!(
            prepared.available_precision(),
            crate::precision::AvailablePrecision::FixedPrecision(5)
        );
        assert_eq!(prepared.sources.len(), 1);
        assert!(!matches!(prepared.expression.as_view(), AtomView::Num(_)));
        assert!(
            prepared
                .origins
                .iter()
                .any(|origin| origin.master_id.as_deref() == Some("test-master")
                    && origin.epsilon_power == Some(0)
                    && origin.available_decimal_precision == Some(5))
        );
    }

    #[test]
    fn lookup_names_are_typed_and_family_ambiguity_is_explicit() {
        use crate::inspection::{ConstantSymbol, InspectionError, MasterSymbol};
        let (mut catalog, first) = catalog(Some("1"), 20);
        catalog.masters.get_mut(&first).unwrap().metadata = serde_json::json!({"name":"P1"});
        let (second_catalog, _) = self::catalog(Some("2"), 20);
        let mut other = second_catalog.masters.into_values().next().unwrap();
        other.metadata = serde_json::json!({"name":"P1"});
        let second = catalog.symbol("another-family", &[1]);
        catalog.masters.insert(second, other);
        let catalog = Arc::new(catalog);
        assert!(matches!(
            catalog.get_constant("foreign::z3".parse::<ConstantSymbol>().unwrap(), 16),
            Err(VakintError::Inspection(
                InspectionError::UnknownConstant { .. }
            ))
        ));
        assert!(matches!(
            catalog.get_master("missing".parse::<MasterSymbol>().unwrap(), 16),
            Err(VakintError::Inspection(
                InspectionError::UnknownMaster { .. }
            ))
        ));
        assert!(
            matches!(catalog.get_master("P1".parse::<MasterSymbol>().unwrap(), 16), Err(VakintError::Inspection(InspectionError::AmbiguousMaster { candidates, .. })) if candidates.len() == 2)
        );
        assert!(
            catalog
                .master_symbols()
                .iter()
                .any(|symbol| symbol.as_atom() == &first)
        );
    }
    #[test]
    fn bounded_period_lookup_caps_storage_and_keeps_its_snapshot() {
        let (mut catalog, symbol) = catalog(None, 30);
        let master = catalog.masters.get_mut(&symbol).unwrap();
        master.loop_count = 4;
        master.metadata = serde_json::json!({"exact_basis_expression":"vakint::PR4"});
        let coefficient = master.coefficients.get_mut(&0).unwrap();
        coefficient.absolute_error = Some("1e-38".into());
        coefficient.error_is_bounded = true;
        let catalog = Arc::new(catalog);
        let constant = catalog.get_constant("PR4fin".parse().unwrap(), 40).unwrap();
        assert_eq!(
            constant.available_precision(),
            crate::precision::AvailablePrecision::FixedPrecision(30)
        );
        assert!(constant.numerical_value().prec() <= crate::precision::decimal_bits(30));
        assert_eq!(
            constant.precision().real().quality(),
            crate::precision::ErrorQuality::Bounded
        );
        assert!(constant.warnings().iter().any(|warning| {
            warning.requested_decimal_precision == 40
                && warning
                    .sources
                    .iter()
                    .any(|source| source.available_decimal_precision == Some(30))
        }));
        assert!(Arc::strong_count(&catalog) > 1);
        drop(catalog);
        assert_eq!(constant.numerical_value(), &Float::with_val(128, 2.5));
    }
    #[test]
    fn an_uncertain_real_zero_remains_inspectable_but_cannot_be_an_atom() {
        let (mut catalog, symbol) = catalog(None, 30);
        let master = catalog.masters.get_mut(&symbol).unwrap();
        master.loop_count = 4;
        master.metadata = serde_json::json!({"exact_basis_expression":"vakint::PR4"});
        let coefficient = master.coefficients.get_mut(&0).unwrap();
        coefficient.numerical = Some("0".into());
        coefficient.absolute_error = Some("1e-20".into());
        coefficient.error_is_bounded = true;
        let constant = Arc::new(catalog)
            .get_constant("PR4fin".parse().unwrap(), 16)
            .unwrap();
        assert!(constant.numerical_value().as_raw().is_zero());
        assert!(!constant.precision().real().exact_zero());
        assert!(constant.precision().real().absolute_error() > &Float::with_val(64, 0));
        assert!(!constant.warnings().is_empty());
        assert!(constant.to_atom().is_err());
    }
    #[test]
    fn instance_numerical_evaluation_reports_terminal_status_before_tag_evaluation() {
        let (mut catalog, master) = catalog(Some("5/2"), 80);
        let settings = settings(40, 2);
        let evaluate = |catalog: &MasterCatalog, expression: &Atom| {
            crate::precision::evaluate_series(
                expression.as_view(),
                vk_symbol!("ep"),
                &HashMap::new(),
                &settings,
                Some(catalog),
            )
        };
        let error = evaluate(&catalog, &master).unwrap_err().to_string();
        assert!(error.contains("Retained masters require") && error.contains("RustRedMaster"));
        let unknown = catalog.symbol("undeclared-family", &[2]);
        let error = evaluate(&catalog, &unknown).unwrap_err().to_string();
        assert!(
            error.contains("undeclared residual master") && error.contains("parent graph"),
            "{error}"
        );
        catalog
            .masters
            .get_mut(&master)
            .unwrap()
            .coefficients
            .clear();
        let error = evaluate(&catalog, &master).unwrap_err().to_string();
        assert!(
            error.contains("declared terminal has no computed coefficients")
                && error.contains("test-parent.dot"),
            "{error}"
        );
        assert!(
            evaluate(
                &catalog,
                &(unknown.clone() - unknown + master.clone() - master)
            )
            .is_ok()
        );
    }
}

#[cfg(test)]
mod laurent_together_tests {
    use super::*;

    /// Gaussian rational Laurent polynomials in symbols and opaque functions,
    /// from a fixed linear congruential sequence.
    fn generated(seed: u64, terms: usize) -> Atom {
        let mut state = seed;
        let mut next = move |modulus: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % modulus
        };
        let symbols = ["ep", "mUV", "x"];
        let functions = [
            "RustRedCoefficient(tag,RustRedMaster(fam,1,1),-2)",
            "RustRedCoefficient(tag,RustRedMaster(fam,1,2),0)",
            "log(𝜋)",
            "f(1,2)",
        ];
        let mut sum = Atom::Zero;
        for _ in 0..terms {
            let re = next(41) as i64 - 20;
            let im = next(41) as i64 - 20;
            let den = next(9) as i64 + 1;
            let mut term = vk_parse!(format!("({re}+{im}*𝑖)/{den}")).unwrap();
            for symbol in symbols {
                let power = next(7) as i64 - 3;
                term *= vk_parse!(symbol).unwrap().pow(Atom::num(power));
            }
            for function in functions {
                let power = next(4) as i64;
                term *= vk_parse!(function).unwrap().pow(Atom::num(power));
            }
            sum += term;
        }
        sum.expand()
    }

    #[test]
    fn gaussian_laurent_assembly_equals_symbolica_together() {
        crate::Vakint::initialize_vakint_symbols();
        let mut inputs: Vec<Atom> = [
            "(3/4+2*𝑖)*ep^-3*f(1)+𝑖*ep^-1*f(2)*x^2+5*f(1)*f(2)*ep^2-7/3*𝑖*x^-2*ep^-1+11",
            "𝑖*RustRedCoefficient(t,RustRedMaster(a,1),-2)*ep^-2+(1/2-𝑖/3)*RustRedCoefficient(t,RustRedMaster(a,1),-1)*ep^-1*mUV^-2+log(x)*EulerGamma*ep",
            "𝑖*f(1)+f(2)^2*x+1",
            "(123456789012345678901234567890/7+𝑖)*ep^-5*y^-1+2*ep^-4+𝑖*y*f(3)^3",
            "𝑖*ep^-2*f(1)+ep^-2*f(2)",
            "𝑖*ep^-2*f(1)+ep^-1*f(2)+ep^-2*f(2)",
        ]
        .into_iter()
        .map(|input| vk_parse!(input).unwrap().expand())
        .collect();
        inputs.extend((0..12).map(|seed| generated(seed, 5 + 7 * seed as usize)));
        for input in inputs {
            let fast = together_gaussian_laurent(&input)
                .unwrap_or_else(|| panic!("fast path declined {input}"));
            assert_eq!(fast, input.together(), "{input}");
            assert_eq!(combine_exact(input.clone()), input.together(), "{input}");
        }
    }

    #[test]
    fn gaussian_laurent_assembly_declines_other_shapes() {
        crate::Vakint::initialize_vakint_symbols();
        for input in [
            // no imaginary coefficient: the integer normal form differs
            "ep^-1*f(1)+ep^-2",
            // polynomial and negative function denominators
            "𝑖*(1+ep)^-1+ep",
            "𝑖*f(1)^-1+ep",
            // non-integer and symbolic exponents
            "𝑖*x^(1/2)+x",
            "𝑖*x^ep+1",
            // a single term
            "𝑖*ep^-2",
        ] {
            let expanded = vk_parse!(input).unwrap().expand();
            assert!(together_gaussian_laurent(&expanded).is_none(), "{input}");
            assert_eq!(combine_exact(expanded.clone()), {
                together_over_shared_remainder(&expanded).unwrap_or_else(|| expanded.together())
            });
        }
    }
}
