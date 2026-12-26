//! The bases of an order's context built natively: `Q` ([`counterterm_basis`]), `N`
//! ([`breaking_basis`]) and the singular basis ([`singular_basis`]) from the model, and their
//! comparison with another copy of the same bases (the frozen oracle's exported fixtures,
//! which remain only as that comparison).
//!
//! [`OrderBases::generate`] builds the three bases (`D = 4` fingerprints on the standard prime,
//! flavour structures bounded at order 1, as the exported files); [`OrderBases::context`] makes
//! an order's context from them without a file; [`OrderBases::write`] writes the three files in
//! the layout that `feynkit-mu-ladder --bases <dir>` and [`crate::order_loop::read_context`]
//! read (`bases/<model>_counterterm_Q.json.gz`, `bases/<model>_breaking_N.json.gz`,
//! `bases_rows/singular<generations>.json.gz`; densities in the text form that reader parses).
//!
//! [`compare`] decides two copies of one basis, never one on the other's terms:
//! * **as spans**: the rank of each copy and of their union equal the number of elements, on two
//!   primes with independent salts, in `D = 4` (`Q`, `N`) or jointly in `D = 6, 8` (the singular
//!   basis, whose evanescent elements vanish in `D = 4`);
//! * **element by element**, matched by name: the position, the classes, the degree and the
//!   value (the fingerprints on every class of either copy, both primes). A value that is a
//!   constant multiple of the other's is a [`Difference::Normalisation`] (the factor
//!   reconstructed as a rational), any other a [`Difference::Value`]; a name in one copy only is
//!   [`Difference::NotInNative`] or [`Difference::NotInReference`].
//!
//! Every difference names its element; [`BasesComparison::verdict`] refuses unless both
//! comparisons hold. A difference of order or normalisation is reported, not hidden.

use std::{
    collections::{BTreeMap, BTreeSet},
    io::Write,
    path::{Path, PathBuf},
};

use serde_json::{Value, json};
use symbolica::atom::AtomCore;

use super::{
    BasisError, MARGIN, OperatorBasis, SingularBasis, breaking_basis, counterterm_basis,
    fingerprint_columns, singular_basis,
};
use crate::{
    exact::PrimeField,
    fingerprint::Fingerprinter,
    flavour::independent_columns,
    matching::{Basis, Element, MatchingError, OrderContext},
    spec::Model,
};

/// The three bases of an order's context, generated from the model.
#[derive(Clone, Debug)]
pub struct OrderBases {
    /// `Q`: ghost number 0, dimension `<= 4`, hermitian.
    pub counterterm: OperatorBasis,
    /// `N`: ghost number 1, dimension `<= 5`.
    pub breaking: OperatorBasis,
    /// The continuation of `Q`, then the evanescent elements.
    pub singular: SingularBasis,
}

impl OrderBases {
    /// `Q`, `N` and the singular basis of `model`.
    ///
    /// # Errors
    ///
    /// The generators' refusals ([`BasisError`]).
    pub fn generate(model: &Model) -> Result<Self, BasisError> {
        Self::generate_at(model, 1)
    }

    /// `Q`, `N` and the singular basis of `model` with the flavour structures of loop order
    /// `order` (the bases of an order step at that order; order 1 is [`OrderBases::generate`]).
    /// A model with a symbolic multiplicity is generated at its own sampling size, which the
    /// caller derives from the order ([`crate::classes::step_sampling_minimum`]).
    ///
    /// # Errors
    ///
    /// The generators' refusals ([`BasisError`]).
    pub fn generate_at(model: &Model, order: u32) -> Result<Self, BasisError> {
        let fp = Fingerprinter::new(model, PrimeField::standard(), 4)?;
        let counterterm = counterterm_basis(model, &fp, order)?;
        let breaking = breaking_basis(model, &fp, order)?;
        let singular = singular_basis(model, &counterterm)?;
        Ok(OrderBases {
            counterterm,
            breaking,
            singular,
        })
    }

    /// The three bases as the order step uses them: `(Q, N, singular)`.
    pub fn as_matching(&self) -> (Basis, Basis, Basis) {
        (
            Basis::from_operator_basis(&self.counterterm),
            Basis::from_operator_basis(&self.breaking),
            Basis::from_singular_basis(&self.singular),
        )
    }

    /// The context of order `order` on these bases (what `read_context` makes from files).
    ///
    /// # Errors
    ///
    /// [`OrderContext::new`]'s refusals.
    pub fn context<'m>(
        &self,
        model: &'m Model,
        order: u32,
    ) -> Result<OrderContext<'m>, MatchingError> {
        let (q, n, s) = self.as_matching();
        OrderContext::new(model, order, q, Some(n), Some(s))
    }

    /// The three files under `dir` (see the module documentation); returns their paths
    /// (`Q`, `N`, singular).
    ///
    /// # Errors
    ///
    /// A file that cannot be written.
    pub fn write(
        &self,
        model: &Model,
        model_name: &str,
        dir: &Path,
    ) -> Result<[PathBuf; 3], String> {
        let origin = "native: feynkit_renorm::bases::native::OrderBases::generate";
        let element = |e: &super::BasisElement| {
            json!({
                "name": e.name,
                "class": e.leg_class,
                "classes": e.classes,
                "degree": if e.degree == usize::MAX { -1 } else { e.degree as i64 },
                "kind": e.kind,
                "origin": e.origin,
                "flavour": e.flavour.as_ref().map(|s| s.to_string()),
                "density": density_text(&e.functional),
            })
        };
        let basis = |b: &OperatorBasis| {
            json!({
                "model": model_name,
                "ghost_number": b.ghost_number,
                "origin": origin,
                "elements": b.elements.iter().map(element).collect::<Vec<_>>(),
            })
        };
        let singular = json!({
            "model": model_name,
            "origin": origin,
            "continued": self.singular.continued.iter().map(|e| e.name.clone()).collect::<Vec<_>>(),
            "continued_elements": self.singular.continued.iter().map(element).collect::<Vec<_>>(),
            "evanescent": self.singular.evanescent.iter().map(element).collect::<Vec<_>>(),
        });
        let paths = [
            dir.join(format!("bases/{model_name}_counterterm_Q.json.gz")),
            dir.join(format!("bases/{model_name}_breaking_N.json.gz")),
            dir.join(format!(
                "bases_rows/singular{}.json.gz",
                model.spec().generations
            )),
        ];
        for (path, doc) in
            paths
                .iter()
                .zip([basis(&self.counterterm), basis(&self.breaking), singular])
        {
            let fail = |e: std::io::Error| format!("{}: {e}", path.display());
            if let Some(parent) = path.parent() {
                std::fs::create_dir_all(parent).map_err(fail)?;
            }
            let mut gz = flate2::write::GzEncoder::new(
                std::fs::File::create(path).map_err(fail)?,
                flate2::Compression::default(),
            );
            gz.write_all(doc.to_string().as_bytes()).map_err(fail)?;
            gz.finish().map_err(fail)?;
        }
        Ok(paths)
    }
}

/// The density of a functional in the text form the bases' reader parses
/// ([`crate::functional::LocalFunctional::from_oracle`]).
fn density_text(f: &crate::functional::LocalFunctional) -> String {
    crate::store::to_oracle_text(&f.density().expression().to_canonical_string())
}

// ------------------------------------------------------------------------------------------ comparison

/// One difference between the native copy of a basis and the reference copy, by element name.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Difference {
    /// An element of the reference that the native copy lacks.
    NotInNative(String),
    /// An element of the native copy that the reference lacks.
    NotInReference(String),
    /// The same name at another position (native, reference; 0-based).
    Order(String, usize, usize),
    /// Other classes.
    Classes(String),
    /// Another degree (native, reference; `None`: mixed).
    Degree(String, Option<usize>, Option<usize>),
    /// The native value is `factor` times the reference's (`factor != 1`).
    Normalisation(String, String),
    /// Values that are not proportional.
    Value(String),
}

impl Difference {
    /// The element named.
    pub fn name(&self) -> &str {
        match self {
            Difference::NotInNative(n)
            | Difference::NotInReference(n)
            | Difference::Order(n, ..)
            | Difference::Classes(n)
            | Difference::Degree(n, ..)
            | Difference::Normalisation(n, _)
            | Difference::Value(n) => n,
        }
    }
}

impl std::fmt::Display for Difference {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Difference::NotInNative(n) => write!(f, "{n}: not in the native basis"),
            Difference::NotInReference(n) => write!(f, "{n}: not in the reference"),
            Difference::Order(n, a, b) => {
                write!(f, "{n}: position {a} (native) vs {b} (reference)")
            }
            Difference::Classes(n) => write!(f, "{n}: other classes"),
            Difference::Degree(n, a, b) => {
                write!(f, "{n}: degree {a:?} (native) vs {b:?} (reference)")
            }
            Difference::Normalisation(n, c) => {
                write!(f, "{n}: normalisation, native = {c} x reference")
            }
            Difference::Value(n) => write!(f, "{n}: value differs (not proportional)"),
        }
    }
}

/// The ranks of one span comparison.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SpanRanks {
    /// The prime.
    pub prime: u64,
    /// The salt of the samples.
    pub salt: u64,
    /// Rank of the native copy, of the reference, of their union.
    pub ranks: (usize, usize, usize),
}

/// Two copies of one basis compared as spans and element by element.
#[derive(Clone, Debug)]
pub struct BasesComparison {
    /// Which basis.
    pub what: String,
    /// The dimensions of the fingerprints.
    pub dimensions: Vec<usize>,
    /// Number of elements: native, reference.
    pub sizes: (usize, usize),
    /// One entry per prime.
    pub spans: Vec<SpanRanks>,
    /// Every difference, by element.
    pub differences: Vec<Difference>,
    /// The elements of the reference that hold the Levi-Civita tensor (the ones sensitive to its sign).
    pub levi_civita_elements: Vec<String>,
}

impl BasesComparison {
    /// The spans are equal: every rank (native, reference, union) equals both sizes.
    pub fn spans_equal(&self) -> bool {
        self.sizes.0 == self.sizes.1
            && self
                .spans
                .iter()
                .all(|s| s.ranks == (self.sizes.0, self.sizes.0, self.sizes.0))
    }

    /// The copies are equal element by element.
    pub fn elements_equal(&self) -> bool {
        self.differences.is_empty()
    }

    /// `Ok` when both comparisons hold; otherwise a refusal naming every difference.
    ///
    /// # Errors
    ///
    /// The refusal text.
    pub fn verdict(&self) -> Result<(), String> {
        if self.spans_equal() && self.elements_equal() {
            return Ok(());
        }
        let ranks: Vec<String> = self
            .spans
            .iter()
            .map(|s| format!("p {}: {:?}", s.prime, s.ranks))
            .collect();
        let names: Vec<String> = self.differences.iter().map(ToString::to_string).collect();
        Err(format!(
            "{}: spans {} (sizes {:?}, ranks native/reference/union {}); elements: {}",
            self.what,
            if self.spans_equal() {
                "equal"
            } else {
                "DIFFER"
            },
            self.sizes,
            ranks.join(", "),
            if names.is_empty() {
                "equal".into()
            } else {
                names.join("; ")
            }
        ))
    }

    /// The comparison as JSON.
    pub fn to_json(&self) -> Value {
        json!({
            "basis": self.what,
            "dimensions": self.dimensions,
            "sizes": {"native": self.sizes.0, "reference": self.sizes.1},
            "spans": self.spans.iter().map(|s| json!({"prime": s.prime, "salt": s.salt,
                "rank_native": s.ranks.0, "rank_reference": s.ranks.1, "rank_union": s.ranks.2})).collect::<Vec<_>>(),
            "spans_equal": self.spans_equal(),
            "elements_equal": self.elements_equal(),
            "differences": self.differences.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "levi_civita_elements": self.levi_civita_elements,
            "levi_civita_elements_with_a_difference": self
                .levi_civita_elements
                .iter()
                .filter(|n| self.differences.iter().any(|d| d.name() == n.as_str()))
                .collect::<Vec<_>>(),
            "verdict": match self.verdict() { Ok(()) => "equal".to_owned(), Err(e) => e },
        })
    }
}

/// `native` against `reference` (see the module documentation), fingerprints in `dimensions`
/// (jointly).
///
/// # Errors
///
/// From the fingerprint engine.
pub fn compare(
    model: &Model,
    what: &str,
    native: &Basis,
    reference: &Basis,
    dimensions: &[usize],
) -> Result<BasesComparison, BasisError> {
    // rows per class: the larger count of either copy, plus the margin
    let count = |b: &Basis| {
        let mut out: BTreeMap<Vec<String>, usize> = BTreeMap::new();
        for e in &b.elements {
            for c in &e.classes {
                *out.entry(c.clone()).or_insert(0) += 1;
            }
        }
        out
    };
    let (a, b) = (count(native), count(reference));
    let classes: BTreeSet<&Vec<String>> = a.keys().chain(b.keys()).collect();
    let layout: Vec<(Vec<String>, usize)> = classes
        .into_iter()
        .map(|c| {
            let n = a
                .get(c)
                .copied()
                .unwrap_or(0)
                .max(b.get(c).copied().unwrap_or(0));
            (c.clone(), n + MARGIN)
        })
        .collect();
    let functionals = |b: &Basis| {
        b.elements
            .iter()
            .map(|e| e.functional.clone())
            .collect::<Vec<_>>()
    };
    let (fa, fb) = (functionals(native), functionals(reference));
    let mut spans = Vec::new();
    // per prime: the columns of every element (all classes, all dimensions)
    let mut columns: Vec<(PrimeField, Vec<Vec<u64>>, Vec<Vec<u64>>)> = Vec::new();
    for (prime, salt) in [
        (PrimeField::standard(), 11u64),
        (PrimeField::second(), 0x77),
    ] {
        let mut ca = vec![Vec::new(); fa.len()];
        let mut cb = vec![Vec::new(); fb.len()];
        for d in dimensions {
            let fp = Fingerprinter::new(model, prime.clone(), *d)?;
            for (k, col) in fingerprint_columns(&fp, &fa, &layout, salt)?
                .into_iter()
                .enumerate()
            {
                ca[k].extend(col);
            }
            for (k, col) in fingerprint_columns(&fp, &fb, &layout, salt)?
                .into_iter()
                .enumerate()
            {
                cb[k].extend(col);
            }
        }
        let union: Vec<Vec<u64>> = ca.iter().chain(&cb).cloned().collect();
        spans.push(SpanRanks {
            prime: prime.p(),
            salt,
            ranks: (
                independent_columns(&prime, &ca).len(),
                independent_columns(&prime, &cb).len(),
                independent_columns(&prime, &union).len(),
            ),
        });
        columns.push((prime, ca, cb));
    }
    // element by element, by name
    fn position(b: &Basis) -> BTreeMap<&str, usize> {
        b.elements
            .iter()
            .enumerate()
            .map(|(i, e)| (e.name.as_str(), i))
            .collect()
    }
    let (pa, pb) = (position(native), position(reference));
    let mut differences = Vec::new();
    for e in &reference.elements {
        if !pa.contains_key(e.name.as_str()) {
            differences.push(Difference::NotInNative(e.name.clone()));
        }
    }
    for (i, e) in native.elements.iter().enumerate() {
        let Some(&j) = pb.get(e.name.as_str()) else {
            differences.push(Difference::NotInReference(e.name.clone()));
            continue;
        };
        let r = &reference.elements[j];
        if i != j {
            differences.push(Difference::Order(e.name.clone(), i, j));
        }
        let classes = |x: &Element| x.classes.iter().cloned().collect::<BTreeSet<_>>();
        if classes(e) != classes(r) {
            differences.push(Difference::Classes(e.name.clone()));
        }
        if e.degree != r.degree {
            differences.push(Difference::Degree(e.name.clone(), e.degree, r.degree));
        }
        // per prime: native = c * reference on every row? equal when c = 1 on every prime
        let mut proportional = true;
        let mut factor: Option<String> = None;
        for (prime, ca, cb) in &columns {
            let (x, y) = (&ca[i], &cb[j]);
            let Some(k) = y.iter().position(|v| *v != 0) else {
                proportional &= x.iter().all(|v| *v == 0);
                continue;
            };
            let c = prime.mul(
                x[k],
                prime
                    .inv(y[k])
                    .map_err(|e| BasisError::Field(e.to_string()))?,
            );
            proportional &= x.iter().zip(y).all(|(u, v)| *u == prime.mul(c, *v));
            if c != 1 && factor.is_none() {
                factor = Some(
                    prime
                        .reconstruct(c)
                        .map_or_else(|_| format!("{c} mod {}", prime.p()), |q| q.to_string()),
                );
            }
        }
        if !proportional {
            differences.push(Difference::Value(e.name.clone()));
        } else if let Some(c) = factor {
            differences.push(Difference::Normalisation(e.name.clone(), c));
        }
    }
    let eps = crate::functional::heads().eps;
    let levi_civita_elements = reference
        .elements
        .iter()
        .filter(|e| e.functional.density().expression().contains_symbol(eps))
        .map(|e| e.name.clone())
        .collect();
    Ok(BasesComparison {
        what: what.to_owned(),
        dimensions: dimensions.to_vec(),
        sizes: (native.elements.len(), reference.elements.len()),
        spans,
        differences,
        levi_civita_elements,
    })
}

/// The three bases of `native` against `reference` (`Q` and `N` in `D = 4`, the singular basis
/// in `D = 6, 8`).
///
/// # Errors
///
/// From [`compare`].
pub fn compare_order_bases(
    model: &Model,
    native: &(Basis, Basis, Basis),
    reference: &(Basis, Basis, Basis),
) -> Result<[BasesComparison; 3], BasisError> {
    Ok([
        compare(model, "Q (counterterm)", &native.0, &reference.0, &[4])?,
        compare(model, "N (breaking)", &native.1, &reference.1, &[4])?,
        compare(model, "singular", &native.2, &reference.2, &[6, 8])?,
    ])
}
