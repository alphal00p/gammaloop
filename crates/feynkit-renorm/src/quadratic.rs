//! The quadratic Slavnov-Taylor pieces `[S_q(C)]^(l)` of the counterterms of
//! lower orders (report 02_method sec:m-vi, sec:m-beyond).
//!
//! With `C = sum_{L >= 1} C^(L)` the counterterms of the action `S_0 + C`,
//! report eq:m-S-exact gives `ST(S_0 + C) = Delta_1 + b_d C + S_q(C)`; `S_q` is
//! quadratic, so its part of loop order `l` is
//!
//! ```text
//! [S_q(C)]^(l) = sum_{L1 + L2 = l, L1, L2 >= 1} S_q(C^(L1), C^(L2))
//! ```
//!
//! with the bilinear [`Brst::quadratic_bilinear`] (`C^(L1)` gives the source
//! derivative, `C^(L2)` the field derivative; both orderings occur when
//! `L1 != L2`). It vanishes at `l = 1`.
//!
//! `C^(L) = deltaS<L> + DeltaS<L>`: the singular and the finite counterterm of order `L`, each a
//! Laurent series `sum_e eps^e C^(L)_e` with `eps`-free coefficients. `C` holds the TRUE
//! counterterms only, never a remainder: [`counterterm_series`] selects the two entries by name and
//! refuses them unless they are counterterms of every bookkeeping (role `ct_singular` /
//! `ct_finite`, no bookkeeping label, a vertex); every other entry of the order is ignored (`E<L>`,
//! `hatDelta<L>`, `deltaS<L>_eta`, `Lambda<L>`, `bd_*<L>`, `Sq<L>`). The coefficient of `eps^e` of
//! `[S_q(C)]^(l)` is the Laurent product `sum_{e1 + e2 = e} S_q(C^(L1)_e1, C^(L2)_e2)` for every
//! exponent present. Nothing is projected and `d` stays symbolic.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::{brst::Brst, quadratic::{CountertermEntry, quadratic_pieces}};
//!
//! let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
//! let brst = Brst::new(&model);
//! let y = brst.external()?.clone();
//! let entries = vec![CountertermEntry::new("deltaS1", 1, "ct_singular", [((0, -1), y)])];
//! // order 1: no quadratic piece; order 2: S_q(C^(1), C^(1)) at eps^-2
//! assert!(quadratic_pieces(&brst, &entries, 1)?.is_empty());
//! assert_eq!(quadratic_pieces(&brst, &entries, 2)?.keys().copied().collect::<Vec<_>>(), vec![-2]);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::collections::BTreeMap;

use crate::{action::ActionError, brst::Brst, functional::LocalFunctional};

/// A Laurent series in `eps`: exponent -> `eps`-free coefficient.
///
/// # Examples
///
/// ```
/// let series: feynkit_renorm::quadratic::Laurent = Default::default();
/// assert!(series.is_empty());
/// ```
pub type Laurent = BTreeMap<i64, LocalFunctional>;

/// A store entry as far as `[S_q(C)]` needs it: name, loop order, role,
/// bookkeeping label, whether it is a vertex, and its coefficients by key
/// `(r, e)` (`eta^r eps^e`).
///
/// # Examples
///
/// ```
/// let e = feynkit_renorm::quadratic::CountertermEntry::new("DeltaS1", 1, "ct_finite", []);
/// assert!(e.vertex && e.bookkeeping.is_empty());
/// ```
#[derive(Clone, Debug, PartialEq)]
pub struct CountertermEntry {
    /// The entry name (`deltaS1`, `DeltaS2`, `E1`, `bd_deltaS1`, ...).
    pub name: String,
    /// Its loop order.
    pub loop_order: usize,
    /// Its role (`ct_singular`, `ct_finite`, `breaking`, ...).
    pub role: String,
    /// Its bookkeeping label (empty: every bookkeeping).
    pub bookkeeping: String,
    /// Whether it is a vertex.
    pub vertex: bool,
    /// The coefficients by key `(r, e)`.
    pub laurent: BTreeMap<(u32, i64), LocalFunctional>,
}

impl CountertermEntry {
    /// A vertex entry of every bookkeeping.
    ///
    /// # Examples
    ///
    /// See [`CountertermEntry`].
    ///
    /// ```
    /// let e = feynkit_renorm::quadratic::CountertermEntry::new("deltaS1", 1, "ct_singular", [((0, -1), Default::default())]);
    /// assert_eq!(e.laurent.len(), 1);
    /// ```
    pub fn new(
        name: &str,
        loop_order: usize,
        role: &str,
        laurent: impl IntoIterator<Item = ((u32, i64), LocalFunctional)>,
    ) -> Self {
        Self {
            name: name.to_owned(),
            loop_order,
            role: role.to_owned(),
            bookkeeping: String::new(),
            vertex: true,
            laurent: laurent.into_iter().collect(),
        }
    }
}

/// The entries of `C^(L)`: name stem and role.
const COUNTERTERMS: [(&str, &str); 2] = [("deltaS", "ct_singular"), ("DeltaS", "ct_finite")];

/// `{e: C^(order)_e}`: the Laurent coefficients of `deltaS<order> + DeltaS<order>`
/// (module documentation); a missing one of the two is zero. Refuses: an order
/// below 1, an order the entries do not hold at all, a `deltaS<order>` or
/// `DeltaS<order>` that is not a counterterm of every bookkeeping, a
/// coefficient with a power of the tag `eta`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::quadratic::{CountertermEntry, counterterm_series};
///
/// let one = CountertermEntry::new("deltaS1", 1, "ct_singular", [((0, -1), Default::default())]);
/// let remainder = CountertermEntry::new("E1", 1, "ct_finite", [((0, 0), Default::default())]);
/// assert_eq!(counterterm_series(&[one.clone(), remainder], 1)?.keys().copied().collect::<Vec<_>>(), vec![-1]);
/// let mut wrong = one;
/// wrong.bookkeeping = "B".into();
/// assert!(counterterm_series(&[wrong], 1).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn counterterm_series(
    entries: &[CountertermEntry],
    order: usize,
) -> Result<Laurent, ActionError> {
    if order < 1 {
        return Err(ActionError::Series(format!(
            "counterterms have loop order >= 1, got {order}"
        )));
    }
    if !entries.iter().any(|e| e.loop_order == order) {
        return Err(ActionError::Series(format!(
            "the store holds no entry of loop order {order}"
        )));
    }
    let mut out = Laurent::new();
    for (stem, role) in COUNTERTERMS {
        let name = format!("{stem}{order}");
        let Some(entry) = entries.iter().find(|e| e.name == name) else {
            continue;
        };
        if entry.role != role
            || entry.loop_order != order
            || !entry.bookkeeping.is_empty()
            || !entry.vertex
        {
            return Err(ActionError::Series(format!(
                "store entry {name:?} is not a counterterm of loop order {order} of every bookkeeping (role \
                 {:?}, loop order {}, bookkeeping {:?}, vertex {}; expected {role:?}, {order}, \"\", true)",
                entry.role, entry.loop_order, entry.bookkeeping, entry.vertex
            )));
        }
        for (&(r, e), coefficient) in &entry.laurent {
            if r != 0 {
                return Err(ActionError::Series(format!(
                    "store entry {name:?} has a coefficient of eta^{r}: C is a series in eps only"
                )));
            }
            let sum = match out.get(&e) {
                Some(prev) => LocalFunctional::integrate(prev.density() + coefficient.density())?,
                None => coefficient.clone(),
            };
            out.insert(e, sum);
        }
    }
    Ok(out)
}

/// `{e: sum_{e1 + e2 = e} S_q(a[e1], b[e2])}`: the bilinear of two Laurent
/// series; exponents whose density is identically zero are omitted.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::Brst, quadratic::{Laurent, laurent_bilinear}};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = Brst::new(&model);
/// let a: Laurent = [(-1, brst.external()?.clone())].into_iter().collect();
/// let b: Laurent = [(0, brst.action()?.clone()), (1, brst.action()?.clone())].into_iter().collect();
/// assert_eq!(laurent_bilinear(&brst, &a, &b)?.keys().copied().collect::<Vec<_>>(), vec![-1, 0]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn laurent_bilinear(brst: &Brst, a: &Laurent, b: &Laurent) -> Result<Laurent, ActionError> {
    let mut out = Laurent::new();
    for (e1, x) in a {
        for (e2, y) in b {
            let piece = brst.quadratic_bilinear(x, y, None)?;
            if piece.is_zero() {
                continue;
            }
            add_to(&mut out, e1 + e2, &piece)?;
        }
    }
    out.retain(|_, f| !f.is_zero());
    Ok(out)
}

fn add_to(out: &mut Laurent, e: i64, piece: &LocalFunctional) -> Result<(), ActionError> {
    let sum = match out.get(&e) {
        Some(prev) => LocalFunctional::integrate(prev.density() + piece.density())?,
        None => piece.clone(),
    };
    out.insert(e, sum);
    Ok(())
}

/// `{e: coefficient of eps^e of [S_q(C)]^(order)}` from `C^(L) = deltaS<L> + DeltaS<L>`
/// of the loop orders `1 .. order - 1` ([`counterterm_series`]: never a
/// remainder); empty at `order = 1`. Identically zero densities are omitted;
/// classes are not pruned.
///
/// # Examples
///
/// See the module documentation.
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let brst = feynkit_renorm::brst::Brst::new(&model);
/// assert!(feynkit_renorm::quadratic::quadratic_pieces(&brst, &[], 0).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn quadratic_pieces(
    brst: &Brst,
    entries: &[CountertermEntry],
    order: usize,
) -> Result<Laurent, ActionError> {
    if order < 1 {
        return Err(ActionError::Series(format!(
            "the order of [S_q(C)]^(l) is >= 1, got {order}"
        )));
    }
    let series: BTreeMap<usize, Laurent> = (1..order)
        .map(|l| Ok((l, counterterm_series(entries, l)?)))
        .collect::<Result<_, ActionError>>()?;
    let mut out = Laurent::new();
    for l1 in 1..order {
        for (e, f) in laurent_bilinear(brst, &series[&l1], &series[&(order - l1)])? {
            add_to(&mut out, e, &f)?;
        }
    }
    out.retain(|_, f| !f.is_zero());
    Ok(out)
}
