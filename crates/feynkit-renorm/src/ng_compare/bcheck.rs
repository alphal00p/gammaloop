//! THE B CHECK of an order-1 `sm_ng` store (the DIRECT comparison, no declared span: two sizes, because a factor `N_g /
//! 3` is invisible at `N = 3` alone).
//!
//! For EVERY class of the store, the numeric contracted values of the class records of the run the store was made
//! from, at a numeric `N` on the exact digest-bound letter tables of the check of every class, against the store's
//! readouts specialised at the same `N` on the same tables. Run once per values file (`N = 3` and `N = 4`).
//!
//! # What is compared (order 1, target 2; the formation of `tree_side::ghost0_entries`, `ghost1_entries`)
//!
//! `R_g[r, k]` is the records' readout `c[r, k]` ([`Readout::kf`], the fits' readout) of a class of ghost number `g`;
//! `u(f)` is a stored functional without its loop factor ([`without_loop_factor`]); `T_n` is the tree side
//! ([`tree_series`]) at `eps^n` computed from the store's own `deltaS1` and `DeltaS1`; the window is
//! [`formation_keys`]`(1, 2)`. Every row compares `V_G` (the vertex function of the store side `G`) with the sum of
//! the records' readouts, on the same samples:
//!
//! | entry, key | store side `G` | records | classes |
//! |---|---|---|---|
//! | `deltaS1 (0, -j)` | `-u(deltaS1)` | `sum_(k - r = j) R_0[r, k]` (the pole `pole(j)`) | ghost 0 |
//! | `deltaS1_eta (r, -k)` | `-u(deltaS1_eta)` | `R_0[r, k]` | ghost 0, no antighost or auxiliary leg |
//! | `E1 (n, 0)` | `u(E1)` | `sum_(r - k = n) R_0[r, k]` | ghost 0, idem |
//! | `Lambda1 (r, -k)` | `u(Lambda1)` | `R_1[r, k]` | ghost 1, idem |
//! | `hatDelta1 (n, 0)` | `u(hatDelta1) - T_n` | `sum_(r - k = n) R_1[r, k]` | ghost 1, idem |
//! | `DeltaS1 (0, 0)` | `-T_0` (it holds `V_(b_d DeltaS1)`) | `sum_(r = k) R_1[r, k]` | ghost 1, in `D = 4` only |
//!
//! The last row is the restoring equation `X_1 + b DeltaS1 = 0` in `D = 4` at `N` on the records themselves (the solve
//! is not a readout of the records: its `b`-image is). The classes of a row are the plan's classes of its ghost number
//! (every generated class and every class the plan proves empty, zero data) and every class on which the store side has
//! a term. A B\* row (the last four entries but `DeltaS1`) with a term on a class with an antighost or auxiliary leg is
//! refused ([`C10C_STORED`]: C10 (c), such a part is never stored), on every class of its side whatever the selection;
//! a plan class with such a leg on which it has no term is declared not stored. A store class of `deltaS1` outside the
//! plan with such a leg is declared not compared by B (a source image: no record of the run exists; D1 compares it);
//! one without such a leg is refused ([`CLASS_OUTSIDE`]).
//!
//! # The rows are the order's
//!
//! The entries and keys of the table are those an order-1 store of target [`TARGET`] holds by the order loop's own
//! definition ([`order_entries`]; the names are the order's, read off its formation), independent of the store read:
//! an entry or key of the definition absent from the store is refused [`KEY_MISSING`] (never read as zero), even when
//! its header and window declaration are removed with it; an entry or key of the store outside the definition is
//! refused [`KEY_UNEXPECTED`]. The rows of `hatDelta1` and `DeltaS1` need the tree side, made from the store's
//! `deltaS1` and `DeltaS1` only when both are present.
//!
//! # The numbers
//!
//! The model the store's step record binds ([`BInput::port`]; the store's header and the model file name it), with
//! sampling size `N` ([`Model::sampled`], minimum `N`, margin 0); its
//! symbolic multiplicity is the one the values file gives the size of. One fingerprinter per field
//! of [`decision_fields`], embedding of `i` and dimension, seeded from the store's digest, with the values of the
//! step's context (the gauge parameter at 1) and of the B check: the multiplicity at `N`; each letter `y_x` the values file's exact
//! table (each `Q(i)` entry mapped to the field with that fingerprinter's image of `i`), `conj:y_x` its entrywise
//! complex conjugate (the file's `y_x_dag` must be the conjugate transpose of `y_x`). The records are read ONLY
//! through the run's binding (the gate verdict by its pin, the plan by the verdict's digest and rows, each record by
//! its digest, the model file by the plan's digest; [`VerifiedBinding`]) into the library's reader, evaluated by
//! [`LaurentData`] (the fits' only door to loop data); the store side by [`Fingerprinter::functional`]. Samples:
//! random momenta and polarisations (flavour polarisations on flavoured legs), `samples` per class, at least one
//! (zero is refused [`NOT_EVALUATED`] before anything is read).
//!
//! Before any value: every monomial of every entry of the store is held to the multiplicity's bound `N_g^k`, `k +
//! #traces <=` the loop order ([`super::multiplicity_degree`], the comparison's one bound, refused [`FLAVOUR_SPLIT`] by
//! name): a polynomial of degree at most 1 in the multiplicity is fixed by its values at the two sizes `N = 3, 4`.
//!
//! # Dimensions and decisions
//!
//! Per class, rule 1 on the maximal bounds of BOTH sides (the records' key-text bound, [`class_key_text_bound`]; the
//! store sides' [`TermBound::on_classes`]): consecutive even dimensions from `D = 4, 6, 8` until every bound is decided
//! (beyond [`MAX_DIMENSION`]: [`VALUE_UNDECIDED`]). Per row and class, the equality is decided by the one function
//! through `ng_cert` ([`ng_cert::decide`] at the boundary [`Boundary::FitVerification`], the producer the order step's
//! window [`SYMBOLIC_STEP_PRIMES`]: the independent pair is checked not to be a producing field): equal in a field
//! means equal on every sample, both embeddings of `i` and every dimension of the class. A decision counts only when it
//! compared at least one evaluated value; a row-class pair without one is refused [`NOT_EVALUATED`], and so is, without
//! a selection of classes, a row with no class compared. Refusals by name: [`VALUE_DIFFERS`], [`VALUE_UNDECIDED`],
//! [`INPUT`], [`CLASS_OUTSIDE`], [`KEY_MISSING`], [`KEY_UNEXPECTED`], [`FLAVOUR_SPLIT`], [`C10C_STORED`],
//! [`NOT_EVALUATED`].
//!
//! # What B does not check
//!
//! [`NOT_CHECKED_BY_B`], also in every report (`not_checked_by_b`): the tree side `T_n` is computed from the store's
//! own `deltaS1` and `DeltaS1`, so a `b_d`-closed or evanescent component of `DeltaS1`, and a shift of `hatDelta1`
//! correlated with one, leave every row unchanged. They rest on D1, D2 and the producer's normalisation (N1)-(N4).
//!
//! # Plants ([`Plant`])
//!
//! `OneCoefficient`: one term of `deltaS1 (0, -1)` on one class doubled (one coefficient of one entry): refused
//! [`VALUE_DIFFERS`] at every `N`. `Alias`: the same term times `N_g / 3`: equal at `N = 3`, refused at `N = 4`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomView};
use symbolica::domains::rational::Rational;

use super::{
    CLASS_OUTSIDE, FLAVOUR_SPLIT, INPUT, KEY_MISSING, KEY_UNEXPECTED, Refusal, VALUE_DIFFERS, VALUE_UNDECIDED, refuse,
};
use crate::brst::{Brst, without_loop_factor};
use crate::exact::{PrimeField, decision_fields, decision_fields_text};
use crate::fields::FieldKind;
use crate::fingerprint::{Fingerprinter, ISign, Value as FpValue};
use crate::functional::{Density, LocalFunctional};
use crate::group_plan::plan3::{ClassStatus, Plan3};
use crate::laurent_data::LaurentData;
use crate::matching::ClassData;
use crate::mu_ladder::binding::{BindingInput, BindingKind, VerifiedBinding};
use crate::mu_ladder::order_l::WithProvedEmpty;
use crate::mu_ladder::order1::class_key_text_bound;
use crate::ng_cert::{self, Boundary, Producer};
use crate::order_loop::{OrderEntryKind, order_entries};
use crate::orders::{BoundSet, MAX_DIMENSION, SYMBOLIC_STEP_PRIMES, TermBound};
use crate::params::ParameterSpace;
use crate::readout::Readout;
use crate::spec::{GaugeParameter, Model, ModelSpec, SamplingSize};
use crate::store::{LaurentKey, OrderStore};
use crate::tree_side::{TreeSeries, formation_keys, tree_series};

/// The target of the stores the B check reads (the table of the module documentation: order 1, target 2).
pub const TARGET: u32 = 2;

/// A row-class decision (or a whole run) that compared no evaluated value: zero samples, or a pair no sample reached.
pub const NOT_EVALUATED: &str = "not_evaluated";

/// A B\* row with a term on a class with an antighost or auxiliary leg (C10 (c): never stored).
pub const C10C_STORED: &str = "c10c_stored";

/// What the B check does not check (module documentation).
pub const NOT_CHECKED_BY_B: &str = "the b_d-closed and the evanescent components of the restoring counterterm DeltaS<L>, and shifts of hatDelta<L> correlated with them (DeltaS<L> += I with hatDelta<L> += b_d I): the rows of hatDelta<L> and DeltaS<L> use the tree side T_n computed from the store's own deltaS<L> and DeltaS<L>, and the DeltaS<L> row compares b_d DeltaS<L> in D = 4 only; they rest on D1, D2 and the producer's normalisation (N1)-(N4) (st_solve::standard_normalisation)";

/// The plants of the check (module documentation); never set by a production path.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Plant {
    /// The genuine store.
    #[default]
    None,
    /// One term of `deltaS1 (0, -1)` on one class doubled.
    OneCoefficient,
    /// One term of `deltaS1 (0, -1)` on one class times `N_g / 3` (equal at `N = 3`).
    Alias,
}

impl Plant {
    /// The plant's name in reports and on the command line.
    pub fn name(self) -> &'static str {
        match self {
            Plant::None => "none",
            Plant::OneCoefficient => "one_coefficient",
            Plant::Alias => "alias",
        }
    }

    /// The plant named `text`.
    ///
    /// # Errors
    ///
    /// An unknown name.
    pub fn parse(text: &str) -> Result<Self, String> {
        [Plant::None, Plant::OneCoefficient, Plant::Alias]
            .into_iter()
            .find(|p| p.name() == text)
            .ok_or_else(|| format!("plant {text:?}: one of none, one_coefficient, alias"))
    }
}

/// The inputs of one B check (one size `N`).
pub struct BInput<'a> {
    /// The store's text and the sha256 of its bytes.
    pub store_text: &'a str,
    /// sha256 of the store file.
    pub store_sha256: &'a str,
    /// The run's gate verdict (bytes) and its pin.
    pub verdict: &'a [u8],
    /// The verdict's pin.
    pub verdict_pin: &'a str,
    /// The run's plan /3 (text; verified against the verdict's digest).
    pub plan_text: &'a str,
    /// The run's model file (text; verified against the plan's digest).
    pub model_text: &'a str,
    /// The port model's specification, as the store's step record binds it (`ng_result::bind_tool`): the store's
    /// `header.model` and the model file's `name` must both be its name.
    pub port: &'a ModelSpec,
    /// The directory of the class records (`<dir>/<id>/class_record.json` of each id the binding names).
    pub classes_dir: &'a Path,
    /// A selection of plan class ids (the check on those classes only; `None`: every class).
    pub ids: Option<&'a [String]>,
    /// The values file (bytes) of the check of every class and its sha256.
    pub values: &'a [u8],
    /// The values file's sha256.
    pub values_sha256: &'a str,
    /// Samples per class.
    pub samples: usize,
    /// The plant.
    pub plant: Plant,
    /// The class of the plant (plan leg order); `None`: the first class of `deltaS1 (0, -1)` in scope.
    pub plant_class: Option<&'a [String]>,
}

/// The outcome of one B check.
#[derive(Debug)]
pub struct BCheck {
    /// The size `N`.
    pub n: u64,
    /// Row-class decisions taken.
    pub decisions: usize,
    /// Of which equal.
    pub equal: usize,
    /// Decisions where a side was non-zero somewhere.
    pub nonzero: usize,
    /// Values compared (samples x embeddings x dimensions x fields, summed).
    pub evaluations: u64,
    /// The failures, by name.
    pub refusals: Vec<Refusal>,
    /// The report.
    pub report: Value,
}

impl BCheck {
    /// True if every row-class decision is equal, nothing was refused, and at least one value was compared.
    pub fn pass(&self) -> bool {
        self.refusals.is_empty() && self.decisions > 0 && self.evaluations > 0 && self.equal == self.decisions
    }
}

/// One row of the table of the module documentation.
struct Row {
    entry: String,
    key: LaurentKey,
    ghost: i32,
    side: LocalFunctional,
    records: Vec<(u32, u32)>,
    d4_only: bool,
    bstar: bool,
}

impl Row {
    fn name(&self) -> String {
        format!("{} {:?}", self.entry, self.key)
    }
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

fn integrate(d: Density) -> Result<LocalFunctional, String> {
    LocalFunctional::integrate(d).map_err(|e| e.to_string())
}

fn scaled(model: &Model, f: &LocalFunctional, c: &Atom) -> Result<LocalFunctional, String> {
    integrate(f.density().scale(model.fields(), c).map_err(|e| e.to_string())?)
}

fn plus(a: &LocalFunctional, b: &LocalFunctional) -> Result<LocalFunctional, String> {
    integrate(a.density() + b.density())
}

fn antighost_or_auxiliary(model: &Model, c: &[String]) -> bool {
    c.iter().any(|x| {
        matches!(
            model.fields().get(x).map(|i| i.kind),
            Some(FieldKind::Antighost | FieldKind::Auxiliary)
        )
    })
}

/// The first term of the piece of `f` on `class` (fields sorted).
fn first_term(f: &LocalFunctional, class: &[String]) -> Result<Atom, String> {
    let pieces = f.by_class().map_err(|e| e.to_string())?;
    let piece = pieces
        .get(&sorted(class))
        .filter(|p| !p.is_zero())
        .ok_or_else(|| format!("the plant: no term on the class {}", class.join(" ")))?;
    let e = piece.density().expression();
    Ok(match e.as_view() {
        AtomView::Add(a) => a.iter().next().map(|t| t.to_owned()).ok_or("the plant: an empty sum")?,
        _ => e.clone(),
    })
}

/// The rows (module documentation) in the model `model` of size `N`, the plant applied: one per entry and key that an
/// order-`order` store of target `target` holds by the order's own definition ([`order_entries`]), read from `store`.
/// Refused by name: an entry or key of the definition absent from the store ([`KEY_MISSING`]; never read as zero),
/// an entry or key of the store outside it ([`KEY_UNEXPECTED`]).
fn rows(
    model: &Model,
    brst: &Brst,
    store: &OrderStore,
    order: u32,
    target: u32,
    plant: Plant,
    plant_class: &[String],
) -> Result<(Vec<Row>, Vec<Refusal>), String> {
    let required = order_entries(order, target).map_err(|e| format!("{INPUT}: {e}"))?;
    let window = formation_keys(order, target).map_err(|e| e.to_string())?;
    let mut refusals = Vec::new();
    for e in store.entries() {
        if e.loop_order != order {
            return Err(format!(
                "{INPUT}: entry {} of loop order {} (the B check reads an order-{order} store)",
                e.name, e.loop_order
            ));
        }
        match required.iter().find(|r| r.name == e.name) {
            None => refusals.push(refuse(
                KEY_UNEXPECTED,
                format!("entry {}: not an entry of an order-{order} store of target {target}", e.name),
            )),
            Some(r) => {
                for key in e.laurent.keys().filter(|k| !r.keys.contains(k)) {
                    refusals.push(refuse(
                        KEY_UNEXPECTED,
                        format!("{} {key:?}: not a key of the entry (an order-{order} store of target {target} holds {:?})", e.name, r.keys),
                    ));
                }
            }
        }
    }
    // the definition's entries and keys in the store, each absent one refused by name
    let mut present: BTreeMap<(String, LaurentKey), &LocalFunctional> = BTreeMap::new();
    for r in &required {
        let Some(e) = store.entry(&r.name) else {
            refusals.push(refuse(
                KEY_MISSING,
                format!("{}: the entry is absent (an order-{order} store of target {target} holds it on the keys {:?})", r.name, r.keys),
            ));
            continue;
        };
        for key in &r.keys {
            match e.laurent.get(key) {
                Some(f) => {
                    present.insert((r.name.clone(), *key), f);
                }
                None => refusals.push(refuse(
                    KEY_MISSING,
                    format!("{} {key:?}: the key is absent (an order-{order} store of target {target} holds the keys {:?})", r.name, r.keys),
                )),
            }
        }
    }
    let u = |name: &str, f: &LocalFunctional| -> Result<LocalFunctional, String> {
        without_loop_factor(model.fields(), f, order).map_err(|e| format!("{name} without its loop factor: {e}"))
    };
    let neg = |f: &LocalFunctional| scaled(model, f, &Atom::num(-1));
    // the tree side T_n from the store's own counterterms, made only when every key of both is present
    let counterterms: Vec<_> =
        required.iter().filter(|r| matches!(r.kind, OrderEntryKind::Singular | OrderEntryKind::Restoring)).collect();
    let complete = counterterms.iter().all(|r| r.keys.iter().all(|k| present.contains_key(&(r.name.clone(), *k))));
    let tree: Option<TreeSeries> = match counterterms.iter().find(|r| r.kind == OrderEntryKind::Restoring) {
        Some(r) if complete => {
            let restoring = u(&r.name, present[&(r.name.clone(), (0, 0))])?;
            let upto = i32::try_from(target - order).map_err(|e| e.to_string())?;
            // The b check compares and no prune of its tree side reaches a store, so the tree side runs in a
            // not-carried scope, as the non-store callers (direct_closing/close.rs:342, direct_sources.rs:399); its
            // b_d images read the producers' fields (brst.rs:1122), bound for this call on this thread to the order
            // step's window the b check names below (Producer::Window(SYMBOLIC_STEP_PRIMES), the same eight primes as
            // certificate::engine_and_fit_window(0)), as the writer binds (bind_producers)
            let window = Producer::Window(SYMBOLIC_STEP_PRIMES)
                .primes()
                .ok_or_else(|| format!("{INPUT}: the order step's producer window states no primes"))?;
            let _producers = crate::certificate::bind_producers(&window);
            Some(
                crate::certificate::bd_prunes_not_carried("ng_compare/bcheck.rs:bcheck", || {
                    tree_series(model, brst, order, store, None, Some(&restoring), upto)
                })
                .map_err(|e| format!("{INPUT}: the tree side of the store: {e}"))?,
            )
        }
        _ => None,
    };
    let t = |name: &str, n: u32| -> Result<Option<LocalFunctional>, String> {
        let Some(tree) = &tree else { return Ok(None) };
        let n = i32::try_from(n).map_err(|e| e.to_string())?;
        tree.get(n).map(Some).ok_or_else(|| format!("{INPUT}: {name}: the tree side has no eps^{n}"))
    };
    let sum_keys = |n: i64| -> Vec<(u32, u32)> {
        window.iter().copied().filter(|(r, k)| i64::from(*r) - i64::from(*k) == n).collect()
    };
    let mut out = Vec::new();
    for r in &required {
        let name = r.name.as_str();
        for key in &r.keys {
            let Some(f) = present.get(&(r.name.clone(), *key)) else { continue };
            let (rr, k) = (key.0, key.1);
            let mut row = Row { entry: r.name.clone(), key: *key, ghost: 0, side: LocalFunctional::default(), records: Vec::new(), d4_only: false, bstar: true };
            let needs_tree = |what: &str| {
                refuse(KEY_MISSING, format!("{name} {key:?}: not compared: {what} needs the tree side, and a counterterm of the order is absent (refused above)"))
            };
            match r.kind {
                OrderEntryKind::Singular => {
                    let j = k.unsigned_abs();
                    let mut side = neg(&u(name, f)?)?;
                    if plant != Plant::None && j == 1 {
                        let term = first_term(&side, plant_class)?;
                        let factor = match plant {
                            Plant::OneCoefficient => Atom::num(1),
                            _ => {
                                let ng = model.multiplicity().symbol().ok_or("the plant: no symbolic multiplicity")?;
                                Atom::var(crate::functional::parameter(model, ng).map_err(|e| e.to_string())?)
                                    / Atom::num(3)
                                    - Atom::num(1)
                            }
                        };
                        let extra = integrate(
                            Density::from_expression(model.fields(), &(term * factor)).map_err(|e| e.to_string())?,
                        )?;
                        side = plus(&side, &extra)?;
                    }
                    row.side = side;
                    row.records = window.iter().copied().filter(|(a, b)| b >= a && b - a == j).collect();
                    row.bstar = false;
                }
                OrderEntryKind::Auxiliary { ghost } => {
                    let v = u(name, f)?;
                    row.ghost = ghost;
                    row.side = if ghost == 0 { neg(&v)? } else { v };
                    row.records = vec![(rr, k.unsigned_abs())];
                }
                OrderEntryKind::Remainder { ghost: 0 } => {
                    row.side = u(name, f)?;
                    row.records = sum_keys(i64::from(rr));
                }
                OrderEntryKind::Remainder { ghost } => {
                    let Some(tn) = t(name, rr)? else {
                        refusals.push(needs_tree("hatDelta's row"));
                        continue;
                    };
                    row.ghost = ghost;
                    row.side = plus(&u(name, f)?, &neg(&tn)?)?;
                    row.records = sum_keys(i64::from(rr));
                }
                OrderEntryKind::Restoring => {
                    let Some(t0) = t(name, 0)? else {
                        refusals.push(needs_tree("the restoring equation"));
                        continue;
                    };
                    row.ghost = 1;
                    row.side = neg(&t0)?;
                    row.records = sum_keys(0);
                    row.d4_only = true;
                    row.bstar = false;
                }
            }
            if row.records.is_empty() {
                refusals.push(refuse(INPUT, format!("{}: no record key of the window", row.name())));
                continue;
            }
            out.push(row);
        }
    }
    Ok((out, refusals))
}

/// The fixed values of a fingerprinter at size `N` (module documentation): `N_g`, the letters and their conjugates
/// as images in the fingerprinter's field for its image of `i`.
fn fixed_values(
    model: &Model,
    fp: &Fingerprinter,
    n: u64,
    tables: &BTreeMap<String, Vec<Vec<crate::index_model::Qi>>>,
) -> Result<Vec<(String, FpValue)>, String> {
    let f = fp.field();
    let i = fp.representation().i();
    let image = |q: &crate::index_model::Qi, conj: bool| -> Result<Rational, String> {
        let re = f.rational(&q.re).map_err(|e| e.to_string())?;
        let im = f.rational(&q.im).map_err(|e| e.to_string())?;
        let i = if conj { f.neg(i) } else { i };
        Ok(Rational::from(f.add(re, f.mul(im, i))))
    };
    let mut out = vec![(
        model.multiplicity().symbol().ok_or("the model has no symbolic multiplicity")?.to_owned(),
        FpValue::Scalar(Rational::from(n)),
    )];
    for (name, t) in tables {
        if name.ends_with("_dag") {
            continue;
        }
        if !model.is_matrix(name) {
            return Err(format!("{INPUT}: the values file's letter {name} is no flavour matrix of {}", model.name()));
        }
        let dag = tables
            .get(&format!("{name}_dag"))
            .ok_or_else(|| format!("{INPUT}: the values file has no {name}_dag"))?;
        let nn = usize::try_from(n).map_err(|e| e.to_string())?;
        for a in 0..nn {
            for b in 0..nn {
                let (x, y) = (&t[a][b], &dag[b][a]);
                if x.re != y.re || x.im != -y.im.clone() {
                    return Err(format!(
                        "{INPUT}: {name}_dag is not the conjugate transpose of {name} (entry {b}, {a})"
                    ));
                }
            }
        }
        let m = |conj: bool| -> Result<Vec<Vec<Rational>>, String> {
            t.iter().map(|row| row.iter().map(|q| image(q, conj)).collect()).collect()
        };
        out.push((name.clone(), FpValue::Matrix(m(false)?)));
        out.push((format!("conj:{name}"), FpValue::Matrix(m(true)?)));
    }
    Ok(out)
}

/// Rule 1 on `bounds` from `D = 4, 6, 8` (module documentation); `None` beyond [`MAX_DIMENSION`].
fn dimensions(bounds: &BoundSet) -> Option<Vec<usize>> {
    let mut dims = vec![4, 6, 8];
    while bounds.undecided(&dims).is_some() {
        let next = dims.last().copied().unwrap_or(8) + 2;
        if next > MAX_DIMENSION {
            return None;
        }
        dims.push(next);
    }
    Some(dims)
}

fn seed_of(sha: &str) -> u64 {
    u64::from_str_radix(sha.get(..16).unwrap_or("0"), 16).unwrap_or(0) ^ 0x6263_6865_636b
}

/// THE B CHECK at the size of `input.values` (module documentation).
///
/// # Errors
///
/// An input that cannot be read or bound (the binding's refusals by name; `INPUT`).
pub fn bcheck(input: &BInput<'_>) -> Result<BCheck, String> {
    let t0 = std::time::Instant::now();
    // a decision compares at least one evaluated sample: zero samples refused before any read
    if input.samples == 0 {
        return Err(format!(
            "{NOT_EVALUATED}: zero samples per class: a decision of the B check compares at least one evaluated sample (refused)"
        ));
    }
    // the model the store's step record binds: the store's header and the model file name it
    let declared: Value = serde_json::from_str(input.store_text).map_err(|e| format!("{INPUT}: the store: {e}"))?;
    let model_name = declared["header"]["model"]
        .as_str()
        .ok_or_else(|| format!("{INPUT}: the store's header declares no model"))?;
    let file: Value = serde_json::from_str(input.model_text).map_err(|e| format!("{INPUT}: the model file: {e}"))?;
    let file_name = file["name"].as_str().ok_or_else(|| format!("{INPUT}: the model file states no name"))?;
    if model_name != input.port.name || file_name != input.port.name {
        return Err(format!(
            "{INPUT}: the store's header names the model {model_name:?} and the model file {file_name:?}; the bound port model is {:?}",
            input.port.name
        ));
    }
    let spec = input.port.clone();
    let multiplicity = spec
        .generations
        .symbol()
        .ok_or_else(|| format!("{INPUT}: the store's model {model_name} has a numeric multiplicity (the B check specialises a symbolic one)"))?
        .to_owned();
    // the values: the digest-bound file, read for the run's model (the letters of its alphabet)
    let values =
        crate::forest_keys::ng_decode::read_values(input.model_text, input.values, input.values_sha256, &multiplicity)?;
    let n = values.n;
    let size = usize::try_from(n).map_err(|e| e.to_string())?;
    let model = Model::sampled(spec, SamplingSize { minimum: size, margin: 0 })
        .map_err(|e| format!("{INPUT}: {model_name} at size {n}: {e}"))?;
    let store = OrderStore::from_json(&model, input.store_text).map_err(|e| format!("{INPUT}: the store: {e}"))?;
    if store.target() != TARGET {
        return Err(format!("{INPUT}: the store's target is {}; the B check reads a store of target {TARGET}", store.target()));
    }
    // the multiplicity's bound on every monomial of the store, before any value
    let (bounded, degree_refusals) =
        super::multiplicity_degree(&model, &store).map_err(|r| format!("{INPUT}: the multiplicity's bound: {r}"))?;
    // the records: only through the run's binding
    let plan = Plan3::read(input.plan_text).map_err(|e| format!("{INPUT}: the plan: {e}"))?;
    if plan.header.order != 1 {
        return Err(format!("{INPUT}: the plan's order is {} (the B check reads order 1)", plan.header.order));
    }
    let order = 1u32;
    let b = VerifiedBinding::admit(&BindingInput { bytes: input.verdict, pin: input.verdict_pin }, order)?;
    if b.kind() != BindingKind::GateVerdict {
        return Err(format!("BindingKind: the B check reads records only through a run's gate verdict, not the {}", b.kind().as_str()));
    }
    let plan_sha = crate::group_graphs::sha256_hex(input.plan_text.as_bytes());
    b.check_plan(&plan_sha)?;
    b.check_plan_rows(&plan)?;
    let model_sha = crate::group_graphs::sha256_hex(input.model_text.as_bytes());
    if model_sha != plan.header.model_sha256 {
        return Err(format!("ForeignModel: the model file {model_sha}, the plan states {}", plan.header.model_sha256));
    }
    // a selection: every id a class of the plan; the binding reads the records of its generated classes
    let generated_ids: Option<Vec<String>> = match input.ids {
        None => None,
        Some(ids) => {
            let mut out = Vec::new();
            for id in ids {
                let c = plan.classes.iter().find(|c| &c.id == id).ok_or_else(|| format!("{INPUT}: {id} is no class of the plan"))?;
                if c.status == Some(ClassStatus::Generated) {
                    out.push(id.clone());
                }
            }
            Some(out)
        }
    };
    let records = b.read_records(input.classes_dir, generated_ids.as_deref())?;
    let bound = b.bind_records(&model, input.model_text, &records)?;
    // the plan's classes (leg order), by ghost number; proved empty: zero data
    let selected = |id: &str| input.ids.is_none_or(|ids| ids.iter().any(|x| x == id));
    let mut plan_classes: BTreeMap<Vec<String>, (Vec<String>, i32, bool)> = BTreeMap::new();
    for c in &plan.classes {
        if !selected(&c.id) {
            continue;
        }
        let empty = match c.status {
            Some(ClassStatus::Generated) => false,
            Some(ClassStatus::ProvedEmpty) => true,
            other => return Err(format!("{INPUT}: plan class {} has status {other:?}", c.id)),
        };
        // the class in its leg order; a class the plan proves empty may list no legs: its fields then
        let class: Vec<String> = if c.legs.is_empty() && empty {
            c.class_fields.clone()
        } else {
            c.legs.iter().map(|l| l.field.clone()).collect()
        };
        if class.is_empty() || sorted(&class) != sorted(&c.class_fields) {
            return Err(format!(
                "{INPUT}: plan class {}: legs {class:?}, class fields {:?} (refused)",
                c.id, c.class_fields
            ));
        }
        if plan_classes.insert(sorted(&class), (class, c.ghost_number, empty)).is_some() {
            return Err(format!("{INPUT}: plan class {}: its fields are those of another class of the plan (refused)", c.id));
        }
    }
    let generated: Vec<Vec<String>> = bound.classes_in_given_order().to_vec();
    for c in &generated {
        if plan_classes.get(&sorted(c)).is_none_or(|(p, _, e)| p != c || *e) {
            return Err(format!("ClassLegs: the record of {} is no generated class of the plan in its leg order", c.join(" ")));
        }
    }
    let with_empty = WithProvedEmpty {
        inner: &bound,
        empty: plan_classes.values().filter(|(_, _, e)| *e).map(|(c, _, _)| c.clone()).collect(),
        order,
    };
    let brst = Brst::new(&model);
    let fixed: Vec<(String, Rational)> = match &model.spec().gauge_fixing {
        GaugeParameter::Parameter(name) => vec![(name.clone(), Rational::from(1))],
        _ => Vec::new(),
    };
    let fixed_ref: Vec<(&str, Rational)> = fixed.iter().map(|(n, v)| (n.as_str(), v.clone())).collect();
    let space = ParameterSpace::new(&model, brst.action().map_err(|e| e.to_string())?, &fixed_ref)
        .map_err(|e| e.to_string())?
        .with_loop_order(order);
    let data = LaurentData::new(&with_empty, order, &space).map_err(|e| e.to_string())?;
    let (kt, _) = class_key_text_bound(&model, bound.source(), &generated, "the run's class records (key text)")?;
    // the plant's class: given, or the first class of deltaS1 (0, -1) in scope
    let plant_class: Vec<String> = match (input.plant, input.plant_class) {
        (Plant::None, _) => Vec::new(),
        (_, Some(c)) => c.to_vec(),
        (_, None) => {
            let d = store.entry("deltaS1").ok_or(format!("{INPUT}: no deltaS1"))?.coefficient((0, -1));
            let pieces = d.by_class().map_err(|e| e.to_string())?;
            plan_classes
                .values()
                .find(|(c, _, _)| pieces.get(&sorted(c)).is_some_and(|p| !p.is_zero()))
                .map(|(c, _, _)| c.clone())
                .ok_or("the plant: no class of deltaS1 (0, -1) in scope")?
        }
    };
    let (rows, mut refusals) = rows(&model, &brst, &store, order, TARGET, input.plant, &plant_class)?;
    refusals.extend(degree_refusals);
    // the classes of every row: the plan's of its ghost number and the store side's
    let mut scope: BTreeMap<Vec<String>, BTreeSet<usize>> = BTreeMap::new();
    let mut declared: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (ri, row) in rows.iter().enumerate() {
        let mut classes: BTreeSet<Vec<String>> =
            plan_classes.iter().filter(|(_, (_, g, _))| *g == row.ghost).map(|(s, _)| s.clone()).collect();
        for (c, p) in row.side.by_class().map_err(|e| e.to_string())? {
            if p.is_zero() {
                continue;
            }
            // C10 (c) on every class of a B* row's side, whatever the selection
            if row.bstar && antighost_or_auxiliary(&model, &c) {
                refusals.push(refuse(
                    C10C_STORED,
                    format!(
                        "{}: a term on the class {} (an antighost or auxiliary leg: C10 (c), never stored)",
                        row.name(),
                        c.join(" ")
                    ),
                ));
                continue;
            }
            if input.ids.is_some() && !plan_classes.contains_key(&c) {
                continue;
            }
            classes.insert(c);
        }
        for c in classes {
            let aux = antighost_or_auxiliary(&model, &c);
            if row.bstar && aux {
                // a plan class on which the row has no term (a term there is refused above)
                declared
                    .entry(format!("{}: C10 (c), not stored (antighost or auxiliary leg; no term on it)", row.name()))
                    .or_default()
                    .push(c.join(" "));
                continue;
            }
            if !plan_classes.contains_key(&c) {
                if aux {
                    declared
                        .entry(format!(
                            "{}: not compared by B, compared by D1 (a source image: antighost or auxiliary leg, outside the plan, no record of the run)",
                            row.name()
                        ))
                        .or_default()
                        .push(c.join(" "));
                } else {
                    refusals.push(refuse(CLASS_OUTSIDE, format!("{}: the store's class {} is no class of the plan", row.name(), c.join(" "))));
                }
                continue;
            }
            scope.entry(c).or_default().insert(ri);
        }
    }
    // the fingerprinters: per field, embedding, dimension (built on demand)
    let seed = seed_of(input.store_sha256);
    let fields = decision_fields();
    let mut fps: BTreeMap<(usize, usize, bool), Fingerprinter<'_>> = BTreeMap::new();
    let build = |fi: usize, d: usize, minus: bool| -> Result<Fingerprinter<'_>, String> {
        let mut fp = Fingerprinter::new(&model, fields[fi].field.clone(), d)
            .and_then(|fp| fp.with_seed(seed))
            .map_err(|e| e.to_string())?;
        if minus {
            fp = fp.with_i_sign(ISign::Minus).map_err(|e| e.to_string())?;
        }
        let mut vals: Vec<(String, FpValue)> =
            fixed.iter().map(|(k, v)| (k.clone(), FpValue::Scalar(v.clone()))).collect();
        vals.extend(fixed_values(&model, &fp, n, &values.tables)?);
        fp.with_values(vals.iter().map(|(k, v)| (k.as_str(), v.clone()))).map_err(|e| e.to_string())
    };
    let readouts: BTreeMap<(u32, u32), Readout> = rows
        .iter()
        .flat_map(|r| r.records.iter().copied())
        .map(|(r, k)| Ok(((r, k), Readout::kf(r as i32, k as i32).map_err(|e| e.to_string())?)))
        .collect::<Result<_, String>>()?;
    let (mut decisions, mut equal, mut nonzero, mut evaluations) = (0usize, 0usize, 0usize, 0u64);
    let mut per_row: BTreeMap<String, (usize, usize, usize)> = BTreeMap::new();
    let mut dims_hist: BTreeMap<String, usize> = BTreeMap::new();
    let producer = Producer::Window(SYMBOLIC_STEP_PRIMES);
    for (sc, row_ids) in &scope {
        let (class, _, _) = &plan_classes[sc];
        let mut bounds = kt.classes.get(sc).map(|b| b.bounds.clone()).unwrap_or_default();
        let sides: Vec<LocalFunctional> = row_ids.iter().map(|ri| rows[*ri].side.clone()).collect();
        let tb = TermBound::on_classes(&sides, std::slice::from_ref(class)).map_err(|e| e.to_string())?;
        bounds.insert(tb, Some("the store side".into()));
        let Some(dims) = dimensions(&bounds) else {
            for ri in row_ids {
                refusals.push(refuse(VALUE_UNDECIDED, format!("{} on {}: rule 1 needs more than D = {MAX_DIMENSION}", rows[*ri].name(), class.join(" "))));
            }
            continue;
        };
        *dims_hist.entry(format!("{dims:?}")).or_default() += 1;
        // per row: equal in each field; a non-zero value seen; the first difference
        let mut eq: BTreeMap<usize, Vec<bool>> = row_ids.iter().map(|ri| (*ri, vec![true; fields.len()])).collect();
        let mut nz: BTreeMap<usize, bool> = row_ids.iter().map(|ri| (*ri, false)).collect();
        // the values each row compared on this class (a decision without one is refused)
        let mut compared: BTreeMap<usize, u64> = row_ids.iter().map(|ri| (*ri, 0)).collect();
        let mut first: BTreeMap<usize, String> = BTreeMap::new();
        for fi in 0..fields.len() {
            for &minus in &[false, true] {
                for &d in &dims {
                    let wanted: Vec<usize> = row_ids.iter().copied().filter(|ri| d == 4 || !rows[*ri].d4_only).collect();
                    if wanted.is_empty() {
                        continue;
                    }
                    if let std::collections::btree_map::Entry::Vacant(slot) = fps.entry((fi, d, minus)) {
                        slot.insert(build(fi, d, minus)?);
                    }
                    let fp = &fps[&(fi, d, minus)];
                    let f: &PrimeField = fp.field();
                    let samples = fp.samples(class, input.samples, 0x6263).map_err(|e| e.to_string())?;
                    let mut rec: BTreeMap<(u32, u32), Vec<u64>> = BTreeMap::new();
                    for ri in &wanted {
                        for k in &rows[*ri].records {
                            if !rec.contains_key(k) {
                                let v = data.values(&readouts[k], class, fp, &samples).map_err(|e| {
                                    format!("the records of {} at N = {n}, readout {k:?}: {e}", class.join(" "))
                                })?;
                                rec.insert(*k, v);
                            }
                        }
                    }
                    for ri in wanted {
                        let row = &rows[ri];
                        let lhs = fp.functional(&row.side, &samples).map_err(|e| format!("{} on {}: {e}", row.name(), class.join(" ")))?;
                        let mut rhs = vec![0u64; samples.n()];
                        for k in &row.records {
                            for (x, y) in rhs.iter_mut().zip(&rec[k]) {
                                *x = f.add(*x, *y);
                            }
                        }
                        if lhs.len() != rhs.len() {
                            return Err(format!(
                                "{} on {}: {} store values against {} record values",
                                row.name(),
                                class.join(" "),
                                lhs.len(),
                                rhs.len()
                            ));
                        }
                        evaluations += lhs.len() as u64;
                        *compared.get_mut(&ri).expect("row") += lhs.len() as u64;
                        if lhs.iter().chain(&rhs).any(|x| *x != 0) {
                            nz.insert(ri, true);
                        }
                        if lhs != rhs {
                            eq.get_mut(&ri).expect("row")[fi] = false;
                            first.entry(ri).or_insert_with(|| {
                                format!(
                                    "field {} D = {d} i -> {} : store {:?} records {:?}",
                                    fields[fi].name,
                                    if minus { "-s" } else { "+s" },
                                    &lhs[..lhs.len().min(2)],
                                    &rhs[..rhs.len().min(2)]
                                )
                            });
                        }
                    }
                }
            }
        }
        for ri in row_ids {
            let row = &rows[*ri];
            let e = &eq[ri];
            let what = format!("{} on {} at N = {n}", row.name(), class.join(" "));
            // a decision counts only if it compared at least one evaluated value
            if compared[ri] == 0 {
                refusals.push(refuse(NOT_EVALUATED, format!("{what}: no value was evaluated (no decision)")));
                continue;
            }
            let r = ng_cert::decide(Boundary::FitVerification, &producer, |i, _f| Ok::<bool, String>(e[i]), |c| c.to_string());
            decisions += 1;
            let slot = per_row.entry(row.name()).or_default();
            slot.0 += 1;
            if nz[ri] {
                nonzero += 1;
                slot.2 += 1;
            }
            match r {
                Ok(true) => {
                    equal += 1;
                    slot.1 += 1;
                }
                Ok(false) => refusals.push(refuse(VALUE_DIFFERS, format!("{what}: {}", first.get(ri).cloned().unwrap_or_default()))),
                Err(x) => refusals.push(refuse(VALUE_UNDECIDED, format!("{what}: {x}"))),
            }
        }
    }
    // without a selection, every row of the order's definition compares at least one class
    if input.ids.is_none() {
        for r in &rows {
            if per_row.get(&r.name()).is_none_or(|x| x.0 == 0) {
                refusals.push(refuse(NOT_EVALUATED, format!("{}: no class compared at N = {n} (every class checked)", r.name())));
            }
        }
    }
    let (calls, reused) = data.evaluation_counts();
    let required: Vec<Value> = order_entries(order, TARGET)
        .map_err(|e| e.to_string())?
        .iter()
        .map(|e| json!({"entry": e.name, "kind": format!("{:?}", e.kind), "keys": e.keys.iter().map(|k| format!("{k:?}")).collect::<Vec<_>>()}))
        .collect();
    let report = json!({
        "n": n,
        "values": {"sha256": input.values_sha256, "set": values.set},
        "model": {"name": model.name(), "declared_by": "the store's header", "sampling_size": model.generations(),
            "multiplicity": multiplicity, "value": n},
        "order": order, "target": TARGET,
        "required": {"rows_of": "order_loop::order_entries (the order's own definition, independent of the store)", "entries": required},
        "degree": {"monomials_held": bounded, "refused": refusals.iter().filter(|r| r.name == FLAVOUR_SPLIT).count(),
            "bound": "N^k with k + #traces <= the loop order on every monomial of every entry (ng_compare::multiplicity_bound), before any value"},
        "not_checked_by_b": NOT_CHECKED_BY_B,
        "store_sha256": input.store_sha256,
        "plan_sha256": plan_sha, "model_sha256": model_sha, "binding": b.report(),
        "fields": decision_fields_text(), "decided_by": "ng_cert::decide (FitVerification, producer window of the order step)",
        "seed": seed, "samples_per_class": input.samples, "embeddings": ["+s", "-s"],
        "plant": input.plant.name(), "plant_class": plant_class.join(" "),
        "rows": rows.iter().map(|r| json!({"row": r.name(), "ghost": r.ghost, "records": r.records.iter().map(|k| format!("{k:?}")).collect::<Vec<_>>(), "d4_only": r.d4_only,
            "classes": per_row.get(&r.name()).map_or(0, |x| x.0), "equal": per_row.get(&r.name()).map_or(0, |x| x.1), "nonzero": per_row.get(&r.name()).map_or(0, |x| x.2)})).collect::<Vec<_>>(),
        "classes": scope.len(), "decisions": decisions, "equal": equal, "nonzero": nonzero, "evaluations": evaluations,
        "dimensions": dims_hist,
        "record_evaluations": {"by_the_reader": calls, "reused": reused},
        "declared_not_compared": declared.iter().map(|(k, v)| json!({"why": k, "classes": v.len(), "list": v})).collect::<Vec<_>>(),
        "refusals": refusals.iter().map(|r| json!({"name": r.name, "detail": r.detail})).collect::<Vec<_>>(),
        "seconds": t0.elapsed().as_secs_f64(),
    });
    Ok(BCheck { n, decisions, equal, nonzero, evaluations, refusals, report })
}
