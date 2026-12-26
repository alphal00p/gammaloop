//! Steps 6 to 10 of the direct step: the fits on every bound class with the one form-dependent column choice
//! ([`fit_basis`]), the readouts by name (step 7), the tree side behind the certified prune and C2 decided per class
//! (step 8), `calX_l` with its hatted part decided zero and THE restoring input `X_l` built once
//! ([`restoring_input`], step 9), and D-4 decided per class by the module (step 10). Every per-class zero decision
//! goes through the module's one decider seam ([`super::decide::Decider`]) under the module's identity; a
//! structurally empty operand is counted, not decided.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::Atom;

use super::decide::{Ask, Decider, operand_digest};
use super::{DirectClosingError as E, Res, layer};
use crate::bases::BasisForms;
use crate::certificate::Boundary;
use crate::direct::{DataForm, ExternalSpace};
use crate::functional::LocalFunctional;
use crate::matching::{ClassData, Element, OrderContext};
use crate::orders::{ClassSelection, FitOptions, LocalMatch};
use crate::remainders::ClassKey;
use crate::store::OrderStore;
use crate::tree_side::{FunctionalChannels, Subsets, TreeSeries};

/// The ghost-zero keys of order `l`: the open poles `(0, k)`, `k = 1..=l`.
pub(crate) fn pole_keys(l: u32) -> Vec<ClassKey> {
    (1..=l).map(|k| (0, k)).collect()
}

/// The ghost-one keys of order `l`: the open poles and the projected constant `(0, 0)`.
pub(crate) fn ghost_one_keys(l: u32) -> Vec<ClassKey> {
    let mut keys = pole_keys(l);
    keys.push((0, 0));
    keys
}

fn neg(ctx: &OrderContext, f: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
    let d = f.density().scale(ctx.model.fields(), &Atom::num(-1)).map_err(|e| layer(what, e))?;
    LocalFunctional::integrate(d).map_err(|e| layer(what, e))
}

fn add(a: &LocalFunctional, b: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
    LocalFunctional::integrate(a.density() + b.density()).map_err(|e| layer(what, e))
}

/// `P f`: the four-dimensional limit (`d -> 4`, hatted objects dropped).
pub(crate) fn four_dim(ctx: &OrderContext, f: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
    let d = f.density().four_dimensional_limit(ctx.model.fields()).map_err(|e| layer(what, e))?;
    LocalFunctional::integrate(d).map_err(|e| layer(what, e))
}

/// `E f = f - P f`: the evanescent (hatted) part.
pub(crate) fn evanescent(ctx: &OrderContext, f: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
    let d = f.density().evanescent(ctx.model.fields()).map_err(|e| layer(what, e))?;
    LocalFunctional::integrate(d).map_err(|e| layer(what, e))
}

// ------------------------------------------------------------------------------------------- step 6: the fits

/// THE one form-dependent column choice of the module: the elements of the all-order basis of ghost number `ghost`;
/// ghost zero always in full; on PHYSICAL-ONLY ghost-one data (`external_space: four_dimensional`, the run's declared
/// space) the BARRED (`D = 4`) selection only, so that no hatted coefficient is fitted ("not measured") and nothing
/// reads one. There the hatted elements are NOT BUILT ([`BasisForms::Barred`]); [`fits_in`]'s report says so.
///
/// # Errors
///
/// The all-order basis's refusals.
pub fn fit_basis(ctx: &OrderContext, ghost: i32, space: ExternalSpace) -> Res<Vec<Element>> {
    Ok(fit_columns(ctx, ghost, space)?.0)
}

/// [`fit_basis`] with the record of the forms built.
fn fit_columns(ctx: &OrderContext, ghost: i32, space: ExternalSpace) -> Res<(Vec<Element>, Value)> {
    let forms = if ghost == 1 && space.is_physical_only() { BasisForms::Barred } else { BasisForms::All };
    let what = format!("order {}, the all-order basis of ghost number {ghost}", ctx.order);
    let basis = crate::orders::all_order_forms(ctx, ghost, forms).map_err(|e| layer(&what, e))?;
    let record = forms_record(&basis).map_err(|e| layer(&what, e))?;
    Ok((crate::orders::elements(&basis), record))
}

/// The forms of a fit's basis for the record, after the basis was found complete against the exact count of structures
/// ([`crate::bases::AllOrderBasis::check_complete`]): per form the number built, or that it was not built, why, and
/// how many elements it has by that count.
///
/// # Errors
///
/// The basis is not the counted one.
fn forms_record(basis: &crate::bases::AllOrderBasis) -> Result<Value, crate::bases::BasisError> {
    basis.check_complete()?;
    let per = |form: char| {
        if basis.forms.builds(form) {
            json!({"status": "built", "elements": basis.elements.iter().filter(|e| e.form == form).count()})
        } else {
            json!({"status": "not built", "elements_by_count": basis.counted(form), "reason": HATTED_NOT_BUILT})
        }
    };
    Ok(json!({"barred": per('b'), "hatted": per('e')}))
}

/// Why a physical-only ghost-one fit has no hatted element.
const HATTED_NOT_BUILT: &str = "the external legs of the ghost-one data are four-dimensional (external_space \
    four_dimensional), so no coefficient of a hatted element is measured; this is no statement that one vanishes";

/// The fits of step 6.
pub(crate) struct Fits {
    /// Ghost zero, keys `(0, k)`.
    pub g0: BTreeMap<ClassKey, LocalMatch>,
    /// Ghost one, keys `(0, k)` and `(0, 0)`.
    pub g1: BTreeMap<ClassKey, LocalMatch>,
    /// What was fitted.
    pub report: Value,
    /// The class selections of the two ghost numbers (the enumeration, or the stage scope's subset).
    pub selections: [ClassSelection; 2],
}

/// Step 6: the fits on ALL bound classes (the model's enumeration, whose rows the read step admitted against the plan;
/// never a subset), ghost zero on the full basis, ghost one on [`fit_basis`]'s columns for the run's space.
///
/// # Errors
///
/// The fit's refusals (`Layer`, naming the key and the ghost number).
#[cfg(test)]
pub(crate) fn fits(ctx: &OrderContext, data: &dyn ClassData, space: ExternalSpace, opts: &FitOptions) -> Res<Fits> {
    fits_in(ctx, data, space, opts, &super::scope::StepScope::full())
}

/// [`fits`] under the step's stage scope: the enumeration under `full`, else the scope's selection per ghost number
/// ([`super::scope::StepScope::selection`]).
///
/// # Errors
///
/// As [`fits`].
pub(crate) fn fits_in(
    ctx: &OrderContext,
    data: &dyn ClassData,
    space: ExternalSpace,
    opts: &FitOptions,
    scope: &super::scope::StepScope,
) -> Res<Fits> {
    let l = ctx.order;
    // The enumeration under `full` (unchanged), else the scope's selection per ghost number
    let selections = [scope.selection(ctx, 0)?, scope.selection(ctx, 1)?];
    let (b0, forms0) = fit_columns(ctx, 0, space)?;
    let (b1, forms1) = fit_columns(ctx, 1, space)?;
    let (n0, n1) = (b0.len(), b1.len());
    let k0 = pole_keys(l);
    let k1 = ghost_one_keys(l);
    let g0 = crate::tree_side::fit_keys_with_basis(ctx, data, 0, &k0, &selections[0], b0, opts)
        .map_err(|e| layer(&format!("order {l}, step 6, the ghost-zero fits"), e))?;
    let g1 = crate::tree_side::fit_keys_with_basis(ctx, data, 1, &k1, &selections[1], b1, opts)
        .map_err(|e| layer(&format!("order {l}, step 6, the ghost-one fits"), e))?;
    let keys = |k: &[ClassKey]| k.iter().map(|(r, k)| format!("({r}, {k})")).collect::<Vec<_>>();
    let basis1 = if space.is_physical_only() {
        "the barred (D = 4) selection of the all-order basis: physical-only ghost-one data; hatted coefficients not measured"
    } else {
        "the all-order basis, in full"
    };
    let mut report = json!({
        "classes": "every bound class (the model's enumeration admitted against the plan; never a subset)",
        "ghost0": {"keys": keys(&k0), "columns": n0, "basis": "the all-order basis, in full", "forms": forms0},
        "ghost1": {"keys": keys(&k1), "columns": n1, "basis": basis1, "forms": forms1},
    });
    if scope.is_restricted() {
        report["classes"] = json!(format!(
            "the classes of the stage scope {}: ghost 0 {}, ghost 1 {}",
            scope.scope,
            selections[0].record().unwrap_or_else(|| "the enumeration".into()),
            selections[1].record().unwrap_or_else(|| "the enumeration".into())
        ));
    }
    Ok(Fits { g0, g1, report, selections })
}

// ---------------------------------------------------------------------------------------- step 7: the readouts

/// The rational channel of the keys `keys` of `chans` through `order_loop::rational_channel_typed` (the one
/// function); its ONE refusal, a named constant in a key (typed, `NamedConstantInKey`), refuses by `make`. Before it:
/// a non-zero declared constant that the class rule `adm` ADMITS at its key is refused by its own name,
/// `ConstantChannelClosingOwed` (the closing of constant channels is not built); a non-admitted one stays `make`'s.
fn rational_on(
    chans: &FunctionalChannels,
    keys: &[ClassKey],
    what: &str,
    adm: &crate::constants::ClassAdmission,
    make: fn(String) -> E,
) -> Res<BTreeMap<ClassKey, LocalFunctional>> {
    let only: FunctionalChannels = chans
        .iter()
        .map(|(name, per)| {
            let per: BTreeMap<ClassKey, LocalFunctional> =
                per.iter().filter(|(k, _)| keys.contains(k)).map(|(k, f)| (*k, f.clone())).collect();
            (name.clone(), per)
        })
        .collect();
    for (name, per) in &only {
        if name == crate::constants::RATIONAL {
            continue;
        }
        for ((r, k), f) in per {
            if f.is_zero() {
                continue;
            }
            let (Ok(ri), Ok(ki)) = (i32::try_from(*r), i32::try_from(*k)) else {
                continue;
            };
            let admitted = adm.admits(name, ri, ki).map_err(|e| make(format!("{what}: {e}")))?;
            if admitted {
                return Err(E::ConstantChannelClosingOwed(format!(
                    "{what}: the declared constant {name} at the class key ({r}, {k}) is admitted there (order {}, {} \
                     data, ghost number {}), but the closing of constant channels is not built \
                     (refused, never dropped)",
                    adm.order, adm.scheme, adm.ghost
                )));
            }
        }
    }
    crate::order_loop::rational_channel_typed(&only, what).map_err(|n| make(n.text))
}

/// What step 7 reads.
pub(crate) struct Readouts {
    /// `deltaS^(l)[j] = -c0[0, j]`, `j = 1..=l` (no loop factor).
    pub singular: BTreeMap<u32, LocalFunctional>,
    /// The rational ghost-one channel: `c1[0, j]`, `j = 1..=l`, and `c1[0, 0]`.
    pub c1: BTreeMap<ClassKey, LocalFunctional>,
}

/// Step 7: the readouts through ONE glue ([`crate::tree_side::channels`], subsets refused): `deltaS^(l)[j] =
/// -c0[0, j]`; `MissingPoleFit` for a pole key without a fit (ghost zero or one); a named constant in a pole key
/// `NamedConstantInPole`, in `c1[0, 0]` `NamedConstantInConstant` (refused by name, never dropped); a declared
/// constant the class rule admits at its key (`ClassAdmission { order: l, scheme of the form, ghost }`)
/// `ConstantChannelClosingOwed`.
///
/// # Errors
///
/// The names above; the glue's refusals (`Layer`).
#[cfg(test)]
pub(crate) fn readouts(ctx: &OrderContext, fits: &Fits, form: DataForm) -> Res<Readouts> {
    readouts_in(ctx, fits, form, &super::scope::StepScope::full())
}

/// [`readouts`] under the step's stage scope: a subset fit read only with exactly the scope's mark.
///
/// # Errors
///
/// As [`readouts`]; `StageScopeFitMismatch`.
pub(crate) fn readouts_in(ctx: &OrderContext, fits: &Fits, form: DataForm, scope: &super::scope::StepScope) -> Res<Readouts> {
    let l = ctx.order;
    for (g, m, keys) in [(0, &fits.g0, pole_keys(l)), (1, &fits.g1, ghost_one_keys(l))] {
        let absent: Vec<String> =
            keys.iter().filter(|k| !m.contains_key(k)).map(|(r, k)| format!("({r}, {k})")).collect();
        if !absent.is_empty() {
            let make: fn(String) -> E = if g == 1 && absent.iter().all(|k| k == "(0, 0)") { E::ConstantNotFitted } else { E::MissingPoleFit };
            return Err(make(format!(
                "order {l}, ghost number {g}: no fit of the keys {absent:?} (read by step 7; refused, never zero)"
            )));
        }
    }
    // Under a restricted scope a subset fit is read, and only with exactly the scope's mark; under `full` a subset is
    // refused (unchanged)
    let subsets = if scope.is_restricted() { Subsets::Read } else { Subsets::Refuse };
    let (ch0, _, m0) = crate::tree_side::channels(ctx, &fits.g0, form, subsets)
        .map_err(|e| layer(&format!("order {l}, step 7, the ghost-zero channels"), e))?;
    let (ch1, _, m1) = crate::tree_side::channels(ctx, &fits.g1, form, subsets)
        .map_err(|e| layer(&format!("order {l}, step 7, the ghost-one channels"), e))?;
    scope.check_marks(&fits.selections[0], fits.g0.len(), &m0, 0)?;
    scope.check_marks(&fits.selections[1], fits.g1.len(), &m1, 1)?;
    let poles = pole_keys(l);
    let scheme = match form {
        DataForm::Tagged => crate::constants::Scheme::Tagged,
        DataForm::Direct { .. } => crate::constants::Scheme::Direct,
    };
    let adm = |ghost| crate::constants::ClassAdmission { order: l, scheme, ghost };
    let (adm0, adm1) = (adm(crate::constants::Ghost::Zero), adm(crate::constants::Ghost::One));
    let c0 =
        rational_on(&ch0, &poles, &format!("order {l}, ghost number 0, a pole key"), &adm0, E::NamedConstantInPole)?;
    let mut c1 =
        rational_on(&ch1, &poles, &format!("order {l}, ghost number 1, a pole key"), &adm1, E::NamedConstantInPole)?;
    let constant = rational_on(
        &ch1,
        &[(0, 0)],
        &format!("order {l}, ghost number 1, the constant c1[0, 0]"),
        &adm1,
        E::NamedConstantInConstant,
    )?;
    c1.extend(constant);
    let mut singular = BTreeMap::new();
    for j in 1..=l {
        let c = c0.get(&(0, j)).cloned().unwrap_or_default();
        singular.insert(j, neg(ctx, &c, &format!("order {l}, deltaS^({l}) at eps^-{j}"))?);
    }
    Ok(Readouts {
        singular,
        c1,
    })
}

// ------------------------------------------------------------------------------- step 8: the tree side and C2

/// The tree side `T^(l)` through `eps^upto` (`tree_side::tree_series` with `deltaS^(l)` and, for the full tree side of
/// step 13, `DeltaS^(l)`). It reaches `Brst::bd_image`: the body runs inside the collector and its certified prunes go
/// into the step's ONE prune list (`dec.prunes`).
///
/// # Errors
///
/// The tree side's refusals (`Layer`); the prune list's (`DuplicateEvidence`).
pub(crate) fn tree_side(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    lower: &OrderStore,
    singular: &BTreeMap<u32, LocalFunctional>,
    restoring: Option<&LocalFunctional>,
    upto: i32,
    what: &str,
) -> Res<TreeSeries> {
    super::prunes::collected(&mut dec.prunes, || {
        crate::tree_side::tree_series(ctx.model, &ctx.brst, ctx.order, lower, Some(singular), restoring, upto)
            .map_err(|e| layer(what, e))
    })
}

/// C2 (step 8): `c1[0, j] + [T^(l)]_(eps^-j) = 0`, `j = 1..=l`, split by class, EACH class decided by the module
/// (`OrderCheck`, stage `C2`, key `(0, j)`, power `-j`); on physical-only ghost-one data the reduced form
/// `c1[0, j] + P_ext [T^(l)]_(eps^-j)` (`P_ext` the four-dimensional limit after the expansion: only hatted objects
/// drop). Returns the check's record.
///
/// # Errors
///
/// `PoleIdentityFails` naming `j` and the classes; the tree side's missing coefficient (`Layer`); the decider's.
#[cfg(test)]
pub(crate) fn c2(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    tree: &TreeSeries,
    space: ExternalSpace,
) -> Res<Value> {
    c2_in(ctx, dec, c1, tree, space, &super::scope::StepScope::full())
}

/// [`c2`] decided on the step's stage scope's classes (every class under `full`).
///
/// # Errors
///
/// As [`c2`].
pub(crate) fn c2_in(
    ctx: &OrderContext,
    dec: &mut Decider<'_>,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    tree: &TreeSeries,
    space: ExternalSpace,
    scope: &super::scope::StepScope,
) -> Res<Value> {
    let l = ctx.order;
    let reduced = space.is_physical_only();
    let mut per = Vec::new();
    for j in 1..=l {
        let t = tree
            .get(-(j as i32))
            .ok_or_else(|| E::Layer(format!("order {l}: the tree side at eps^-{j} was not computed (refused)")))?;
        let t = if reduced { four_dim(ctx, &t, &format!("order {l}, P_ext [T]_(eps^-{j})"))? } else { t };
        let c = c1
            .get(&(0, j))
            .ok_or_else(|| E::MissingPoleFit(format!("order {l}, ghost number 1: no c1[0, {j}] (refused, never zero)")))?;
        let d = add(c, &t, &format!("order {l}, C2 at eps^-{j}"))?;
        // Decided on the scope's classes (every class under `full`)
        let d = if scope.is_restricted() { scope.restrict(&d, &format!("order {l}, C2 at eps^-{j} in scope"))? } else { d };
        let ask = Ask::new(Boundary::OrderCheck, "C2", &format!("C2 at eps^-{j}"), &format!("(0, {j})"), Some(-i64::from(j)));
        let decided = dec.decide_by_class(&ask, &d, &format!("order {l}, C2 at eps^-{j}"))?;
        let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
        if !bad.is_empty() {
            return Err(E::PoleIdentityFails(format!(
                "order {l}: c1[0, {j}] + {}[T^({l})]_(eps^-{j}) != 0 on the classes {bad:?} (C2 at j = {j}, decided per class; refused)",
                if reduced { "P_ext " } else { "" }
            )));
        }
        let mut rec = json!({"j": j, "classes_decided_zero": decided.len()});
        // Under a restricted scope, every class with no plan row the scope keeps, by name: whether c1[0, j] and the
        // tree side have a part on it, and its C2 outcome
        let planless: Vec<&Vec<String>> =
            scope.planless.iter().filter(|(_, r)| r.unretained.is_empty()).map(|(k, _)| k).collect();
        if scope.is_restricted() && !planless.is_empty() {
            let what = format!("order {l}, C2 at eps^-{j}, the classes with no plan row");
            let (c1_by, t_by) = (c.by_class().map_err(|e| layer(&what, e))?, t.by_class().map_err(|e| layer(&what, e))?);
            rec["planless_classes"] = json!(planless
                .iter()
                .map(|k| {
                    let outcome = match decided.iter().find(|(d, _)| d == *k) {
                        Some((_, true)) => "decided zero by the module",
                        Some((_, false)) => "decided non-zero by the module",
                        None => "identically zero: c1 + T has no part on the class",
                    };
                    json!({"class": k.join(" "), "c1_part": c1_by.contains_key(*k), "tree_part": t_by.contains_key(*k),
                        "c2": outcome, "zero": !matches!(decided.iter().find(|(d, _)| d == *k), Some((_, false)))})
                })
                .collect::<Vec<_>>());
        }
        per.push(rec);
    }
    let check = if reduced { "C2 direct (P_ext form)" } else { "C2 direct" };
    Ok(json!({"check": check, "per_pole": per}))
}

// ----------------------------------------------------------------------------- step 9: calX_l and X_l

/// THE restoring input of order `l`: `X_l = calX_l + P[T^(l)]_0` with `calX_l = c1[0, 0]`, built ONCE, the same
/// object for D-4, the solve and the report; its loop and tree parts kept apart, so that a qualification localises
/// it per class without a second tree side.
#[derive(Clone, Debug)]
pub struct RestoringInput {
    /// `X_l`.
    pub x: LocalFunctional,
    /// `calX_l = c1[0, 0]` (the loop part).
    pub calx: LocalFunctional,
    /// `P[T^(l)]_0` (the tree part).
    pub tree0: LocalFunctional,
    /// Per class: the sha256 of `calX_l`, `P[T^(l)]_0` and `X_l` on it (an absent part: `null`).
    pub per_class: BTreeMap<Vec<String>, [Option<String>; 3]>,
    /// The sha256 of `X_l` (the operand digest, `decide::operand_digest`).
    pub digest: String,
}

impl RestoringInput {
    /// The report's record: the digest and the per-class digests.
    #[must_use]
    pub fn report(&self) -> Value {
        json!({
            "x_sha256": self.digest,
            "per_class": self.per_class.iter().map(|(c, [a, t, x])| json!({"class": c.join(" "),
                "calX_sha256": a, "tree0_sha256": t, "x_sha256": x})).collect::<Vec<_>>(),
        })
    }
}

/// [`RestoringInput`] of order `ctx.order` from the rational ghost-one channel `c1` and the tree side `tree` of the
/// order (step 8's, through `eps^0`): THE constructor of `X_l`.
///
/// # Errors
///
/// `ConstantNotFitted` (no `c1[0, 0]`); the tree side without `eps^0` and the functional layer (`Layer`).
pub(crate) fn restoring_input_from(
    ctx: &OrderContext,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    tree: &TreeSeries,
) -> Res<RestoringInput> {
    let l = ctx.order;
    let calx = c1.get(&(0, 0)).cloned().ok_or_else(|| {
        E::ConstantNotFitted(format!("order {l}: no ghost-one fit of the constant key (0, 0) (calX_{l} reads it; refused, never zero)"))
    })?;
    let t0 = tree
        .get(0)
        .ok_or_else(|| E::Layer(format!("order {l}: the tree side at eps^0 was not computed (refused)")))?;
    let tree0 = four_dim(ctx, &t0, &format!("order {l}, P[T^({l})]_0"))?;
    restoring_input_of_parts(ctx, calx, tree0)
}

/// [`RestoringInput`] from its two parts `calX_l` and `P[T^(l)]_0` (the one assembly of [`restoring_input_from`]: the
/// stage scope's restricted parts are assembled by it too).
///
/// # Errors
///
/// The functional layer (`Layer`).
pub(crate) fn restoring_input_of_parts(
    ctx: &OrderContext,
    calx: LocalFunctional,
    tree0: LocalFunctional,
) -> Res<RestoringInput> {
    let l = ctx.order;
    let x = add(&calx, &tree0, &format!("order {l}, X_{l}"))?;
    let parts = [&calx, &tree0, &x];
    let mut per_class: BTreeMap<Vec<String>, [Option<String>; 3]> = BTreeMap::new();
    for (i, f) in parts.iter().enumerate() {
        for (class, piece) in f.by_class().map_err(|e| layer(&format!("order {l}, X_{l} by class"), e))? {
            per_class.entry(class).or_default()[i] = Some(operand_digest(&piece));
        }
    }
    let digest = operand_digest(&x);
    Ok(RestoringInput {
        x,
        calx,
        tree0,
        per_class,
        digest,
    })
}

/// THE restoring input of the direct method from the lower store, the rational ghost-one channel and
/// `deltaS^(l)`: the tree side through `eps^0`, then [`restoring_input_from`]. The qualification
/// (`direct_qual::run::rows_side`) calls this function: a NON-CLOSING entry, so its tree side runs inside the
/// not-carried scope (`certificate::bd_prunes_not_carried`: its certified prunes are made and not recorded; a
/// collector held by a caller still receives them). The step's own tree side is [`tree_side`].
///
/// # Errors
///
/// `ConstantNotFitted`; the layers'.
pub fn restoring_input(
    ctx: &OrderContext,
    lower: &OrderStore,
    c1: &BTreeMap<ClassKey, LocalFunctional>,
    singular: &BTreeMap<u32, LocalFunctional>,
) -> Res<RestoringInput> {
    let what = format!("order {}, the restoring input's tree side", ctx.order);
    let tree = crate::certificate::bd_prunes_not_carried("direct_closing/close.rs:restoring_input", || {
        crate::tree_side::tree_series(ctx.model, &ctx.brst, ctx.order, lower, Some(singular), None, 0)
            .map_err(|e| layer(&what, e))
    })?;
    restoring_input_from(ctx, c1, &tree)
}

/// `HattedPartInConstant` (step 9): `calX_l - P calX_l` (its hatted part) decided zero per class (`Vanishes`, stage
/// `hatted`); a structurally empty part is counted. Returns the record.
///
/// # Errors
///
/// `HattedPartInConstant` naming the classes; the decider's.
pub(crate) fn hatted_part(ctx: &OrderContext, dec: &mut Decider<'_>, calx: &LocalFunctional) -> Res<Value> {
    let l = ctx.order;
    let e = evanescent(ctx, calx, &format!("order {l}, E calX_{l}"))?;
    let ask = Ask::new(Boundary::Vanishes, "hatted", "HattedPartInConstant", "(0, 0)", Some(0));
    let decided = dec.decide_by_class(&ask, &e, &format!("order {l}, the hatted part of calX_{l}"))?;
    let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
    if !bad.is_empty() {
        return Err(E::HattedPartInConstant(format!(
            "order {l}: calX_{l} = c1[0, 0] has a hatted part on the classes {bad:?} (the projected constant must be four-dimensional; refused)"
        )));
    }
    Ok(json!({"check": "HattedPartInConstant", "classes_decided_zero": decided.len(), "structurally_empty": decided.is_empty()}))
}

// ----------------------------------------------------------------------------------------- step 10: D-4

/// The image `b P X_l` (as `order_loop::wess_zumino_check` forms it), split by ghost-two class, EACH class decided
/// by the module (`OrderCheck`, stage `D-4`), not by `wess_zumino_check`'s own decision. Returns the record.
///
/// # Errors
///
/// `D4Fails` naming the classes; the image's (`Layer`) and the decider's.
pub(crate) fn d4(ctx: &OrderContext, dec: &mut Decider<'_>, x: &RestoringInput) -> Res<Value> {
    let l = ctx.order;
    let image = crate::order_loop::wess_zumino_image(ctx, &x.x).map_err(|e| layer(&format!("order {l}, D-4"), e))?;
    let ask = Ask::new(Boundary::OrderCheck, "D-4", "D-4", "(0, 0)", None);
    let decided = dec.decide_by_class(&ask, &image, &format!("order {l}, D-4: b P X_{l}"))?;
    let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
    if !bad.is_empty() {
        return Err(E::D4Fails(format!(
            "order {l}: b P X_{l} != 0 on the ghost-two classes {bad:?} (the Wess-Zumino condition, D = 4, decided per class by the module; refused)"
        )));
    }
    let classes: BTreeSet<String> = decided.iter().map(|(c, _)| c.join(" ")).collect();
    Ok(json!({"check": "D-4", "ghost_two_classes_decided_zero": classes.len(), "image_cancels_identically": decided.is_empty()}))
}

#[cfg(test)]
pub(crate) mod tests;
