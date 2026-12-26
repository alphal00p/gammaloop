//! The DIAGNOSTIC of the direct closing. the qualification (`direct_qual::run::rows_side`) and the
//! subset callers use it instead of the deleted direct path. It serves EITHER form (tagged and direct) with:
//! - fits on a NAMED subset of the classes ([`subset_fit`]);
//! - their readouts with the subset marks ([`subset_readouts`], through the one glue `tree_side::channels(..,
//!   Subsets::Read)`);
//! - the proved-empty wrapper, ghost-aware ([`WithProvedEmpty`]).
//!
//! It keeps the mark and the form and writes NO store: a subset is never the content of a complete order (the closing's
//! readouts refuse a subset fit, `Subsets::Refuse`).

use std::collections::BTreeMap;

use serde_json::json;
use symbolica::atom::Atom;

use super::close::{fit_basis, ghost_one_keys, pole_keys};
use super::step::{Carrier, proved_empty_form};
use super::{DirectClosingError as E, Res, layer};
use crate::direct::{DataForm, DirectOptionLabel, ExternalSpace};
use crate::fingerprint::{Fingerprinter, Samples};
use crate::functional::LocalFunctional;
use crate::laurent_data::{LaurentSource, ParametricLaurent};
use crate::matching::{ClassData, MatchingError, OrderContext};
use crate::mu_ladder::binding::DirectRunEvidence;
use crate::orders::{ClassSelection, FitOptions, LocalMatch};
use crate::remainders::ClassKey;
use crate::spec::Model;
use crate::tree_side::{FunctionalChannels, Subsets};

// ------------------------------------------------------------------------------------ the proved-empty wrapper

/// How the classes a run's plan PROVES empty are stamped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EmptyStamp {
    /// Tagged zero data.
    Tagged,
    /// Direct zero data of the run's option. Each class is stamped by its ghost number. Ghost zero is `not_requested`
    /// in the full space; ghost one is `complete` in the VERIFIED run declaration's space ([`declared_space`]), never
    /// a source's run form.
    Direct {
        /// The run's option.
        option: DirectOptionLabel,
        /// The run's declared ghost-one space (verified).
        ghost_one: ExternalSpace,
    },
}

/// A source of class data with the classes PROVED EMPTY by the run's plan stated as zero data, each of its own form
/// (stamped by ghost number; an earlier remap stamped every class `complete` and took the space from the run form,
/// `order_l.rs:550-565`); every other class is the inner source's.
pub struct WithProvedEmpty<'a> {
    inner: &'a dyn LaurentSource,
    empty: Vec<(Vec<String>, DataForm)>,
    order: u32,
}

impl<'a> WithProvedEmpty<'a> {
    /// The wrapper of `inner` with the classes `empty` (class leg order) stamped by `stamp`. If the inner source holds
    /// classes, its form must be of the stamp's kind and option (zero data of the run's form, never another).
    ///
    /// # Errors
    ///
    /// `MixedForms` (the inner source's form is not the stamp's); a class's ghost number (`Layer`).
    pub fn new(
        model: &Model,
        inner: &'a dyn LaurentSource,
        empty: &[Vec<String>],
        order: u32,
        stamp: EmptyStamp,
    ) -> Res<Self> {
        if !inner.classes().is_empty() {
            let f = inner.form().map_err(|e| layer("the proved-empty wrapper, the records' form", e))?;
            let agree = match (stamp, f) {
                (EmptyStamp::Tagged, DataForm::Tagged) => true,
                (EmptyStamp::Direct { option, .. }, DataForm::Direct { option: o, .. }) => o == option,
                _ => false,
            };
            if !agree {
                return Err(E::MixedForms(format!(
                    "the proved-empty classes are stamped {stamp:?}; the records are {} (zero data of the run's form only; refused)",
                    f.describe()
                )));
            }
        }
        let mut stamped = Vec::with_capacity(empty.len());
        for c in empty {
            let form = match stamp {
                EmptyStamp::Tagged => DataForm::Tagged,
                EmptyStamp::Direct { option, ghost_one } => {
                    let g = crate::matching::ghost_number(model, c)
                        .map_err(|e| layer(&format!("the proved-empty class {}", c.join(" ")), e))?;
                    proved_empty_form(option, g, ghost_one)
                }
            };
            stamped.push((c.clone(), form));
        }
        Ok(Self {
            inner,
            empty: stamped,
            order,
        })
    }

    /// The form of the proved-empty class `class` (`None`: not one of them).
    #[must_use]
    pub fn empty_form(&self, class: &[String]) -> Option<DataForm> {
        self.empty.iter().find(|(c, _)| c.as_slice() == class).map(|(_, f)| *f)
    }
}

impl LaurentSource for WithProvedEmpty<'_> {
    fn has_key_text(&self) -> bool {
        self.inner.has_key_text()
    }

    fn form(&self) -> Result<DataForm, MatchingError> {
        self.inner.form()
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut v = self.inner.classes();
        v.extend(self.empty.iter().map(|(c, _)| c.clone()));
        v
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        if let Some(form) = self.empty_form(class) {
            // the class has no graph: its sum, constant included, is zero by the proof re-run at admission
            return Ok(ParametricLaurent::zero_of(form, self.order, fp.field().clone(), samples.n()));
        }
        self.inner.laurent(class, fp, names, samples)
    }
}

// ------------------------------------------------------------------------------- the declared ghost-one space

fn missing(what: &str) -> E {
    E::RunEvidenceMissing(format!(
        "the verdict's direct_run_evidence carries no {what} (missing evidence is refused even where a count would be zero; refused)"
    ))
}

/// The run's ghost-one space as its VERIFIED declaration states it. The declaration (`ghost_one_external_space`)
/// must be present and readable (`RunEvidenceMissing`). It must equal the ghost-one records' space when there are
/// any (`MixedExternalSpace`, naming the carrier it was read through). A physical-only declaration is read like a
/// full one: its carrier is lifted on `direct-ext4-carrier`, and every guard of the forms stays.
///
/// # Errors
///
/// The names above.
pub(crate) fn declared_space(
    ev: &DirectRunEvidence,
    records_ghost_one: Option<ExternalSpace>,
    carrier: Carrier,
) -> Res<ExternalSpace> {
    let declared = ev
        .ghost_one_external_space
        .as_ref()
        .ok_or_else(|| missing("run-level ghost-one external_space declaration"))?;
    let declared = ExternalSpace::from_json(&json!(declared)).map_err(|e| {
        E::RunEvidenceMissing(format!("the run-level ghost-one external_space declaration is not readable: {e}"))
    })?;
    if let Some(r) = records_ghost_one
        && r != declared
    {
        return Err(E::MixedExternalSpace(format!(
            "the run declares the ghost-one space {}; its ghost-one records state {} (read through {}; refused)",
            declared.as_str(),
            r.as_str(),
            carrier.as_str()
        )));
    }
    Ok(declared)
}

/// [`declared_space`] for a diagnostic reading records through the reader: EVERY ghost-one record's space (a record
/// stating none: `ExternalSpaceUnattested`) against the declaration.
///
/// # Errors
///
/// As [`declared_space`]; `ExternalSpaceUnattested`.
pub(crate) fn read_ghost_one_space(
    ev: &DirectRunEvidence,
    records_ghost_one: &[(Vec<String>, Option<ExternalSpace>)],
) -> Res<ExternalSpace> {
    let unattested: Vec<String> =
        records_ghost_one.iter().filter(|(_, s)| s.is_none()).map(|(c, _)| c.join(" ")).collect();
    if !unattested.is_empty() {
        return Err(E::ExternalSpaceUnattested(format!(
            "direct ghost-one class records stating no {}: {unattested:?} (every direct record states its space; refused)",
            crate::direct::EXTERNAL_SPACE_FIELD
        )));
    }
    let mut declared = declared_space(ev, None, Carrier::Reader)?;
    for (_, s) in records_ghost_one {
        declared = declared_space(ev, *s, Carrier::Reader)?;
    }
    Ok(declared)
}

// ---------------------------------------------------------------------------------------------- the subset fits

/// The fits of a diagnostic on a NAMED subset of the classes, in the data's own form.
#[derive(Clone, Debug)]
pub struct SubsetFits {
    /// The data's form (kept).
    pub form: DataForm,
    /// Per ghost number the fits (each [`LocalMatch`] marked by the subset).
    pub fits: [BTreeMap<ClassKey, LocalMatch>; 2],
    /// Per ghost number the named classes.
    pub classes: [Vec<Vec<String>>; 2],
}

/// The fits on the named classes `classes` (per ghost number), marked by `reason`, in the data's own form. Tagged data
/// are fitted as the tagged step fits them (`order_loop::fit_order`, target = the order). Direct data are fitted as the
/// closing's step 6 fits them: keys `(0, k)` and `(0, 0)`, ghost zero on the full all-order basis, ghost one on
/// [`fit_basis`]'s columns for the run's ghost-one space `space`.
///
/// # Errors
///
/// The data's form and the fits' refusals (`Layer`).
pub fn subset_fit(
    ctx: &OrderContext,
    data: &dyn ClassData,
    classes: [&[Vec<String>]; 2],
    reason: &str,
    space: ExternalSpace,
) -> Res<SubsetFits> {
    let l = ctx.order;
    let form = data.form().map_err(|e| layer(&format!("order {l}, the diagnostic's data form"), e))?;
    let sel = [ClassSelection::subset(classes[0], reason), ClassSelection::subset(classes[1], reason)];
    let opts = FitOptions::default();
    let fits = if form.is_direct() {
        let keys = [pole_keys(l), ghost_one_keys(l)];
        let mut out: [BTreeMap<ClassKey, LocalMatch>; 2] = [BTreeMap::new(), BTreeMap::new()];
        for (g, slot) in out.iter_mut().enumerate() {
            let ghost = i32::from(g == 1);
            let basis = fit_basis(ctx, ghost, space)?;
            *slot = crate::tree_side::fit_keys_with_basis(ctx, data, ghost, &keys[g], &sel[g], basis, &opts)
                .map_err(|e| layer(&format!("order {l}, the diagnostic's ghost-{ghost} fits on named classes"), e))?;
        }
        out
    } else {
        crate::order_loop::fit_order(ctx, data, [&sel[0], &sel[1]], l, &opts)
            .map_err(|e| layer(&format!("order {l}, the diagnostic's tagged fits on named classes"), e))?
    };
    Ok(SubsetFits {
        form,
        fits,
        classes: [classes[0].to_vec(), classes[1].to_vec()],
    })
}

/// What a diagnostic reads off its subset fits.
#[derive(Clone, Debug)]
pub struct SubsetReadouts {
    /// The form of the fits (kept).
    pub form: DataForm,
    /// `deltaS^(l)[j]`, `j = 1..=l` (no loop factor).
    pub singular: BTreeMap<u32, LocalFunctional>,
    /// Per ghost number every channel of the fits (the caller decides on a named one).
    pub channels: [FunctionalChannels; 2],
    /// Per ghost number the classes read (canonical).
    pub classes: [Vec<Vec<String>>; 2],
    /// Per ghost number the subset marks (`key (r, k): reason`).
    pub marks: [Vec<String>; 2],
}

/// The readouts of [`subset_fit`]'s fits, with their marks, through the one glue (`tree_side::channels(..,
/// Subsets::Read)`). `deltaS^(l)` is read as the closing's step 7 reads it on direct data (`-c0[0, j]` on the rational
/// channel: `MissingPoleFit`, `NamedConstantInPole`), and as the tagged step reads it on tagged data
/// (`order_loop::singular_readout`).
///
/// # Errors
///
/// The names above; the glue's and the readout's refusals (`Layer`).
pub fn subset_readouts(ctx: &OrderContext, fits: &SubsetFits) -> Res<SubsetReadouts> {
    let l = ctx.order;
    let mut channels: [FunctionalChannels; 2] = [BTreeMap::new(), BTreeMap::new()];
    let mut classes: [Vec<Vec<String>>; 2] = [Vec::new(), Vec::new()];
    let mut marks: [Vec<String>; 2] = [Vec::new(), Vec::new()];
    for g in 0..2 {
        let (ch, cl, mk) = crate::tree_side::channels(ctx, &fits.fits[g], fits.form, Subsets::Read)
            .map_err(|e| layer(&format!("order {l}, the diagnostic's ghost-{g} channels"), e))?;
        channels[g] = ch;
        classes[g] = cl;
        marks[g] = mk;
    }
    let singular = if fits.form.is_direct() {
        let absent: Vec<String> = pole_keys(l)
            .iter()
            .filter(|k| !fits.fits[0].contains_key(k))
            .map(|(r, k)| format!("({r}, {k})"))
            .collect();
        if !absent.is_empty() {
            return Err(E::MissingPoleFit(format!(
                "order {l}, ghost number 0, the diagnostic: no fit of the keys {absent:?} (refused, never zero)"
            )));
        }
        let poles: FunctionalChannels = channels[0]
            .iter()
            .map(|(name, per)| {
                (name.clone(), per.iter().filter(|(k, _)| k.0 == 0 && k.1 >= 1).map(|(k, f)| (*k, f.clone())).collect())
            })
            .collect();
        let c0 = crate::order_loop::rational_channel_typed(&poles, &format!("order {l}, the diagnostic, a pole key"))
            .map_err(|n| E::NamedConstantInPole(n.text))?;
        let mut out = BTreeMap::new();
        for j in 1..=l {
            let c = c0.get(&(0, j)).cloned().unwrap_or_default();
            let d = c
                .density()
                .scale(ctx.model.fields(), &Atom::num(-1))
                .map_err(|e| layer(&format!("order {l}, the diagnostic, deltaS^({l}) at eps^-{j}"), e))?;
            out.insert(
                j,
                LocalFunctional::integrate(d)
                    .map_err(|e| layer(&format!("order {l}, the diagnostic, deltaS^({l}) at eps^-{j}"), e))?,
            );
        }
        out
    } else {
        crate::order_loop::singular_readout(ctx, &fits.fits[0])
            .map_err(|e| layer(&format!("order {l}, the diagnostic's tagged singular readout"), e))?
    };
    Ok(SubsetReadouts {
        form: fits.form,
        singular,
        channels,
        classes,
        marks,
    })
}

#[cfg(test)]
mod tests;
