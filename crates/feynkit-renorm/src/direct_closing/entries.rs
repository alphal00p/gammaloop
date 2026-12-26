//! C5 and C10 (c) on EVERY entry of the order-`l` store: `deltaS<j>`, `DeltaS<j>`, `a<j>`, with no
//! `checks::bstar_name` filter.
//!
//! - C5 is `tree_side::unit_channels_typed` on every slot: the declared constants by identity
//!   (`constants::check_native`, `constants::split_linear`), each admitted in the slot by THE STORE rule
//!   (`constants::admitted_in_store` on the entry's role and bookkeeping, its loop order and the key), else
//!   `NonAdmittedConstant` (model parameters, `d` and `N_g` are not named constants). No zero decision.
//! - C10 (c) is the IMAGE RULE of `antighost::RemainderImages::check_ordinary`, implemented by the module: per slot
//!   touching an `agh`, auxiliary or gauge-source class, the loop factor stripped, `d = f - shift_gauge_sources(model,
//!   kept(f))` (`kept`: the classes without an antighost or auxiliary leg), split by class, EACH class decided on the
//!   slot's exact value by the module (`Vanishes`, stage `agh_image`, must hold). An `agh` part that is not the image,
//!   or an auxiliary-leg class not decided zero, refuses `CountertermAghClass` (`deltaS<j>`, `DeltaS<j>`) or
//!   `SourceAghClass` (`a<j>`); an image is never refused. `check_ordinary` is the cross-check of the unit tests (the
//!   same verdict).

use std::collections::BTreeMap;

use serde_json::{Value, json};

use super::decide::{Ask, Decider};
use super::{DirectClosingError as E, Res, layer};
use crate::certificate::Boundary;
use crate::functional::LocalFunctional;
use crate::spec::Model;
use crate::store::{OrderStore, Role};

/// C5 on every slot of every entry. Returns the record: per entry, the slots checked and the named constants met.
///
/// # Errors
///
/// `NonAdmittedConstant` (the TYPED C5 refusal of `tree_side::unit_channels_typed`, whose text names the entry, the
/// key and the constants); the layer's other refusals (the loop factor, the density) as `Layer`.
pub(crate) fn c5(model: &Model, store: &OrderStore) -> Res<Value> {
    let mut per = BTreeMap::new();
    for e in store.entries() {
        let mut named = std::collections::BTreeSet::new();
        for (key, f) in &e.laurent {
            let what = format!("C5: {} at {key:?}", e.name);
            let slot = (e.role, e.bookkeeping, *key);
            let channels = crate::tree_side::unit_channels_typed(model, f, e.loop_order, slot, &what).map_err(|x| match x {
                crate::tree_side::UnitChannelsRefusal::NotAdmitted(b) => E::NonAdmittedConstant(format!("{b} (refused)")),
                crate::tree_side::UnitChannelsRefusal::Layer(b) => layer(&what, b),
            })?;
            // the channel names from the split (identity, not prefix): every channel but the rational part
            named.extend(channels.into_keys().filter(|c| c != crate::constants::RATIONAL));
        }
        per.insert(e.name.clone(), json!({"slots": e.laurent.len(), "named_constants": named}));
    }
    Ok(json!({"check": "C5", "entries": per}))
}

/// C10 (c) on every slot of every entry, under `dec`. Returns the record: slots touching an `agh`, auxiliary or
/// gauge-source class, classes decided, structurally empty differences, slots touching none.
///
/// # Errors
///
/// `CountertermAghClass`, `SourceAghClass`; the layers' and the decider's.
pub(crate) fn c10c(model: &Model, dec: &mut Decider<'_>, store: &OrderStore) -> Res<Value> {
    let fields = model.fields();
    let sources = crate::antighost::gauge_sources(model);
    let (mut touched, mut untouched, mut decided_classes, mut zero_slots) = (0usize, 0usize, 0usize, 0usize);
    for e in store.entries() {
        for (key, f) in &e.laurent {
            if f.is_zero() {
                zero_slots += 1;
                continue;
            }
            let what = format!("C10 (c): {} at {key:?}", e.name);
            let classes = f.leg_classes(fields).map_err(|x| layer(&what, x))?;
            let touches = classes.iter().any(|c| {
                let v: Vec<&str> = c.iter().map(String::as_str).collect();
                crate::antighost::excluded(fields, &v) || c.iter().any(|x| sources.contains(x))
            });
            if !touches {
                untouched += 1;
                continue;
            }
            touched += 1;
            let g = crate::brst::without_loop_factor(fields, f, e.loop_order).map_err(|x| layer(&what, x))?;
            let kept = crate::antighost::restrict(fields, &g, |c| !crate::antighost::excluded(fields, c))
                .map_err(|x| layer(&what, x))?;
            let image = crate::store::shift_gauge_sources(model, &kept).map_err(|x| layer(&what, x))?;
            let d = LocalFunctional::integrate(g.density() - image.density()).map_err(|x| layer(&what, x))?;
            let ask = Ask::new(
                Boundary::Vanishes,
                "agh_image",
                &format!("C10 (c) {}", e.name),
                &format!("({}, {})", key.0, key.1),
                Some(i64::from(key.1)),
            );
            let decided = dec.decide_by_class(&ask, &d, &format!("{what}: f minus the src_A -> src_A + d agh image of its other classes"))?;
            decided_classes += decided.len();
            let bad: Vec<String> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c.join(" ")).collect();
            if !bad.is_empty() {
                let text = format!(
                    "{} at {key:?}: the classes {bad:?} are not the src_A -> src_A + d agh image of its other classes (an antighost part that is not that image, or an auxiliary-leg class not zero; GENERAL_BOOKKEEPING 2.2; refused)",
                    e.name
                );
                return Err(if e.role == Role::Breaking { E::SourceAghClass(text) } else { E::CountertermAghClass(text) });
            }
        }
    }
    Ok(json!({"check": "C10 (c)", "slots_touching_agh_auxiliary_or_gauge_source": touched, "classes_decided": decided_classes,
        "slots_touching_none": untouched, "zero_slots": zero_slots}))
}

#[cfg(test)]
mod tests;
