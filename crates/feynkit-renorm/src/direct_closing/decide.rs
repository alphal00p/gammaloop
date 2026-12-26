//! The module's ONE decider seam and its ledger of obligations.
//!
//! Every per-class zero decision of the module goes through [`Decider::decide_one`] (or its per-class wrapper
//! [`Decider::decide_by_class`]). The OBLIGATION (its `certificate::Identity`) is formed by the module from the
//! pre-decision operand BEFORE the call, with the operand's digest for the replay; an operand without a class (a
//! syntactically zero functional) makes no obligation and is counted ([`Ledger::empty`]).
//!
//! The decision is `orders::zero_in_check_certified`: `orders::zero_in_check`'s decision (both deciders must agree; a
//! one-decider outcome refuses), RECORDED by the one writer under the module's identity with the outcome of every
//! field, the declared producers' fields and the operand (whose digest is [`operand_digest`]). The consumer's gate
//! verifies those records against the obligations of the [`Ledger`]; the module never writes a record on a decider's
//! behalf.

use std::collections::BTreeMap;

use serde_json::{Value, json};
use symbolica::atom::AtomCore;

use super::{Res, layer};
use crate::certificate::{Boundary, Identity};
use crate::functional::LocalFunctional;
use crate::spec::Model;

/// The scope string of an admission's records (ONE scope per admitted lower store).
#[must_use]
pub fn producer_scope_admission(lower_store_sha256: &str) -> String {
    format!("direct_closing/admission/{lower_store_sha256}")
}

/// What one decision decides, without its class (the obligation's coordinates).
#[derive(Clone, Debug)]
pub(crate) struct Ask {
    pub boundary: Boundary,
    pub stage: String,
    pub check: String,
    pub key: String,
    pub power: Option<i64>,
}

impl Ask {
    pub(crate) fn new(boundary: Boundary, stage: &str, check: &str, key: &str, power: Option<i64>) -> Self {
        Self {
            boundary,
            stage: stage.to_owned(),
            check: check.to_owned(),
            key: key.to_owned(),
            power,
        }
    }
}

/// The obligations the module computed from its bound pre-decision inputs, in the order they were formed, with the
/// operand digest of each (the replay), the structurally empty operands counted per stage, and the outcomes counted.
#[derive(Clone, Debug, Default)]
pub struct Ledger {
    pub(crate) obligations: Vec<Identity>,
    pub(crate) operands: BTreeMap<Identity, String>,
    pub(crate) empty: BTreeMap<String, usize>,
    pub(crate) outcomes: BTreeMap<String, (usize, usize)>,
    pub(crate) kept: Vec<Identity>,
    occurrences: BTreeMap<Identity, u32>,
}

impl Ledger {
    /// The obligations, in order.
    #[must_use]
    pub fn obligations(&self) -> &[Identity] {
        &self.obligations
    }

    /// The candidates kept in the result (discard boundaries).
    #[must_use]
    pub fn kept(&self) -> &[Identity] {
        &self.kept
    }

    /// The operand digest the module computed for an obligation (the replay of `certificate::verify`).
    #[must_use]
    pub fn operand(&self, identity: &Identity) -> Option<&String> {
        self.operands.get(identity)
    }

    /// The identity with its occurrence (the repetition of the same coordinates).
    pub(crate) fn identity(&mut self, mut id: Identity) -> Identity {
        id.occurrence = 0;
        let n = self.occurrences.entry(id.clone()).or_insert(0);
        id.occurrence = *n;
        *n += 1;
        id
    }

    /// A structurally empty operand of `stage` (no class to decide): counted, no obligation.
    pub(crate) fn count_empty(&mut self, stage: &str) {
        *self.empty.entry(stage.to_owned()).or_insert(0) += 1;
    }

    /// The report: obligations per stage, outcomes, structurally empty operands per stage.
    #[must_use]
    pub fn report(&self) -> Value {
        let mut per: BTreeMap<String, usize> = BTreeMap::new();
        for o in &self.obligations {
            *per.entry(format!("{} / {}", o.boundary.name(), o.stage)).or_insert(0) += 1;
        }
        json!({
            "obligations": self.obligations.len(),
            "by_boundary_and_stage": per,
            "outcomes_zero_nonzero_by_stage": self.outcomes.iter().map(|(k, (z, n))| (k.clone(), json!([z, n]))).collect::<BTreeMap<_, _>>(),
            "empty_operands_by_stage": self.empty,
            "note": "an operand without a class (syntactically zero) makes no obligation and no record; it is counted here",
        })
    }
}

/// The sha256 of an operand's canonical text (the digest a record's operand carries).
#[must_use]
pub fn operand_digest(f: &LocalFunctional) -> String {
    crate::certificate::sha256_hex(f.density().expression().to_canonical_string().as_bytes())
}

/// The decider of one scope.
pub(crate) struct Decider<'m> {
    model: &'m Model,
    scope: String,
    pub ledger: Ledger,
    /// THE step's prune list: the certified prunes of steps 8 and 13, merged by input
    /// ([`super::prunes::collected`]).
    pub prunes: super::prunes::PruneList,
}

impl<'m> Decider<'m> {
    pub(crate) fn new(model: &'m Model, scope: &str) -> Self {
        Self {
            model,
            scope: scope.to_owned(),
            ledger: Ledger::default(),
            prunes: super::prunes::PruneList::default(),
        }
    }

    /// The obligation of `ask` on `class` for the operand `f`, formed BEFORE the decision with the operand's digest for
    /// the replay; the decision is another component's, which records it under this identity (the solve's emitter).
    /// Returns the identity.
    pub(crate) fn oblige(&mut self, ask: &Ask, class: &[String], f: &LocalFunctional) -> Identity {
        let mut id = Identity::new(ask.boundary, &self.scope, &ask.stage, &ask.check, class);
        id.key.clone_from(&ask.key);
        id.power = ask.power;
        let id = self.ledger.identity(id);
        self.ledger.obligations.push(id.clone());
        self.ledger.operands.insert(id.clone(), operand_digest(f));
        id
    }

    /// The obligation of `ask` on `class` for the operand `f`, then THE decision: `Ok(true)` for zero.
    pub(crate) fn decide_one(
        &mut self,
        ask: &Ask,
        class: &[String],
        f: &LocalFunctional,
        what: &str,
    ) -> Res<bool> {
        let id = self.oblige(ask, class, f);
        let zero = zero_decision(self.model, f, &id, what)?;
        let e = self.ledger.outcomes.entry(ask.stage.clone()).or_insert((0, 0));
        if zero {
            e.0 += 1;
        } else {
            e.1 += 1;
        }
        Ok(zero)
    }

    /// `f` split by class (`LocalFunctional::by_class`), each class decided ([`Decider::decide_one`]); an `f` without
    /// a class is counted as structurally empty. Returns each class with its outcome.
    pub(crate) fn decide_by_class(
        &mut self,
        ask: &Ask,
        f: &LocalFunctional,
        what: &str,
    ) -> Res<Vec<(Vec<String>, bool)>> {
        let classes = f.by_class().map_err(|e| layer(what, e))?;
        if classes.is_empty() {
            self.ledger.count_empty(&ask.stage);
            return Ok(Vec::new());
        }
        let mut out = Vec::new();
        for (class, piece) in classes {
            let zero = self.decide_one(ask, &class, &piece, &format!("{what} on {}", class.join(" ")))?;
            out.push((class, zero));
        }
        Ok(out)
    }

    /// A DISCARD decision (a boundary of kind discard, `TreeSideErasure`): `f` split by class, each class decided
    /// ([`Decider::decide_one`]); a class decided non-zero is KEPT (its identity among the ledger's kept candidates),
    /// a zero one is erased. Returns each class with its outcome and the kept part (the sum of the non-zero classes;
    /// `LocalFunctional::default()` when none is kept).
    pub(crate) fn discard_by_class(
        &mut self,
        ask: &Ask,
        f: &LocalFunctional,
        what: &str,
    ) -> Res<(Vec<(Vec<String>, bool)>, LocalFunctional)> {
        let classes = f.by_class().map_err(|e| layer(what, e))?;
        if classes.is_empty() {
            self.ledger.count_empty(&ask.stage);
            return Ok((Vec::new(), LocalFunctional::default()));
        }
        let mut out = Vec::new();
        let mut kept = crate::functional::Density::zero();
        for (class, piece) in classes {
            let zero = self.decide_one(ask, &class, &piece, &format!("{what} on {}", class.join(" ")))?;
            if !zero {
                if let Some(id) = self.ledger.obligations.last() {
                    self.ledger.kept.push(id.clone());
                }
                kept = &kept + piece.density();
            }
            out.push((class, zero));
        }
        Ok((out, LocalFunctional::integrate(kept).map_err(|e| layer(what, e))?))
    }

    /// The classes of `f` decided not zero.
    pub(crate) fn nonzero_classes(
        &mut self,
        ask: &Ask,
        f: &LocalFunctional,
        what: &str,
    ) -> Res<Vec<Vec<String>>> {
        Ok(self
            .decide_by_class(ask, f, what)?
            .into_iter()
            .filter(|(_, z)| !z)
            .map(|(c, _)| c)
            .collect())
    }
}

/// THE seam: `orders::zero_in_check_certified` under the obligation's identity.
fn zero_decision(model: &Model, f: &LocalFunctional, identity: &Identity, what: &str) -> Res<bool> {
    crate::orders::zero_in_check_certified(model, f, &[], identity.clone(), what)
        .map_err(|e| layer("the zero decision (orders::zero_in_check_certified)", e))
}

/// TEST DOUBLES ONLY (`#[cfg(test)]`). The certified prune has no double: it is the real one.
#[cfg(test)]
pub(crate) mod test_double {
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Mutex, MutexGuard, PoisonError};
    use std::thread::ThreadId;

    /// THE test guard of the process-global doubles: ONE lock for every test that turns a double on, in every test
    /// module, and on drop (a panic included) every double back off (the production behaviour). A double is turned on
    /// only by the thread holding it ([`on`] panics otherwise), so no test can leave a double on for another, under
    /// `cargo test`'s threads or nextest's processes. Re-entrant on its thread (a helper that takes it inside a test
    /// that holds it gets a no-op guard). Lock order: this guard first, then the module's `serial()`.
    static GUARD: Mutex<()> = Mutex::new(());
    static OWNER: Mutex<Option<ThreadId>> = Mutex::new(None);

    /// The held guard ([`guard`]).
    #[must_use = "the doubles are guarded only while this lives"]
    pub(crate) struct Doubles {
        lock: Option<MutexGuard<'static, ()>>,
    }

    fn owner() -> Option<ThreadId> {
        *OWNER.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn all_off() {
        for d in [&WRITER, &FIT, &SYMBOLIC, &STEP_REENTRY] {
            d.store(false, Ordering::SeqCst);
        }
    }

    /// Takes THE guard: every double off on entry and on drop.
    pub(crate) fn guard() -> Doubles {
        let me = std::thread::current().id();
        if owner() == Some(me) {
            return Doubles { lock: None };
        }
        let lock = GUARD.lock().unwrap_or_else(PoisonError::into_inner);
        all_off();
        *OWNER.lock().unwrap_or_else(PoisonError::into_inner) = Some(me);
        Doubles { lock: Some(lock) }
    }

    impl Drop for Doubles {
        fn drop(&mut self) {
            if self.lock.is_some() {
                all_off();
                *OWNER.lock().unwrap_or_else(PoisonError::into_inner) = None;
            }
        }
    }

    /// Whether every double is off (the production behaviour).
    pub(crate) fn all_are_off() -> bool {
        [&WRITER, &FIT, &SYMBOLIC, &STEP_REENTRY].iter().all(|d| !d.load(Ordering::SeqCst))
    }

    fn on(d: &AtomicBool, name: &str) {
        assert_eq!(
            owner(),
            Some(std::thread::current().id()),
            "the test double {name} is turned on outside THE test guard (decide::test_double::guard)"
        );
        d.store(true, Ordering::SeqCst);
    }

    static WRITER: AtomicBool = AtomicBool::new(false);
    static FIT: AtomicBool = AtomicBool::new(false);
    static SYMBOLIC: AtomicBool = AtomicBool::new(false);
    static STEP_REENTRY: AtomicBool = AtomicBool::new(false);

    /// THE MUTANT: the public `step` calls a public locking entry (`admit_lower`) under its own lock. Its test
    /// must fail by a timeout (the lock's re-entry detector ends the worker), never hang.
    pub(crate) fn step_reentry_on() {
        on(&STEP_REENTRY, "step_reentry");
    }

    pub(crate) fn step_reentry_is_on() -> bool {
        STEP_REENTRY.load(Ordering::SeqCst)
    }

    /// Makes `super::super::is_symbolic` answer true for this test process, so that each symbolic arm is reached
    /// through its real path (on the one-family model: most arms run as on a symbolic model, the ones still owed
    /// refuse by their `*Owed` name).
    pub(crate) fn symbolic_on() {
        on(&SYMBOLIC, "symbolic");
    }

    /// Turns it off again (the production behaviour at this base: no model is symbolic).
    pub(crate) fn symbolic_off() {
        SYMBOLIC.store(false, Ordering::SeqCst);
    }

    pub(crate) fn symbolic_is_on() -> bool {
        SYMBOLIC.load(Ordering::SeqCst)
    }

    /// Turns the double of the fit verification's emitter (`matching::verify` under the boundary
    /// `FitVerification`, owed) on for this test process.
    pub(crate) fn fit_on() {
        on(&FIT, "fit");
    }

    /// Turns it off again (the production behaviour: step 15 refuses `UnaccountedDecision`).
    pub(crate) fn fit_off() {
        FIT.store(false, Ordering::SeqCst);
    }

    /// Whether the fit verification's double is on.
    pub(crate) fn fit_is_on() -> bool {
        FIT.load(Ordering::SeqCst)
    }

    // No double of the restoring solve's emitter: the gate admits no exact or modular record for step 11's operand
    // `X_l`, which is non-zero; step 11's two obligations stay without a record, and the release refuses
    // `UnaccountedDecision` at each, in tests as in production.

    /// Turns the double of the model writer's decision certificates (the emitters) on for this test process.
    pub(crate) fn writer_on() {
        on(&WRITER, "writer");
    }

    /// Turns it off again (the production behaviour, `WriterCertificatesOwed`).
    pub(crate) fn writer_off() {
        WRITER.store(false, Ordering::SeqCst);
    }

    pub(crate) fn writer_is_on() -> bool {
        WRITER.load(Ordering::SeqCst)
    }
}
