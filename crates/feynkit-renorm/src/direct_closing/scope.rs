//! The direct step under a STAGE SCOPE (the one filter [`crate::group_plan::StageScope`]): which classes of the run
//! the closing reads, fits, solves on and decides on.
//!
//! - `full` is today's step, unchanged: every class, [`ClassSelection::Enumeration`], no restriction of any operand,
//!   no row scope on the context, no stamp in the store.
//! - A restricted scope (`no_stage5`, `stages_1_2`): the classes are the plan's rows the scope admits (fields sorted,
//!   [`ScopedClasses`]). Ghost zero is stage 1, checked to be exactly the verified ghost-zero enumeration
//!   ([`StepScope::check_stage_one`]), so it stays on the enumeration in every scope; ghost one is fitted on a NAMED
//!   subset whose reason is the scope's ([`StepScope::selection`]), and step 7 reads it only with exactly that mark
//!   ([`StepScope::check_marks`], `StageScopeFitMismatch`). `X_l`, C2, the residual and the source projection lose
//!   their parts on the classes the scope drops ([`StepScope::restrict`]); the solve's rows and its verification lose
//!   the same classes (`OrderContext::scope_ghost_one_rows`). A class with no plan row is fed by no record, but
//!   through the fitted elements that reach it: it is kept as under `full` iff every fit element reaching it is
//!   retained by the subset fit, else dropped like an excluded stage's class, named with the unretained elements
//!   ([`StepScope::settle_planless`]). D-4 (the Wess-Zumino image of `X_l`, which needs `X_l` on every ghost-one
//!   class) is not performed in the step, no credit.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};

use super::{DirectClosingError as E, Res, layer};
use crate::functional::LocalFunctional;
use crate::group_plan::{STAGE_SCOPE_FIELD, ScopedClasses, StageScope};
use crate::group_plan::plan3::Plan3;
use crate::matching::OrderContext;
use crate::direct::ExternalSpace;
use crate::orders::ClassSelection;

/// The status text of D-4 in a step under a restricted scope (not performed, no credit; the post-solve stage-4 check
/// is the ghost-one residual, never D-4).
pub const D4_NOT_RUN_IN_SCOPE: &str = "not performed, no credit: D-4 is the ghost-two Wess-Zumino image b P X_l over the full \
    input, and a restricted stage scope's X_l lacks the classes the scope drops; the ghost-one residual b DeltaS + X = 0 is \
    decided on the scope's classes, and on stage 4 by the post-solve check (direct-stage4-check) under stages_1_2, which \
    is not D-4";

/// The provenance field of a restricted step's store naming the classes with no plan row its scope drops, each with
/// the fit elements the subset fit does not retain that reach it (written only when there is one).
pub const PLANLESS_DROPPED_FIELD: &str = "stage_scope_planless_dropped";

/// A class with no plan row as a subset fit reaches it ([`StepScope::settle_planless`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PlanlessReach {
    /// The number of fit elements reaching it.
    pub reaching: usize,
    /// The names of those the subset fit does not retain (sorted; empty: the class is kept as under `full`).
    pub unretained: Vec<String>,
}

/// The stage scope of one direct step: the scope and its classes of the run's plan.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StepScope {
    /// The scope.
    pub scope: StageScope,
    /// The plan's classes it keeps and drops.
    pub classes: ScopedClasses,
    /// The classes with no plan row a subset fit's elements reach ([`StepScope::settle_planless`]), each with its
    /// reach; the scope drops those with an unretained element. Empty under `full`.
    pub planless: BTreeMap<Vec<String>, PlanlessReach>,
}

/// Maps a refusal text of [`StageScope`] (`UnknownStageScope: ...`, `UnlistedStageInScope: ...`) to its variant.
pub(crate) fn scope_refusal(text: String) -> E {
    if text.contains("UnlistedStageInScope") {
        E::UnlistedStageInScope(text)
    } else {
        E::UnknownStageScope(text)
    }
}

impl StepScope {
    /// The `full` scope: every class (today's step).
    #[must_use]
    pub fn full() -> Self {
        Self { scope: StageScope::Full, classes: ScopedClasses::default(), planless: BTreeMap::new() }
    }

    /// The step's scope on the run's plan.
    ///
    /// # Errors
    ///
    /// `UnlistedStageInScope`, `UnknownStageScope` (every row named).
    pub fn of_plan(scope: StageScope, plan: &Plan3) -> Res<Self> {
        let classes = scope.split_plan(plan).map_err(scope_refusal)?;
        Ok(Self { scope, classes, planless: BTreeMap::new() })
    }

    /// The same plan's rows under another scope: split again from `stage_of`, which holds EVERY row of the plan
    /// (no row is cut from the plan itself), by [`StageScope::admits`]; nothing settled yet
    /// ([`StepScope::settle_planless`]).
    ///
    /// # Errors
    ///
    /// `UnlistedStageInScope`, `UnknownStageScope` (every row named).
    pub(crate) fn rescoped(&self, scope: StageScope) -> Res<Self> {
        let mut classes = ScopedClasses { stage_of: self.classes.stage_of.clone(), ..ScopedClasses::default() };
        let mut bad = Vec::new();
        for (c, s) in &self.classes.stage_of {
            // as `StageScope::split_plan` reads the row: `""` is a row without a stage
            match scope.admits((!s.is_empty()).then_some(s.as_str())) {
                Ok(true) => {
                    classes.kept.insert(c.clone());
                }
                Ok(false) => {
                    classes.dropped.insert(c.clone(), s.clone());
                }
                Err(e) => bad.push(format!("{}: {e}", c.join(" "))),
            }
        }
        if bad.is_empty() {
            Ok(Self { scope, classes, planless: BTreeMap::new() })
        } else {
            Err(scope_refusal(bad.join("; ")))
        }
    }

    /// Whether the scope is restricted.
    #[must_use]
    pub fn is_restricted(&self) -> bool {
        self.scope.is_restricted()
    }

    /// Whether the class (any leg order) is read under this scope: every class under `full`.
    #[must_use]
    pub fn keeps(&self, class: &[String]) -> bool {
        !self.is_restricted() || self.classes.keeps(class)
    }

    /// Under a restricted scope, stage 1 is EXACTLY the verified ghost-zero enumeration, proved-empty rows included.
    /// `ghost_zero` is the model's ghost-zero fit classes, matched one to one with the plan's rows by
    /// `order_l::plan_rows` before this check: the row of every one of them is of stage `1`, and no other row is. A
    /// ghost-zero row with another VALID label (`5`, say) would leave both reductions, and a column confined to it with
    /// it, while the two restricted solves still agreed. The split of ghost one into 2a-2c, 4 and 5 stays an input.
    /// Nothing under `full`.
    ///
    /// # Errors
    ///
    /// `StageOneNotGhostZero`, every row named at once.
    pub fn check_stage_one(&self, ghost_zero: &[Vec<String>]) -> Res<()> {
        if !self.is_restricted() {
            return Ok(());
        }
        let zero: BTreeSet<Vec<String>> = ghost_zero.iter().cloned().map(sorted).collect();
        let mut bad = Vec::new();
        for c in &zero {
            match self.classes.stage_of.get(c).map(String::as_str) {
                Some("1") => {}
                Some(s) => bad.push(format!("the ghost-zero class {} is of stage {s:?}", c.join(" "))),
                None => bad.push(format!("the ghost-zero class {} has no plan row", c.join(" "))),
            }
        }
        for (c, s) in &self.classes.stage_of {
            if s == "1" && !zero.contains(c) {
                bad.push(format!("the class {} of stage \"1\" is not of ghost number zero", c.join(" ")));
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(E::StageOneNotGhostZero(format!(
                "under the stage scope {}, stage 1 must be exactly the verified ghost-zero enumeration: {} (refused)",
                self.scope,
                bad.join("; ")
            )))
        }
    }

    /// The class selection of a fit of ghost number `ghost`: the enumeration when the scope keeps every fit class of
    /// it (always under `full`), else the named subset of the classes it keeps, with the scope's reason. Ghost zero is
    /// never a subset ([`StepScope::check_stage_one`] keeps all of it in every scope; refused here as well).
    ///
    /// # Errors
    ///
    /// The enumeration's (`Layer`); `StageOneNotGhostZero` for a ghost-zero subset.
    pub fn selection(&self, ctx: &OrderContext, ghost: i32) -> Res<ClassSelection> {
        if !self.is_restricted() {
            return Ok(ClassSelection::Enumeration);
        }
        let all = crate::orders::fit_classes(ctx, ghost)
            .map_err(|e| layer(&format!("the ghost-number-{ghost} fit classes"), e))?;
        if all.iter().all(|c| self.keeps(c)) {
            return Ok(ClassSelection::Enumeration);
        }
        if ghost == 0 {
            return Err(E::StageOneNotGhostZero(format!(
                "the stage scope {} would fit ghost zero on a subset (refused)",
                self.scope
            )));
        }
        let kept: Vec<Vec<String>> = all.into_iter().filter(|c| self.keeps(c)).collect();
        Ok(ClassSelection::subset(&kept, &self.scope.reason()))
    }

    /// Step 7's admission of the subset marks of a ghost number's fits: under `full`, or on the enumeration, none;
    /// under a restricted scope with a subset selection, exactly the scope's mark on every key.
    ///
    /// # Errors
    ///
    /// `StageScopeFitMismatch` naming the marks.
    pub fn check_marks(&self, selection: &ClassSelection, keys: usize, marks: &[String], ghost: i32) -> Res<()> {
        let want = selection.record();
        let ok = match &want {
            None => marks.is_empty(),
            Some(rec) => marks.len() == keys && marks.iter().all(|m| m.ends_with(&format!(": {rec}"))),
        };
        if ok {
            Ok(())
        } else {
            Err(E::StageScopeFitMismatch(format!(
                "ghost number {ghost}: the fits carry the subset marks {marks:?}; the stage scope {} admits {} (refused)",
                self.scope,
                want.map_or_else(|| "none".to_owned(), |r| format!("exactly {r:?} on each of {keys} keys"))
            )))
        }
    }

    /// Settles the classes with no plan row. No record of the run feeds one (every fit class has its plan row,
    /// `NotInPlan`), but the fitted elements reach it: under a subset fit an element reaching no class of the subset
    /// is not in the fit (`tree_side::fit_keys_with_basis`), and the fit is unique (`matching`'s kernel refusal), so
    /// every retained coefficient is the full fit's. A class with no plan row is therefore kept as under `full` iff
    /// every fit element reaching it is retained; otherwise it is dropped like an excluded stage's class, named with
    /// the unretained elements. On [`super::close::fit_basis`]'s elements in the run's declared ghost-one space;
    /// nothing under `full` or on a ghost number fitted on the enumeration.
    ///
    /// # Errors
    ///
    /// The fit classes' and the basis' refusals (`Layer`).
    pub fn settle_planless(&mut self, ctx: &OrderContext, space: ExternalSpace) -> Res<()> {
        self.planless.clear();
        if !self.is_restricted() {
            return Ok(());
        }
        for ghost in 0..2 {
            let ClassSelection::Subset { classes, .. } = self.selection(ctx, ghost)? else {
                continue;
            };
            let subset: BTreeSet<Vec<String>> = classes.into_iter().map(sorted).collect();
            // an element reaches the classes it is declared on AND those its functional has a part on: a basis
            // element declared on a source class carries its antighost part on the antighost class (no plan row)
            let what = format!("the ghost-number-{ghost} fit elements' classes");
            let els: Vec<ElementReach> = super::close::fit_basis(ctx, ghost, space)?
                .into_iter()
                .map(|e| {
                    let support = e.functional.by_class().map_err(|x| layer(&what, x))?.into_keys().collect();
                    Ok(ElementReach { name: e.name, declared: e.classes, support })
                })
                .collect::<Res<_>>()?;
            for (c, r) in planless_reach(&self.classes, &subset, &els) {
                let e = self.planless.entry(c).or_default();
                e.reaching += r.reaching;
                let mut names: BTreeSet<String> = e.unretained.drain(..).collect();
                names.extend(r.unretained);
                e.unretained = names.into_iter().collect();
            }
        }
        Ok(())
    }

    /// The classes with no plan row the scope drops, with their unretained elements.
    pub fn planless_dropped(&self) -> impl Iterator<Item = (&Vec<String>, &PlanlessReach)> {
        self.planless.iter().filter(|(_, r)| !r.unretained.is_empty())
    }

    /// Whether the scope drops the class (fields sorted): a plan row of a stage outside it, or a class with no plan
    /// row [`StepScope::settle_planless`] dropped. Never under `full`.
    #[must_use]
    pub fn drops(&self, class: &[String]) -> bool {
        self.is_restricted()
            && (self.classes.dropped.contains_key(class)
                || self.planless.get(class).is_some_and(|r| !r.unretained.is_empty()))
    }

    /// Every class the scope drops (fields sorted): the solve's rows and verification lose them.
    #[must_use]
    pub fn dropped_classes(&self) -> BTreeSet<Vec<String>> {
        self.classes.dropped.keys().chain(self.planless_dropped().map(|(c, _)| c)).cloned().collect()
    }

    /// Writes the scope into a store's provenance `doc`: [`StageScope::stamp`] (nothing under `full`), and
    /// [`PLANLESS_DROPPED_FIELD`] when the scope drops a class with no plan row (so a scope that drops none writes
    /// the bytes it wrote before).
    pub fn stamp(&self, doc: &mut Value) {
        self.scope.stamp(doc);
        if self.is_restricted()
            && self.planless_dropped().next().is_some()
            && let Some(o) = doc.as_object_mut()
        {
            o.insert(PLANLESS_DROPPED_FIELD.to_owned(), self.planless_record());
        }
    }

    /// The classes with no plan row the scope drops, as `{"class": .., "unretained_elements": [..]}`.
    pub(crate) fn planless_record(&self) -> Value {
        json!(self
            .planless_dropped()
            .map(|(c, r)| json!({"class": c.join(" "), "unretained_elements": r.unretained}))
            .collect::<Vec<_>>())
    }

    /// Every class with no plan row a subset fit reaches, kept or dropped, with its reach.
    fn planless_reach_record(&self) -> Value {
        json!(self
            .planless
            .iter()
            .map(|(c, r)| json!({"class": c.join(" "), "fit_elements_reaching": r.reaching,
                "unretained_elements": r.unretained, "kept": r.unretained.is_empty()}))
            .collect::<Vec<_>>())
    }

    /// `f` restricted to the scope: its parts on the classes the scope DROPS ([`StepScope::drops`]: the plan's rows
    /// of a stage outside it, and the classes with no plan row a fit element the subset fit does not retain reaches)
    /// removed, by class; every other part kept. Under `full` `f` itself (never called there by the step).
    ///
    /// # Errors
    ///
    /// The functional layer's (`Layer`).
    pub fn restrict(&self, f: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
        if !self.is_restricted() {
            return Ok(f.clone());
        }
        let mut acc = LocalFunctional::default();
        for (class, part) in f.by_class().map_err(|e| layer(what, e))? {
            if !self.drops(&class) {
                acc = LocalFunctional::integrate(acc.density() + part.density()).map_err(|e| layer(what, e))?;
            }
        }
        Ok(acc)
    }

    /// The report's record of the scope (`full`: its label only).
    #[must_use]
    pub fn report(&self) -> Value {
        if !self.is_restricted() {
            return json!({STAGE_SCOPE_FIELD: self.scope.label(), "stages": self.scope.stages()});
        }
        let mut dropped: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
        for s in self.classes.dropped.values() {
            *dropped.entry(s.as_str()).or_default() += 1;
        }
        json!({
            STAGE_SCOPE_FIELD: self.scope.label(),
            "stages": self.scope.stages(),
            "plan_classes_kept": self.classes.kept.len(),
            "plan_classes_dropped_by_stage": dropped,
            "planless_classes_dropped": self.planless_record(),
            "planless_classes_reached": self.planless_reach_record(),
            "rule": "the plan's rows the scope admits (fields sorted); ghost one fitted on the named subset; X_l, C2, the residual and the source projection lose their parts on the classes the scope drops, and the solve's rows and verification the same classes (OrderContext::scope_ghost_one_rows); a class with no plan row is kept as under full iff every fit element reaching it is retained by the subset fit, else dropped and named with the unretained elements (planless_classes_dropped); D-4 not performed, no credit",
        })
    }
}

/// The class's fields sorted.
fn sorted(mut c: Vec<String>) -> Vec<String> {
    c.sort();
    c
}

/// A fit element as the rule on classes with no plan row reads it.
#[derive(Clone, Debug)]
pub(crate) struct ElementReach {
    /// Its name.
    pub name: String,
    /// The classes it is declared on (`Element::classes`): the subset fit's retention reads these.
    pub declared: Vec<Vec<String>>,
    /// The classes its functional has a part on (`LocalFunctional::by_class`).
    pub support: Vec<Vec<String>>,
}

/// Every class with no plan row (in neither `plan.kept` nor `plan.dropped`) an element reaches (declared on, or its
/// functional has a part on), with the number of elements reaching it and the names (sorted, once each) of those the
/// subset fit does not retain. An element is retained iff a class it is DECLARED on is in `subset` (fields sorted;
/// exactly `tree_side::fit_keys_with_basis`'s rule).
pub(crate) fn planless_reach(
    plan: &ScopedClasses,
    subset: &BTreeSet<Vec<String>>,
    elements: &[ElementReach],
) -> BTreeMap<Vec<String>, PlanlessReach> {
    let mut out: BTreeMap<Vec<String>, (usize, BTreeSet<String>)> = BTreeMap::new();
    for ElementReach { name, declared, support } in elements {
        let retained = declared.iter().any(|c| subset.contains(&sorted(c.clone())));
        let reach: BTreeSet<Vec<String>> = declared.iter().chain(support).cloned().map(sorted).collect();
        for c in reach {
            if !plan.kept.contains(&c) && !plan.dropped.contains_key(&c) {
                let e = out.entry(c).or_default();
                e.0 += 1;
                if !retained {
                    e.1.insert(name.clone());
                }
            }
        }
    }
    out.into_iter().map(|(c, (reaching, n))| (c, PlanlessReach { reaching, unretained: n.into_iter().collect() })).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spec::Model;

    fn v(x: &[&str]) -> Vec<String> {
        let mut k: Vec<String> = x.iter().map(|s| (*s).to_owned()).collect();
        k.sort();
        k
    }

    fn restricted(kept: &[&[&str]], dropped: &[(&[&str], &str)]) -> StepScope {
        let mut classes = ScopedClasses::default();
        for k in kept {
            classes.kept.insert(v(k));
        }
        for (d, s) in dropped {
            classes.dropped.insert(v(d), (*s).to_owned());
        }
        StepScope { scope: StageScope::Stages12, classes, planless: BTreeMap::new() }
    }

    const CLASS: &[&str] = &["src_gh_B", "gh_B"];

    /// The comparison: the same plan's rows split again under another scope, from EVERY row (`stage_of`), by the
    /// plan's own rule; a row without a stage refused under a restricted scope, by name.
    #[test]
    fn a_scope_rescoped_splits_every_plan_row_again() {
        let mut classes = ScopedClasses::default();
        for (c, s) in [("A", "1"), ("B", "2a"), ("C", "4"), ("D", "5")] {
            classes.stage_of.insert(v(&[c]), s.to_owned());
            if s == "5" {
                classes.dropped.insert(v(&[c]), s.to_owned());
            } else {
                classes.kept.insert(v(&[c]));
            }
        }
        let ns5 = StepScope { scope: StageScope::NoStage5, classes, planless: BTreeMap::new() };
        let narrow = ns5.rescoped(StageScope::Stages12).expect("every row of a known stage");
        assert_eq!(narrow.scope, StageScope::Stages12);
        let kept: BTreeSet<Vec<String>> = [v(&["A"]), v(&["B"])].into();
        let dropped: BTreeMap<Vec<String>, String> = [(v(&["C"]), "4".to_owned()), (v(&["D"]), "5".to_owned())].into();
        assert_eq!(narrow.classes.kept, kept);
        assert_eq!(narrow.classes.dropped, dropped);
        assert_eq!(narrow.classes.stage_of, ns5.classes.stage_of, "no row is cut from the plan itself");
        assert!(narrow.planless.is_empty(), "nothing settled yet");
        let back = narrow.rescoped(StageScope::NoStage5).expect("the same rows");
        assert_eq!(back.classes, ns5.classes);
        let mut odd = ns5.clone();
        odd.classes.stage_of.insert(v(&["E"]), String::new());
        let e = odd.rescoped(StageScope::Stages12).expect_err("a row without a stage");
        assert_eq!(e.name(), "UnlistedStageInScope", "{e}");
        assert!(e.detail().starts_with("E: "), "{e}");
    }

    /// A restricted step reads stage 1 as exactly the verified ghost-zero enumeration, proved-empty rows included. A
    /// ghost-zero row with a VALID excluded label (5) is refused by name, under both restricted scopes and whatever the
    /// label; so is a ghost-one row labelled 1. Nothing under `full`. The scope's classes are split by the plan's own
    /// rule (`StageScope::admits`).
    #[test]
    fn a_restricted_step_refuses_a_ghost_zero_row_outside_stage_one_by_name() {
        // ghost zero: `A B` (generated) and `C` (proved empty); ghost one: `D` (2a), `E` (4), `F` (5)
        let ghost_zero = [vec!["B".to_owned(), "A".to_owned()], vec!["C".to_owned()]];
        let rows = |relabel: Option<(&[&str], &str)>| -> Vec<(Vec<String>, String)> {
            let base: [(&[&str], &str); 5] =
                [(&["A", "B"][..], "1"), (&["C"][..], "1"), (&["D"][..], "2a"), (&["E"][..], "4"), (&["F"][..], "5")];
            base.iter()
                .map(|(c, s)| {
                    let s = relabel.filter(|(r, _)| r == c).map_or(*s, |(_, t)| t);
                    (v(c), s.to_owned())
                })
                .collect()
        };
        let staged = |scope: StageScope, rows: &[(Vec<String>, String)]| {
            let mut classes = ScopedClasses::default();
            for (c, s) in rows {
                classes.stage_of.insert(c.clone(), s.clone());
                if scope.admits(Some(s.as_str())).expect("a known stage") {
                    classes.kept.insert(c.clone());
                } else {
                    classes.dropped.insert(c.clone(), s.clone());
                }
            }
            StepScope { scope, classes, planless: BTreeMap::new() }
        };
        // (relabelled row, the refusal's words; `None`: admitted)
        let cases: [(Option<(&[&str], &str)>, Option<&str>); 5] = [
            (None, None),
            (Some((&["A", "B"][..], "5")), Some("the ghost-zero class A B is of stage \"5\"")),
            (Some((&["A", "B"][..], "2a")), Some("the ghost-zero class A B is of stage \"2a\"")),
            (Some((&["C"][..], "4")), Some("the ghost-zero class C is of stage \"4\"")),
            (Some((&["D"][..], "1")), Some("the class D of stage \"1\" is not of ghost number zero")),
        ];
        for scope in [StageScope::Stages12, StageScope::NoStage5] {
            for (relabel, want) in cases {
                let got = staged(scope, &rows(relabel)).check_stage_one(&ghost_zero);
                match want {
                    None => got.expect("stage 1 is the ghost-zero enumeration"),
                    Some(words) => {
                        let e = got.expect_err("refused");
                        assert_eq!(e.name(), "StageOneNotGhostZero", "{scope}: {relabel:?}");
                        assert!(e.detail().contains(words), "{scope}: {relabel:?}: {}", e.detail());
                    }
                }
            }
        }
        // a ghost-zero class without its row (`order_l::plan_rows` refuses it first): named too
        let mut s = staged(StageScope::Stages12, &rows(None));
        s.classes.stage_of.remove(&v(&["C"]));
        assert!(s.check_stage_one(&ghost_zero).unwrap_err().detail().contains("the ghost-zero class C has no plan row"));
        // `full`: today's step, nothing checked
        let mut f = StepScope::full();
        f.classes = staged(StageScope::Full, &rows(Some((&["A", "B"][..], "5")))).classes;
        f.check_stage_one(&ghost_zero).expect("nothing under full");
    }

    #[test]
    fn full_keeps_every_class_and_admits_no_subset_mark() {
        let f = StepScope::full();
        assert!(!f.is_restricted() && f.keeps(&v(&["X", "Y"])));
        let e = ClassSelection::Enumeration;
        f.check_marks(&e, 3, &[], 0).expect("no mark on the enumeration");
        let err = f.check_marks(&e, 1, &["k: subset of 1 classes: other".into()], 1).unwrap_err();
        assert_eq!(err.name(), "StageScopeFitMismatch");
    }

    #[test]
    fn a_restricted_fit_is_read_only_with_exactly_the_scopes_mark_on_every_key() {
        let s = restricted(&[CLASS], &[]);
        assert!(s.keeps(&["gh_B".to_owned(), "src_gh_B".to_owned()]) && s.keeps(&["src_gh_B".to_owned(), "gh_B".to_owned()]));
        let sel = ClassSelection::subset(&[v(CLASS)], &s.scope.reason());
        let rec = sel.record().expect("a subset's record");
        let good = vec![format!("key (0, 0): {rec}"), format!("key (0, -1): {rec}")];
        s.check_marks(&sel, 2, &good, 1).expect("the scope's mark on every key");
        // PLANTED: a key without the mark, another reason, no mark at all
        assert_eq!(s.check_marks(&sel, 3, &good, 1).unwrap_err().name(), "StageScopeFitMismatch");
        let other = vec!["key (0, 0): subset of 1 classes: another reason".to_owned(); 2];
        assert_eq!(s.check_marks(&sel, 2, &other, 1).unwrap_err().name(), "StageScopeFitMismatch");
        assert_eq!(s.check_marks(&sel, 2, &[], 1).unwrap_err().name(), "StageScopeFitMismatch");
    }

    #[test]
    fn restrict_removes_only_the_classes_the_scope_drops() {
        let m = Model::builtin("sm_one_family").expect("model");
        let f = LocalFunctional::from_native(
            m.fields(),
            "feynkit_renorm::{}::occ(0,feynkit_renorm_field::{}::gh_B)*feynkit_renorm::{}::occ(1,feynkit_renorm_field::{}::src_gh_B)",
        )
        .expect("f");
        assert_eq!(StepScope::full().restrict(&f, "unit").unwrap(), f);
        assert_eq!(restricted(&[CLASS], &[]).restrict(&f, "unit").unwrap(), f);
        assert!(restricted(&[], &[(CLASS, "4")]).restrict(&f, "unit").unwrap().is_zero());
        // a class with no row in the plan is kept, as under full, unless settle_planless dropped it
        assert_eq!(restricted(&[], &[]).restrict(&f, "unit").unwrap(), f);
        let mut s = restricted(&[], &[]);
        s.planless.insert(v(CLASS), PlanlessReach { reaching: 1, unretained: vec!["E1".into()] });
        assert!(s.restrict(&f, "unit").unwrap().is_zero());
        assert!(s.dropped_classes().contains(&v(CLASS)) && !StepScope::full().drops(&v(CLASS)));
    }

    /// A class with no plan row is kept iff every fit element reaching it is retained by the subset fit (an element
    /// reaching a subset class); one unretained element drops it, named with that element.
    #[test]
    fn a_planless_class_is_dropped_by_name_iff_an_unretained_element_reaches_it() {
        let s = restricted(&[&["A", "B"], &["C", "D"]], &[(&["E", "F"], "4")]);
        let subset: BTreeSet<Vec<String>> = [v(&["A", "B"]), v(&["C", "D"])].into_iter().collect();
        let list = |cls: &[&[&str]]| -> Vec<Vec<String>> {
            cls.iter().map(|c| c.iter().map(|x| (*x).to_owned()).collect()).collect()
        };
        // an element declared (and supported) on `cls`
        let el = |n: &str, cls: &[&[&str]]| ElementReach { name: n.to_owned(), declared: list(cls), support: list(cls) };
        // an element declared on `declared` whose functional also has a part on `more` (an antighost part)
        let el2 = |n: &str, declared: &[&[&str]], more: &[&[&str]]| ElementReach {
            name: n.to_owned(),
            declared: list(declared),
            support: list(declared).into_iter().chain(list(more)).collect(),
        };
        // (elements, the planless classes reached: (class, elements reaching, unretained), kept iff none unretained)
        type Case = (Vec<ElementReach>, Vec<(Vec<String>, usize, Vec<&'static str>)>);
        let cases: Vec<Case> = vec![
            // every element reaching the planless class P (Q P, any leg order) is retained: kept
            (vec![el("E1", &[&["B", "A"], &["P", "Q"]]), el("E2", &[&["Q", "P"], &["D", "C"]])], vec![(v(&["P", "Q"]), 2, vec![])]),
            // one unretained element (it reaches only a dropped stage's class and P): P dropped, named with it
            (
                vec![el("E1", &[&["A", "B"], &["P", "Q"]]), el("E3", &[&["F", "E"], &["Q", "P"]])],
                vec![(v(&["P", "Q"]), 2, vec!["E3"])],
            ),
            // an unretained element reaching only plan rows touches no planless class; two unretained ones on R
            (
                vec![el("E4", &[&["E", "F"]]), el("E6", &[&["R"]]), el("E5", &[&["R"], &["E", "F"]])],
                vec![(v(&["R"]), 2, vec!["E5", "E6"])],
            ),
            // reached through the functional only (declared on a subset class): retained, so kept
            (vec![el2("E7", &[&["A", "B"]], &[&["P", "Q"]])], vec![(v(&["P", "Q"]), 1, vec![])]),
            // reached through the functional only, declared on a dropped stage's class: unretained, P dropped
            (vec![el2("E8", &[&["E", "F"]], &[&["Q", "P"]])], vec![(v(&["P", "Q"]), 1, vec!["E8"])]),
            // the functional's part on a subset class does not retain an element declared elsewhere (the fit's rule)
            (vec![el2("E9", &[&["E", "F"]], &[&["A", "B"], &["P", "Q"]])], vec![(v(&["P", "Q"]), 1, vec!["E9"])]),
            // no element at all: nothing reached, nothing dropped
            (vec![], vec![]),
        ];
        for (k, (els, want)) in cases.into_iter().enumerate() {
            let got = planless_reach(&s.classes, &subset, &els);
            let want: BTreeMap<Vec<String>, PlanlessReach> = want
                .into_iter()
                .map(|(c, reaching, n)| (c, PlanlessReach { reaching, unretained: n.into_iter().map(str::to_owned).collect() }))
                .collect();
            assert_eq!(got, want, "case {k}");
            // the scope drops exactly the classes with an unretained element
            let mut sc = s.clone();
            sc.planless = got;
            for (c, r) in &sc.planless {
                assert_eq!(sc.drops(c), !r.unretained.is_empty(), "case {k}: {c:?}");
            }
        }
        // the record: the class by name with its unretained elements; the stamp only when one is dropped
        let mut d = restricted(&[], &[]);
        d.planless.insert(v(&["X"]), PlanlessReach { reaching: 3, unretained: vec![] });
        let mut doc = json!({});
        d.stamp(&mut doc);
        assert_eq!(doc, json!({STAGE_SCOPE_FIELD: "stages_1_2"}));
        d.planless.insert(v(&["Q", "P"]), PlanlessReach { reaching: 2, unretained: vec!["E3".into()] });
        d.stamp(&mut doc);
        assert_eq!(doc[PLANLESS_DROPPED_FIELD], json!([{"class": "P Q", "unretained_elements": ["E3"]}]));
        assert_eq!(d.report()["planless_classes_dropped"][0]["class"], json!("P Q"));
        let mut full = json!({});
        StepScope::full().stamp(&mut full);
        assert_eq!(full, json!({}));
    }
}
