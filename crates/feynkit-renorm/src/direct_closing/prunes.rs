//! THE prune list of a direct closing: every certified prune a step, an admission or a composition made, each ONE
//! [`BoundPrune`] (the carrier, `certificate::prune_evidence`: the `CertifiedPrune` value with the binding of its
//! producers' fields). The prunes reach the direct closing BY VALUE only: the collector
//! (`certificate::collect_bd_prunes`) around the bodies of step 8, check 9 and step 13 and around the composition's
//! b_d images, and `Brst::breaking_certified` for `Delta1`. Their records were verified by the prune's own gate
//! (`brst::prune_certified`) and never enter a sink, a set or `gate::release`: a `Prune` record found there is
//! `UnaccountedDecision`.
//!
//! The list is keyed by the invocation's `input_sha256` ALONE: a repeat with the same input merges into ONE
//! entry only when it is IDENTICAL (the same evidence: invocation, report and binding); any other repeat is
//! `DuplicateEvidence` (`PruneEvidenceConflict` does not exist). The evidence is COMPUTED from the list, never
//! stored.

use serde_json::Value;

use crate::certificate::{self, BoundPrune, GateRefusal, PruneEvidence, RefusalName};

use super::{DirectClosingError as E, Res};

/// THE list: ONE per carrier (`AdmittedLower`, the step's `Decider`, `Composed`), in first-made order.
#[derive(Clone, Debug, Default)]
pub(crate) struct PruneList(Vec<BoundPrune>);

impl PruneList {
    /// Merges `made` into the list (THE pure merge function): a new `input_sha256` is appended; an identical
    /// repeat merges into the entry already held; a repeat that differs refuses.
    ///
    /// # Errors
    ///
    /// `DuplicateEvidence` (`DirectClosingError::Gate`): two different prunes of one input.
    pub(crate) fn merge(&mut self, made: Vec<BoundPrune>) -> Res<()> {
        let mut out = self.0.clone();
        for p in made {
            let new = p.evidence();
            match out.iter().find(|q| q.prune().invocation.input_sha256 == new.invocation.input_sha256) {
                None => out.push(p),
                Some(held) if held.evidence() == new => {}
                Some(held) => {
                    return Err(E::Gate(GateRefusal {
                        name: RefusalName::DuplicateEvidence,
                        identity: None,
                        detail: format!(
                            "two certified prunes of the input {} differ (records_sha256 {} and {}, bindings {:?} and {:?}): the prune list holds ONE entry per input (refused)",
                            new.invocation.input_sha256,
                            held.prune().invocation.records_sha256,
                            new.invocation.records_sha256,
                            held.binding(),
                            new.binding
                        ),
                    }));
                }
            }
        }
        self.0 = out;
        Ok(())
    }

    /// Merges another list ([`Self::merge`]).
    ///
    /// # Errors
    ///
    /// As [`Self::merge`].
    pub(crate) fn extend(&mut self, other: &PruneList) -> Res<()> {
        self.merge(other.0.clone())
    }

    /// The entries, in first-made order.
    pub(crate) fn entries(&self) -> &[BoundPrune] {
        &self.0
    }

    /// The evidence of every entry, COMPUTED, sorted by `invocation.records_sha256`.
    pub(crate) fn evidence(&self) -> Vec<PruneEvidence> {
        let mut out: Vec<PruneEvidence> = self.0.iter().map(BoundPrune::evidence).collect();
        out.sort_by(|a, b| a.invocation.records_sha256.cmp(&b.invocation.records_sha256));
        out
    }

    /// The report's list (listed, accounted by `invocation.records_sha256`): the ONE JSON form of each
    /// entry ([`PruneEvidence::to_json`]), in [`Self::evidence`]'s order.
    pub(crate) fn report(&self) -> Value {
        Value::Array(self.evidence().iter().map(PruneEvidence::to_json).collect())
    }

    /// The number of their records (each verified by its prune's own gate).
    pub(crate) fn records(&self) -> usize {
        self.0.iter().map(|p| p.prune().records.len()).sum()
    }
}

/// Runs `f` inside the collector (`certificate::collect_bd_prunes`) and merges the prunes it made on this thread into
/// `list` (the bodies of step 8, check 9 and step 13; the composition's b_d images).
///
/// # Errors
///
/// `f`'s; [`PruneList::merge`]'s.
pub(crate) fn collected<R>(list: &mut PruneList, f: impl FnOnce() -> Res<R>) -> Res<R> {
    let (value, made) = certificate::collect_bd_prunes(f)?;
    list.merge(made)?;
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::certificate::Invocation;

    fn prune(input: &str, records_sha256: &str) -> BoundPrune {
        let invocation = Invocation {
            boundary: certificate::Boundary::Prune,
            input_sha256: input.repeat(64),
            candidates: vec![],
            survivors: vec![],
            result_sha256: "c".repeat(64),
            records: 0,
            records_sha256: records_sha256.repeat(64),
            producer_fields: vec![998_244_353],
        };
        let p = crate::brst::CertifiedPrune {
            result: crate::functional::LocalFunctional::default(),
            records: vec![],
            report: certificate::GateReport::default(),
            scope: input.repeat(64),
            invocation,
        };
        BoundPrune::fields(p).expect("a well-formed prune")
    }

    /// THE pure merge function. Key `input_sha256` alone: an identical repeat is ONE entry; a repeat of the same
    /// input that differs is `DuplicateEvidence`; another input is a second entry.
    #[test]
    fn the_prune_list_merges_by_input_alone() {
        let mut l = PruneList::default();
        l.merge(vec![prune("a", "1"), prune("a", "1")]).expect("an identical repeat merges");
        assert_eq!(l.entries().len(), 1);
        l.merge(vec![prune("b", "2")]).expect("another input");
        assert_eq!(l.entries().len(), 2);
        // a good entry before the conflicting one: it must not stay either
        let e = l.merge(vec![prune("d", "4"), prune("a", "3")]).unwrap_err();
        assert_eq!(e.name(), "DuplicateEvidence", "{e}");
        assert_eq!(l.entries().len(), 2, "a refused merge adds nothing");
        assert_eq!(l.report().as_array().map(Vec::len), Some(2));
    }
}
