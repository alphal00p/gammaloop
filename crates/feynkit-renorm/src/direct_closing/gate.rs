//! Step 15, THE release gate: two calls of [`certificate::verify`] over the step's records, partitioned by `(boundary,
//! stage)`. Must hold (a failing proposition refuses `CheckFails`): the `OrderCheck` checks (C2, D-4, the residual, the
//! source projection); `Vanishes` at the stages `hatted`, `deltaS_four_dim`, `agh_image`, `n1`; `CompareStores`
//! (`SourceNotOfStore`); `StrictNormalisation`; `ModelValues`, `MultipletCheck`; `FlavourCovariance`; `ReadBack`; every
//! writer result of check 10 (`WriterGroupZero`, `WriterNonzero`, `WriterCoordinates` discard, `WriterIndexProduct`
//! check). Classifications (a `Fails` verdict is a legitimate outcome): `Vanishes` at the stage `eps_terms` and the
//! `TreeSideErasure` discards. `KeyZero`, `C9`, `Support`, `RulesMin` and a `Vanishes` stage the step does not make are
//! not the step's ([`of_the_step`]): an obligation or kept candidate there refuses `UnaccountedDecision`; a RECORD
//! there goes to the must-hold call, where no obligation claims it: `SubstitutedEvidence`. `FitVerification` has no
//! boundary on this tree.
//!
//! `Prune` records never reach this gate: the certified prune RETURNS its verified records in the `CertifiedPrune`
//! value, which the direct closing carries by value in its ONE prune list ([`super::prunes::PruneList`]), listed in the
//! report and accounted by `invocation.records_sha256`; `release` takes no prune argument. A `Prune` record found in
//! the drained sink is a prune decision no certified prune covers: `UnaccountedDecision`, by the module itself. Every
//! other drained record goes to `verify`: a stray one refuses there (`SubstitutedEvidence`).

use crate::certificate::{self, Boundary, Certificate, GateReport, Identity};

use super::{DirectClosingError as E, Res};

/// The partition of step 15: `Some(true)` must hold, `Some(false)` a classification, `None` only for `Prune` (set
/// apart before). A boundary or `Vanishes` stage the step does not make MUST HOLD: a record there is claimed by no
/// obligation and refuses `SubstitutedEvidence`. No wildcard over boundaries: a boundary added later fails to compile
/// here.
pub(crate) fn must_hold(boundary: Boundary, stage: &str) -> Option<bool> {
    match boundary {
        Boundary::Prune => None,
        _ => Some(of_the_step(boundary, stage).unwrap_or(true)),
    }
}

/// The boundaries and stages the step itself makes: `Some(true)` must hold, `Some(false)` a classification, `None`
/// not the step's (an obligation or kept candidate there refuses `UnaccountedDecision`). No wildcard over boundaries.
pub(crate) fn of_the_step(boundary: Boundary, stage: &str) -> Option<bool> {
    match boundary {
        Boundary::OrderCheck
        | Boundary::CompareStores
        | Boundary::ReadBack
        | Boundary::StrictNormalisation
        | Boundary::ModelValues
        | Boundary::MultipletCheck
        | Boundary::FlavourCovariance
        | Boundary::WriterGroupZero
        | Boundary::WriterNonzero
        | Boundary::WriterIndexProduct
        | Boundary::WriterCoordinates => Some(true),
        Boundary::Vanishes => match stage {
            "hatted" | "deltaS_four_dim" | "agh_image" | "n1" => Some(true),
            "eps_terms" => Some(false),
            _ => None,
        },
        Boundary::TreeSideErasure => Some(false),
        // ModelValuesNg (appended at the merge): M13-ng's decisions, made by the consumer, never by this step (no
        // path of the direct closing calls `certificate::ng`): not the step's, so an obligation there refuses and
        // a record there must hold (fail closed)
        Boundary::Prune
        | Boundary::KeyZero
        | Boundary::C9
        | Boundary::Support
        | Boundary::RulesMin
        | Boundary::ModelValuesNg => None,
    }
}

/// Drains the WHOLE process sink: every record but a `Prune` one, which refuses.
///
/// # Errors
///
/// `UnaccountedDecision`: a `Prune` record in the sink (no certified prune carries it: the returns its records by
/// value).
pub(crate) fn drain() -> Res<Vec<Certificate>> {
    let rest = certificate::take();
    if let Some(c) = rest.iter().find(|c| c.identity.boundary == Boundary::Prune) {
        return Err(E::UnaccountedDecision(format!(
            "a Prune record in the sink ({:?}, scope {}, stage {}, check {}): a prune decision no certified prune carries (the certified prune returns its records by value; refused by the module before verify)",
            c.identity.class, c.identity.scope, c.identity.stage, c.identity.check
        )));
    }
    Ok(rest)
}

/// What step 15 found: the two gate reports.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct Released {
    /// The must-hold call.
    pub invariants: GateReport,
    /// The classifications' call.
    pub classifications: GateReport,
}

/// The two calls of `verify` over `records` (the admitted token's records plus the drained ones), with the
/// `obligations` and `kept` candidates the step computed from its BOUND pre-decision inputs, each partitioned by
/// [`must_hold`]. `producers`: the fields the step's BOUND inputs declare (`verify`: every modular record's fields
/// must EQUAL them, `ProducerFieldsMismatch`). Refusal names pass through (`DirectClosingError::Gate`).
///
/// # Errors
///
/// `UnaccountedDecision`: an obligation, kept candidate or record outside the partition, or a `Prune` record handed
/// in; the gate's refusals.
pub(crate) fn release(
    obligations: &[Identity],
    kept: &[Identity],
    records: &[Certificate],
    producers: &[u64],
    replay: &dyn Fn(&Certificate) -> Option<String>,
) -> Res<Released> {
    let side = |i: &Identity, what: &str| {
        of_the_step(i.boundary, &i.stage).ok_or_else(|| {
            E::UnaccountedDecision(format!(
                "{what} on the boundary {} at the stage {} is outside step 15's partition (refused)",
                i.boundary.name(),
                i.stage
            ))
        })
    };
    let mut parts: [(Vec<Identity>, Vec<Identity>, Vec<Certificate>); 2] = Default::default();
    for o in obligations {
        parts[usize::from(side(o, "an obligation")?)].0.push(o.clone());
    }
    for k in kept {
        parts[usize::from(side(k, "a kept candidate")?)].1.push(k.clone());
    }
    // a record: N3c, outside the step's partition it must hold (claimed by no obligation: SubstitutedEvidence)
    for c in records {
        let hold = must_hold(c.identity.boundary, &c.identity.stage).ok_or_else(|| {
            E::UnaccountedDecision(format!(
                "a {} record handed to verify (Prune records are set apart before; refused)",
                c.identity.boundary.name()
            ))
        })?;
        parts[usize::from(hold)].2.push(c.clone());
    }
    let gate = |(o, k, c): &(Vec<Identity>, Vec<Identity>, Vec<Certificate>), hold: bool| {
        certificate::verify(o, k, c, producers, replay, hold).map_err(E::Gate)
    };
    let invariants = gate(&parts[1], true)?;
    let classifications = gate(&parts[0], false)?;
    Ok(Released {
        invariants,
        classifications,
    })
}
