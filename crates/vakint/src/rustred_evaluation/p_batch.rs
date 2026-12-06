//! Route (B) of the pooled stage d) (lane vkpool1, B7; `FORMAT.md` section 9):
//! in round 1 a bucket job writes its Off requests with exactly L loops (L =
//! [`crate::RustRedPSweepSettings::min_loops`], the PACKAGE loop count) into
//! one PBatch contribution; RustRed's batch runner reduces the contributions;
//! in round 2 the bucket job reads the runner's result back.
//!
//! This module holds the switch's preconditions ([`pbatch_level`]) and the
//! contribution's arithmetic; the rounds are `crate::p_integral::stages`'
//! `pbatch` module.

use super::p_zero::{ZeroPrune, zero_prune};
use crate::VakintSettings;

/// Whether `text` is `length` lowercase hexadecimal digits.
fn lower_hex(text: &str, length: usize) -> bool {
    text.len() == length
        && text
            .bytes()
            .all(|byte| matches!(byte, b'0'..=b'9' | b'a'..=b'f'))
}

/// The loop count L of route (B) under `settings`: `None` when route (B) is
/// off ([`crate::RustRedPSweepSettings::pbatch`] unset); with it set, L =
/// `min_loops`, or the refusal at the start of stage d) listing every reason
/// (`FORMAT.md` 9.1): `min_loops` 0 (L not set; never inferred from a
/// bucket), a runner sha256 that is not 64 lowercase hex, a runner commit
/// that is not 40 lowercase hex, `VAKINT_P_ZERO_PRUNE` other than `off`
/// (route (B) takes the zero-sector drop of the settings only).
pub(crate) fn pbatch_level(settings: &VakintSettings) -> Result<Option<usize>, String> {
    pbatch_level_with(settings, zero_prune())
}

/// The contribution's arithmetic for requests of `loops` loops under
/// `settings` (the arithmetic of the stand-alone request), or `None` when it
/// is not one route (B) takes (only the modular ones).
pub(crate) fn pbatch_arithmetic(
    settings: &VakintSettings,
    loops: usize,
) -> Option<rustred::propagator::batch::PBatchArithmetic> {
    use rustred::propagator::batch::PBatchArithmetic;
    use rustred::reduction::OrderedWeightArithmetic;
    match super::p_integral::request_options(settings).arithmetic_for(loops) {
        OrderedWeightArithmetic::ModularSampled(..) => Some(PBatchArithmetic::Sampled),
        OrderedWeightArithmetic::ModularPolynomial(..) => Some(PBatchArithmetic::Polynomial),
        _ => None,
    }
}

fn pbatch_level_with(settings: &VakintSettings, prune: ZeroPrune) -> Result<Option<usize>, String> {
    let sweep = &settings.rustred_p_sweep;
    let Some(pbatch) = &sweep.pbatch else {
        return Ok(None);
    };
    let mut refusals = Vec::new();
    if sweep.min_loops == 0 {
        refusals.push(
            "min_loops is 0: route (B) takes its loop count L (the package loop count) from min_loops".to_owned(),
        );
    }
    if !lower_hex(&pbatch.runner_sha256, 64) {
        refusals.push(format!(
            "the runner sha256 {:?} is not 64 lowercase hex digits",
            pbatch.runner_sha256
        ));
    }
    if !lower_hex(&pbatch.runner_revision, 40) {
        refusals.push(format!(
            "the runner revision {:?} is not a full 40-hex git commit",
            pbatch.runner_revision
        ));
    }
    if prune != ZeroPrune::Off {
        refusals.push(format!(
            "VAKINT_P_ZERO_PRUNE={}: route (B) takes the zero-sector drop of the settings only \
             (RustRedPSweepSettings::zero_sector_drop)",
            prune.as_str()
        ));
    }
    if refusals.is_empty() {
        Ok(Some(sweep.min_loops))
    } else {
        Err(format!(
            "route (B) (RustRedPSweepSettings::pbatch) refused: {}",
            refusals.join("; ")
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{PSweepCampaignUnit, PSweepUnitKind, RustRedPBatch, RustRedPSweepSettings};

    fn settings(min_loops: usize, pbatch: Option<RustRedPBatch>) -> VakintSettings {
        VakintSettings {
            rustred_p_sweep: RustRedPSweepSettings {
                min_loops,
                pbatch,
                ..RustRedPSweepSettings::default()
            },
            ..VakintSettings::default()
        }
    }

    fn runner() -> RustRedPBatch {
        RustRedPBatch::new("a".repeat(64), "0123456789abcdef0123456789abcdef01234567")
    }

    /// FORMAT.md 9.1: off by default; L = min_loops when set; every refusal
    /// listed, none inferred.
    #[test]
    fn route_b_takes_l_from_min_loops_and_refuses_at_start() {
        assert!(RustRedPSweepSettings::default().pbatch.is_none());
        assert_eq!(
            pbatch_level_with(&settings(5, None), ZeroPrune::Early),
            Ok(None)
        );
        assert_eq!(
            pbatch_level_with(&settings(5, Some(runner())), ZeroPrune::Off),
            Ok(Some(5))
        );
        let refused = pbatch_level_with(
            &settings(0, Some(RustRedPBatch::new("A".repeat(64), "1234567"))),
            ZeroPrune::Early,
        )
        .unwrap_err();
        for reason in [
            "min_loops is 0",
            "runner sha256",
            "runner revision",
            "VAKINT_P_ZERO_PRUNE=early",
        ] {
            assert!(refused.contains(reason), "{reason}: {refused}");
        }
        let short = pbatch_level_with(
            &settings(5, Some(RustRedPBatch::new("a".repeat(63), "0".repeat(40)))),
            ZeroPrune::Off,
        )
        .unwrap_err();
        assert!(
            short.contains("runner sha256") && !short.contains("revision"),
            "{short}"
        );
        crate::rustred_evaluation::p_zero::with_zero_prune(ZeroPrune::Off, || {
            assert_eq!(pbatch_level(&settings(5, Some(runner()))), Ok(Some(5)));
        });
    }

    /// FORMAT.md 9.1 and 9.2: the settings' Debug text shows `pbatch` only
    /// when set (last); the other team builds the runner with `new` and the
    /// unit with `..Default::default()`, whose kind is a sweep package.
    #[test]
    fn the_switch_is_debug_neutral_and_the_unit_defaults_to_a_sweep() {
        let off = format!("{:?}", RustRedPSweepSettings::default());
        assert!(!off.contains("pbatch"), "{off}");
        let on = format!("{:?}", settings(5, Some(runner())).rustred_p_sweep);
        assert!(
            on.ends_with(&format!(
                ", package_first: false, pbatch: Some(RustRedPBatch {{ runner_sha256: \"{}\", runner_revision: \
                 \"0123456789abcdef0123456789abcdef01234567\" }}) }}",
                "a".repeat(64)
            )),
            "{on}"
        );
        let unit = PSweepCampaignUnit {
            loops: 5,
            ..Default::default()
        };
        assert_eq!(unit.kind, PSweepUnitKind::Sweep);
        let pbatch = PSweepCampaignUnit {
            kind: PSweepUnitKind::PBatch {
                contribution_sha256: "b".repeat(64),
            },
            ..unit.clone()
        };
        assert_ne!(pbatch, unit);
    }
}
